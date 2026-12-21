# tools/plan_multiple.R
#
# Read multiple_settings.R, validate it, and emit one row per setting for a shell to loop over.
#
#   cd <repo>/scripts/Analysis_Claude/optimizer
#   Rscript tools/plan_multiple.R --check        # human summary + the wall-clock arithmetic
#   Rscript tools/plan_multiple.R --time-needed  # ONE sbatch --time value, or exit 1
#   Rscript tools/plan_multiple.R                # TSV on stdout: file <TAB> days <TAB> holdouts
#
# Options:
#   --file=<path>        the plan; default multiple_settings.R in the optimizer root
#   --check              validate and describe, emit no TSV
#   --time-needed        print the allocation this plan needs, as D-HH:MM:SS, and nothing else.
#                        Exits 1 with the reason when the plan CANNOT fit `max_wall_days`, which
#                        is what container/submit_reference.sh refuses to submit on. It reads
#                        the plan ONLY -- no settings.R, no domain files, no store -- so it runs
#                        on a login node, where settings.local.R's cluster_scratch_paths() would
#                        otherwise stop it.
#   --skip-holdout       no holdout test after each setting, so no 24 h reserve per setting.
#                        Implied by MULTI_SKIP_HOLDOUT=1 in the environment.
#   --days=<n>           override days_per_setting (a short shakeout of a real plan)
#   --barrier-hours=<n>  override the plan's `barrier_hours` (below)
#   --max-days=<n>       override the plan's `max_wall_days`
#
# WHAT A SAFE ALLOCATION HAS TO COVER, and why the obvious sum is short. After each window the
# driver touches the stop file and then WAITS for every worker to finish the evaluation it is
# inside -- `run_workers.sh` ends in `wait`, so this is a hard barrier. On 0.9.0 rows a median
# evaluation takes 9 min but the tail does not: 99% under 6.3 h, 99.9% under 34 h, longest
# 252 h. With a dozen workers in flight the barrier is the MAX of a dozen such draws, so the
# allocation needs a per-setting allowance for it (`barrier_hours`) on top of the windows
# themselves. A campaign that budgets only the windows loses its last settings to
# MULTI_MIN_OPT_HOURS, which is what happened on 2026-12-17.
#
# WHY A SEPARATE SCRIPT. container/t3multi_ceres.sh is bash and the plan is R, so something has
# to read one and hand it to the other. Putting it here rather than in the job script means the
# plan is checkable BEFORE a three-week allocation starts, from a login node, in a second -- and
# the checks below are the ones worth running early, because every one of them describes work
# that would otherwise fail on day four or, worse, succeed and mean nothing.
#
# On stdout goes ONLY the TSV; everything else is a message, i.e. stderr. A caller doing
# `plan=$(Rscript tools/plan_multiple.R)` must not get a banner in its first row.
#
# Read-only: no store, no network, no credentials.

if (!file.exists("settings.R"))
  stop("run this from the optimizer ROOT:\n",
       "  cd <repo>/scripts/Analysis_Claude/optimizer\n",
       "  Rscript tools/plan_multiple.R --check\n",
       "  (working directory was: ", getwd(), ")")

suppressMessages(library(tidyverse))
here::i_am("tools/plan_multiple.R")

args <- commandArgs(trailingOnly = TRUE)
opt  <- function(n, d = NULL) { h <- grep(paste0("^--", n, "="), args, value = TRUE)
  if (!length(h)) d else sub(paste0("^--", n, "="), "", h[1]) }
o_file    <- opt("file", here::here("multiple_settings.R"))
o_check   <- "--check" %in% args
o_time    <- "--time-needed" %in% args
o_skip    <- "--skip-holdout" %in% args ||
             identical(Sys.getenv("MULTI_SKIP_HOLDOUT"), "1")
o_days    <- suppressWarnings(as.numeric(opt("days", NA)))
o_barrier <- suppressWarnings(as.numeric(opt("barrier-hours", NA)))
o_maxdays <- suppressWarnings(as.numeric(opt("max-days", NA)))

# settings.R and R/ are needed only to VALIDATE the domain files, which --time-needed does not
# do. Loading them on a login node stops: settings.local.R splices in cluster_scratch_paths(),
# and that refuses to compute a WAL store path outside a SLURM job. --time-needed has to work
# there, because that is where sbatch is.
if (!o_time) {
  source(here::here("settings.R"))
  for (f in list.files(here::here("R"), pattern = "[.]R$", full.names = TRUE)) source(f)
}

# How long a holdout test is allowed before the driver stops starting new settings. Matches the
# --time in container/submit_holdout.sh, which is the only measurement there is of what one
# costs. Read by the driver, printed here so the two cannot disagree silently.
HOLDOUT_RESERVE_HOURS <- 24
# The shortest window the driver will start, so a plan whose windows are under it loses
# settings however much wall clock it is given (container/t3multi_ceres.sh, MULTI_MIN_OPT_HOURS).
MIN_OPT_HOURS <- suppressWarnings(as.numeric(Sys.getenv("MULTI_MIN_OPT_HOURS", "2")))
if (!is.finite(MIN_OPT_HOURS)) MIN_OPT_HOURS <- 2
# Per-setting allowance for the stop barrier, when the plan does not say (see the header).
DEFAULT_BARRIER_HOURS <- 24
# The site ceiling, when the plan does not say.
DEFAULT_MAX_WALL_DAYS <- 21

# An sbatch --time value from a number of seconds, always rounded UP to the whole hour: a
# ceiling that lands mid-hour buys nothing and reads like a measurement rather than a budget.
.slurm_time <- function(seconds) {
  s <- as.numeric(seconds)
  s <- ceiling(s / 3600) * 3600
  d <- s %/% 86400; r <- s %% 86400
  sprintf("%d-%02d:%02d:%02d", d, r %/% 3600, (r %% 3600) %/% 60, r %% 60)
}

# THE arithmetic, in one place because --check describes it and --time-needed acts on it.
# Every term is per setting, and the barrier term is charged for the LAST setting too: when the
# allocation ends inside the barrier SLURM kills the evaluations in flight, which is the work
# the window was spent on.
.wall_clock <- function(days, barrier_hours, skip_holdout) {
  n <- length(days)
  opt_d  <- sum(days)
  bar_d  <- n * barrier_hours / 24
  hold_d <- if (isTRUE(skip_holdout)) 0 else n * HOLDOUT_RESERVE_HOURS / 24
  list(n = n, opt_days = opt_d, barrier_days = bar_d, holdout_days = hold_d,
       total_days = opt_d + bar_d + hold_d)
}

# ---- read ------------------------------------------------------------------
# A plan is R source, so an error in it is an R error. Evaluate it in its own environment: the
# plan must not be able to redefine a setting or a function this script just sourced.
if (!file.exists(o_file))
  stop("no plan at ", o_file, "\n  copy multiple_settings.R.example and edit it.", call. = FALSE)
e <- new.env(parent = globalenv())
tryCatch(sys.source(o_file, envir = e),
         error = function(err)
           stop(basename(o_file), " does not parse: ", conditionMessage(err), call. = FALSE))

days_global <- get0("days_per_setting", envir = e, ifnotfound = NULL)
if (is.finite(o_days)) days_global <- o_days
plan_list   <- get0("setting_file_names_holdouts", envir = e, ifnotfound = NULL)

if (is.null(days_global) || length(days_global) != 1L ||
    !is.finite(suppressWarnings(as.numeric(days_global))) || as.numeric(days_global) <= 0)
  stop(basename(o_file), " must define `days_per_setting` as one positive number", call. = FALSE)
if (!is.list(plan_list) || !length(plan_list))
  stop(basename(o_file), " must define `setting_file_names_holdouts` as a non-empty list()",
       call. = FALSE)

# Optional, plan-level, with the command line winning over both: a campaign on a site with a
# different ceiling, or one whose evaluations are known to be short, says so in the plan.
plan_num <- function(nm, default) {
  v <- suppressWarnings(as.numeric(get0(nm, envir = e, ifnotfound = NA_real_)))
  if (length(v) != 1L || is.na(v) || v < 0) default else v
}
barrier_hours <- if (is.finite(o_barrier)) o_barrier else plan_num("barrier_hours", DEFAULT_BARRIER_HOURS)
max_wall_days <- if (is.finite(o_maxdays)) o_maxdays else plan_num("max_wall_days", DEFAULT_MAX_WALL_DAYS)

# Per-setting windows, needed by both modes. A malformed `days` is reported by the validation
# below; here it only has to not crash the arithmetic.
setting_days <- vapply(plan_list, function(el) {
  d <- suppressWarnings(as.numeric((if (is.list(el)) el$days else NULL) %||% days_global))
  if (length(d) != 1L || is.na(d)) NA_real_ else d
}, numeric(1))

# ---- --time-needed: the allocation, or a refusal ---------------------------
# stdout carries ONE line and only when the plan fits, so a caller can write
#   t=$(Rscript tools/plan_multiple.R --time-needed) || exit 1
# and know that an empty answer never reaches sbatch.
if (o_time) {
  if (anyNA(setting_days))
    stop("setting ", paste(which(is.na(setting_days)), collapse = ", "),
         " has no usable `days`; run --check for the details", call. = FALSE)
  w <- .wall_clock(setting_days, barrier_hours, o_skip)
  message(sprintf("plan        : %s", o_file))
  message(sprintf("settings    : %d", w$n))
  message(sprintf("windows     : %.2f d (%s)", w$opt_days,
                  paste(sprintf("%g", setting_days), collapse = " + ")))
  message(sprintf("stop barrier: %.2f d (%g h x %d settings)", w$barrier_days, barrier_hours, w$n))
  message(sprintf("holdouts    : %.2f d%s", w$holdout_days,
                  if (o_skip) "  (skipped)" else sprintf("  (%g h x %d settings)",
                                                         HOLDOUT_RESERVE_HOURS, w$n)))
  message(sprintf("total       : %.2f d, against a %g d ceiling", w$total_days, max_wall_days))

  short <- setting_days * 24 < MIN_OPT_HOURS
  if (any(short))
    stop("setting(s) ", paste(which(short), collapse = ", "), " ask for under ",
         MIN_OPT_HOURS, " h of optimizing, and the driver refuses to START a window that ",
         "short (MULTI_MIN_OPT_HOURS). Raise `days` to at least ",
         sprintf("%.3f", MIN_OPT_HOURS / 24), " d.", call. = FALSE)
  if (w$total_days > max_wall_days) {
    # The per-setting allowances are FIXED: shortening the windows cannot touch them, so when
    # they alone overrun the ceiling, "use shorter windows" is not an option and must not be
    # offered -- it is how the arithmetic produces advice like `days_per_setting <- 0.000`.
    fixed_d  <- w$barrier_days + w$holdout_days
    fit_days <- (max_wall_days - fixed_d) / w$n
    fit_sets <- floor(max_wall_days / (w$total_days / w$n))
    fixes <- character()
    if (fit_days * 24 >= MIN_OPT_HOURS)
      fixes <- c(fixes, sprintf("days_per_setting <- %.3f   (keeping all %d settings%s)",
                                fit_days, w$n, if (o_skip) "" else " and their holdout tests"))
    if (fit_sets >= 1 && fit_sets < w$n)
      fixes <- c(fixes, sprintf("%d setting(s) instead of %d, at the current %g d each",
                                fit_sets, w$n, days_global))
    fixes <- c(fixes, sprintf("barrier_hours <- <less than %g>, if this domain's evaluations are short",
                              barrier_hours))
    stop(sprintf("this plan cannot fit: it needs %.2f days and the ceiling is %g.\n", 
                 w$total_days, max_wall_days),
         if (fit_days * 24 < MIN_OPT_HOURS)
           sprintf(paste0("  Its per-setting allowances alone come to %.2f d (%g h barrier%s",
                          " x %d settings), so NO window length fits.\n"),
                   fixed_d, barrier_hours,
                   if (o_skip) "" else sprintf(" + %g h holdout", HOLDOUT_RESERVE_HOURS), w$n)
         else "",
         "  Any ONE of these makes it fit:\n    ", paste(fixes, collapse = "\n    "),
         "\n  Splitting the plan in two jobs is the other way, and it also gets you a\n",
         "  complete scheme if the first job is cut short (dev/HOLDOUT.md).",
         call. = FALSE)
  }
  cat(.slurm_time(w$total_days * 86400), "\n", sep = "")
  quit(save = "no", status = 0)
}

# ---- validate --------------------------------------------------------------
# Each check names the failure it prevents, because "invalid plan" on day four is not actionable.
problems <- character()
note     <- function(...) problems <<- c(problems, paste0(...))

rows <- purrr::imap(plan_list, function(el, i) {
  where <- sprintf("setting %d", i)
  if (!is.list(el)) { note(where, ": not a list()"); return(NULL) }
  sf <- el$setting_file_name
  ho <- el$holdouts
  if (!is.character(sf) || length(sf) != 1L || !nzchar(sf)) {
    note(where, ": `setting_file_name` must be one non-empty string"); return(NULL)
  }
  if (!is.character(ho) || !length(ho) || any(!nzchar(ho))) {
    note(where, " (", sf, "): `holdouts` must be a non-empty character vector. A setting with ",
         "no holdouts cannot be tested, which is the whole point of the sequence."); return(NULL)
  }
  d <- el$days %||% days_global
  if (length(d) != 1L || !is.finite(suppressWarnings(as.numeric(d))) || as.numeric(d) <= 0) {
    note(where, " (", sf, "): `days` must be one positive number"); return(NULL)
  }

  path <- if (startsWith(sf, "/")) sf else here::here(sf)
  if (!file.exists(path)) {
    note(where, ": no settings file at ", path, "\n      ",
         "settings.local.*.R is gitignored -- copy it to this checkout.")
    return(NULL)
  }
  # The same reader run_optimizer.R and holdout_test.R use, so a file that passes here cannot
  # fail there: it enforces that a domain file sets only keys that can identify a run.
  ov <- tryCatch(read_domain_settings(path), error = function(err) {
    note(where, " (", sf, "): ", conditionMessage(err)); NULL })
  if (is.null(ov)) return(NULL)

  # THE INVARIANT. A holdout inside its own target domain means the optimizer trains on the
  # trial the test then "holds out", and the comparison with the submissions is worthless.
  # Checkable offline only when the domain names its trials; programs/years/locations resolve
  # against the live catalogue, so those are reported as unchecked rather than assumed clean.
  td   <- ov$target_domain
  bad  <- if (!is.null(td$trials)) intersect(ho, as.character(td$trials)) else character()
  if (length(bad))
    note(where, " (", sf, "): holdout(s) ", paste(bad, collapse = ", "),
         " are IN target_domain$trials. Remove them from the domain or drop them as holdouts; ",
         "as written the test would hold out a trial the optimizer trained on.")
  unchecked <- is.null(td$trials) &&
    any(!vapply(td[c("programs", "years", "locations")], is.null, logical(1)))

  tibble::tibble(settings_file = sf, days = as.numeric(d),
                 holdouts = paste(ho, collapse = ","), n_holdouts = length(ho),
                 scheme = as.character(ov$optimize_scheme %||% NA_character_),
                 n_domain_trials = length(td$trials %||% character()),
                 unchecked = unchecked)
}) |> purrr::compact() |> dplyr::bind_rows()

# One file per setting: the holdout store is named from it (holdout_XYZ.sqlite), so two settings
# sharing a file would write one store and the second would be read as the first.
if (nrow(rows)) {
  dup <- rows$settings_file[duplicated(rows$settings_file)]
  if (length(dup))
    note("duplicate settings file(s): ", paste(unique(dup), collapse = ", "),
         ". Each setting needs its own file -- the holdout store is named after it.")
}

if (length(problems))
  stop("plan ", basename(o_file), " has ", length(problems), " problem(s):\n  - ",
       paste(problems, collapse = "\n  - "), call. = FALSE)
if (!nrow(rows)) stop("plan ", basename(o_file), " yielded no settings", call. = FALSE)

# ---- emit ------------------------------------------------------------------
if (o_check) {
  message("plan      : ", o_file)
  message("settings  : ", nrow(rows), "   days_per_setting: ", days_global,
          if (is.finite(o_days)) "  (overridden by --days)" else "")
  print(as.data.frame(rows[c("settings_file", "scheme", "days", "n_domain_trials",
                             "n_holdouts", "holdouts")]), row.names = FALSE)
  if (any(rows$unchecked))
    message("\nNOTE: ", sum(rows$unchecked), " setting(s) define the domain by ",
            "program/year/location rather than by trial name, so the holdout-not-in-domain ",
            "check could not run offline for them. Confirm with ",
            "dev/check_domain_coverage.R against today's catalogue.")
  # Holdout names are resolved to ids by holdout_test.R against the LIVE catalogue, so a trial
  # T3 has since renamed fails there, hours in, not here. The offline check cannot see that.
  message("\nNOT checked here (needs T3): that every holdout name still resolves. ",
          "Run dev/check_trial_renames.R if any of these trials are older than a few months.")
  w <- .wall_clock(rows$days, barrier_hours, o_skip)
  message(sprintf(paste0("\nwall clock: %.1f d optimizing + %.1f d stop barrier (%g h x %d)",
                         " + %.1f d holdout tests%s = %.1f days"),
                  w$opt_days, w$barrier_days, barrier_hours, w$n, w$holdout_days,
                  if (o_skip) " (skipped)" else "", w$total_days))
  message(sprintf("            --time must be at least %s; the ceiling here is %g days%s",
                  .slurm_time(w$total_days * 86400), max_wall_days,
                  if (w$total_days > max_wall_days) "  ** THIS PLAN EXCEEDS IT **" else ""))
  if (any(rows$days * 24 < MIN_OPT_HOURS))
    message(sprintf(paste0("            ** %d setting(s) ask for under %g h and the driver will",
                           " not START a window that short (MULTI_MIN_OPT_HOURS) **"),
                    sum(rows$days * 24 < MIN_OPT_HOURS), MIN_OPT_HOURS))
  message("\nrun it with: container/submit_multiple.local.sh")
  message("  (container/submit_reference.sh for a reference-only campaign: it asks this script",
          " for --time)")
} else {
  # TSV only. No header: the driver reads it with `while IFS=$'\t' read -r f d h`.
  for (i in seq_len(nrow(rows)))
    cat(sprintf("%s\t%g\t%s\n", rows$settings_file[i], rows$days[i], rows$holdouts[i]))
}
