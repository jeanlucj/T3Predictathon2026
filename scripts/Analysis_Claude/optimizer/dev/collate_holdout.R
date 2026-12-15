# dev/collate_holdout.R
#
# One dataset from every held-out test that has been run.
#
# dev/holdout_test.R --report answers "did optimization beat the submissions ON THIS SETTING?",
# one store at a time. With a handful of held-out trials and five fixed submissions, the SE of
# that answer floors at ~0.0086 on the z scale (dev/HOLDOUT.md, "Choosing the trials"), so no
# single setting is likely to clear it. The question this script exists for is the next one up:
# across ALL the settings tested, is the optimized group better? It gathers every holdout store
# into ONE long table and then tests the settings together.
#
#   cd <repo>/scripts/Analysis_Claude/optimizer
#   Rscript dev/collate_holdout.R                                  # stores beside the optimizer's
#   Rscript dev/collate_holdout.R --stores=~/holdouts              # a directory of copied stores
#   Rscript dev/collate_holdout.R --stores=a.sqlite,b.sqlite       # named files
#
# WHAT IT WRITES, IN ORDER
#   1. finds the holdout stores            (--stores, or beside db_path / db_backup_path)
#   2. reads each one's `evals` through a temp copy, never the file itself
#   3. tags every row with its SETTING -- the store's domain tag plus the row's CV scheme --
#      and names the seed rows by submission (Prediction1..5), matching config_hash against
#      seed_configs(); `seed3` is the third hash alphabetically and means a DIFFERENT
#      submission in each store, so labels never travel between stores
#   4. binds them into one row-per-(setting x configuration x held-out trial) table and writes
#      <out>.csv / <out>.rds, plus <out>_by_config.csv and <out>_by_setting.csv
#   5. reports: per-setting fits, then the settings combined, then a pooled model
#
# Options:
#   --stores=<paths>   comma-separated files, directories or globs. A directory is searched for
#                      holdout*.sqlite. Default: dirname(db_path) and dirname(db_backup_path).
#   --out=<prefix>     output path prefix; default state/holdout_collated.
#   --min-trials=2     a setting with fewer scored trials than this is kept in the dataset but
#                      left out of the combined test, where its SE would be meaningless.
#   --no-write         report only, write nothing.
#
# NEEDS NEITHER T3 NOR THE OPTIMIZER'S STORE. Each row carries its own group and scheme, so this
# runs anywhere the holdout stores can be copied to.

if (!file.exists("settings.R"))
  stop("run this from the optimizer ROOT:\n",
       "  cd <repo>/scripts/Analysis_Claude/optimizer\n",
       "  Rscript dev/collate_holdout.R\n",
       "  (working directory was: ", getwd(), ")")

suppressMessages(library(tidyverse))
here::i_am("dev/collate_holdout.R")
source(here::here("settings.R"))
for (f in list.files(here::here("R"), pattern = "[.]R$", full.names = TRUE)) source(f)

args <- commandArgs(trailingOnly = TRUE)
opt  <- function(n, d = NULL) { h <- grep(paste0("^--", n, "="), args, value = TRUE)
  if (!length(h)) d else sub(paste0("^--", n, "="), "", h[1]) }
o_stores <- opt("stores")
o_out    <- opt("out", "state/holdout_collated")
o_min    <- suppressWarnings(as.integer(opt("min-trials", "2")))
o_nowrite <- "--no-write" %in% args
if (!is.finite(o_min)) o_min <- 2L

s  <- optimizer_settings()
hr <- function(t) cat("\n\n", t, "\n", strrep("=", nchar(t)), "\n", sep = "")

# ---- 1. find the stores ----------------------------------------------------
# A holdout store is named holdout[_TAG][_backup].sqlite (dev/HOLDOUT.md, "Where things are
# written"). Working store and durable backup are the same results, so one TAG keeps one file:
# whichever holds more rows, which after a node wipe is the backup.
.store_tag <- function(p) {
  b <- tools::file_path_sans_ext(basename(p))
  b <- sub("_backup$", "", sub("^holdout", "", b))
  b <- sub("^_", "", b)
  if (nzchar(b)) b else "default"
}

store_paths <- if (is.null(o_stores)) {
  dirs <- unique(c(dirname(s$db_path %||% "state/x"),
                   if (nzchar(s$db_backup_path %||% "")) dirname(s$db_backup_path)))
  unlist(lapply(dirs, function(d)
    list.files(d, pattern = "^holdout.*[.]sqlite$", full.names = TRUE)))
} else {
  unlist(lapply(trimws(strsplit(o_stores, ",")[[1]]), function(p) {
    p <- path.expand(p)
    if (dir.exists(p)) list.files(p, pattern = "^holdout.*[.]sqlite$", full.names = TRUE)
    else Sys.glob(p)
  }))
}
store_paths <- unique(store_paths[file.exists(store_paths %||% character())])

if (!length(store_paths))
  stop("no holdout store found.\n",
       "  Looked in: ", paste(if (is.null(o_stores)) c(dirname(s$db_path %||% "state/x"),
         dirname(s$db_backup_path %||% "")) else o_stores, collapse = ", "), "\n",
       "  The stores are written on the node that ran the job and are named\n",
       "  holdout[_TAG][_backup].sqlite beside the optimizer's db_backup_path. Copy them to one\n",
       "  directory and name it:  Rscript dev/collate_holdout.R --stores=<dir>", call. = FALSE)

# ---- 2+3. read each store, tag every row -----------------------------------
# Seed rows are named by SUBMISSION, not by hash order. seed_configs() is scheme-dependent
# (Prediction5 submitted a different model per scheme), so the lookup is built per scheme.
.seed_lookup <- local({
  cache <- list()
  function(scheme) {
    if (!scheme %in% c("CV0", "CV00")) return(character())
    if (is.null(cache[[scheme]])) {
      sc <- seed_configs(scheme)
      cache[[scheme]] <<- stats::setNames(names(sc), vapply(sc, config_hash, character(1)))
    }
    cache[[scheme]]
  }
})

# The six subtask methods, which is what "the same algorithm skeleton" means. Contenders are
# bred from shared elites, so configurations are not independent draws and skeletons are the
# honest count (dev/HOLDOUT.md, section 4 of the report).
.skeleton <- function(json) {
  cfg <- tryCatch(config_from_json(json), error = function(e) list())
  paste(vapply(names(SUBTASKS), function(st) {
    x <- as.character(cfg[[paste0(st, ".method")]] %||% "?")
    if (length(x) == 1L) x else "?"
  }, character(1)), collapse = "|")
}

read_holdout_store <- function(path) {
  cp  <- .copy_store_with_sidecars(path, file.path(tempdir(), paste0("collate_", basename(path))))
  con <- suppressMessages(open_store(cp))
  on.exit(close_store(con), add = TRUE)
  e <- read_evals(con)
  if (!nrow(e)) return(NULL)
  # The group is the one thing `evals` has no column for; holdout_test.R carries it in run_id.
  e$group <- sub("^holdout:", "", e$run_id %||% NA_character_)
  e <- dplyr::filter(e, .data$group %in% c("contender", "seed"))
  if (!nrow(e)) return(NULL)
  e$store_file <- path
  e$store_tag  <- .store_tag(path)
  e
}

cat("stores\n")
raw <- list()
for (p in store_paths) {
  e <- tryCatch(read_holdout_store(p), error = function(err) {
    cat(sprintf("  %-44s unreadable: %s\n", basename(p), conditionMessage(err))); NULL })
  cat(sprintf("  %-44s %5s holdout row(s)\n", basename(p), if (is.null(e)) "0" else nrow(e)))
  if (!is.null(e)) raw[[p]] <- e
}
if (!length(raw)) stop("every store opened, none held holdout rows (run_id `holdout:*`).", call. = FALSE)

# One file per tag: the working store and its backup are the same evaluations.
keep <- tibble::tibble(path = names(raw),
                       tag  = vapply(raw, function(e) e$store_tag[1], character(1)),
                       n    = vapply(raw, nrow, integer(1))) |>
  dplyr::group_by(.data$tag) |> dplyr::arrange(dplyr::desc(.data$n)) |>
  dplyr::mutate(use = dplyr::row_number() == 1L) |> dplyr::ungroup()
if (any(!keep$use)) {
  cat("\n  same domain tag seen twice (working store and its backup); using the fuller file:\n")
  for (i in which(!keep$use))
    cat(sprintf("    dropped %s (%d rows) in favour of %s\n", basename(keep$path[i]), keep$n[i],
                basename(keep$path[keep$tag == keep$tag[i] & keep$use][1])))
}
raw <- raw[keep$path[keep$use]]

d <- dplyr::bind_rows(raw)

# THE ANALYSIS UNIT is domain tag x CV scheme, not the store. One store normally holds one
# scheme, but nothing stops a domain being optimized under both, and pooling CV0 with CV00
# inside one comparison would be wrong.
d <- d |>
  dplyr::mutate(scheme  = .data$scheme %||% NA_character_,
                setting = paste0(.data$store_tag, "/", .data$scheme))

# Names and skeletons, per distinct configuration within a scheme.
cfgs <- d |> dplyr::distinct(.data$scheme, .data$config_hash, .data$group, .data$config_json) |>
  dplyr::mutate(skeleton = vapply(.data$config_json, .skeleton, character(1)))
cfgs$config_label <- mapply(function(sch, h, g) {
  if (identical(g, "seed")) {
    nm <- .seed_lookup(sch)[h]
    if (!is.na(nm)) return(nm)
    paste0("seed_", substr(h, 1, 8))            # a seed the current seed_configs() no longer makes
  } else paste0("opt_", substr(h, 1, 8))
}, cfgs$scheme, cfgs$config_hash, cfgs$group, USE.NAMES = FALSE)

d <- d |>
  dplyr::left_join(dplyr::select(cfgs, "scheme", "config_hash", "config_label", "skeleton"),
                   by = c("scheme", "config_hash"))

# The Fisher-z scale and inverse-variance weights every score-level estimate in this project
# uses -- a score is a correlation over n_test accessions, not an observation of equal worth.
d <- .fisher_weights(d, .min_test(s), .weight_cap(s)) |>
  dplyr::rename(z = ".z", w = ".w", usable = ".usable") |>
  dplyr::select(-".n_test")

# ---- 4. the dataset --------------------------------------------------------
cols <- c("setting", "store_tag", "scheme", "group", "config_label", "config_hash", "skeleton",
          "trial_id", "study_name", "program_name", "location_name", "year",
          "status", "reason", "score", "n_test", "z", "w", "usable",
          "seconds", "build", "ts", "store_file")
long <- d |> dplyr::select(dplyr::any_of(cols)) |>
  dplyr::arrange(.data$setting, .data$group != "contender", .data$config_label, .data$trial_id)

by_config <- long |> dplyr::filter(.data$usable) |>
  dplyr::group_by(.data$setting, .data$scheme, .data$group, .data$config_label,
                  .data$config_hash, .data$skeleton) |>
  dplyr::summarise(n_trials = dplyr::n(), mean_score = mean(.data$score),
                   sd_score = stats::sd(.data$score), mean_z = mean(.data$z),
                   wtd_mean_z = stats::weighted.mean(.data$z, .data$w),
                   mean_n_test = mean(.data$n_test, na.rm = TRUE), .groups = "drop") |>
  dplyr::arrange(.data$setting, dplyr::desc(.data$mean_score))

hr("1. what is in the dataset")
cat(sprintf("%d rows: %d setting(s), %d configuration(s), %d held-out trial(s)\n",
            nrow(long), dplyr::n_distinct(long$setting),
            dplyr::n_distinct(long$config_hash), dplyr::n_distinct(long$trial_id)))
inv <- long |> dplyr::group_by(.data$setting) |>
  dplyr::summarise(trials = dplyr::n_distinct(.data$trial_id),
                   opt = dplyr::n_distinct(.data$config_hash[.data$group == "contender"]),
                   seeds = dplyr::n_distinct(.data$config_hash[.data$group == "seed"]),
                   cells = dplyr::n(), scored = sum(.data$usable),
                   rate = .data$scored / .data$cells,
                   builds = paste(sort(unique(stats::na.omit(.data$build))), collapse = ","),
                   .groups = "drop")
print(inv, n = Inf)
if (any(grepl(",", inv$builds)))
  cat("\n  ** a setting spanning two builds has had the pipeline change under it; those rows are\n",
      "     not interchangeable (filter_evals_to_build() is what the optimizer uses). **\n", sep = "")
bad <- dplyr::filter(long, !.data$usable)
if (nrow(bad)) {
  cat("\nunscored cells (a configuration's mean is taken over whatever it survived):\n")
  print(dplyr::count(bad, .data$setting, .data$status, .data$reason, sort = TRUE), n = Inf)
}
miss <- long |> dplyr::filter(.data$group == "seed") |>
  dplyr::group_by(.data$setting) |>
  dplyr::summarise(n = dplyr::n_distinct(.data$config_label), .groups = "drop") |>
  dplyr::filter(.data$n < 5)
if (nrow(miss)) {
  cat("\n  ** fewer than five submissions in: ", paste(miss$setting, collapse = ", "),
      " -- the seed arm is incomplete there.\n", sep = "")
}

if (!o_nowrite) {
  dir.create(dirname(here::here(o_out)), showWarnings = FALSE, recursive = TRUE)
  readr::write_csv(long, here::here(paste0(o_out, ".csv")))
  saveRDS(long, here::here(paste0(o_out, ".rds")))
  readr::write_csv(by_config, here::here(paste0(o_out, "_by_config.csv")))
  cat("\nwritten:\n  ", here::here(paste0(o_out, ".csv")), "   (one row per setting x configuration x trial)\n",
      "  ", here::here(paste0(o_out, ".rds")), "   (the same, types preserved)\n",
      "  ", here::here(paste0(o_out, "_by_config.csv")), "\n", sep = "")
}

# ---- 5a. each setting on its own -------------------------------------------
# The same model dev/holdout_test.R section 3 fits: group FIXED, configuration RANDOM so that
# group is tested against configuration-level variance rather than evaluation noise.
.fit_one <- function(dd) {
  ok <- dplyr::filter(dd, .data$usable)
  out <- list(est = NA_real_, se = NA_real_, fit = "none",
              n_opt = dplyr::n_distinct(ok$config_hash[ok$group == "contender"]),
              n_seed = dplyr::n_distinct(ok$config_hash[ok$group == "seed"]),
              n_trial = dplyr::n_distinct(ok$trial_id), p_w = NA_real_, p_t = NA_real_,
              diff_mean = NA_real_)
  if (out$n_opt < 1 || out$n_seed < 1) return(out)
  ok$group <- factor(ok$group, levels = c("contender", "seed"))
  # Per-configuration means, the descriptive comparison and the distribution-free tests.
  pc <- ok |> dplyr::group_by(.data$config_hash, .data$group) |>
    dplyr::summarise(m = mean(.data$score), .groups = "drop")
  cs <- pc$m[pc$group == "contender"]; ss <- pc$m[pc$group == "seed"]
  out$diff_mean <- mean(cs) - mean(ss)
  out$p_w <- tryCatch(suppressWarnings(
    stats::wilcox.test(cs, ss, alternative = "greater")$p.value), error = function(e) NA_real_)
  out$p_t <- tryCatch(stats::t.test(cs, ss, alternative = "greater")$p.value,
                      error = function(e) NA_real_)
  # Drop the trial term when there are too few trials to estimate it; keep going rather than
  # lose the setting from the combined test for want of one variance component.
  forms <- c(if (out$n_trial >= 3) "z ~ group + (1 | trial_id) + (1 | config_hash)",
             "z ~ group + (1 | config_hash)")
  for (f in forms) {
    fit <- tryCatch(suppressMessages(suppressWarnings(
      lme4::lmer(stats::as.formula(f), data = ok, weights = ok$w))), error = function(e) NULL)
    if (is.null(fit)) next
    co <- summary(fit)$coefficients
    i  <- grep("^group", rownames(co))
    if (!length(i)) next
    out$est <- -co[i, 1]              # negate: `contender` is the reference level
    out$se  <- co[i, 2]
    out$fit <- if (grepl("trial_id", f)) "trial+config" else "config only"
    break
  }
  # Last resort: the Welch comparison of per-configuration means, on the z scale.
  if (!is.finite(out$est)) {
    zc <- ok |> dplyr::group_by(.data$config_hash, .data$group) |>
      dplyr::summarise(m = mean(.data$z), .groups = "drop")
    tt <- tryCatch(stats::t.test(zc$m[zc$group == "contender"], zc$m[zc$group == "seed"]),
                   error = function(e) NULL)
    if (!is.null(tt)) {
      out$est <- unname(diff(rev(tt$estimate))); out$se <- tt$stderr; out$fit <- "welch"
    }
  }
  out
}

hr("2. each setting on its own (optimized - seeds, z scale)")
per <- long |> dplyr::group_by(.data$setting) |> dplyr::group_split() |>
  purrr::map_dfr(function(dd) {
    r <- .fit_one(dd)
    tibble::tibble(setting = dd$setting[1], scheme = dd$scheme[1],
                   n_trial = r$n_trial, n_opt = r$n_opt, n_seed = r$n_seed,
                   skeletons = dplyr::n_distinct(dd$skeleton[dd$group == "contender"]),
                   est = r$est, se = r$se,
                   p_one_sided = stats::pnorm(r$est / r$se, lower.tail = FALSE),
                   diff_r = r$diff_mean, p_wilcox = r$p_w, p_welch = r$p_t, fit = r$fit)
  })
print(dplyr::mutate(per, dplyr::across(c("est", "se", "diff_r"), ~ round(.x, 4)),
                    dplyr::across(dplyr::starts_with("p_"), ~ round(.x, 3))),
      n = Inf, width = Inf)
cat("\n  est/se are on the Fisher-z scale; diff_r is the difference of raw mean accuracies.\n",
    "  `fit` says which model carried the estimate; `skeletons` is how many DISTINCT method\n",
    "  skeletons the optimized configurations collapse to -- their effective sample size.\n", sep = "")
if (!o_nowrite) {
  readr::write_csv(per, here::here(paste0(o_out, "_by_setting.csv")))
  cat("  ", here::here(paste0(o_out, "_by_setting.csv")), "\n", sep = "")
}

# ---- 5b. the settings together ---------------------------------------------
hr("3. the settings together")
use <- dplyr::filter(per, is.finite(.data$est), is.finite(.data$se), .data$se > 0,
                     .data$n_trial >= o_min)
dropped <- dplyr::anti_join(per, use, by = "setting")
if (nrow(dropped))
  cat("  left out (no usable estimate, or fewer than ", o_min, " trials): ",
      paste(dropped$setting, collapse = ", "), "\n\n", sep = "")
if (nrow(use) < 2) {
  cat("  fewer than two settings with an estimate; nothing to combine.\n")
} else {
  k  <- nrow(use); wi <- 1 / use$se^2
  fe <- sum(wi * use$est) / sum(wi); fe_se <- sqrt(1 / sum(wi))
  Q  <- sum(wi * (use$est - fe)^2)
  C  <- sum(wi) - sum(wi^2) / sum(wi)
  tau2 <- max(0, (Q - (k - 1)) / C)                       # DerSimonian-Laird
  w2 <- 1 / (use$se^2 + tau2)
  re <- sum(w2 * use$est) / sum(w2); re_se <- sqrt(1 / sum(w2))
  pv <- function(e, se) stats::pnorm(e / se, lower.tail = FALSE)
  cat(sprintf("  %d settings combined (inverse-variance over the per-setting estimates)\n", k))
  cat(sprintf("  fixed effect : %+.4f  (SE %.4f, 95%% CI %+.4f to %+.4f)  one-sided p = %.4f\n",
              fe, fe_se, fe - 1.96 * fe_se, fe + 1.96 * fe_se, pv(fe, fe_se)))
  cat(sprintf("  random effect: %+.4f  (SE %.4f, 95%% CI %+.4f to %+.4f)  one-sided p = %.4f\n",
              re, re_se, re - 1.96 * re_se, re + 1.96 * re_se, pv(re, re_se)))
  cat(sprintf("  on the correlation scale: fixed %+.4f, random %+.4f\n", tanh(fe), tanh(re)))
  cat(sprintf("  heterogeneity: Q = %.2f on %d df (p = %.3f), tau = %.4f, I2 = %.0f%%\n",
              Q, k - 1, stats::pchisq(Q, k - 1, lower.tail = FALSE), sqrt(tau2),
              100 * max(0, (Q - (k - 1)) / max(Q, .Machine$double.eps))))
  # Two tests that assume nothing about the SEs, for when a per-setting SE is itself shaky.
  npos <- sum(use$est > 0)
  bt <- stats::binom.test(npos, k, alternative = "greater")
  cat(sprintf("\n  direction only: %d of %d settings favour the optimized group (sign test p = %.3f)\n",
              npos, k, bt$p.value))
  if (k >= 3) {
    st <- stats::t.test(use$est, alternative = "greater")
    cat(sprintf("  unweighted mean of the %d estimates: %+.4f (one-sided t p = %.3f)\n",
                k, mean(use$est), st$p.value))
  }
  cat("\n  CAVEAT the inverse-variance weighting cannot see: the SEED ARM IS THE SAME FIVE\n",
      "  CONFIGURATIONS in every setting, so the per-setting estimates share those five\n",
      "  configuration effects and are not fully independent. That shared part inflates nothing\n",
      "  in the trials or the contenders, but it means the p-values above are mildly\n",
      "  anti-conservative. Section 4 is the model that accounts for it.\n", sep = "")
}

# ---- 5c. one model over everything -----------------------------------------
hr("4. pooled model over all settings")
# Each term and why it is there:
#   (1|setting)             settings differ in difficulty; a between-setting intercept
#   (1|setting:trial_id)    trials nest in settings, and a trial held out of two settings is not
#                           the same observation twice
#   (1|config_hash)         the five submissions recur across settings: this is the shared part
#                           section 3 cannot see
#   (1|setting:config_hash) a configuration's performance moves with the setting; the error term
#                           for group once config_hash is in
ok <- dplyr::filter(long, .data$usable) |>
  dplyr::mutate(group = factor(.data$group, levels = c("contender", "seed")))
if (dplyr::n_distinct(ok$setting) < 2 || dplyr::n_distinct(ok$group) < 2) {
  cat("  needs two settings and both groups.\n")
} else {
  forms <- c("z ~ group + (1|setting) + (1|setting:trial_id) + (1|config_hash) + (1|setting:config_hash)",
             "z ~ group + (1|setting) + (1|setting:trial_id) + (1|config_hash)",
             "z ~ group + (1|setting:trial_id) + (1|config_hash)",
             "z ~ group + (1|trial_id) + (1|config_hash)")
  fit <- NULL; used <- NA_character_
  for (f in forms) {
    fit <- tryCatch(suppressMessages(suppressWarnings(
      lme4::lmer(stats::as.formula(f), data = ok, weights = ok$w))), error = function(e) NULL)
    if (!is.null(fit)) { used <- f; break }
  }
  if (is.null(fit)) {
    cat("  no pooled model would fit; section 3 is the answer.\n")
  } else {
    co <- summary(fit)$coefficients
    i  <- grep("^group", rownames(co))
    est <- -co[i, 1]; se <- co[i, 2]
    cat("  ", used, "\n", sep = "")
    if (!identical(used, forms[1]))
      cat("  (the fuller models above it would not fit)\n")
    cat(sprintf("\n  optimized - seeds = %+.4f  (SE %.4f, 95%% CI %+.4f to %+.4f) on the z scale\n",
                est, se, est - 1.96 * se, est + 1.96 * se))
    cat(sprintf("  one-sided p = %.4f;  on the correlation scale: %+.4f\n",
                stats::pnorm(est / se, lower.tail = FALSE), tanh(est)))
    v <- as.data.frame(lme4::VarCorr(fit))
    cat("\n  variance components (sd):\n")
    for (r in seq_len(nrow(v)))
      cat(sprintf("    %-24s %.3f\n", v$grp[r], v$sdcor[r]))
    cat("\n  sd for config_hash against sd for setting:config_hash says how much of a\n",
        "  configuration's standing travels between settings. If the interaction dominates,\n",
        "  a configuration optimized on one setting is not a configuration for another, and\n",
        "  that is the finding whatever the group term says.\n", sep = "")
  }
}

# ---- how much of this is independent ---------------------------------------
hr("5. how much to trust it")
sk <- long |> dplyr::group_by(.data$group) |>
  dplyr::summarise(configs = dplyr::n_distinct(.data$config_hash),
                   skeletons = dplyr::n_distinct(.data$skeleton), .groups = "drop")
print(sk, n = Inf)
cat("\n  More than five seed configurations is correct, not a fault: Prediction5 submitted a\n",
    "  different model per scheme, so it is two configurations across a CV0 and a CV00 setting.\n",
    sep = "")
cat("\n  SMAC breeds contenders by crossover and mutation from shared elites, so configurations\n",
    "  are not independent draws. Where a setting's skeleton count (section 2) is well below its\n",
    "  configuration count, its effective sample size is nearer the skeletons, and sections 3\n",
    "  and 4 are weaker than their n suggests.\n", sep = "")
rec <- long |> dplyr::filter(.data$group == "contender") |>
  dplyr::group_by(.data$config_hash) |>
  dplyr::summarise(settings = dplyr::n_distinct(.data$setting), .groups = "drop") |>
  dplyr::filter(.data$settings > 1)
if (nrow(rec))
  cat(sprintf("\n  %d optimized configuration(s) were tested in more than one setting; they are\n",
              nrow(rec)),
      "  one configuration, not several, and the pooled model treats them that way.\n", sep = "")
cat("\n\ndone.\n")
