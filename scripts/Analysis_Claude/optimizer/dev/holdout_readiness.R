# dev/holdout_readiness.R
#
# Is a held-out test worth running on this store yet, and did the last one measure anything?
#
# dev/holdout_test.R builds its grid from ONE run's contenders and needs T3 to resolve the
# held-out trials. This reads the whole store offline and answers the two questions that come
# before that:
#
#   1. READINESS, per (domain x scheme) slice -- how large the reference population is, whether
#      .reference_sd_config() yields a usable estimate, and how many configurations the two
#      selection rules would therefore put in the grid. `ref_pop` counts tagged random draws and `ref_scored` those of them with a usable
#      score, which is what the Phase 1c gate and .reference_sd_config() both count.
#      `pool_mean` is the `--select=mean` pool
#      and `pool_ucb` the `--select=ucb` one. WATCH pool_mean: with a usable reference estimate
#      the BLUPs are no longer exactly tied, so the tied set collapses to ONE configuration and
#      --max-equal stops binding. n_opt = 1 against 5 fixed seeds floors the SE of the group
#      difference at about 1.1 x sd_config (dev/HOLDOUT.md, "Choosing the trials").
#
#   2. RANK VALIDITY, for each holdout store already written -- does a configuration's in-domain
#      mean_score predict its held-out score? The group test asks whether the optimized arm beats
#      the seeds; this asks the prior question, whether the ranking carries any out-of-domain
#      information at all. `dom_spread` is the range of in-domain estimates among the
#      configurations that were tested: when it is ~0 the arm was a tied set, i.e. a random
#      sample of the space rather than an optimized configuration, and the group test is then
#      comparing the submissions with random draws.
#
# NEEDS NEITHER T3 NOR A LIVE OPTIMIZER: each run record carries its own trial universe.
#
#   cd <repo>/scripts/Analysis_Claude/optimizer
#   Rscript dev/holdout_readiness.R
#   Rscript dev/holdout_readiness.R --store=state/evals_backup20261221.sqlite --stores=state/final_holdouts
#
# Options:
#   --store=<path>    the optimizer store to read. Default: resolve_read_store().
#   --stores=<dir>    directory of holdout*.sqlite for section 2. Default: state/final_holdouts.
#                     --stores=none skips section 2.
#   --out=<prefix>    where the two tables are written; default state/holdout_readiness.

if (!file.exists("settings.R"))
  stop("run this from the optimizer ROOT:\n",
       "  cd <repo>/scripts/Analysis_Claude/optimizer\n",
       "  Rscript dev/holdout_readiness.R\n",
       "  (working directory was: ", getwd(), ")")

suppressMessages(library(tidyverse))
here::i_am("dev/holdout_readiness.R")
source(here::here("settings.R"))
for (f in list.files(here::here("R"), pattern = "[.]R$", full.names = TRUE)) source(f)

args <- commandArgs(trailingOnly = TRUE)
opt  <- function(n, d = NULL) { h <- grep(paste0("^--", n, "="), args, value = TRUE)
  if (!length(h)) d else sub(paste0("^--", n, "="), "", h[1]) }
o_store  <- opt("store")
o_stores <- opt("stores", "state/final_holdouts")
o_out    <- opt("out", "state/holdout_readiness")
hr <- function(t) cat("\n\n", t, "\n", strrep("=", nchar(t)), "\n", sep = "")

base   <- optimizer_settings()
src    <- resolve_read_store(o_store, "dev/holdout_readiness.R")
con    <- open_store(.copy_store_with_sidecars(src, file.path(tempdir(), "readiness_src.sqlite")))
all_ev <- read_evals(con)
runs   <- tibble::as_tibble(DBI::dbGetQuery(con, "SELECT * FROM runs ORDER BY started_ts"))
close_store(con)
if (!nrow(runs)) stop("no run records in ", src, " -- nothing to report a domain for.")

# A run's own settings, over the current ones. Only the atomic keys are taken: the rest
# (paths, sizing) must stay as this checkout has them, since the store and cache are local.
run_settings <- function(rr) {
  js   <- tryCatch(jsonlite::fromJSON(rr$settings_json), error = function(e) list())
  keep <- names(js)[vapply(js, function(x) is.atomic(x) && length(x) == 1L, logical(1))]
  s <- modifyList(base, js[keep])
  s$optimize_scheme <- rr$scheme
  s$build <- rr$build
  s
}
# filter_evals_to_build() parses every row's config_json, so it is the expensive step and is
# memoised on (scheme, build) -- a dozen runs share four distinct answers.
.bf <- new.env(parent = emptyenv())
build_filtered <- function(scheme, build) {
  k <- paste(scheme, build)
  if (is.null(.bf[[k]]))
    .bf[[k]] <- all_ev |> filter_evals_to_scheme(scheme) |> filter_evals_to_build(build)
  .bf[[k]]
}
slice_for <- function(s, uni) filter_evals_to_universe(build_filtered(s$optimize_scheme, s$build), uni)

# aggregate_scores() fits a mixed model and runs the reference stability draws, so it is
# memoised too: the rank-validity section asks for the same slices again.
.ag <- new.env(parent = emptyenv())
agg_for <- function(s, uni, key) {
  if (is.null(.ag[[key]])) .ag[[key]] <- aggregate_scores(slice_for(s, uni), s)
  .ag[[key]]
}

# ---- 1. readiness, one row per run ----------------------------------------
hr("1. what a holdout test would select, per run")
ready <- map_dfr(seq_len(nrow(runs)), function(i) {
  rr  <- runs[i, , drop = FALSE]
  s   <- run_settings(rr)
  uni <- run_universe(rr)
  sl  <- slice_for(s, uni)
  if (!nrow(sl)) return(NULL)
  fw  <- .fisher_weights(sl, .min_test(s), .weight_cap(s))
  agg <- tryCatch(agg_for(s, uni, rr$run_id), error = function(e) NULL)
  if (is.null(agg) || !nrow(agg)) return(NULL)
  vc  <- attr(agg, "var_comps")
  sp  <- .contender_spec(s)
  okc <- dplyr::filter(agg, is.finite(mean_score))
  pool_mean <- okc$config_hash[okc$mean_score >= max(okc$mean_score) - 1e-8]
  pool_ucb  <- tryCatch(.in_play(agg, sp$z, sp$delta, sp$rule), error = function(e) character())
  seed_h <- vapply(seed_configs(s$optimize_scheme), config_hash, character(1))
  tibble(run = rr$run_id, started = substr(rr$started_ts, 1, 10), build = rr$build,
         scheme = rr$scheme, n_dom = length(uni), rows = nrow(sl),
         configs = dplyr::n_distinct(sl$config_hash), trials = dplyr::n_distinct(sl$trial_id),
         ref_pop = length(tryCatch(.reference_hashes(fw, s), error = function(e) character())),
         ref_scored = local({
           r <- tryCatch(.reference_hashes(fw, s), error = function(e) character())
           dplyr::n_distinct(fw$config_hash[fw$.usable & fw$config_hash %in% r])
         }),
         sd_ref = tryCatch(.reference_sd_config(fw, s), error = function(e) NA_real_),
         sd_config_fit = if (!is.null(vc) && "sd_config" %in% names(vc)) vc[["sd_config"]] else NA_real_,
         sd_trial = if (!is.null(vc) && "sd_trial" %in% names(vc)) vc[["sd_trial"]] else NA_real_,
         pool_mean = length(pool_mean), pool_ucb = length(pool_ucb),
         best_mean = max(okc$mean_score),
         seed_best = suppressWarnings(max(okc$mean_score[okc$config_hash %in% seed_h])))
})
print(ready |> select(run, started, scheme, n_dom, rows, configs, ref_pop, ref_scored,
                      sd_ref, sd_config_fit), n = 50, width = 220)
cat("\n")
print(ready |> select(run, scheme, pool_mean, pool_ucb, best_mean, seed_best), n = 50, width = 220)
cat("\n  pool_mean = 1 is the degenerate case: a usable sd_ref un-ties the BLUPs, so `--select=mean`\n",
    "  puts ONE configuration in the grid whatever --max-equal says. pool_mean in the thousands is\n",
    "  the opposite failure -- sd_config fitted at 0, every configuration shrunk onto the grand mean.\n", sep = "")

# ---- 2. rank validity against the holdout stores ---------------------------
if (!identical(o_stores, "none")) {
  files <- if (dir.exists(o_stores))
    list.files(o_stores, pattern = "^holdout.*[.]sqlite$", full.names = TRUE) else
    Sys.glob(o_stores)
  if (!length(files)) {
    message("no holdout stores under ", o_stores, " -- section 2 skipped.")
  } else {
    hr("2. does the in-domain ranking predict the held-out score?")
    hold <- map_dfr(files, function(p) {
      cn <- DBI::dbConnect(RSQLite::SQLite(), p); on.exit(DBI::dbDisconnect(cn))
      tibble::as_tibble(DBI::dbGetQuery(cn, "SELECT * FROM evals")) |>
        mutate(store = sub("^holdout_?", "",
                           sub("_backup$", "", tools::file_path_sans_ext(basename(p)))))
    })
    # Match each store to the run it drew contenders from: same scheme, every tested
    # configuration present in that run's slice, and NO held-out trial inside its universe --
    # the last is the condition that makes it a holdout at all.
    cand <- map_dfr(unique(hold$store), function(st) {
      h <- filter(hold, store == st)
      map_dfr(seq_len(nrow(runs)), function(i) {
        rr <- runs[i, , drop = FALSE]
        if (!identical(rr$scheme, unique(h$scheme)[1])) return(NULL)
        s <- run_settings(rr); uni <- run_universe(rr)
        tibble(store = st, run = rr$run_id, build = rr$build, n_dom = length(uni),
               cfg_in_slice = mean(unique(h$config_hash) %in% slice_for(s, uni)$config_hash),
               trials_in_universe = sum(unique(h$trial_id) %in% as.character(uni)))
      })
    })
    pick <- cand |> filter(cfg_in_slice > 0.9, trials_in_universe == 0) |>
      group_by(store) |> slice_max(build, n = 1, with_ties = FALSE) |> ungroup()
    if (!nrow(pick)) {
      message("no run matches any holdout store's configurations -- section 2 skipped.")
      rank_rows <- tibble()
    } else {
      print(pick, width = 200)
      rank_rows <- map_dfr(seq_len(nrow(pick)), function(k) {
        rr  <- runs[match(pick$run[k], runs$run_id), , drop = FALSE]
        s   <- run_settings(rr); uni <- run_universe(rr)
        agg <- agg_for(s, uni, rr$run_id)
        seed_h <- vapply(seed_configs(s$optimize_scheme), config_hash, character(1))
        hold |> filter(store == pick$store[k], status == "ok", is.finite(score),
                       n_test > .min_test(s)) |>
          mutate(z = atanh(pmin(pmax(score, -0.999), 0.999)),
                 w = .eval_weight(n_test, .weight_cap(s))) |>
          group_by(config_hash) |>
          summarise(z_hold = weighted.mean(z, w), n_trial_hold = n(), .groups = "drop") |>
          left_join(select(agg, config_hash, mean_score, n, n_ok), by = "config_hash") |>
          mutate(store = pick$store[k], run = rr$run_id, scheme = rr$scheme,
                 z_dom = atanh(mean_score),
                 group = if_else(config_hash %in% seed_h, "seed", "contender"))
      })
      per <- rank_rows |> filter(is.finite(z_dom), is.finite(z_hold)) |> group_by(store, run, scheme) |>
        summarise(n_cfg = n(), n_contender = sum(group == "contender"),
                  dom_spread = diff(range(z_dom)), hold_spread = diff(range(z_hold)),
                  r = if (n() > 2 && sd(z_dom) > 0) cor(z_dom, z_hold) else NA_real_,
                  rho = if (n() > 2 && sd(z_dom) > 0) cor(z_dom, z_hold, method = "spearman") else NA_real_,
                  p = if (n() > 2 && sd(z_dom) > 0) cor.test(z_dom, z_hold)$p.value else NA_real_,
                  .groups = "drop")
      print(per, n = 50, width = 220)
      dd <- rank_rows |> filter(is.finite(z_dom), is.finite(z_hold)) |> group_by(store) |>
        filter(sd(z_dom) > 0) |>
        mutate(x = z_dom - mean(z_dom), y = z_hold - mean(z_hold)) |> ungroup()
      if (nrow(dd) > 5) {
        m <- lm(y ~ 0 + x, data = dd); co <- summary(m)$coefficients
        cat(sprintf("\n  pooled within-store slope of held-out z on in-domain z: %+.2f (SE %.2f, p %.3f, n %d over %d store(s))\n",
                    co[1,1], co[1,2], co[1,4], nrow(dd), dplyr::n_distinct(dd$store)))
        cat("  A slope of 1 would mean the in-domain estimate transfers one for one; 0 that it\n",
            "  carries no out-of-domain information. Read it against dom_spread: a setting whose\n",
            "  tested configurations span almost no in-domain range cannot estimate this slope.\n", sep = "")
      }
    }
  }
}

write_csv(ready, paste0(o_out, "_runs.csv"))
if (exists("rank_rows") && nrow(rank_rows)) write_csv(rank_rows, paste0(o_out, "_rank.csv"))
cat("\nwritten: ", o_out, "_runs.csv",
    if (exists("rank_rows") && nrow(rank_rows)) paste0(", ", o_out, "_rank.csv") else "", "\n", sep = "")
