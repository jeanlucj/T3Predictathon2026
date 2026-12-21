# dev/seeds_vs_reference.R
#
# The five submissions against the RANDOM reference draws, on the optimizer's own trials.
#
# WHY THIS NEEDS NO HELD-OUT TRIALS. The held-out test exists because an incumbent's score is a
# maximum over noisy means on the trials it was selected from (docs/BACKGROUND.md sec. 4). That
# argument applies to the SELECTED configuration and to nothing else. The seeds are fixed before
# any evaluation and the reference population is drawn at random (SEARCH_ALGORITHM.md sec. 5,
# Phase 3/3b), so neither arm was chosen for its score: comparing them in-domain is unbiased,
# and it uses every evaluation in the store rather than the handful a holdout job can afford.
#
# It answers "are the submissions better than a pipeline drawn at random from the search space?",
# which the holdout test is too small to answer, and it prices the selected configuration's
# apparent gain against the same reference distribution.
#
# What it prints, per (domain x scheme) slice, taking the newest run on each:
#   * n_ref, sd_ref            the reference population and the sd_config estimated from it
#   * seed_vs_ref_z            z ~ group + (1|trial_id) + (1|config_hash) on seed + reference
#                              rows ONLY -- nothing the search chose enters the fit
#   * the reference distribution of mean_score, and where the seeds and the selected best sit
#   * the settings combined by inverse variance
#
# The pooled p-value is mildly anti-conservative for the same reason dev/collate_holdout.R's is:
# the seed arm is the same configurations in every setting.
#
#   cd <repo>/scripts/Analysis_Claude/optimizer
#   Rscript dev/seeds_vs_reference.R
#   Rscript dev/seeds_vs_reference.R --store=state/evals_backup20261221.sqlite

if (!file.exists("settings.R"))
  stop("run this from the optimizer ROOT:\n",
       "  cd <repo>/scripts/Analysis_Claude/optimizer\n",
       "  Rscript dev/seeds_vs_reference.R\n",
       "  (working directory was: ", getwd(), ")")

suppressMessages({library(tidyverse); library(lme4)})
here::i_am("dev/seeds_vs_reference.R")
source(here::here("settings.R"))
for (f in list.files(here::here("R"), pattern = "[.]R$", full.names = TRUE)) source(f)

args <- commandArgs(trailingOnly = TRUE)
opt  <- function(n, d = NULL) { h <- grep(paste0("^--", n, "="), args, value = TRUE)
  if (!length(h)) d else sub(paste0("^--", n, "="), "", h[1]) }
o_out <- opt("out", "state/seeds_vs_reference")
hr <- function(t) cat("\n\n", t, "\n", strrep("=", nchar(t)), "\n", sep = "")

base   <- optimizer_settings()
src    <- resolve_read_store(opt("store"), "dev/seeds_vs_reference.R")
con    <- open_store(.copy_store_with_sidecars(src, file.path(tempdir(), "svr_src.sqlite")))
all_ev <- read_evals(con)
runs   <- tibble::as_tibble(DBI::dbGetQuery(con, "SELECT * FROM runs ORDER BY started_ts"))
close_store(con)
if (!nrow(runs)) stop("no run records in ", src, " -- no domain to scope a slice to.")

run_settings <- function(rr) {
  js   <- tryCatch(jsonlite::fromJSON(rr$settings_json), error = function(e) list())
  keep <- names(js)[vapply(js, function(x) is.atomic(x) && length(x) == 1L, logical(1))]
  s <- modifyList(base, js[keep]); s$optimize_scheme <- rr$scheme; s$build <- rr$build; s
}
.bf <- new.env(parent = emptyenv())
build_filtered <- function(scheme, build) {           # the expensive filter, memoised
  k <- paste(scheme, build)
  if (is.null(.bf[[k]]))
    .bf[[k]] <- all_ev |> filter_evals_to_scheme(scheme) |> filter_evals_to_build(build)
  .bf[[k]]
}

# One row per (domain, scheme): the newest run on it. Older runs on the same domain read the
# same evaluations -- the slice is the domain's, not the run's -- so they would be duplicates.
runs$dom_key <- vapply(seq_len(nrow(runs)),
                       function(i) paste(sort(run_universe(runs[i, , drop = FALSE])), collapse = ","),
                       character(1))
sel <- runs |> group_by(dom_key, scheme) |> slice_max(started_ts, n = 1, with_ties = FALSE) |> ungroup()

summ <- list(); seedpos <- list()
for (i in seq_len(nrow(sel))) {
  rr  <- sel[i, , drop = FALSE]
  s   <- run_settings(rr)
  uni <- run_universe(rr)
  sl  <- filter_evals_to_universe(build_filtered(s$optimize_scheme, s$build), uni)
  if (!nrow(sl)) next
  fw     <- .fisher_weights(sl, .min_test(s), .weight_cap(s))
  seed_h <- vapply(seed_configs(s$optimize_scheme), config_hash, character(1))
  # tagged_only = FALSE: on rows written before `source` was stored the population is inferred
  # from arrival order, which is what .reference_sd_config() does and is exact for one run.
  ref    <- setdiff(tryCatch(.reference_hashes(fw, s), error = function(e) character()), seed_h)
  if (!length(ref)) next
  agg    <- aggregate_scores(sl, s)

  # The fit: seed and reference rows only. (1|trial_id) removes the trials each arm happened to
  # draw -- trials vary far more than configurations (LESSONS #19) -- and (1|config_hash) is the
  # error term for a GROUP of configurations, without which `group` is tested against
  # evaluation-level noise.
  d <- fw |> filter(.usable, config_hash %in% c(ref, seed_h)) |>
    mutate(group = factor(if_else(config_hash %in% seed_h, "seed", "reference"),
                          levels = c("reference", "seed")))
  est <- se <- p <- NA_real_; fitn <- "none"
  if (dplyr::n_distinct(d$group) == 2 && dplyr::n_distinct(d$trial_id) > 1 &&
      dplyr::n_distinct(d$config_hash) > 4) {
    m <- tryCatch(suppressMessages(suppressWarnings(
           lmer(.z ~ group + (1 | trial_id) + (1 | config_hash), data = d, weights = .w))),
         error = function(e) NULL)
    if (!is.null(m)) {
      co   <- summary(m)$coefficients
      est  <- co["groupseed", "Estimate"]; se <- co["groupseed", "Std. Error"]
      p    <- 2 * stats::pnorm(-abs(est / se)); fitn <- "lmer"
    }
  }
  a_ref  <- agg |> filter(config_hash %in% ref,    is.finite(mean_score))
  a_seed <- agg |> filter(config_hash %in% seed_h, is.finite(mean_score))
  seedpos[[length(seedpos) + 1]] <- tibble(
    run = rr$run_id, scheme = rr$scheme, config_hash = a_seed$config_hash,
    # seed_configs() names its elements PredictionN, so the hashes never have to be read.
    submission = names(seed_h)[match(a_seed$config_hash, seed_h)],
    seed_mean = a_seed$mean_score,
    pctile_in_ref = vapply(a_seed$mean_score, function(x) mean(a_ref$mean_score <= x), numeric(1)))
  summ[[length(summ) + 1]] <- tibble(
    run = rr$run_id, scheme = rr$scheme, n_dom = length(uni),
    n_ref = nrow(a_ref), n_seed = nrow(a_seed), rows_fit = nrow(d),
    sd_ref = tryCatch(.reference_sd_config(fw, s), error = function(e) NA_real_),
    ref_mean = mean(a_ref$mean_score), ref_sd = stats::sd(a_ref$mean_score),
    ref_max = max(a_ref$mean_score),
    seed_mean = mean(a_seed$mean_score), seed_best = max(a_seed$mean_score),
    selected_best = max(agg$mean_score, na.rm = TRUE),
    seed_vs_ref_z = est, se = se, p = p, fit = fitn)
}
S <- bind_rows(summ)
if (!nrow(S)) stop("no slice has a reference population -- nothing to compare against.")

hr("1. the submissions against random draws from the search space (in-domain, unselected)")
print(S |> select(run, scheme, n_dom, n_ref, n_seed, rows_fit, sd_ref,
                  seed_vs_ref_z, se, p, fit), n = 40, width = 220)
d <- S |> filter(is.finite(se), se > 0)
if (nrow(d)) {
  w <- 1 / d$se^2; e <- sum(w * d$seed_vs_ref_z) / sum(w); sg <- 1 / sqrt(sum(w))
  Q <- sum(w * (d$seed_vs_ref_z - e)^2)
  cat(sprintf("\n  %d setting(s) combined: seed - reference = %+.4f (SE %.4f, 95%% CI %+.4f to %+.4f), two-sided p = %.3f\n",
              nrow(d), e, sg, e - 1.96 * sg, e + 1.96 * sg, 2 * stats::pnorm(-abs(e / sg))))
  cat(sprintf("  heterogeneity: Q = %.2f on %d df (p = %.3f)\n",
              Q, nrow(d) - 1L, stats::pchisq(Q, nrow(d) - 1L, lower.tail = FALSE)))
  cat("  Read it against sd_ref: that is the sd of configuration quality, so an effect well\n",
      "  under one sd_ref says the submissions sit inside the ordinary spread of the space.\n", sep = "")
}

hr("2. the reference distribution, and where the seeds and the selected best sit in it")
print(S |> mutate(best_over_ref_max = selected_best - ref_max,
                  best_over_ref_mean = selected_best - ref_mean) |>
        select(run, scheme, n_ref, ref_mean, ref_sd, ref_max, seed_best, selected_best,
               best_over_ref_max, best_over_ref_mean), n = 40, width = 220)
cat("\n  best_over_ref_max is the apparent gain of optimization over the best random draw. It is\n",
    "  an upper bound on the real one: the selected configuration is a maximum over noisy means\n",
    "  and the reference maximum is taken over far fewer draws. The held-out test is what\n",
    "  separates the two (dev/HOLDOUT.md).\n", sep = "")

hr("3. each submission's percentile in the reference draws")
print(bind_rows(seedpos) |> select(run, scheme, submission, seed_mean, pctile_in_ref) |>
        arrange(run, desc(seed_mean)), n = 100, width = 200)

write_csv(S, paste0(o_out, "_settings.csv"))
write_csv(bind_rows(seedpos), paste0(o_out, "_seeds.csv"))
cat("\nwritten: ", o_out, "_settings.csv, ", o_out, "_seeds.csv\n", sep = "")
