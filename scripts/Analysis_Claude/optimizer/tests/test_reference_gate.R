# test_reference_gate.R
#
# Phase 1c: no search until this slice has its own randomly-drawn population.
# Run: Rscript tests/test_reference_gate.R
#
# THE REGRESSION THIS REPRODUCES. `n_random_init` gates on SCORED configurations in the slice,
# and a slice arrives pre-populated -- universes overlap and filter_evals_to_universe() keeps any
# evaluation whose TRIAL is in the list, whoever produced it. On the six build-0.9.0 runs, 73-100%
# of each slice's configurations were first evaluated before that run started, so the gate was
# satisfied on step one by configurations another domain's SURROGATE had chosen. `random_init`
# has zero rows anywhere in the real store, and four of six domains never reached
# reference_min_configs. This store is seeded the same way: configurations tagged
# `acquisition_merf`, as an inherited slice looks.

library(tidyverse)
here::i_am("tests/test_reference_gate.R")
source(here::here("settings.R"))
invisible(lapply(list.files(here::here("R"), "[.]R$", full.names = TRUE), source))
source(here::here("run_optimizer.R"))

set.seed(5)

MIN_CFG <- 6L; MAX_CFG <- 12L; CR <- 2L; RR <- 3L
db <- tempfile(fileext = ".sqlite")
settings <- modifyList(optimizer_settings(), list(
  simulate              = TRUE,
  config_replication    = CR,
  reference_replication = RR,
  reference_min_configs = MIN_CFG,
  reference_max_configs = MAX_CFG,
  n_random_init         = 25,     # left high on purpose: the inherited rows satisfy it at once
  db_path     = db,
  stop_file   = tempfile(),
  report_path = tempfile(fileext = ".md"),
  max_iters   = 60,
  checkpoint_every = 1000
))
floor_n <- max(CR, RR)

# ---- the inherited slice: 40 configurations another domain's surrogate chose ---------------
con <- open_store(db)
inherited <- replicate(40, repair_config(sample_config()), simplify = FALSE)
for (j in seq_along(inherited)) for (k in 1:2)
  store_eval(con, inherited[[j]], paste0("simtrial_", 900000 + k), settings$optimize_scheme,
             0.2 + stats::rnorm(1, 0, 0.05), 100L, "ok",
             build = settings$build, source = "acquisition_merf")
# The seeds too, so Phase 1 is satisfied and the gate is the next thing reached.
for (sd_cfg in seed_configs(settings$optimize_scheme))
  store_eval(con, sd_cfg, "simtrial_900001", settings$optimize_scheme, 0.2, 100L, "ok",
             build = settings$build, source = "seed:x")
n_before <- nrow(read_evals(con))
close_store(con)

stopifnot(sum(is.finite(aggregate_scores(
  read_evals(open_store(db)), settings)$mean_score)) >= settings$n_random_init)

run_optimizer(settings)

con   <- open_store(db)
evals <- read_evals(con)
new   <- evals[seq(n_before + 1L, nrow(evals)), , drop = FALSE]
fw    <- .fisher_weights(evals, .min_test(settings), .weight_cap(settings))
ref   <- .reference_hashes(fw, settings, tagged_only = TRUE)
nev   <- evals |> dplyr::filter(config_hash %in% ref) |> dplyr::count(config_hash)

cat("\n================ REFERENCE GATE RESULT ================\n")
cat(sprintf("inherited rows before the run: %d\n", n_before))
print(dplyr::count(new, source, sort = TRUE))
cat(sprintf("randomly-drawn configs: %d (floor %d, cap %d)\n", length(ref), MIN_CFG, MAX_CFG))
if (nrow(nev)) cat(sprintf("evals per drawn config: min %d, max %d (floor %d)\n",
                           min(nev$n), max(nev$n), floor_n))

fail <- 0L
# 1. THE REGRESSION: the gate fires despite n_scored being past n_random_init on step one.
if (!any(new$source == "random_init")) {
  cat("\nFAIL: no random_init step -- the inherited rows satisfied the gate again\n"); fail <- 1L
}
# 2. No search until the floor is met. Every step up to the one that reached MIN_CFG drawn
#    configurations must be a draw or a top-up of one.
first_src <- new$source[order(new$id)]
k <- which(cumsum(first_src == "random_init") == MIN_CFG)[1]
if (is.na(k)) {
  cat(sprintf("\nFAIL: the run never reached %d drawn configurations in %d steps\n",
              MIN_CFG, nrow(new))); fail <- 1L
} else if (any(!first_src[seq_len(k)] %in% c("random_init", "replicate"))) {
  cat("\nFAIL: a search step ran before the floor was met: ",
      paste(unique(setdiff(first_src[seq_len(k)], c("random_init", "replicate"))),
            collapse = ", "), "\n", sep = ""); fail <- 1L
}
# 3. Replication behind them -- the count alone returns a boundary estimate and is declined.
if (nrow(nev) && sum(nev$n >= floor_n) < length(ref) - 1L) {
  cat(sprintf("\nFAIL: only %d of %d drawn configs reached the %d-evaluation floor\n",
              sum(nev$n >= floor_n), length(ref), floor_n)); fail <- 1L
}
# 4. The cap terminates it: the gate must not draw past reference_max_configs, however the
#    estimate turns out. A genuine 0 is a finding, not a reason to draw forever.
if (length(ref) > MAX_CFG) {
  cat(sprintf("\nFAIL: %d drawn configs, past the cap of %d\n", length(ref), MAX_CFG)); fail <- 1L
}
# 5. Having cleared the gate, the run searches -- the preamble must not be absorbing.
if (is.finite(k) && !any(first_src[-seq_len(k)] %in% c("acquisition_merf", "acquisition_blocked",
                                                       "acquisition_pooled", "random_fallback",
                                                       "random_reference"))) {
  cat("\nFAIL: nothing but reference work after the floor was met\n"); fail <- 1L
}

close_store(con)
if (fail) { cat("\nTEST FAILED\n"); quit(save = "no", status = 1) }
cat("\nAll reference-gate assertions passed.\n")
