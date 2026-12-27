# test_reference_only.R
#
# settings$reference_only: the run builds the reference population and nothing else.
# Run: Rscript tests/test_reference_only.R
#
# The mode exists to TOP UP a domain whose reference population is short of
# n_random_reference_configs, so .reference_sd_config() declines and selection falls back to the
# fitted sd_config it exists to distrust. This asserts the mode reaches that target WITH
# replication behind each configuration -- configurations at one row each return a boundary 0
# and are declined just the same.

library(tidyverse)
here::i_am("tests/test_reference_only.R")
source(here::here("settings.R"))
invisible(lapply(list.files(here::here("R"), "[.]R$", full.names = TRUE), source))
source(here::here("run_optimizer.R"))   # defines run_optimizer(); does not auto-run when sourced

set.seed(11)

CR <- 2L; RR <- 4L; WANT <- 20L
settings <- modifyList(optimizer_settings(), list(
  simulate           = TRUE,
  reference_only     = TRUE,
  config_replication = CR,
  reference_replication = RR,
  n_random_reference_configs = WANT,
  db_path     = tempfile(fileext = ".sqlite"),
  stop_file   = tempfile(),
  report_path = tempfile(fileext = ".md"),
  max_iters   = 140,
  checkpoint_every = 50
))
floor_n <- max(CR, RR)

run_optimizer(settings)

con   <- open_store(settings$db_path)
evals <- read_evals(con)
fw    <- .fisher_weights(evals, .min_test(settings), .weight_cap(settings))
ref   <- .reference_hashes(fw, settings)

src   <- dplyr::count(evals, source, sort = TRUE)
nev   <- evals |> dplyr::filter(config_hash %in% ref) |> dplyr::count(config_hash)

cat("\n================ REFERENCE-ONLY RESULT ================\n")
cat(sprintf("evaluations stored:     %d\n", nrow(evals)))
print(src)
cat(sprintf("reference configs:      %d (threshold %d)\n", length(ref), WANT))
cat(sprintf("evals per reference cfg: min %d, median %.1f, max %d (floor %d)\n",
            min(nev$n), stats::median(nev$n), max(nev$n), floor_n))

fail <- 0L
# 1. The surrogate is never consulted: no acquisition row, and nothing from the random
#    fallback either, which would mean the branch was bypassed and phase 5 reached.
bad <- setdiff(stats::na.omit(unique(evals$source)),
               c("random_reference", "replicate", paste0("seed:", names(seed_configs()))))
if (length(bad)) {
  cat("\nFAIL: steps taken outside the reference phase: ",
      paste(bad, collapse = ", "), "\n", sep = ""); fail <- 1L
}
# 2. The population reaches the threshold that gates .reference_sd_config().
if (length(ref) < WANT) {
  cat(sprintf("\nFAIL: %d reference configs after %d evaluations, needs %d\n",
              length(ref), nrow(evals), WANT)); fail <- 1L
}
# 3. Replication behind each one, which reaching the count alone would miss. All but the
#    configuration in flight when the budget ran out should be at the floor.
if (sum(nev$n >= floor_n) < length(ref) - 1L) {
  cat(sprintf("\nFAIL: only %d of %d reference configs reached the %d-evaluation floor\n",
              sum(nev$n >= floor_n), length(ref), floor_n)); fail <- 1L
}
# 4. The point of all of it: a finite, positive reference estimate, so selection stops falling
#    back to the fitted sd_config. The stability gate is left ON -- a value it would refuse is
#    not a value the optimizer would use.
rsd <- .reference_sd_config(fw, settings)
cat(sprintf("reference sd_config:     %s\n",
            if (is.finite(rsd)) sprintf("%.4f", rsd) else "NA (declined)"))
if (!is.finite(rsd) || rsd <= 0) {
  cat("\nFAIL: .reference_sd_config() still declines after a reference-only run\n"); fail <- 1L
}

close_store(con)
if (fail) { cat("\nTEST FAILED\n"); quit(save = "no", status = 1) }
cat("\nAll reference-only assertions passed.\n")
