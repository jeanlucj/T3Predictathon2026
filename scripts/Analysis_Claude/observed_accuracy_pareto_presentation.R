# observed_accuracy_pareto_presentation.R
#
# A presentation version of the observed-accuracy Pareto scatter: three trials,
# both CV schemes, in one 2 x 3 panel grid.
#
#   rows    CV0 (top), CV00 (bottom)
#   columns AWY1_DVPWA_2024, YT_Urb_25, 25_Big6_SVREC_SVREC
#
# facet_grid(..., scales = "free_x") is what the layout asks for: x is free per
# COLUMN, so each trial gets its own genotyped-training-size range, while y stays
# common to every panel. The shared y is the point of the figure -- it is what
# makes the CV00 row visibly lower than the CV0 row.
#
# Inputs and Pareto rule are identical to observed_accuracy_pareto.R; see that
# script's header for what the axes mean. Read-only apart from the one .png.

library(tidyverse)
here::i_am("observed_accuracy_pareto_presentation.R")
out_dir <- here::here("output", "reliability")
fig_path <- here::here("..", "..", "writing", "notes",
                       "observed_pareto_accuracy_presentation.png")

TRIALS <- c("AWY1_DVPWA_2024", "YT_Urb_25", "25_Big6_SVREC_SVREC")
SCHEMES <- c("CV0", "CV00")

sub2alg <- c(Prediction1 = "Pred1", Prediction2 = "Pred2", Prediction3 = "Pred3",
             Prediction4 = "Pred4", Prediction5 = "Pred5")
obs <- readr::read_csv(here::here("data", "core_germplasm_long_with_overlap_df.csv"),
                       show_col_types = FALSE) |>
  dplyr::transmute(trial = studyName, alg = sub2alg[submission_folder],
                   cv = CV_type, accuracy = y)

size <- readr::read_csv(file.path(out_dir, "reliability_by_alg_trial.csv"),
                        show_col_types = FALSE) |>
  dplyr::select(alg, trial, cv, n_train_geno)

# The frontier is a property of the (trial, scheme) cell, so it is computed on the
# FULL table and the three trials are selected afterwards. Subsetting first would
# not change any frontier -- cells are independent -- but computing it on the whole
# table keeps this figure's circles identical to the per-scheme figures'.
on_pareto <- function(acc, size) {
  ok <- !is.na(acc) & !is.na(size); out <- rep(NA, length(acc))
  out[ok] <- vapply(which(ok), function(i)
    !any(ok & acc >= acc[i] & size <= size[i] & (acc > acc[i] | size < size[i])),
    logical(1))
  out
}

lab <- c(Pred1 = "Prediction1", Pred2 = "Prediction2", Pred3 = "Prediction3",
         Pred4 = "Prediction4", Pred5 = "Prediction5")
alg_pal <- setNames(scales::hue_pal()(5), unname(lab))

d <- dplyr::left_join(obs, size, by = c("alg", "trial", "cv")) |>
  dplyr::group_by(trial, cv) |>
  dplyr::mutate(pareto = on_pareto(accuracy, n_train_geno)) |>
  dplyr::ungroup() |>
  dplyr::filter(trial %in% TRIALS, cv %in% SCHEMES,
                !is.na(accuracy), !is.na(n_train_geno), n_train_geno > 0) |>
  dplyr::mutate(alglab = lab[alg],
                trial = factor(trial, levels = TRIALS),
                cv = factor(cv, levels = SCHEMES))

missing <- setdiff(
  paste(rep(TRIALS, each = length(SCHEMES)), SCHEMES),
  paste(d$trial, d$cv))
if (length(missing))
  warning("no plottable points in panel(s): ", paste(missing, collapse = ", "))

p <- ggplot2::ggplot(d, ggplot2::aes(n_train_geno, accuracy)) +
  ggplot2::geom_point(data = ~ dplyr::filter(.x, pareto), shape = 21, size = 5,
                      stroke = 1.1, colour = "grey20", fill = NA) +
  ggplot2::geom_point(ggplot2::aes(colour = alglab), size = 2.6) +
  ggplot2::facet_grid(cv ~ trial, scales = "free_x") +
  ggplot2::scale_x_log10() +
  ggplot2::scale_colour_manual(values = alg_pal) +
  ggplot2::labs(x = "genotyped training size", y = "observed accuracy",
                colour = NULL) +
  ggplot2::theme_bw(base_size = 12) +
  ggplot2::theme(legend.position = "bottom")

ggplot2::ggsave(fig_path, p, width = 10, height = 6.5, dpi = 200)
cat("wrote", normalizePath(fig_path), "\n")
