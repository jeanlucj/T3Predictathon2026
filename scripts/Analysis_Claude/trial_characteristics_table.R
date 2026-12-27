# trial_characteristics_table.R
#
# Builds the manuscript Table 1: characteristics of the nine Predictathon focal
# trials. Adds to the T3 study metadata already in writing/notes/Trial_characteristics.csv
# the two counts the manuscript sentence needs -- accessions phenotyped for grain
# yield, and how many of those the recommended focal VCF genotyped -- plus plot
# counts, yield range and marker counts.
#
# Accession matching is synonym-aware: a recommended VCF may carry an accession
# under a demoted preliminary name, so VCF sample ids are canonicalized through
# output/reliability/synonym_map.rds before intersecting (see
# project_vcf_synonym_matching).
#
# LOCATION: Claude-generated; scripts/Analysis_Claude/. Read-only inputs; writes
# ./output/trial_characteristics_table.csv.

library(tidyverse)
here::i_am("trial_characteristics_table.R")

pheno_dir <- here::here("..", "..", "T3_predictathon_scripts", "data",
                        "observed_data", "Original_Trial_Data")
vcf_dir   <- here::here("..", "..", "T3_predictathon_scripts", "data",
                        "recommended_vcfs")
meta_path <- here::here("..", "..", "writing", "notes", "Trial_characteristics.csv")
map_path  <- here::here("output", "reliability", "synonym_map.rds")

alias <- if (file.exists(map_path)) readRDS(map_path) else character()
canon <- function(s) {
  hit <- alias[s]
  ifelse(is.na(hit), s, unname(hit))
}

# Sample ids from a VCF header line, plus the variant count.
read_vcf_header <- function(path) {
  con <- file(path, "r")
  on.exit(close(con))
  samples <- character()
  repeat {
    l <- readLines(con, 1L)
    if (!length(l)) break
    if (startsWith(l, "#CHROM")) {
      samples <- strsplit(l, "\t")[[1]][-(1:9)]
      break
    }
  }
  samples
}

count_variants <- function(path) {
  as.integer(system2("sh", c("-c", shQuote(paste("grep -vc '^#'", shQuote(path)))),
                     stdout = TRUE))
}

# Wheat market class. T3 carries no market-class field, so each trial is assigned
# from the strongest evidence available, recorded in `basis`:
#   description -- the T3 study description names the class;
#   trial_code  -- the program's own trial code names it (OHRWW = organic hard red
#                  winter wheat; the Spooner nursery is nonetheless a diverse organic
#                  panel that also carries other classes);
#   entries     -- the entry names identify it (MSU codes red/white as MI__R/MI__W;
#                  TAM 114/204/304 and Amigos are hard red winter; Kaskaskia and
#                  AgriMAXX are soft red winter; MN-Torgy/Shelly are hard red spring;
#                  Alliance/Everest/Jagalene/Zenda are hard red winter);
#   program     -- the breeding program's market class, no finer evidence found.
MARKET_CLASS <- tibble::tribble(
  ~study_name,                  ~market_class,                                     ~basis,
  "2025_AYT_Aurora",            "Hard red winter",                                 "entries",
  "24Crk_AY2-3",                "Hard red spring",                                 "entries",
  "25_Big6_SVREC_SVREC",        "Soft red winter (some soft white winter)",        "entries",
  "CornellMaster_2025_McGowan", "Soft white and soft red winter",                   "program",
  "YT_Urb_25",                  "Soft red winter",                                 "entries",
  "AWY1_DVPWA_2024",            "Soft white winter",                               "description",
  "OHRWW_2025_SPO",             "Hard red winter (organic)",                       "trial_code",
  "TCAP_2025_MANKS",            "Hard red winter (wild relative introgressions)",  "entries",
  "STP1_2025_MCG",              "Hard red winter",                                 "entries"
)

yield_col <- "Grain yield - kg/ha|CO_321:0001218"

trials <- meta_path |>
  readr::read_csv(show_col_types = FALSE) |>
  dplyr::pull(study_name)

per_trial <- purrr::map(trials, function(tr) {
  ph <- readr::read_csv(file.path(pheno_dir, paste0(tr, ".csv")),
                        show_col_types = FALSE)
  y <- ph[[yield_col]]

  acc_all   <- unique(ph$germplasmName)
  acc_yield <- unique(ph$germplasmName[!is.na(y)])

  # Per-accession mean yield, for the range reported in the table.
  acc_mean <- ph |>
    dplyr::filter(!is.na(.data[[yield_col]])) |>
    dplyr::group_by(germplasmName) |>
    dplyr::summarise(y = mean(.data[[yield_col]]), .groups = "drop")

  vcf_path <- file.path(vcf_dir, paste0(tr, ".vcf"))
  samp_raw <- read_vcf_header(vcf_path)
  samp     <- union(samp_raw, canon(samp_raw))

  tibble::tibble(
    study_name    = tr,
    n_plots       = nrow(ph),
    n_acc         = length(acc_all),
    n_acc_yield   = length(acc_yield),
    n_plots_yield = sum(!is.na(y)),
    n_geno        = length(intersect(acc_yield, samp)),
    n_geno_naive  = length(intersect(acc_yield, samp_raw)),
    n_vcf_samples = length(samp_raw),
    n_markers     = count_variants(vcf_path),
    yield_mean    = mean(acc_mean$y),
    yield_min     = min(acc_mean$y),
    yield_max     = max(acc_mean$y)
  )
}) |>
  purrr::list_rbind()

tab <- meta_path |>
  readr::read_csv(show_col_types = FALSE) |>
  dplyr::select(study_name, location_name, start_date, end_date, program_name,
                experimental_design, n_accessions_t3 = n_accessions,
                n_primary_trials = n_primary_study_db_ids,
                n_primary_germplasm, n_secondary_trials = n_secondary_study_db_ids,
                n_secondary_germplasm) |>
  dplyr::left_join(MARKET_CLASS, by = "study_name") |>
  dplyr::left_join(per_trial, by = "study_name") |>
  dplyr::mutate(pct_geno = round(100 * n_geno / n_acc_yield, 1)) |>
  dplyr::relocate(market_class, basis, .after = program_name)

readr::write_csv(tab, here::here("output", "trial_characteristics_table.csv"))

cat("=== Table 1 inputs ===\n")
tab |>
  dplyr::select(study_name, market_class, basis, n_plots, n_acc_yield, n_geno,
                pct_geno, n_vcf_samples, n_markers) |>
  as.data.frame() |>
  print(row.names = FALSE, digits = 4)

cat("\n=== cross-checks ===\n")
tab |>
  dplyr::select(study_name, n_accessions_t3, n_acc, n_acc_yield,
                n_geno, n_geno_naive) |>
  as.data.frame() |>
  print(row.names = FALSE)

cat("\nAccession range: ", min(tab$n_acc_yield), "-", max(tab$n_acc_yield),
    "; genotyped range: ", min(tab$n_geno), "-", max(tab$n_geno), "\n", sep = "")
