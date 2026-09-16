# =============================================================================
# Ensemble variable importance with CV-run uncertainty
#
# The ensemble VI already saved in All_model_VI.csv (source == "ensemble")
# comes from get_variables_importance() on the single merged ensemble model,
# so its sd_VI reflects only the 2 permutation repeats (var.import = 2) on
# that one model - tiny relative to the mean, and not a meaningful
# uncertainty band.
#
# This instead builds a TSS-weighted ensemble VI PER CV RUN (the same
# per-run weighted-combination approach used for the response curve CI in
# 3x3_RC_plots_extended.R): for each of the 8 CV runs (PA1-4 x RUN1-2),
# combine that run's own per-algorithm VI using the same TSS-based weights
# used for the real ensemble, then take mean +/- SD across those 8 combined
# values. This SD reflects genuine between-run variability, not permutation
# noise from a single fit.
# =============================================================================

library(biomod2)
library(dplyr)
library(readr)
library(tidyr)

ALGOS <- c("GAM", "GBM", "GLM", "MAXENT", "RF")
EVAL_DIR <- "/Users/hamn0008/Documents/Local_R/Outputs_for_analysis/Model evaluations"
OUT_CSV  <- "/Users/hamn0008/Documents/Local_R/Outputs_for_analysis/Ensemble_VI_CVrun_by_model.csv"

# Pretty variable labels - reuse the mapping already established in
# All_model_VI.csv rather than redefining one here.
label_map <- read_csv(
  "/Users/hamn0008/Documents/Local_R/Outputs_for_analysis/All_model_VI.csv",
  show_col_types = FALSE
) %>%
  distinct(model_extent, expl.var, expl.var.full)

# -----------------------------------------------------------------------------
# TSS-based algorithm weights (mean validation TSS, CV runs only, normalised
# to sum to 1) - identical convention to get_rf_gbm_weights() in
# 3x3_RC_plots_extended.R, generalised to all 5 algorithms.
# -----------------------------------------------------------------------------
get_algo_weights <- function(eval_filepath, algos) {
  eval_df <- read_csv(eval_filepath, show_col_types = FALSE) %>%
    select(-1) %>%
    filter(!is.na(full.name)) %>%
    filter(!grepl("Showing", full.name, fixed = TRUE)) %>%
    mutate(metric.eval = recode(metric.eval, "ROC" = "AUCroc")) %>%
    filter(run %in% c("RUN1", "RUN2"), metric.eval == "TSS", algo %in% algos)

  algo_tss <- eval_df %>%
    group_by(algo) %>%
    summarise(mean_valid_tss = mean(validation, na.rm = TRUE), .groups = "drop")

  w <- setNames(algo_tss$mean_valid_tss, algo_tss$algo)
  w <- w[algos]
  w / sum(w)
}

# -----------------------------------------------------------------------------
# Per-CV-run TSS-weighted ensemble VI, mean +/- SD across the 8 runs
# -----------------------------------------------------------------------------
compute_ensemble_vi_cvrun <- function(bm_mod, weights, algos = ALGOS) {
  vi_df <- get_variables_importance(bm_mod) %>%
    filter(PA %in% c("PA1", "PA2", "PA3", "PA4"), run %in% c("RUN1", "RUN2")) %>%
    group_by(full.name, PA, run, algo, expl.var) %>%
    summarise(VI = mean(var.imp, na.rm = TRUE), .groups = "drop")  # average permutation replicates

  wide <- vi_df %>%
    select(PA, run, expl.var, algo, VI) %>%
    pivot_wider(names_from = algo, values_from = VI) %>%
    filter(if_all(all_of(algos), ~ !is.na(.)))

  wmat <- as.matrix(wide[, algos])
  wide$weighted_VI <- as.numeric(wmat %*% weights[algos])

  wide %>%
    group_by(expl.var) %>%
    summarise(
      n_runs  = n(),
      mean_VI = mean(weighted_VI, na.rm = TRUE),
      sd_VI   = sd(weighted_VI,   na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      rel_VI_pct = 100 * mean_VI / sum(mean_VI),
      rel_sd_pct = rel_VI_pct * sd_VI / mean_VI
    )
}

# -----------------------------------------------------------------------------
# Model A (SA) - patched object; needs setwd for its stored relative link
# -----------------------------------------------------------------------------
run_model_A <- function() {
  owd <- getwd()
  on.exit(setwd(owd))
  setwd("/Users/hamn0008/Documents/Local_R/DeerSDM_local/outputs")
  load("deer/deer.AllModels.models.out.patched.RData")  # loads bm_mod
  w <- get_algo_weights(file.path(EVAL_DIR, "SA_algos_evaluation.csv"), ALGOS)
  compute_ensemble_vi_cvrun(bm_mod, w) %>% mutate(model_extent = "A")
}

# -----------------------------------------------------------------------------
# Model B (LC) and Model C (GAHFNY) - load directly
# -----------------------------------------------------------------------------
run_model_extent <- function(models_out_path, eval_path, extent_code) {
  nm  <- load(models_out_path)
  obj <- get(nm)
  w   <- get_algo_weights(eval_path, ALGOS)
  compute_ensemble_vi_cvrun(obj, w) %>% mutate(model_extent = extent_code)
}

res_A <- run_model_A()
res_B <- run_model_extent(
  "/Users/hamn0008/Documents/Local_R/DeerSDM_local_regional/LimestoneCoast/outputs/deer/deer.AllModels.models.out",
  file.path(EVAL_DIR, "LC_algos_evaluation.csv"), "B"
)
res_C <- run_model_extent(
  "/Users/hamn0008/Documents/Local_R/DeerSDM_local_regional/MtLoftyRanges/outputs/deer/deer.AllModels.models.out",
  file.path(EVAL_DIR, "MLR_algos_evaluation.csv"), "C"
)

ensemble_vi_cvrun <- bind_rows(res_A, res_B, res_C) %>%
  left_join(label_map, by = c("model_extent", "expl.var")) %>%
  select(model_extent, expl.var, expl.var.full, n_runs, mean_VI, sd_VI, rel_VI_pct, rel_sd_pct) %>%
  arrange(model_extent, desc(rel_VI_pct))

print(ensemble_vi_cvrun, n = 50)

write_csv(ensemble_vi_cvrun, OUT_CSV)
message("Saved: ", OUT_CSV)
