# =============================================================================
# Biomod2 Response Curve Plots
# 3x3 panel: columns = Model A, B, C | rows = 1st, 2nd, 3rd ranked variable
#
# FIGURE 1 (response_curves_3x3.png): lines per algorithm (mean ± 95% CI
#   ribbon across all runs) + dashed ensemble weighted mean by TSS (95% CI
#   ribbon from biomod2's own EMci output) - all ribbons are the same kind
#   of interval, just computed from each line's own underlying runs.
# FIGURE 2 (response_curves_3x3_RF_GBM.png): RF+GBM combined into a single
#   TSS-weighted ensemble line, with a 95% CI ribbon derived from the 8
#   underlying CV runs (PA1-4 x RUN1-2) - no individual algorithm lines.
#
# Requires: tidyverse, patchwork
#   install.packages(c("tidyverse", "patchwork"))
#
# Axis notes:
#   - Distance variables (d2dfarm, d2wood) converted from metres to km
#   - Model A d2dfarm: broken x-axis (0-150 km | gap | 950-1022 km)
#     implemented as two sub-plots joined with patchwork inside one panel slot.
#     The boundary ticks (150, 950) are omitted from each side, since with a
#     zero-width gap between adjacent panels they collide in the rendered
#     figure ("150" and "950" print as one run-on label) - the "//" break
#     marks alone signal the discontinuity.
#   - Model C d2dfarm: x-axis truncated at 50 km (data only runs to ~94 km)
# =============================================================================

library(tidyverse)
library(patchwork)
source("scripts/config.R")

# -----------------------------------------------------------------------------
# 0.  Configuration
# -----------------------------------------------------------------------------
setwd(FIG_DIR)
DATA_DIR <- RESULTS_CURVES

MODEL_FILES <- list(
  "Model A" = file.path(DATA_DIR, "SA_curve_tab.csv"),
  "Model B" = file.path(DATA_DIR, "LC_curve_tab.csv"),
  "Model C" = file.path(DATA_DIR, "GAHFNY_curve_tab.csv")
)

ENSEMBLE_FILES <- list(
  "Model A" = file.path(DATA_DIR, "SA_ENS_curve_tab.csv"),
  "Model B" = file.path(DATA_DIR, "LC_ENS_curve_tab.csv"),
  "Model C" = file.path(DATA_DIR, "GAHFNY_ENS_curve_tab.csv")
)

TOP_VARS <- list(
  "Model A" = c("d2dfarm", "PrescottIndex", "d2wood"),
  "Model B" = c("prcp",    "p_wood",        "minT"),
  "Model C" = c("d2dfarm", "p_wood",        "prescott")
)

# Variables whose raw values are in metres — converted to km before plotting
METRE_VARS <- c("d2dfarm", "d2wood", "d2woodland")

# Pretty x-axis labels (post unit-conversion)
VAR_LABELS <- c(
  d2dfarm       = "Distance to deer farm (km)",
  d2wood        = "Distance to woodland (km)",
  d2woodland    = "Distance to woodland (km)",
  PrescottIndex = "Prescott soil moisture index",
  prescott      = "Prescott soil moisture index",
  p_wood        = "Proportion woodland",
  prcp          = "Mean annual precipitation (mm)",
  minT          = "Mean min. temp. coolest month (\u00b0C)",
  maxT          = "Mean max. temp. hottest month (\u00b0C)"
)

ALGOS <- c("GAM", "GBM", "GLM", "MAXENT", "RF")

ALGO_COLOURS <- c(
  GAM      = "#E69F00",
  GBM      = "#56B4E9",
  GLM      = "#009E73",
  MAXENT   = "#CC79A7",
  RF       = "#0072B2",
  Ensemble = "#D55E00"
)

ENS_TARGET <- "EMwmeanByTSS"

# --- Model A d2dfarm broken-axis settings (km) ---
# Lower segment: 0 to 150 km; upper segment: 950 to max (~1022 km)
# The gap (150-950 km) is omitted. Relative widths reflect actual km shown.
BREAK_A_LO   <- c(0,   150)   # lower segment x limits
BREAK_A_HI   <- c(950, 1022)  # upper segment x limits
# Width ratio lower:upper proportional to km shown (150 vs 72 km)
BREAK_A_WIDTHS <- c(150, 72)

# --- Model C d2dfarm x-axis truncation (km) ---
TRUNC_C_XLIM <- 50   # show only 0-50 km

OUT_FILE   <- "response_curves_3x3.png"
OUT_WIDTH  <- 14
OUT_HEIGHT <- 12
OUT_DPI    <- 300

# -----------------------------------------------------------------------------
# 0b. Configuration for second figure: RF + GBM combined into a single
#     TSS-weighted ensemble curve, with a 95% CI band from the underlying
#     cross-validation runs (no individual algorithm lines).
#
#     This is a restricted, illustrative subset chosen for response-curve
#     interpretability - NOT the full predictive ensemble, and NOT a
#     reflection of relative model skill. Checked against validation TSS
#     (mean across PA1-4 x RUN1-2): GAM/GLM/MAXENT score within ~0.03-0.10
#     TSS of RF/GBM in every model (e.g. Model A: RF 0.97, GBM 0.95, GAM
#     0.93, GLM 0.94, MAXENT 0.90) - they are not poor performers and pull
#     real weight in Figure 1's full 5-algorithm ensemble.
#
#     GLM and GAM are excluded here because their response curves saturate
#     near-zero across the full explanatory range when other variables are
#     held at their mean - a known artifact of "hold at mean" response
#     curves for parametric/threshold-based algorithms (Elith et al. 2005),
#     not evidence the models themselves are uninformative. MAXENT is
#     excluded for the same reason: flat for most variables, though it
#     shows genuine (non-artifact) response for a few (e.g. Model A's
#     Prescott Index). RF and GBM are the only two with well-behaved,
#     non-degenerate curves across all nine panels, which is why they alone
#     are used for this illustrative curve-shape figure.
# -----------------------------------------------------------------------------

EVAL_DIR <- RESULTS_EVAL

EVAL_FILES <- list(
  "Model A" = file.path(EVAL_DIR, "SA_algos_evaluation.csv"),
  "Model B" = file.path(EVAL_DIR, "LC_algos_evaluation.csv"),
  "Model C" = file.path(EVAL_DIR, "MLR_algos_evaluation.csv")
)

RF_GBM_ALGOS <- c("RF", "GBM")

ENSEMBLE_LABEL  <- "Ensemble (RF+GBM, TSS-weighted)"
ENSEMBLE_COLOUR <- c("Ensemble (RF+GBM, TSS-weighted)" = "#D55E00")

OUT_FILE_RFGBM   <- "response_curves_3x3_RF_GBM.png"
OUT_WIDTH_RFGBM  <- 14
OUT_HEIGHT_RFGBM <- 12
OUT_DPI_RFGBM    <- 300

# -----------------------------------------------------------------------------
# 1.  Helper: extract algorithm name from pred.name string
# -----------------------------------------------------------------------------

extract_algo <- function(pred_name) {
  sub(".*_([^_]+)$", "\\1", pred_name)
}

# -----------------------------------------------------------------------------
# 2.  Load and process individual model data
#
#     Ribbon is a 95% CI (t-distribution, df = n_runs - 1) across the runs
#     averaged into mean_pred/sd_pred below - the same "mean ± CI" statistic
#     used for the ensemble ribbon (loaded from biomod2's own EMci output in
#     load_ensemble_curves()), rather than a plain ±1 SD band, so all lines
#     in the figure carry the same kind of interval.
# -----------------------------------------------------------------------------

load_model_curves <- function(filepath, variables) {
  read_csv(filepath, show_col_types = FALSE) %>%
    filter(expl.name %in% variables) %>%
    mutate(
      algo     = extract_algo(pred.name),
      expl.val = if_else(expl.name %in% METRE_VARS, expl.val / 1000, expl.val)
    ) %>%
    filter(algo %in% ALGOS) %>%
    group_by(expl.name, algo, expl.val) %>%
    summarise(
      mean_pred = mean(pred.val, na.rm = TRUE),
      sd_pred   = sd(pred.val,   na.rm = TRUE),
      n_runs    = n(),
      .groups   = "drop"
    ) %>%
    mutate(
      ci_mult   = qt(0.975, df = pmax(n_runs - 1, 1)),
      ribbon_lo = pmax(mean_pred - ci_mult * sd_pred / sqrt(n_runs), 0),
      ribbon_hi = pmin(mean_pred + ci_mult * sd_pred / sqrt(n_runs), 1)
    )
}

# -----------------------------------------------------------------------------
# 3.  Load and process ensemble data
#
#     Includes the ensemble's own 95% CI (EMciInfByTSS/EMciSupByTSS), output
#     alongside EMwmeanByTSS by BIOMOD_EnsembleModeling(EMci.alpha = 0.05,
#     em.algo including 'EMci') - joined on "id", the shared curve-grid
#     index within this file/call, rather than reconstructed by hand.
#     (Model A's ensemble file originally lacked these rows because its
#     rerun in SA VIs.R only requested em.algo = "EMwmean"; see
#     rerun_SA_ensemble_with_CI.R, which reran it including 'EMci' so all
#     three models now carry the same CI columns.)
# -----------------------------------------------------------------------------

load_ensemble_curves <- function(filepath, variables) {
  raw <- read_csv(filepath, show_col_types = FALSE) %>%
    filter(expl.name %in% variables) %>%
    mutate(expl.val = if_else(expl.name %in% METRE_VARS, expl.val / 1000, expl.val))

  wmean <- raw %>%
    filter(str_detect(pred.name, ENS_TARGET)) %>%
    select(expl.name, id, expl.val, mean_pred = pred.val)

  ci_lo <- raw %>%
    filter(str_detect(pred.name, "EMciInfByTSS")) %>%  # NB: must not also match ...ByAUCroc variants
    select(expl.name, id, ribbon_lo = pred.val)

  ci_hi <- raw %>%
    filter(str_detect(pred.name, "EMciSupByTSS")) %>%
    select(expl.name, id, ribbon_hi = pred.val)

  wmean %>%
    left_join(ci_lo, by = c("expl.name", "id")) %>%
    left_join(ci_hi, by = c("expl.name", "id")) %>%
    mutate(
      ribbon_lo = pmax(ribbon_lo, 0),
      ribbon_hi = pmin(ribbon_hi, 1),
      algo      = "Ensemble"
    )
}

# -----------------------------------------------------------------------------
# 3b. RF+GBM weighted-mean figure: weight computation and curve construction
# -----------------------------------------------------------------------------

# Compute normalised RF/GBM weights from each model's mean validation TSS
# (CV models only - PA1-4 x RUN1/RUN2 - matching the same validation-based
# performance summary used elsewhere in this project).
get_rf_gbm_weights <- function(eval_filepath) {
  eval_df <- read_csv(eval_filepath, show_col_types = FALSE) %>%
    select(-1) %>%  # drop leftover row-index column if present
    filter(!is.na(full.name)) %>%
    filter(!grepl("Showing", full.name, fixed = TRUE)) %>%
    mutate(metric.eval = recode(metric.eval, "ROC" = "AUCroc")) %>%
    filter(run %in% c("RUN1", "RUN2"), metric.eval == "TSS", algo %in% RF_GBM_ALGOS)

  algo_tss <- eval_df %>%
    group_by(algo) %>%
    summarise(mean_valid_tss = mean(validation, na.rm = TRUE), .groups = "drop")

  w <- setNames(algo_tss$mean_valid_tss, algo_tss$algo)
  w <- w[RF_GBM_ALGOS]           # enforce RF, GBM order
  w / sum(w)                      # normalise to sum to 1
}

# Build a TSS-weighted ensemble curve from RF and GBM's *own cross-validation
# runs*, with a 95% CI derived from the spread across those runs - rather
# than a single hold-at-mean point estimate.
#
# Each PA(1-4) x RUN(1-2) combination is one CV run (8 total). For each run,
# RF and GBM's predictions at a given grid point are combined using that
# model's TSS-based weight; the resulting 8 per-run weighted predictions at
# each grid point give a mean and a t-based 95% CI (df = n_runs - 1).
# Runs are paired on (expl.name, id) - id is the shared curve-grid index
# bm_PlotResponseCurves() generates identically across algorithms within the
# same call - safer than joining on floating-point expl.val values.
# "allRun"/"allData" pooled fits are excluded, matching the CV-only
# convention used for the weights themselves in get_rf_gbm_weights().
compute_rf_gbm_ci_curve <- function(filepath, variables, weights) {
  raw <- read_csv(filepath, show_col_types = FALSE) %>%
    filter(
      expl.name %in% variables,
      str_detect(pred.name, "^[A-Za-z]+_PA[1-4]_RUN[1-2]_(RF|GBM)$")
    ) %>%
    mutate(
      algo     = extract_algo(pred.name),
      run_id   = str_remove(pred.name, "_(RF|GBM)$"),
      expl.val = if_else(expl.name %in% METRE_VARS, expl.val / 1000, expl.val)
    )

  wide <- raw %>%
    select(expl.name, id, expl.val, run_id, algo, pred.val) %>%
    pivot_wider(names_from = algo, values_from = pred.val) %>%
    filter(!is.na(RF), !is.na(GBM))  # keep only runs present for both algorithms

  wide %>%
    mutate(weighted_pred = weights[["RF"]] * RF + weights[["GBM"]] * GBM) %>%
    group_by(expl.name, id) %>%
    summarise(
      expl.val  = dplyr::first(expl.val),
      mean_pred = mean(weighted_pred, na.rm = TRUE),
      sd_pred   = sd(weighted_pred,   na.rm = TRUE),
      n_runs    = n(),
      .groups   = "drop"
    ) %>%
    mutate(
      ci_mult   = qt(0.975, df = pmax(n_runs - 1, 1)),
      ribbon_lo = pmax(mean_pred - ci_mult * sd_pred / sqrt(n_runs), 0),
      ribbon_hi = pmin(mean_pred + ci_mult * sd_pred / sqrt(n_runs), 1),
      algo      = ENSEMBLE_LABEL
    )
}

# -----------------------------------------------------------------------------
# 3c. Panel builders for the ensemble-only (line + CI ribbon) figure
# -----------------------------------------------------------------------------

compute_y_max_ci <- function(cd, variable, x_max = Inf) {
  cd %>%
    filter(expl.name == variable, expl.val <= x_max) %>%
    pull(ribbon_hi) %>%
    max(na.rm = TRUE) %>%
    { ceiling(. / 0.25) * 0.25 }
}

base_ci_layers <- function(cd, y_max, x_label, y_label, show_legend, show_y_axis = TRUE) {
  y_breaks <- seq(0, y_max, by = 0.25)

  p <- ggplot(cd, aes(x = expl.val)) +
    geom_ribbon(aes(ymin = ribbon_lo, ymax = ribbon_hi, fill = algo), alpha = 0.25) +
    geom_line(aes(y = mean_pred, colour = algo), linewidth = 1) +
    scale_colour_manual(name = "Model", values = ENSEMBLE_COLOUR) +
    scale_fill_manual(name = "Model", values = ENSEMBLE_COLOUR) +
    scale_y_continuous(
      limits = c(0, y_max),
      breaks = y_breaks,
      labels = scales::label_number(accuracy = 0.01),
      expand = expansion(mult = c(0, 0.02))
    ) +
    labs(x = x_label, y = y_label) +
    theme_bw(base_size = 10) +
    theme(
      panel.grid.minor  = element_blank(),
      panel.grid.major  = element_line(colour = "grey92"),
      axis.title        = element_text(size = 9),
      axis.text         = element_text(size = 8),
      legend.position   = if (show_legend) "right" else "none",
      legend.title      = element_text(size = 9, face = "bold"),
      legend.text       = element_text(size = 8),
      legend.key.height = unit(0.5, "cm")
    )

  if (!show_y_axis) {
    p <- p + theme(
      axis.title.y = element_blank(),
      axis.text.y  = element_blank(),
      axis.ticks.y = element_blank()
    )
  }

  p
}

make_ci_panel <- function(cd, variable, x_label, y_label, show_legend, x_max = Inf) {
  d     <- cd %>% filter(expl.name == variable)
  y_max <- compute_y_max_ci(cd, variable, x_max)

  p <- base_ci_layers(d, y_max, x_label, y_label, show_legend)

  if (is.finite(x_max)) {
    p <- p + coord_cartesian(xlim = c(0, x_max))
  }

  p
}

make_ci_broken_panel <- function(cd, variable, x_label, y_label, show_legend, row_label = NULL,
                                 row_label_style = "rotated") {
  d     <- cd %>% filter(expl.name == variable)
  y_max <- compute_y_max_ci(cd, variable)

  p_lo <- base_ci_layers(d, y_max, x_label, y_label, FALSE, show_y_axis = TRUE) +
    coord_cartesian(xlim = BREAK_A_LO) +
    scale_x_continuous(breaks = c(0, 50, 100)) +
    theme(
      plot.margin  = margin(t = 5, r = 3, b = 5, l = 5),
      panel.border = element_rect(colour = "grey50", fill = NA),
      axis.title.x = element_text(size = 9)
    ) +
    annotate("text", x = 150, y = y_max * 0.5,
             label = "//", size = 3.5, colour = "grey40",
             hjust = 0.5, fontface = "bold")

  if (!is.null(row_label)) {
    # "rotated" (default) matches the original "1st/2nd/3rd variable" row
    # labels elsewhere in this script - sideways text reads naturally for a
    # multi-word phrase. "upright" is for a single letter (a/b/c style panel
    # tag), where rotating it would be an unnecessary, less legible carryover.
    tag_theme <- if (row_label_style == "upright") {
      theme(
        plot.tag          = element_text(size = 12, face = "bold", colour = "grey30",
                                         angle = 0, hjust = 0),
        plot.tag.position = "topleft"
      )
    } else {
      theme(
        plot.tag          = element_text(size = 9, face = "bold", colour = "grey30",
                                         angle = 90, hjust = 0.5),
        plot.tag.position = "left"
      )
    }
    p_lo <- p_lo + labs(tag = row_label) + tag_theme
  }

  p_hi <- base_ci_layers(d, y_max, "", "", show_legend, show_y_axis = FALSE) +
    coord_cartesian(xlim = BREAK_A_HI) +
    scale_x_continuous(breaks = c(1000, 1022)) +
    theme(
      plot.margin  = margin(t = 5, r = 5, b = 5, l = 3),
      panel.border = element_rect(colour = "grey50", fill = NA)
    ) +
    annotate("text", x = 950, y = y_max * 0.5,
             label = "//", size = 3.5, colour = "grey40",
             hjust = 0.5, fontface = "bold")

  p_lo + p_hi +
    plot_layout(ncol = 2, widths = BREAK_A_WIDTHS, guides = "collect")
}

# -----------------------------------------------------------------------------
# 4.  Compute per-panel y-axis ceiling
#     = max(ribbon_hi, ensemble pred) rounded up to nearest 0.25
#     Optionally restrict to data within an x range (for truncated panels)
# -----------------------------------------------------------------------------

compute_y_max <- function(model_data, ens_data, variable, x_max = Inf) {
  md_max <- model_data %>%
    filter(expl.name == variable, expl.val <= x_max) %>%
    pull(ribbon_hi) %>% max(na.rm = TRUE)
  ens_max <- ens_data %>%
    filter(expl.name == variable, expl.val <= x_max) %>%
    pull(ribbon_hi) %>% max(na.rm = TRUE)
  ceiling(max(md_max, ens_max) / 0.25) * 0.25
}

# -----------------------------------------------------------------------------
# 5a. Core ggplot layer builder — shared by all panel types
# -----------------------------------------------------------------------------

base_plot_layers <- function(md, ed, y_max, x_label, y_label, show_legend,
                             show_y_axis = TRUE,
                             colour_values = ALGO_COLOURS,
                             colour_breaks = c(ALGOS, "Ensemble")) {
  y_breaks <- seq(0, y_max, by = 0.25)
  
  p <- ggplot() +
    geom_ribbon(
      data  = md,
      aes(x = expl.val, ymin = ribbon_lo, ymax = ribbon_hi, fill = algo),
      alpha = 0.15
    ) +
    geom_ribbon(
      data  = ed,
      aes(x = expl.val, ymin = ribbon_lo, ymax = ribbon_hi, fill = algo),
      alpha = 0.2
    ) +
    geom_line(
      data      = md,
      aes(x = expl.val, y = mean_pred, colour = algo),
      linewidth = 0.75
    ) +
    geom_line(
      data      = ed,
      aes(x = expl.val, y = mean_pred, colour = algo),
      linewidth = 1.3,
      linetype  = "dashed"
    ) +
    scale_colour_manual(
      name   = "Model",
      values = colour_values,
      breaks = colour_breaks
    ) +
    scale_fill_manual(
      name   = "Model",
      values = colour_values,
      breaks = colour_breaks,
      guide  = "none"  # ribbon fill mirrors the line colour; showing it too just
                        # duplicates the "Model" legend as a second, pale key
    ) +
    scale_y_continuous(
      limits = c(0, y_max),
      breaks = y_breaks,
      labels = scales::label_number(accuracy = 0.01),
      expand = expansion(mult = c(0, 0.02))
    ) +
    labs(x = x_label, y = y_label) +
    theme_bw(base_size = 10) +
    theme(
      panel.grid.minor  = element_blank(),
      panel.grid.major  = element_line(colour = "grey92"),
      axis.title        = element_text(size = 9),
      axis.text         = element_text(size = 8),
      legend.position   = if (show_legend) "right" else "none",
      legend.title      = element_text(size = 9, face = "bold"),
      legend.text       = element_text(size = 8),
      legend.key.height = unit(0.5, "cm")
    )
  
  if (!show_y_axis) {
    p <- p + theme(
      axis.title.y = element_blank(),
      axis.text.y  = element_blank(),
      axis.ticks.y = element_blank()
    )
  }
  
  return(p)
}

# -----------------------------------------------------------------------------
# 5b. Standard panel (no axis modifications)
# -----------------------------------------------------------------------------

make_panel <- function(model_data, ens_data, variable,
                       x_label, y_label, show_legend,
                       x_max = Inf,
                       colour_values = ALGO_COLOURS,
                       colour_breaks = c(ALGOS, "Ensemble")) {
  md    <- model_data %>% filter(expl.name == variable)
  ed    <- ens_data   %>% filter(expl.name == variable)
  y_max <- compute_y_max(model_data, ens_data, variable, x_max)
  
  p <- base_plot_layers(md, ed, y_max, x_label, y_label, show_legend,
                        colour_values = colour_values, colour_breaks = colour_breaks)
  
  if (is.finite(x_max)) {
    p <- p + coord_cartesian(xlim = c(0, x_max))
  }
  
  return(p)
}

# -----------------------------------------------------------------------------
# 5c. Broken-axis panel for Model A d2dfarm
#
#     Strategy: build two separate ggplots (lower and upper x segments),
#     strip the y-axis from the upper one, then join them side-by-side with
#     patchwork using widths proportional to the km range shown in each.
#     A double-slash annotation on the shared inner border signals the gap.
# -----------------------------------------------------------------------------

make_broken_panel <- function(model_data, ens_data, variable,
                              x_label, y_label, show_legend,
                              row_label = NULL,
                              colour_values = ALGO_COLOURS,
                              colour_breaks = c(ALGOS, "Ensemble")) {
  md    <- model_data %>% filter(expl.name == variable)
  ed    <- ens_data   %>% filter(expl.name == variable)
  y_max <- compute_y_max(model_data, ens_data, variable)
  
  # --- Lower segment (0 to 150 km) ---
  p_lo <- base_plot_layers(md, ed, y_max,
                           x_label     = x_label,
                           y_label     = y_label,
                           show_legend = FALSE,
                           show_y_axis = TRUE,
                           colour_values = colour_values,
                           colour_breaks = colour_breaks) +
    coord_cartesian(xlim = BREAK_A_LO) +
    scale_x_continuous(breaks = c(0, 50, 100)) +  # 150 dropped: collides with the "950" tick across the gap
    theme(
      plot.margin  = margin(t = 5, r = 3, b = 5, l = 5),
      panel.border = element_rect(colour = "grey50", fill = NA),
      axis.title.x = element_text(size = 9)
    ) +
    annotate("text", x = 150, y = y_max * 0.5,
             label = "//", size = 3.5, colour = "grey40",
             hjust = 0.5, fontface = "bold")
  
  # Apply row label to the left sub-panel only, so it sits on the far left
  if (!is.null(row_label)) {
    p_lo <- p_lo +
      labs(tag = row_label) +
      theme(
        plot.tag          = element_text(size = 9, face = "bold", colour = "grey30",
                                         angle = 90, hjust = 0.5),
        plot.tag.position = "left"
      )
  }
  
  # --- Upper segment (950 to 1022 km) ---
  p_hi <- base_plot_layers(md, ed, y_max,
                           x_label     = "",   # x label on lower only
                           y_label     = "",
                           show_legend = show_legend,
                           show_y_axis = FALSE,
                           colour_values = colour_values,
                           colour_breaks = colour_breaks) +
    coord_cartesian(xlim = BREAK_A_HI) +
    scale_x_continuous(breaks = c(1000, 1022)) +  # 950 dropped: collides with the "150" tick across the gap
    theme(
      plot.margin  = margin(t = 5, r = 5, b = 5, l = 3),
      panel.border = element_rect(colour = "grey50", fill = NA)
    ) +
    # Diagonal break marks on left edge of upper panel
    annotate("text", x = 950, y = y_max * 0.5,
             label = "//", size = 3.5, colour = "grey40",
             hjust = 0.5, fontface = "bold")
  
  # Join with patchwork; widths proportional to km shown in each segment
  combined <- p_lo + p_hi +
    plot_layout(
      ncol   = 2,
      widths = BREAK_A_WIDTHS,
      guides = "collect"
    )
  
  return(combined)
}

# -----------------------------------------------------------------------------
# 6.  Build all panels
# -----------------------------------------------------------------------------

rank_labels <- c("1st variable", "2nd variable", "3rd variable")

model_names <- names(MODEL_FILES)
all_panels  <- list()

for (mod in model_names) {
  vars     <- TOP_VARS[[mod]]
  mod_data <- load_model_curves(MODEL_FILES[[mod]], vars)
  ens_data <- load_ensemble_curves(ENSEMBLE_FILES[[mod]], vars)
  
  col_idx <- which(model_names == mod)
  
  for (rank in 1:3) {
    v <- vars[rank]
    
    x_lab    <- ifelse(!is.na(VAR_LABELS[v]), VAR_LABELS[v], v)
    y_lab    <- if (col_idx == 1) "Predicted suitability" else ""
    show_leg <- (col_idx == 3 && rank == 2)
    
    panel_key <- paste0(mod, "_rank", rank)
    
    if (mod == "Model A" && v == "d2dfarm") {
      # Broken-axis panel — row label applied inside to the left sub-panel
      all_panels[[panel_key]] <- make_broken_panel(
        model_data  = mod_data,
        ens_data    = ens_data,
        variable    = v,
        x_label     = x_lab,
        y_label     = y_lab,
        show_legend = show_leg,
        row_label   = rank_labels[rank]
      )
    } else if (mod == "Model C" && v == "d2dfarm") {
      # Truncated x-axis at 50 km
      all_panels[[panel_key]] <- make_panel(
        model_data  = mod_data,
        ens_data    = ens_data,
        variable    = v,
        x_label     = x_lab,
        y_label     = y_lab,
        show_legend = show_leg,
        x_max       = TRUNC_C_XLIM
      )
    } else {
      # Standard panel
      all_panels[[panel_key]] <- make_panel(
        model_data  = mod_data,
        ens_data    = ens_data,
        variable    = v,
        x_label     = x_lab,
        y_label     = y_lab,
        show_legend = show_leg
      )
    }
  }
}

# -----------------------------------------------------------------------------
# 7.  Assemble 3x3 grid with patchwork
#
#     Use explicit | and / operators rather than wrap_plots() so that
#     the broken-axis panel (which is itself a patchwork object) slots in
#     as a single unit without confusing the panel count.
# -----------------------------------------------------------------------------

add_row_label <- function(p, label) {
  p + labs(tag = label) +
    theme(
      plot.tag          = element_text(size = 9, face = "bold", colour = "grey30",
                                       angle = 90, hjust = 0.5),
      plot.tag.position = "left"
    )
}

# Upright variant for a single-letter panel tag (a/b/c) - used only by the
# RF+GBM v2 figure below; add_row_label() above (rotated, sized for a
# multi-word phrase like "1st variable") stays as-is for the other figures.
add_row_label_upright <- function(p, label) {
  p + labs(tag = label) +
    theme(
      plot.tag          = element_text(size = 12, face = "bold", colour = "grey30",
                                       angle = 0, hjust = 0),
      plot.tag.position = "topleft"
    )
}

# Model A rank1 is the broken-axis panel — its row label is already applied
# to the left sub-panel inside make_broken_panel(), so we don't wrap it again
p_A1 <- all_panels[["Model A_rank1"]]
p_A2 <- add_row_label(all_panels[["Model A_rank2"]], rank_labels[2])
p_A3 <- add_row_label(all_panels[["Model A_rank3"]], rank_labels[3])

p_B1 <- all_panels[["Model B_rank1"]]
p_B2 <- all_panels[["Model B_rank2"]]
p_B3 <- all_panels[["Model B_rank3"]]

p_C1 <- all_panels[["Model C_rank1"]]
p_C2 <- all_panels[["Model C_rank2"]]
p_C3 <- all_panels[["Model C_rank3"]]

row1 <- (p_A1 | p_B1 | p_C1)
row2 <- (p_A2 | p_B2 | p_C2)
row3 <- (p_A3 | p_B3 | p_C3)

pw_labelled <- row1 / row2 / row3

# Column headers are bare panel letters (a/b/c) rather than "Model A/B/C" so
# they can be referenced directly in the figure caption (e.g. "(a) ...").
col_titles <- wrap_elements(
  grid::textGrob("a", gp = grid::gpar(fontsize = 12, fontface = "bold"))
) + wrap_elements(
  grid::textGrob("b", gp = grid::gpar(fontsize = 12, fontface = "bold"))
) + wrap_elements(
  grid::textGrob("c", gp = grid::gpar(fontsize = 12, fontface = "bold"))
)

final_plot <- col_titles / pw_labelled +
  plot_layout(heights = c(0.04, 1)) +
  plot_annotation(
    title    = "Biomod2 response curves \u2014 top 3 predictor variables",
    subtitle = paste0(
      "Lines: algorithm means (95% CI ribbon) | Dashed: ensemble weighted mean by TSS (95% CI ribbon)\n",
      "Algorithms: ", paste(ALGOS, collapse = ", ")
    ),
    theme = theme(
      plot.title    = element_text(size = 13, face = "bold"),
      plot.subtitle = element_text(size = 9,  colour = "grey40")
    )
  )

# -----------------------------------------------------------------------------
# 8.  Save
# -----------------------------------------------------------------------------

ggsave(
  filename = OUT_FILE,
  plot     = final_plot,
  width    = OUT_WIDTH,
  height   = OUT_HEIGHT,
  dpi      = OUT_DPI,
  bg       = "white"
)

message("Saved: ", OUT_FILE)


# =============================================================================
# FIGURE 2: RF + GBM illustrative subset, TSS-weighted mean of the two with
# a 95% CI band. An interpretability aid, not the full predictive ensemble -
# GAM, GLM and MAXENT are omitted for curve-shape reasons, not model skill;
# see rationale in section 0b above.
# Reuses the same panel-building infrastructure as Figure 1.
# =============================================================================

# -----------------------------------------------------------------------------
# 9. Build all RF/GBM ensemble (line + 95% CI) panels
# -----------------------------------------------------------------------------

rf_gbm_panels <- list()

for (mod in model_names) {
  vars    <- TOP_VARS[[mod]]
  weights <- get_rf_gbm_weights(EVAL_FILES[[mod]])
  ci_data <- compute_rf_gbm_ci_curve(MODEL_FILES[[mod]], vars, weights)

  col_idx <- which(model_names == mod)

  for (rank in 1:3) {
    v <- vars[rank]

    x_lab    <- ifelse(!is.na(VAR_LABELS[v]), VAR_LABELS[v], v)
    y_lab    <- if (col_idx == 1) "Predicted suitability" else ""
    show_leg <- (col_idx == 3 && rank == 2)

    panel_key <- paste0(mod, "_rank", rank)

    if (mod == "Model A" && v == "d2dfarm") {
      rf_gbm_panels[[panel_key]] <- make_ci_broken_panel(
        cd          = ci_data,
        variable    = v,
        x_label     = x_lab,
        y_label     = y_lab,
        show_legend = show_leg,
        row_label   = rank_labels[rank]
      )
    } else if (mod == "Model C" && v == "d2dfarm") {
      rf_gbm_panels[[panel_key]] <- make_ci_panel(
        cd          = ci_data,
        variable    = v,
        x_label     = x_lab,
        y_label     = y_lab,
        show_legend = show_leg,
        x_max       = TRUNC_C_XLIM
      )
    } else {
      rf_gbm_panels[[panel_key]] <- make_ci_panel(
        cd          = ci_data,
        variable    = v,
        x_label     = x_lab,
        y_label     = y_lab,
        show_legend = show_leg
      )
    }
  }
}

# -----------------------------------------------------------------------------
# 10. Assemble 3x3 grid
# -----------------------------------------------------------------------------

p_A1_rg <- rf_gbm_panels[["Model A_rank1"]]
p_A2_rg <- add_row_label(rf_gbm_panels[["Model A_rank2"]], rank_labels[2])
p_A3_rg <- add_row_label(rf_gbm_panels[["Model A_rank3"]], rank_labels[3])

p_B1_rg <- rf_gbm_panels[["Model B_rank1"]]
p_B2_rg <- rf_gbm_panels[["Model B_rank2"]]
p_B3_rg <- rf_gbm_panels[["Model B_rank3"]]

p_C1_rg <- rf_gbm_panels[["Model C_rank1"]]
p_C2_rg <- rf_gbm_panels[["Model C_rank2"]]
p_C3_rg <- rf_gbm_panels[["Model C_rank3"]]

row1_rg <- (p_A1_rg | p_B1_rg | p_C1_rg)
row2_rg <- (p_A2_rg | p_B2_rg | p_C2_rg)
row3_rg <- (p_A3_rg | p_B3_rg | p_C3_rg)

pw_labelled_rg <- row1_rg / row2_rg / row3_rg

final_plot_rfgbm <- col_titles / pw_labelled_rg +
  plot_layout(heights = c(0.04, 1)) +
  plot_annotation(
    title    = "Biomod2 response curves \u2014 RF+GBM illustrative subset (TSS-weighted)",
    subtitle = paste0(
      "Line: TSS-weighted mean of RF and GBM | Band: 95% CI across CV runs (PA1\u20134 \u00d7 RUN1\u20132, n = 8)\n",
      "GAM, GLM and MAXENT omitted for curve-shape interpretability, not model skill \u2014 all score within ~0.03\u20130.10 TSS\n",
      "of RF/GBM (see Supplementary Fig. S[X] and accompanying text) and contribute to the full ensemble in Fig. 1"
    ),
    theme = theme(
      plot.title    = element_text(size = 13, face = "bold"),
      plot.subtitle = element_text(size = 9,  colour = "grey40")
    )
  )

# -----------------------------------------------------------------------------
# 11. Save
# -----------------------------------------------------------------------------

ggsave(
  filename = OUT_FILE_RFGBM,
  plot     = final_plot_rfgbm,
  width    = OUT_WIDTH_RFGBM,
  height   = OUT_HEIGHT_RFGBM,
  dpi      = OUT_DPI_RFGBM,
  bg       = "white"
)

message("Saved: ", OUT_FILE_RFGBM)


# =============================================================================
# FIGURE 2 (relabelled variant): same RF+GBM content as above, saved
# separately (does not overwrite response_curves_3x3_RF_GBM.png) with:
#   - transposed layout: one ROW per model (A/B/C), with that model's 1st,
#     2nd and 3rd most important variables running left to right
#   - row labels "A"/"B"/"C" (match the model names), column headers "1"/"2"/"3"
#     (variable rank) instead of "1st/2nd/3rd variable"
#   - no x-axis titles (tick values stay) - the variable plotted in each
#     panel is listed in the figure caption instead, e.g. panel A1
#   - no legend (only one line per panel, so the "Model" key is redundant)
# =============================================================================

OUT_FILE_RFGBM_V2 <- "response_curves_3x3_RF_GBM_v2.png"

# -----------------------------------------------------------------------------
# 12. Rebuild panels: identical data/curves to section 9, just show_legend
#     forced off and row labels swapped to letters.
# -----------------------------------------------------------------------------

row_labels_v2 <- c("A", "B", "C")   # one per model, i.e. per row

rf_gbm_panels_v2 <- list()

for (mod in model_names) {
  vars    <- TOP_VARS[[mod]]
  weights <- get_rf_gbm_weights(EVAL_FILES[[mod]])
  ci_data <- compute_rf_gbm_ci_curve(MODEL_FILES[[mod]], vars, weights)

  col_idx <- which(model_names == mod)

  for (rank in 1:3) {
    v <- vars[rank]

    x_lab <- NULL   # x-axis title omitted; variables are listed in the caption
    y_lab <- if (rank == 1) "Predicted suitability" else ""   # leftmost panel of each row

    panel_key <- paste0(mod, "_rank", rank)

    if (mod == "Model A" && v == "d2dfarm") {
      rf_gbm_panels_v2[[panel_key]] <- make_ci_broken_panel(
        cd              = ci_data,
        variable        = v,
        x_label         = x_lab,
        y_label         = y_lab,
        show_legend     = FALSE,
        row_label       = row_labels_v2[col_idx],
        row_label_style = "upright"
      )
    } else if (mod == "Model C" && v == "d2dfarm") {
      rf_gbm_panels_v2[[panel_key]] <- make_ci_panel(
        cd          = ci_data,
        variable    = v,
        x_label     = x_lab,
        y_label     = y_lab,
        show_legend = FALSE,
        x_max       = TRUNC_C_XLIM
      )
    } else {
      rf_gbm_panels_v2[[panel_key]] <- make_ci_panel(
        cd          = ci_data,
        variable    = v,
        x_label     = x_lab,
        y_label     = y_lab,
        show_legend = FALSE
      )
    }
  }
}

# -----------------------------------------------------------------------------
# 13. Assemble 3x3 grid
# -----------------------------------------------------------------------------

# Row = model, column = variable rank. The row letter is carried by the
# first (leftmost) panel of each row; Model A's is already applied inside
# make_ci_broken_panel() above, so only B and C need tagging here.
p_A1_rg_v2 <- rf_gbm_panels_v2[["Model A_rank1"]]
p_A2_rg_v2 <- rf_gbm_panels_v2[["Model A_rank2"]]
p_A3_rg_v2 <- rf_gbm_panels_v2[["Model A_rank3"]]

p_B1_rg_v2 <- add_row_label_upright(rf_gbm_panels_v2[["Model B_rank1"]], row_labels_v2[2])
p_B2_rg_v2 <- rf_gbm_panels_v2[["Model B_rank2"]]
p_B3_rg_v2 <- rf_gbm_panels_v2[["Model B_rank3"]]

p_C1_rg_v2 <- add_row_label_upright(rf_gbm_panels_v2[["Model C_rank1"]], row_labels_v2[3])
p_C2_rg_v2 <- rf_gbm_panels_v2[["Model C_rank2"]]
p_C3_rg_v2 <- rf_gbm_panels_v2[["Model C_rank3"]]

row1_rg_v2 <- (p_A1_rg_v2 | p_A2_rg_v2 | p_A3_rg_v2)
row2_rg_v2 <- (p_B1_rg_v2 | p_B2_rg_v2 | p_B3_rg_v2)
row3_rg_v2 <- (p_C1_rg_v2 | p_C2_rg_v2 | p_C3_rg_v2)

pw_labelled_rg_v2 <- row1_rg_v2 / row2_rg_v2 / row3_rg_v2

# Column headers "1"/"2"/"3" = variable rank (1st/2nd/3rd most important),
# distinct from Figure 1's col_titles
col_titles_v2 <- wrap_elements(
  grid::textGrob("1", gp = grid::gpar(fontsize = 12, fontface = "bold"))
) + wrap_elements(
  grid::textGrob("2", gp = grid::gpar(fontsize = 12, fontface = "bold"))
) + wrap_elements(
  grid::textGrob("3", gp = grid::gpar(fontsize = 12, fontface = "bold"))
)

final_plot_rfgbm_v2 <- col_titles_v2 / pw_labelled_rg_v2 +
  plot_layout(heights = c(0.04, 1)) +
  plot_annotation(
    title    = "Biomod2 response curves \u2014 RF+GBM illustrative subset (TSS-weighted)",
    subtitle = paste0(
      "Line: TSS-weighted mean of RF and GBM | Band: 95% CI across CV runs (PA1\u20134 \u00d7 RUN1\u20132, n = 8)\n",
      "GAM, GLM and MAXENT omitted for curve-shape interpretability, not model skill \u2014 all score within ~0.03\u20130.10 TSS\n",
      "of RF/GBM (see Supplementary Fig. S[X] and accompanying text) and contribute to the full ensemble in Fig. 1"
    ),
    theme = theme(
      plot.title    = element_text(size = 13, face = "bold"),
      plot.subtitle = element_text(size = 9,  colour = "grey40")
    )
  )

# -----------------------------------------------------------------------------
# 14. Save
# -----------------------------------------------------------------------------

ggsave(
  filename = OUT_FILE_RFGBM_V2,
  plot     = final_plot_rfgbm_v2,
  width    = OUT_WIDTH_RFGBM,
  height   = OUT_HEIGHT_RFGBM,
  dpi      = OUT_DPI_RFGBM,
  bg       = "white"
)

message("Saved: ", OUT_FILE_RFGBM_V2)