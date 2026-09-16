library(readr)
library(dplyr)
library(ggplot2)
library(patchwork)
library(ragg)

# ggsave() wrapper that always renders through ragg::agg_png. The session
# locale here is "C" (ASCII-only), so R's default graphics device mangles
# non-Latin-1 Unicode (e.g. the superscript "-1" in "m ha-1") via a failed
# mbcsToSbcs conversion; ragg renders text independently of the locale.
save_plot <- function(filename, plot, ...) {
  ggsave(filename, plot, ..., device = ragg::agg_png)
}

# ============================================================
# Load merged VI data
# ============================================================
vi_all <- read_csv("/Users/hamn0008/Documents/Local_R/Outputs_for_analysis/All_model_VI.csv")

extent_names <- c(A = "SA", B = "LC", C = "GAHFNY")
out_dir <- "/Users/hamn0008/Documents/Local_R/Outputs_for_analysis"
si_dir  <- file.path(out_dir, "SI")
dir.create(si_dir, showWarnings = FALSE)

# Same colour used for "Ensemble" in the response curve figures
# (3x3_RC_plots_extended.R), so it means the same thing across the paper.
ENSEMBLE_COLOUR <- "#D55E00"
BASE_ALGOS <- c("GAM", "GBM", "GLM", "MAXENT", "RF")

# Error-bar source: SD across the 5 base algorithms' OWN relative importance
# for each variable (each already averaged over its 13 model runs). This is
# between-algorithm spread / disagreement, NOT a sampling-uncertainty band
# on the ensemble estimate itself - deliberately chosen over two rejected
# alternatives:
#   - biomod2's native ensemble VI SD (get_variables_importance() on the
#     merged ensemble model) is only 2 permutation repeats on one fit -
#     technically correct but numerically negligible (often <1% of the
#     mean), so bars were invisible.
#   - a TSS-weighted combination of each CV run's per-algorithm VI (mean +/-
#     SD across the 8 runs) looked like a natural CV-based analogue of the
#     response-curve CI, but VI is a permutation statistic, not a linear
#     function of predictions - weight-combining per-algorithm VI values is
#     NOT the same quantity as the ensemble's own permutation VI (e.g. for
#     Model A this reconstruction put d2dfarm at 41% vs the real ensemble's
#     19%, a different ranking, not just a noisier estimate of the same
#     number). Using it here would silently mislabel a different statistic
#     as "ensemble VI".
algo_spread <- vi_all %>%
  filter(algo %in% BASE_ALGOS) %>%
  group_by(model_extent, expl.var.full) %>%
  summarise(algo_sd_pct = sd(rel_VI_pct, na.rm = TRUE), n_algos = n(), .groups = "drop")

vi_ensemble_all <- vi_all %>%
  filter(algo == "EMwmeanByTSS_ensemble") %>%
  left_join(algo_spread, by = c("model_extent", "expl.var.full"))


# ============================================================
# 1) MAIN FIGURE: ensemble-only, tagged a/b/c in the top-left corner of each
#    panel, each ranked purely by that model's own importance. Bar height
#    is the real ensemble VI (unchanged); error bars are the
#    between-algorithm SD described above.
#
#    The redundant "Variable" axis title is dropped (variable names are
#    already self-evident from the tick labels). Each panel keeps its own
#    "Relative importance (%)" title, but plot_layout(axis_titles =
#    "collect") merges the three duplicates into a single shared title -
#    works for either orientation below.
#
#    Two orientations are saved (3x1 stacked and 1x3 side-by-side) since
#    it's not yet decided which goes to the main text; drop whichever isn't
#    wanted once decided.
#
#    Replaces the previous main-text comparison figure
#    (AllModels_ensemble_VI_faceted_comparison.png, shared variable order
#    across panels) - the 2x3 per-algorithm panels below have moved to SI.
# ============================================================

make_extent_plot <- function(extent_code, title = NULL, tag = NULL) {

  df <- vi_ensemble_all %>%
    filter(model_extent == extent_code) %>%
    arrange(rel_VI_pct) %>%
    mutate(expl.var.full = factor(expl.var.full, levels = expl.var.full))

  ggplot(df, aes(x = expl.var.full, y = rel_VI_pct)) +
    geom_col(width = 0.72, fill = ENSEMBLE_COLOUR) +
    geom_errorbar(
      aes(ymin = pmax(rel_VI_pct - algo_sd_pct, 0), ymax = rel_VI_pct + algo_sd_pct),
      width = 0.25, linewidth = 0.4, colour = "grey30"
    ) +
    coord_flip() +
    labs(title = title, tag = tag, x = NULL, y = "Relative importance (%)") +
    theme_minimal(base_size = 12) +
    theme(
      panel.grid.minor = element_blank(),
      plot.tag          = element_text(face = "bold", size = 12),
      plot.margin       = margin(t = 4, r = 10, b = 4, l = 4)
    )
}

p_A <- make_extent_plot("A", tag = "a")
p_B <- make_extent_plot("B", tag = "b")
p_C <- make_extent_plot("C", tag = "c")

ensemble_annotation <- plot_annotation(
  title    = "Ensemble (TSS-weighted mean) relative variable importance",
  subtitle = "Error bars: SD across the 5 base algorithms' own relative importance (between-algorithm spread, not sampling uncertainty)",
  theme = theme(
    plot.title    = element_text(size = 13, face = "bold"),
    plot.subtitle = element_text(size = 9,  colour = "grey40")
  )
)

# --- 3 x 1 (stacked) ---
p_ensemble_compare_3x1 <- (p_A / p_B / p_C) +
  plot_layout(axis_titles = "collect") +
  ensemble_annotation
if (interactive()) print(p_ensemble_compare_3x1)

save_plot(
  file.path(out_dir, "Fig_VI_ensemble_by_model_3x1.png"),
  p_ensemble_compare_3x1, width = 8, height = 11, dpi = 300, bg = "white"
)

# --- 1 x 3 (side-by-side) ---
p_ensemble_compare_1x3 <- (p_A | p_B | p_C) +
  plot_layout(axis_titles = "collect") +
  ensemble_annotation
if (interactive()) print(p_ensemble_compare_1x3)

save_plot(
  file.path(out_dir, "Fig_VI_ensemble_by_model_1x3.png"),
  p_ensemble_compare_1x3, width = 15.5, height = 4.8, dpi = 300, bg = "white"
)


# ============================================================
# 1b) Individual ensemble plots per model extent - same content as the
#     combined figure above (SD error bars included), titled and saved
#     standalone for uses outside the main combined figure (e.g. slides).
# ============================================================

save_plot(file.path(out_dir, "ModelA_SA_ensemble_VI_ranked.png"),
       make_extent_plot("A", paste0("Ensemble relative variable importance - Model A (", extent_names[["A"]], ")")),
       width = 10, height = 7, dpi = 300, bg = "white")
save_plot(file.path(out_dir, "ModelB_LC_ensemble_VI_ranked.png"),
       make_extent_plot("B", paste0("Ensemble relative variable importance - Model B (", extent_names[["B"]], ")")),
       width = 10, height = 7, dpi = 300, bg = "white")
save_plot(file.path(out_dir, "ModelC_GAHFNY_ensemble_VI_ranked.png"),
       make_extent_plot("C", paste0("Ensemble relative variable importance - Model C (", extent_names[["C"]], ")")),
       width = 10, height = 7, dpi = 300, bg = "white")


# ============================================================
# 2) SI FIGURE: unweighted mean + individual algorithm panels per model
#    extent - 2 x 3 layout (5 base algorithms + ensemble = 6 panels),
#    ordered by that model's own ensemble ranking.
#    Moved from main text to SI (saved under out_dir/SI/).
# ============================================================

make_algo_panel_plot <- function(extent_code) {
  
  df <- vi_all %>%
    filter(model_extent == extent_code, algo != "ALL_unweighted") %>%
    mutate(algo = ifelse(algo == "EMwmeanByTSS_ensemble", "Ensemble", algo))
  
  var_order <- df %>%
    filter(algo == "Ensemble") %>%
    arrange(rel_VI_pct) %>%
    pull(expl.var.full)
  
  df <- df %>%
    mutate(expl.var.full = factor(expl.var.full, levels = var_order))
  
  ggplot(df, aes(x = expl.var.full, y = rel_VI_pct, fill = algo)) +
    geom_col(width = 0.72, show.legend = FALSE) +
    coord_flip() +
    facet_wrap(~ algo, nrow = 2, ncol = 3) +
    labs(
      title = paste0("Variable importance by algorithm - Model ", extent_code,
                     " (", extent_names[[extent_code]], ")"),
      subtitle = "Base algorithms and ensemble",
      x = "Variable",
      y = "Relative importance (%)"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      panel.grid.minor = element_blank(),
      strip.text = element_text(face = "bold")
    )
}

p_algo_A <- make_algo_panel_plot("A")
p_algo_B <- make_algo_panel_plot("B")
p_algo_C <- make_algo_panel_plot("C")

if (interactive()) print(p_algo_A)
if (interactive()) print(p_algo_B)
if (interactive()) print(p_algo_C)

save_plot(file.path(si_dir, "ModelA_SA_algo_panel_VI.png"),
       p_algo_A, width = 14, height = 9, dpi = 300)
save_plot(file.path(si_dir, "ModelB_LC_algo_panel_VI.png"),
       p_algo_B, width = 14, height = 9, dpi = 300)
save_plot(file.path(si_dir, "ModelC_GAHFNY_algo_panel_VI.png"),
       p_algo_C, width = 14, height = 9, dpi = 300)
