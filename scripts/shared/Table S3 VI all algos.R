library(readr)
library(dplyr)
library(tidyr)
library(flextable)
library(officer)

vi_all <- read_csv("/Users/hamn0008/Documents/Local_R/Outputs_for_analysis/All_model_VI.csv")

extent_labels <- c(A = "Model A (SA)", B = "Model B (LC)", C = "Model C (GAHFNY)")
algo_order <- c("EMwmeanByTSS_ensemble", "RF", "GBM", "GLM", "GAM", "MAXENT", "ALL_unweighted")
algo_labels <- c("Ensemble (TSS-wtd)", "RF", "GBM", "GLM", "GAM", "MaxEnt", "Unweighted mean")

vi_wide <- vi_all %>%
  mutate(
    model_extent = recode(model_extent, !!!extent_labels),
    cell_value = sprintf("%.3f \u00B1 %.3f (%.1f%%)", mean_VI, sd_VI, rel_VI_pct)
  ) %>%
  select(model_extent, expl.var.full, algo, cell_value) %>%
  pivot_wider(names_from = algo, values_from = cell_value)

ordered_cols <- intersect(algo_order, names(vi_wide))
vi_wide <- vi_wide %>% select(model_extent, expl.var.full, all_of(ordered_cols))

var_order_ref <- vi_all %>%
  filter(algo == "EMwmeanByTSS_ensemble") %>%
  arrange(model_extent, desc(rel_VI_pct)) %>%
  pull(expl.var.full)

vi_wide <- vi_wide %>%
  mutate(expl.var.full = factor(expl.var.full, levels = unique(c(var_order_ref, expl.var.full)))) %>%
  arrange(model_extent, expl.var.full) %>%
  mutate(expl.var.full = as.character(expl.var.full)) %>%
  rename(!!!setNames(ordered_cols, algo_labels[match(ordered_cols, algo_order)]))

ft <- vi_wide %>%
  as_grouped_data(groups = "model_extent") %>%
  as_flextable() %>%
  set_header_labels(expl.var.full = "Variable") %>%
  bold(j = 1, i = ~ !is.na(model_extent)) %>%   # bold the group header rows
  fontsize(size = 9, part = "all") %>%
  autofit()

# save as a standalone Word document
save_as_docx(ft, path = "/Users/hamn0008/Documents/Local_R/Outputs_for_analysis/Supplementary_VI_table.docx")
ft
