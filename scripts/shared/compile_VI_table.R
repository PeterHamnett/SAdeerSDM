# Combine the three models' variable importance tables into
# results/variable_importance/All_model_VI.csv.
# Run after the three variable importance scripts.

library(readr)
library(dplyr)
source("scripts/config.R")

inputs <- data.frame(
  model_extent      = c("A", "B", "C"),
  Model_extent_name = c("South Australia", "Limestone Coast",
                        "Green Adelaide, Hills and Fleurieu, Northern and Yorke"),
  file = c(file.path(OUT_SA,  "reports", "SA_deer_VI_combined_algo_unweighted_ensemble.csv"),
           file.path(OUT_LC,  "reports", "LC_deer_VI_combined_algo_unweighted_ensemble.csv"),
           file.path(OUT_MLR, "reports", "GAHFNY_deer_VI_combined_algo_unweighted_ensemble.csv"))
)

# Predictor names differ slightly between the statewide and regional scripts
labels <- c(
  N = "Nitrogen in topsoil (%)", nitrogen = "Nitrogen in topsoil (%)",
  P = "Phosphorus in topsoil (%)", phosphorus = "Phosphorus in topsoil (%)",
  PrescottIndex = "Prescott soil moisture index", prescott = "Prescott soil moisture index",
  TRI = "terrain ruggedness index", baresoil = "bare soil (%)",
  d2dfarm = "distance to deer farm (m)",
  d2wood = "distance to woodland (m)", d2woodland = "distance to woodland (m)",
  elev = "elevation (m above sea level)",
  maxT = "mean maximum temperature of hottest month (\u00b0C)",
  minT = "mean minimum temperature of coldest month (\u00b0C)",
  p_wood = "proportion woodland", prcp = "mean annual precipitation (mm)",
  prcpCV = "precipitation seasonality (coefficient of variation)",
  wood_ed = "woodland edge density (m ha\u207b\u00b9)", wood_ED = "woodland edge density (m ha\u207b\u00b9)"
)

vi_all <- bind_rows(lapply(seq_len(nrow(inputs)), function(i) {
  read_csv(inputs$file[i], show_col_types = FALSE) %>%
    mutate(Model_extent_name = inputs$Model_extent_name[i],
           model_extent      = inputs$model_extent[i],
           expl.var.full     = unname(labels[expl.var]))
})) %>%
  select(Model_extent_name, model_extent, algo, expl.var, expl.var.full,
         n_models, mean_VI, sd_VI, source, rel_VI, rel_VI_pct)

write_csv(vi_all, file.path(RESULTS_VI, "All_model_VI.csv"))
