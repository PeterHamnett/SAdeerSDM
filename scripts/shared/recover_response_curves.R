# Export the raw response curve data for the three fitted models to
# results/response_curves/.
#
# Run after the three model scripts and BEFORE the variable importance scripts,
# which rerun the ensembles (EMwmean by TSS only) and overwrite the saved
# ensemble objects. The statewide ensemble curves are written separately by
# scripts/sa/rerun_SA_ensemble_with_CI.R.

rm(list = ls()); gc()
library(biomod2)
library(terra)
source("scripts/config.R")

# Load a biomod2 object by its saved name
load_obj <- function(path) get(load(path))

# Individual-model object: use the patched copy if the variable importance
# script has made one (needed for objects saved by older biomod2 releases)
load_models <- function() {
  patched <- "deer/deer.AllModels.models.out.patched.RData"
  if (file.exists(patched)) load_obj(patched) else load_obj("deer/deer.AllModels.models.out")
}

export_curves <- function(obj, env, file) {
  rc <- bm_PlotResponseCurves(bm.out = obj, new.env = env, models.chosen = "all",
                              fixed.var = "mean", do.plot = FALSE)
  write.csv(rc$tab, file.path(RESULTS_CURVES, file), row.names = FALSE)
}

models <- list(
  SA     = list(out = OUT_SA,  env = file.path(DATA_SA, "SDM_250m", "envVars.tif"), ensemble = FALSE),
  LC     = list(out = OUT_LC,  env = file.path(DATA_REG, "lc_envVars.tif"),         ensemble = TRUE),
  GAHFNY = list(out = OUT_MLR, env = file.path(DATA_REG, "mlr_envVars.tif"),        ensemble = TRUE)
)

for (m in names(models)) {
  setwd(models[[m]]$out)   # biomod2 objects store paths relative to this folder
  env <- rast(models[[m]]$env)
  export_curves(load_models(), env, paste0(m, "_curve_tab.csv"))
  if (models[[m]]$ensemble) {
    export_curves(load_obj("deer/deer.AllModels.ensemble.models.out"), env,
                  paste0(m, "_ENS_curve_tab.csv"))
  }
}
setwd(ROOT)
