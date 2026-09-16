# =============================================================================
# Rerun the SA (Model A) ensemble to add CI output (EMciInfByTSS/EMciSupByTSS)
# to its response curve export.
#
# SA_ENS_curve_tab.csv currently contains only the EMwmeanByTSS point
# estimate, because the ensemble rerun in "SA VIs.R" (needed to get variable
# importance working again after a biomod2 version mismatch) only requested
# em.algo = "EMwmean" - it never asked for 'EMci', the algorithm that
# generates confidence bounds. Models B and C (LC/GAHFNY) were built earlier
# with em.algo including 'EMci' (see DeerSDM26_local.R), which is why their
# ensemble curve tables already have EMciInfByTSS/EMciSupByTSS rows.
#
# This reruns BIOMOD_EnsembleModeling on the SAME patched models.out object
# and the SAME TSS-only selection settings already used in SA VIs.R (metric
# .select = "TSS", thresh = 0.7), so the EMwmeanByTSS point estimate that's
# already plotted in Figure 1 does not shift - it just adds 'EMci' to
# em.algo so CI bounds are produced alongside it.
# =============================================================================

library(biomod2)
library(terra)
library(dplyr)

setwd("/Users/hamn0008/Documents/Local_R/DeerSDM_local/outputs")

# ---- load the already-patched models.out object (data.type + MAXENT args fixed
#      in SA VIs.R; reused as-is here) ----
load("deer/deer.AllModels.models.out.patched.RData")   # loads bm_mod
mods.use <- get_built_models(bm_mod)
cat("n built models:", length(mods.use), "\n")

# ---- rerun ensemble modeling, now including 'EMci' alongside 'EMwmean' ----
BiomodEM_ci <- BIOMOD_EnsembleModeling(
  bm.mod               = bm_mod,
  models.chosen        = mods.use,
  em.by                = "all",
  em.algo              = c("EMwmean", "EMci"),
  metric.select        = "TSS",
  metric.select.thresh = 0.7,
  metric.eval          = "TSS",
  EMci.alpha           = 0.05,
  EMwmean.decay        = "proportional"
)

print(BiomodEM_ci)
cat("em.computed:\n")
print(BiomodEM_ci@em.computed)

# ---- response curves for the ensemble - same settings as "Recover SA RC data.R" ----
SA_expl_vars <- rast("/Users/hamn0008/Documents/Local_R/DeerSDM_local/SDM_250m/envVars.tif")

SA_ENS_curve <- bm_PlotResponseCurves(
  bm.out        = BiomodEM_ci,
  new.env       = SA_expl_vars,
  models.chosen = "all",
  fixed.var     = "mean",
  do.plot       = FALSE
)

new_tab <- SA_ENS_curve$tab
cat("New table pred.name levels:\n")
print(unique(new_tab$pred.name))

# ---- sanity check: new EMwmeanByTSS point estimate should match the old one ----
out_path <- "/Users/hamn0008/Documents/Local_R/Outputs_for_analysis/Response curve data/SA_ENS_curve_tab.csv"
old_tab  <- read.csv(out_path)

new_wmean <- new_tab %>%
  filter(pred.name == "deer_EMwmeanByTSS_mergedData_mergedRun_mergedAlgo") %>%
  arrange(expl.name, expl.val) %>%
  select(expl.name, expl.val, new_val = pred.val)

old_wmean <- old_tab %>%
  filter(pred.name == "deer_EMwmeanByTSS_mergedData_mergedRun_mergedAlgo") %>%
  arrange(expl.name, expl.val) %>%
  select(expl.name, expl.val, old_val = pred.val)

check <- inner_join(new_wmean, old_wmean, by = c("expl.name", "expl.val")) %>%
  mutate(diff = new_val - old_val)

cat("\nEMwmeanByTSS point-estimate check (new rerun vs currently-used file):\n")
print(check %>% group_by(expl.name) %>%
        summarise(mean_abs_diff = mean(abs(diff)), max_abs_diff = max(abs(diff)), n = n()))

# ---- back up the old file, then write the new one ----
file.copy(out_path, paste0(out_path, ".bak_", format(Sys.time(), "%Y%m%d_%H%M%S")))
write.csv(new_tab, out_path, row.names = FALSE)
cat("\nWrote:", out_path, "\n")

# ---- save the CI-enabled ensemble object for future reuse ----
save(BiomodEM_ci, file = "deer/deer.Ensemble.models.out.CI.RData")
cat("Saved: deer/deer.Ensemble.models.out.CI.RData\n")
