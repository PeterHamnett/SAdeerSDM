# SA deer SDM, refit with the original data, splits and algorithm settings.
#
# Rscript R/02_run_sdm.R <scenario> [--test] [--smooth-gam]
#   full        original 11 predictors (control, refit on this biomod2 version)
#   nofarm      original predictors without d2dfarm
#   nofarm_vif  nofarm plus mintemp, which passes the VIF < 5 screen once d2dfarm is gone
#   --test      quick pipeline check on a small subsample (results are meaningless)
#   --smooth-gam  fit GAM with smoothers (mgcv defaults, as LC and MLR did). Default is linear terms, which is what the
#                 original SA run fitted (its gam::s() terms were not read by mgcv as smooths)

suppressMessages({library(biomod2); library(terra); library(dplyr)})

args     <- commandArgs(TRUE)
test     <- "--test" %in% args
smooth   <- "--smooth-gam" %in% args
args     <- setdiff(args, c("--test", "--smooth-gam"))
scenario <- match.arg(args[1], c("full", "nofarm", "nofarm_vif"))

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
root   <- normalizePath(file.path(dirname(script), ".."))
run_dir <- file.path(root, paste0("outputs", if (smooth) "_smoothgam", if (test) "_test"), scenario)
if (dir.exists(file.path(run_dir, "deer")))
  stop(run_dir, " already holds a run. Rename or delete it first.")
res_dir <- file.path(run_dir, "results")
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

d <- readRDS(file.path(root, "inputs/training_data.rds"))
predictors <- switch(scenario,
  full       = d$original_predictors,
  nofarm     = setdiff(d$original_predictors, "d2dfarm"),
  nofarm_vif = c(setdiff(d$original_predictors, "d2dfarm"), "mintemp"))
env <- rast(file.path(root, "inputs/predictors.tif"))[[predictors]]

if (test) {
  set.seed(1)
  keep <- sort(sample(nrow(d$coord), 6000))
  d$coord <- d$coord[keep, ]; d$resp <- d$resp[keep]; d$env <- d$env[keep, ]
  d$pa_table <- d$pa_table[keep, ]; d$cv_table <- d$cv_table[keep, ]
  env <- aggregate(env, 20, na.rm = TRUE)
}

setwd(run_dir)   # biomod2 writes everything below the working directory
message("Scenario: ", scenario, " | predictors: ", paste(predictors, collapse = ", "))

fmt <- BIOMOD_FormatingData(
  resp.name = "deer", resp.var = d$resp, resp.xy = as.matrix(d$coord),
  expl.var = d$env[, predictors], PA.strategy = "user.defined", PA.user.table = d$pa_table)

# Algorithm settings, unchanged from DeerSDM26_local.R
replicate_to_all_datasets <- function(model_opts) {
  keys <- c("_allData_allRun", "_PA1_allRun", "_PA2_allRun", "_PA3_allRun", "_PA4_allRun")
  setNames(rep(list(model_opts[["_allData_allRun"]]), length(keys)), keys)
}
user.RF  <- list("_allData_allRun" = list(do.classif = FALSE, ntree = if (test) 100 else 3000, nodesize = 5))
user.GBM <- list("_allData_allRun" = list(distribution = "bernoulli", n.trees = if (test) 500 else 10000,
                                          interaction.depth = 2, bag.fraction = 0.7, cv.folds = 5))
user.GLM <- list("_allData_allRun" = list(type = "quadratic", interaction.level = 1, myFormula = NULL,
                                          test = "AIC", family = "binomial",
                                          control = glm.control(epsilon = 1e-08, maxit = 1000, trace = FALSE)))
# Never pass k to gam(): R partially matches it to "knots" and every smooth fails
gam_terms <- if (smooth) paste0("s(", predictors, ")") else predictors
user.GAM <- list("_allData_allRun" = list(formula = reformulate(gam_terms, response = "deer"),
                                          type = "s_smoother", interaction.level = 1,
                                          family = "binomial", link = "logit"))
user.MAXENT <- list("_allData_allRun" = list(path_to_maxent.jar = file.path(root, "maxent"),
                                             memory_allocated = 2048, visible = FALSE, quadratic = TRUE,
                                             hinge = FALSE, beta_categorical = -1, beta_lqp = -1))

opts <- bm_ModelingOptions(
  data.type = "binary", models = c("RF", "GBM", "GLM", "GAM", "MAXENT"), strategy = "user.defined",
  user.base = "bigboss",   # matches the original SA run (biomod2 4.2-6-2), whose unspecified options were bigboss values
  user.val = list(RF.binary.randomForest.randomForest = replicate_to_all_datasets(user.RF),
                  GBM.binary.gbm.gbm = replicate_to_all_datasets(user.GBM),
                  GLM.binary.stats.glm = replicate_to_all_datasets(user.GLM),
                  MAXENT.binary.MAXENT.MAXENT = replicate_to_all_datasets(user.MAXENT),
                  GAM.binary.mgcv.gam = replicate_to_all_datasets(user.GAM)),
  bm.format = fmt)

# bigboss adds k = 4 to the GAM arguments; drop it so k is never passed to gam()
for (ds in names(opts@options[["GAM.binary.mgcv.gam"]]@args.values)) {
  opts@options[["GAM.binary.mgcv.gam"]]@args.values[[ds]][["k"]] <- NULL
}

mod <- BIOMOD_Modeling(
  bm.format = fmt, modeling.id = "AllModels", models = c("RF", "GBM", "GLM", "GAM", "MAXENT"),
  OPT.user = opts, OPT.strategy = "user.defined",
  CV.strategy = "user.defined", CV.user.table = d$cv_table, CV.do.full.models = FALSE,
  metric.eval = c("TSS", "AUCroc"), var.import = 2, seed.val = 42, do.progress = TRUE)

built <- get_built_models(mod)
if (length(built) != 65) warning("Expected 65 models, built ", length(built))
write.csv(get_evaluations(mod), file.path(res_dir, "eval_models.csv"), row.names = FALSE)

em <- BIOMOD_EnsembleModeling(
  bm.mod = mod, models.chosen = built, em.by = "all", em.algo = c("EMwmean", "EMci"),
  metric.select = "TSS", metric.select.thresh = 0.7, metric.eval = c("TSS", "AUCroc"),
  EMci.alpha = 0.05, EMwmean.decay = "proportional", var.import = 2, seed.val = 42)
write.csv(get_evaluations(em), file.path(res_dir, "eval_ensemble.csv"), row.names = FALSE)

# Variable importance: per algorithm, all models unweighted, and the ensemble
summarise_vi <- function(x, algo_name) x %>% group_by(expl.var) %>%
  summarise(mean_VI = mean(var.imp), sd_VI = sd(var.imp), .groups = "drop") %>%
  mutate(algo = algo_name, rel_VI_pct = 100 * mean_VI / sum(mean_VI))
vi_mod <- get_variables_importance(mod)
vi_ens <- get_variables_importance(em) %>% filter(grepl("EMwmean", full.name))
vi <- bind_rows(
  bind_rows(lapply(split(vi_mod, vi_mod$algo, drop = TRUE), function(x) summarise_vi(x, x$algo[1]))),
  summarise_vi(vi_mod, "ALL_unweighted"),
  summarise_vi(vi_ens, "EMwmeanByTSS_ensemble"))
write.csv(vi, file.path(res_dir, "variable_importance.csv"), row.names = FALSE)

# Suitability map (0-1000) from the TSS-weighted ensemble
wmean <- grep("EMwmean", get_built_models(em), value = TRUE)
fc <- BIOMOD_EnsembleForecasting(bm.em = em, new.env = env, proj.name = "sa",
                                 models.chosen = wmean)
writeRaster(get_predictions(fc)[[1]], file.path(res_dir, "suitability_EMwmeanByTSS.tif"), overwrite = TRUE)

# Response curves, same settings as the original exports
curves <- function(obj, file) {
  r <- bm_PlotResponseCurves(bm.out = obj, new.env = env, models.chosen = "all",
                             fixed.var = "mean", do.plot = FALSE)
  write.csv(r$tab, file.path(res_dir, file), row.names = FALSE)
}
curves(mod, "curve_tab.csv")
curves(em, "ENS_curve_tab.csv")

writeLines(capture.output(sessionInfo()), file.path(res_dir, "sessionInfo.txt"))
message("Finished ", scenario, ". Results in ", res_dir)
