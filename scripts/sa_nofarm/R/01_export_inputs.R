# Run once, after the statewide model (scripts/sa/DeerSDM26_local.R) has been fitted.
# Exports the exact presences, pseudo-absences, CV splits and predictors of that fit.
suppressMessages({library(biomod2); library(terra)})

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
root   <- normalizePath(file.path(dirname(script), ".."))
repo   <- normalizePath(file.path(root, "..", ".."))

setwd(file.path(repo, "outputs", "sa"))
m  <- get(load("deer/deer.AllModels.models.out"))
fd <- get(load(m@formated.input.data@link))
cv <- get(load(m@calib.lines@link))

env    <- rast(file.path(repo, "data", "sa", "SDM_250m", "envVars.tif"))
used   <- names(fd@data.env.var)
layers <- c(used, "mintemp")          # mintemp passes VIF once d2dfarm is removed
extracted <- extract(env[[layers]], as.matrix(fd@coord))
stopifnot(max(abs(extracted[, used] - fd@data.env.var)) < 1e-4)

saveRDS(list(coord = fd@coord, resp = fd@data.species,
             env = cbind(fd@data.env.var, mintemp = extracted$mintemp),
             pa_table = as.matrix(fd@PA.table), cv_table = as.matrix(cv),
             original_predictors = used),
        file.path(root, "inputs/training_data.rds"))

writeRaster(env[[layers]], file.path(root, "inputs/predictors.tif"), overwrite = TRUE,
            datatype = "FLT4S", gdal = c("COMPRESS=DEFLATE", "PREDICTOR=3"))
cat("Exported", nrow(fd@coord), "points and", length(layers), "predictor layers\n")
