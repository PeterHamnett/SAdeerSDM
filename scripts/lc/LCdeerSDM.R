# script preparing the inputs for regional SDMs at finer resolution than the state level SDM
# omitting climatic variables as these don't vary much at a regional scale.
# rater, these regional SDMs focus on woodland cover, terrain ruggedness and distance to deer farms.

rm(list = ls())
gc()

if (!requireNamespace("mgcv", quietly = TRUE)) install.packages("mgcv")

# libraries
install.packages(c("gam", "xgboost","mda"))
install.packages("sf", type = "binary")
install.packages("terra", type = "binary")
install.packages("R.utils")

library(terra)
library(predicts)
library(biomod2)
library(rgbif)
library(dismo)
library(raster)
library(sp)
library(adehabitatLT)
library(randomForest)
library(caret)
library(ggplot2)
library(dplyr)
library(usdm)
library(tidyterra)
library(ggtext)
library(mgcv)
library(readr)
library(sf)
library(foreach)
library(gam)
library(xgboost)
library(mda)
library(tidyr)
library(purrr)
library(stringr)

getwd()

setwd('/Users/hamn0008/Documents/Local_R/DeerSDM_local_regional/GIS')

## Import deer presence records
datOrig <- read.csv("AllDeerPresence.csv", sep=",", header=T) # this is the most recent consolidated list of deer presence records to Feb 2026
head(datOrig)
dim(datOrig)
str(datOrig)

## missing geography
# check for rows with na lat or lon values and remove them. 
which(is.na(datOrig$lon) == T)
which(is.na(datOrig$lat) == T)
dat <- datOrig[-which(is.na(datOrig$lat) == T),]

# create bounding boxes for regions of interest.
# arbitrary rectangles that encompass the regions of interest, to be used for cropping the rasters to the extent of the regional SDMs.

# Limestone Coast boundary for masking presence records and cropping rasters to the extent of the regional SDM.
lc_shp <- vect('lclb_shp.shp')
# lc_bbox <- c(xmin = 139.4, xmax = 140.75, ymin = -37.75, ymax = -35.9)

# define CRS for all layers
crsUse <- "EPSG:4326"

## create a table with just lon and lat for each record
occur <- dat[,c(1, 2, 3)]
colnames(occur)[1] <- "ID"
head(occur)

# convert presence records to spatial vector and clip to SA outline
occur_vect <- vect(occur, geom = c("lon","lat"), crs = "EPSG:4326", keepgeom = TRUE)
occur_clipped <- occur_vect[lc_shp, ]

# Convert back to dataframe
lc_occur <- as.data.frame(occur_clipped)

# pts <- vect(occur, geom = c("lon","lat"), crs = "EPSG:4326", keepgeom = TRUE)
# pts_bbox <- crop(pts, lc_bbox)
# lc_occur <- values(pts_bbox)

# geographic extent of deer records
## define objects (values) for the lat/lon min/max extent of deer occurrences. Note these are given as integers (numeric class)
max.lat <- ceiling(max(lc_occur$lat, na.rm=T))
min.lat <- floor(min(lc_occur$lat, na.rm=T))
max.lon <- ceiling(max(lc_occur$lon, na.rm=T))
min.lon <- floor(min(lc_occur$lon, na.rm=T))

# store boundaries in a single extent object
lc_geogr.extent <- ext(x = c(min.lon, max.lon, min.lat, max.lat))

head(lc_occur)

# load adn crop SA outline to lc extent for plotting
# SAshp <- vect("sa.shp")
# lc_shp <- crop(SAshp, lc_bbox)
# plot(lc_shp)

# load independent variables
d2wood <- rast('distance_to_woodland.tif')
p_wood <- rast("prop_wood_radius1250m.tif")
wood_ed <- rast("SA_Woodland_ED_1250m.tif")
baresoil <- rast("Veg_FC_Mean_BS.tif")
d2dfarm <- rast("new_d2df.tif")
TRI <- rast("SAruggedness.tif")
prescott <- rast("SA_Prescott.tif")
maxT <- rast("Clim_maxann.tif")
minT <- rast("Clim_minann.tif")
prcpCV <-rast("Clim_prcpCV.tif")
prcp <- rast("Clim_rainan.tif")
N <- rast("SA_Nitrogen_0_15cm_%_weight.tif")
P <- rast("SA_Phosphorus_0_15cm_%_weight.tif")

dem_path <- file.path('3secSRTM_DEM/DEM_ESRI_GRID_16bit_Integer/dem3s_int')
elev <- rast(dem_path)


# standardise CRS for all rasters

d2wood <- project(d2wood, crsUse)
prcpCV <- project(prcpCV, crsUse)
prcp <- project(prcp, crsUse)
p_wood <- project(p_wood, crsUse)
wood_ed <- project(wood_ed, crsUse)
baresoil <- project(baresoil, crsUse)
d2dfarm <- project(d2dfarm, crsUse)
elev<- project(elev, crsUse)
TRI <- project(TRI, crsUse)
prescott <- project(prescott, crsUse)
maxT <- project(maxT, crsUse)
minT <- project(minT, crsUse)
N <- project(N, crsUse)
P <- project(P, crsUse)


# Limestone Coast rasters
d2wood_lc <- crop(d2wood, lc_shp)
prcpCV_lc <- crop(prcpCV, lc_shp)
prcp_lc <- crop(prcp, lc_shp)
p_wood_lc <- crop(p_wood, lc_shp)
wood_ed_lc <- crop(wood_ed, lc_shp)
baresoil_lc <- crop(baresoil, lc_shp)
d2dfarm_lc <- crop(d2dfarm, lc_shp)
elev_lc <- crop(elev, lc_shp)
TRI_lc <- crop(TRI, lc_shp)
prescott_lc <- crop(prescott, lc_shp)
maxT_lc <- crop(maxT, lc_shp)
minT_lc <- crop(minT, lc_shp)
N_lc <- crop(N, lc_shp)
P_lc <- crop(P, lc_shp)

# reasmple to resolution of terrain ruggedness (d2farm is the lowest resolution , ...
# but as it is represents linear distance, it can be downsampled to using bilinear interpolation without losing much information).

d2wood_lc_res <- resample(d2wood_lc, TRI_lc, method = "bilinear")
prcpCV_lc_res <- resample(prcpCV_lc, TRI_lc, method = "bilinear")
prcp_lc_res <- resample(prcp_lc, TRI_lc, method = "bilinear")
p_wood_lc_res <- resample(p_wood_lc, TRI_lc, method = "bilinear")
wood_ed_lc_res <- resample(wood_ed_lc, TRI_lc, method = "bilinear")
baresoil_lc_res <- resample(baresoil_lc, TRI_lc, method = "bilinear")
d2dfarm_lc_res <- resample(d2dfarm_lc, TRI_lc, method = "bilinear")
elev_lc_res <- resample(elev_lc, TRI_lc, method = "bilinear") 
prescott_lc_res <- resample(prescott_lc, TRI_lc, method = "bilinear")
maxT_lc_res <- resample(maxT_lc, TRI_lc, method = "bilinear")
minT_lc_res <- resample(minT_lc, TRI_lc, method = "bilinear")
N_lc_res <- resample(N_lc, TRI_lc, method = "bilinear")
P_lc_res <- resample(P_lc, TRI_lc, method = "bilinear")

lc_envVars <- c(d2wood_lc_res, 
                prcp_lc_res,
                prcpCV_lc_res,
                p_wood_lc_res, 
                wood_ed_lc_res, 
                baresoil_lc_res, 
                d2dfarm_lc_res, 
                elev_lc_res,
                TRI_lc, 
                prescott_lc_res, 
                maxT_lc_res, 
                minT_lc_res, 
                N_lc_res, 
                P_lc_res)
set.names(lc_envVars, c("d2woodland", 
                        "prcp",
                        "prcp_CV",
                        "p_wood",
                        "wood_ED", 
                        "baresoil", 
                        "d2dfarm", 
                        "elev",
                        "TRI",
                        "prescott",
                        "maxT",
                        "minT",
                        "nitrogen",
                        "phosphorus"))

lc_envVars <- mask(lc_envVars, lc_shp)
plot(lc_envVars)


writeRaster(lc_envVars, "lc_envVars.tif", overwrite = TRUE)

# test multicollinearity of predictor variables using Variance Inflation Factor (VIF)
vif(lc_envVars)
#  Variables       VIF
# 1  d2woodland  1.623545
# 2        prcp 35.837169
# 3     prcp_CV 13.568761
# 4      p_wood  2.021365
# 5     wood_ED  1.447889
# 6    baresoil  2.033500
# 7     d2dfarm  4.418560
# 8        elev  5.356251
# 9         TRI  1.103688
# 10   prescott 39.541063
# 11       maxT 48.507993
# 12       minT  5.566837
# 13   nitrogen  3.351961
# 14 phosphorus  2.783166

# perform stepwise elimiation of highly collinear variables until all VIF scores are below 5
vifstep(lc_envVars, th=5)
# 3 variables from the 14 input variables have collinearity problem: 

# maxT prescott prcp_CV 
# 
# After excluding the collinear variables, the linear correlation coefficients ranges between: 
#   min correlation ( phosphorus ~ p_wood ):  -0.00487568 
# max correlation ( minT ~ elev ):  -0.7006796 
# 
# ---------- VIFs of the remained variables -------- 
#   Variables      VIF
# 1  d2woodland 1.620416
# 2        prcp 3.694433
# 3      p_wood 1.656722
# 4     wood_ED 1.416001
# 5    baresoil 1.833815
# 6     d2dfarm 2.247348
# 7        elev 3.003807
# 8         TRI 1.077351
# 9        minT 3.116441
# 10   nitrogen 2.922314
# 11 phosphorus 2.329219

lc_envVars <- dplyr::select(lc_envVars, 
                                d2woodland, prcp, p_wood, wood_ED, baresoil,
                                d2dfarm, elev, TRI, minT, nitrogen, phosphorus)

# Double-check
names(lc_envVars)

summary (lc_envVars)

# presences/absences
locs <- data.frame(as.numeric(lc_occur$lon),as.numeric(lc_occur$lat))## create a dataframe of lat/lon data for occurences
colnames(locs) <- c("lon","lat")
plot(lc_shp) # plot the SAshp outline
points(locs$lon, locs$lat, col = 'red', pch=4, cex=0.5) # plot the location of occurrences over SAshp
presences <- data.frame(rep(1,dim(locs)[1])) # creates a dataframe with 1 column and the same number of rows as "locs". All rows = 1
pres.dat <- data.frame(locs, presences) # combines "locs" and "presences" into a single data.frame (3 columns)
colnames(pres.dat) <- c("lon", "lat", "pres") # rename the columns in "pres.dat" data.frame
head(pres.dat)

colnames(presences) <- c("pres") # rename the column in "presences" data.frame
coordinates(locs) <- c("lon","lat") # classifies the "lon" and "lat" columns in data.table "locs" as SpatialPoints
as(locs, "SpatialPoints") # not sure what this step does. Appears to perform a similar function to row above 
##i.e., classifies data in "locs" as SpatialPoints, converting numeric data into a format that r immediately recognises as coordinates.
#proj4string(locs) <- CRS(crsUse)
locsproj <- SpatialPointsDataFrame(coords = locs, data = presences) # creates a SpatialPointsDataFrame
Datalocs.proj <- locsproj #duplicates locsproj with a new object "Datalocs.proj"

# generate random points for absences
nAbs <- dim(Datalocs.proj)[1]*2  # Generate the x times the number of absences as presences
abs.dat <- data.frame(
  lon = runif(nAbs, min.lon, max.lon), #runif() returns random numbers from a uniform distribution bound by min.lon and max.lon
  lat = runif(nAbs, min.lat, max.lat), # random latitude from uniform distribution within the project spatial extent of deer records.
  pres = 0  # set presences to 0
)

absall <- SpatialPoints(coords = cbind(abs.dat$lon,abs.dat$lat)) #create a SpatialPoints object from "abs.dat" dataframe
#cbind combines data from mulitiple columns, in this case, lon and lat data.
abs.crp <- crop(vect(absall), lc_shp) # use the SA outline to crop the PAs to only include the ones over land

# plot the randomly generated absence data onto the SA outline
plot(lc_shp)
plot(abs.crp, col = 'grey', pch=4, cex=0.5, add=T)

## following codes is similar approach as was followed for the presence data
absXY <- crds(abs.crp) #extracts the coordinates from a spatial vector as a matrix or array
# create 2 dataframes from the absXY spatial vector
absences <- as.data.frame(absXY)
PSabs <- as.data.frame(absXY)
colnames(PSabs) <- c("lon", "lat") # change column names from x and Y to lon and lat
head(PSabs)
colnames(absences) <- c("lon", "lat")
absVals <- data.frame(rep(0,dim(absences)[1])) # create a data frame with 1 column and same no. rows as "absences" dataframe
colnames(absVals) <- c("pres")
coordinates(absences) <- c("lon","lat")
as(absences, "SpatialPoints")
absproj <- SpatialPointsDataFrame(coords = absences, data = absVals)
databs.proj <- absproj

# combine presence and absence data
presabs <- rbind(pres.dat, abs.dat)
presCol <- presabs$pres
colnames(presabs) <- c("pres")
as(locs, "SpatialPoints")
#proj4string(locs) <- CRS(crsUse)
locsproj <- SpatialPointsDataFrame(coords = locs, data = presences)
Datalocs.proj <- locsproj

locs <- data.frame(as.numeric(lc_occur$lon),as.numeric(lc_occur$lat))
colnames(locs) <- c("lon","lat")
plot(locs$lon, locs$lat, col = 'red', pch=4, cex=0.5)
plot(lc_shp, add=T)
pres <- data.frame(rep(1,dim(locs)[1]))
colnames(pres) <- c("pres")
coordinates(locs) <- c("lon","lat")
as(locs, "SpatialPoints")
locsproj <- SpatialPointsDataFrame(coords = locs, data = pres)
datlocs.proj <- locsproj

# up to this point, the code has been standardising the format of data, readying it for use in BIOMOD2 package
# following steps create objects for use as input data for the BIOMOD2 package 
# presence/absences data for our species
Resp <- as.numeric(pres$pres)

# XY coordinates of species data
RespXY <- coordinates(datlocs.proj)

# combine presence and absence data
comb.dat <- rbind(locsproj, absproj)
str(comb.dat)
RespXY <- as.matrix(coordinates(comb.dat))
Resp <- as.numeric(comb.dat$pres)

deerXY <- rbind(lc_occur[,c(2,3)], PSabs)
head(PSabs)
deerResp <- as.numeric(c(rep(1, dim(lc_occur)[1]), rep(0, dim(PSabs)[1])))

deerPresOnly <- as.numeric(pres.dat$pres)
deerPresOnlyXY <- pres.dat[, c('lon', 'lat')]

# studied species
RespName <- 'deer'
# set directory for all model outputs
setwd('/Users/hamn0008/Documents/Local_R/DeerSDM_local_regional/LimestoneCoast/outputs')

par(mfrow=c(1,1))

######
# format BIOMOD data
lc_BiomodData <- BIOMOD_FormatingData(
  resp.var = deerPresOnly,##response variable i.e., deer presence, based on the explanatory variables provided in "envVars"
  expl.var = lc_envVars,# "envVars is a SpatialRaster and biomod2 is able to extract the xy coordinates from resp.xy (the next row).
  ## need to make sure expl.var and resp.xy are in the same coordinate system.
  resp.xy = deerPresOnlyXY,## specifying the 2-column matrix or data frame containing the xy coords for deer presence records
  resp.name = RespName,# see above, RespName <- "deer". Coding approach to allow code to be easily repurposed for other species in the future
  PA.nb.rep = 4,# number of sets (repetitions) of pseudo-absences
  PA.nb.absences = length(deerPresOnly),#integer corresponding to the number of pseudo-absence points that will be selected in each PA rep
  PA.strategy = 'random',
  na.rm = TRUE,
  filter.raster = FALSE # if set to TRUE, only one record per raster cell will be used. 
)

# BIOMOD data
summary(lc_BiomodData)
plot(lc_BiomodData)


replicate_to_all_datasets <- function(model_opts) {
  keys <- c('_allData_allRun', '_PA1_allRun', '_PA2_allRun', '_PA3_allRun', '_PA4_allRun')
  out <- vector('list', length(keys))
  names(out) <- keys
  
  src <- if (!is.null(model_opts[['\u005FallData_allRun']])) model_opts[['\u005FallData_allRun']] else model_opts
  for (k in keys) out[[k]] <- src
  out
}

# set options
user.RF <- list('_allData_allRun' = list(do.classif=F, 
                                         ntree=3000,
                                         nodesize = 5))
# user.RFd <- list('allData_allRun' = list (do.classif = FALSE, 
# ntree = 2000, 
# nodesize = 5))
user.GBM <- list('_allData_allRun' = list(distribution="bernoulli", n.trees=10000, interaction.depth=2,
                                          bag.fraction=0.7, cv.folds=5))
user.GLM <- list('_allData_allRun' = list(type = 'quadratic',
                                          interaction.level = 1,
                                          myFormula = NULL,
                                          test = 'AIC',
                                          family = 'binomial',
                                          control = glm.control(epsilon = 1e-08, maxit = 1000, trace = FALSE)))

user.GAM.mgcv_fast <- list('_allData_allRun' = list(type = 's_smoother',   # thin-plate splines per predictor
                                                    k = 4,                 # basis size per predictor (fast/stable)
                                                    interaction.level = 1, # additive only
                                                    family = 'binomial',
                                                    link = 'logit',
                                                    method = 'REML',       # good default smoothing selection
                                                    select = TRUE,         # allow dropping unhelpful terms
                                                    gamma = 1.4 ))           # extra penalty reduces overfit


maxent.dir <- "/Users/hamn0008/Documents/Local_R/DeerSDM_local_regional/LimestoneCoast/outputs/maxent" 
stopifnot(file.exists(file.path(maxent.dir, 'maxent.jar')))

user.MAXENT <- list('_allData_allRun' = list(path_to_maxent.jar = maxent.dir,
                                             memory_allocated=2048, visible=F, quadratic=T, hinge=F,
                                             beta_categorical=-1, beta_lqp=-1))


user.val <- list(RF.binary.randomForest.randomForest = replicate_to_all_datasets(user.RF),
                 GBM.binary.gbm.gbm = replicate_to_all_datasets(user.GBM),
                 GLM.binary.stats.glm = replicate_to_all_datasets(user.GLM),
                 MAXENT.binary.MAXENT.MAXENT = replicate_to_all_datasets(user.MAXENT),
                 GAM.binary.mgcv.bam = replicate_to_all_datasets(user.GAM.mgcv_fast))

lc_BiomodOptionsSet <- bm_ModelingOptions(data.type='binary',
                                       models=c('RF','GBM','GLM','GAM','MAXENT'),
                                       strategy='user.defined',
                                       user.val = user.val,
                                       bm.format = lc_BiomodData)

# Define models options and training models
# Run models
lc_BiomodModelOut <- BIOMOD_Modeling(
  bm.format = lc_BiomodData,
  modeling.id = "AllModels",
  models = c('RF', 'GBM', 'GLM', 'GAM', 'MAXENT'),
  OPT.user = lc_BiomodOptionsSet,
  CV.strategy = 'random',
  CV.nb.rep = 2, # number of cross validation repetitions
  CV.perc = 0.7, # % of data set aside for cross validation
  OPT.strategy = "user.defined", 
  metric.eval = c('TSS', 'ROC'), # Evaluation metrics to be used. Here we are using 'True Skill Statistic' and 'Relative Operating Characteristic'
  var.import = 2, # number of permutations done to each variable to estimate variable importance
  seed.val = 42,# seed value for random number generation.
  do.progress=T # includes a progress bar in the console
)

mods <- get_built_models(lc_BiomodModelOut)
mods
mods.use <- mods

# Project models
lc_BiomodModelProj <- BIOMOD_Projection(bm.mod = lc_BiomodModelOut, 
                                     modeling.output = lc_BiomodModelOut, 
                                     new.env = lc_envVars, 
                                     proj.name = "alldat", 
                                     binary.meth = "ROC", 
                                     output.format = ".img", 
                                     do.stack = FALSE,
                                     models.chosen = mods.use, 
                                     overwrite = TRUE)
plot(lc_BiomodModelProj)

# get all model evaluations
lc_BiomodModelEval <- get_evaluations(lc_BiomodModelOut, metric.eval=c("AUCroc","TSS"))

# model evaluation: by models 
bm_PlotEvalMean(lc_BiomodModelOut)

# print the ROC scores
ROC.data <- subset(lc_BiomodModelEval, metric.eval == "AUCroc")
ROC.average <- aggregate(ROC.data$validation, by = list(PA = ROC.data$PA, run = ROC.data$run), FUN = mean, na.rm = TRUE)
colnames(ROC.average) <- c("PA", "run", "Average_ROC")
print(ROC.average)

# print the TSS scores 
TSS.data <- subset(lc_BiomodModelEval, metric.eval == "TSS")
TSS.average <- aggregate(TSS.data$validation, by = list(PA = TSS.data$PA, run = TSS.data$run), FUN = mean, na.rm = TRUE)
colnames(TSS.average) <- c("PA", "run", "Average_TSS")
print(TSS.average)

get_built_models(lc_BiomodModelOut)


#create Variable Importance Plots and response plots for individual models

# Outputs folder 
out_dir <- "/Users/hamn0008/Documents/Local_R/DeerSDM_local_regional/LimestoneCoast"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# Inputs 
mod_out <- lc_BiomodModelOut   # BIOMOD_Modeling() result from all individual models
resp_name <- "deer"

### Part 1: calculate unweighted mean variable importance across all model runs #####
# 1A) Tidy VI from your build (already a data.frame)
# Columns: full.name, PA, run, algo, expl.var, rand, var.imp
vi_df <- get_variables_importance(mod_out)

# 1B) Average multiple permutation replicates (rand) per model-variable
vi_by_model <- vi_df %>%
  group_by(full.name, PA, run, algo, expl.var) %>%
  summarise(VI = mean(var.imp, na.rm = TRUE), .groups = "drop")

# 1C) Unweighted summary across all models (PA × run × algo)
vi_summary_unw <- vi_by_model %>%
  group_by(expl.var) %>%
  summarise(
    n_models   = n_distinct(full.name),
    mean_VI    = mean(VI, na.rm = TRUE),
    sd_VI      = sd(VI, na.rm = TRUE),
    .groups    = "drop"
  ) %>%
  arrange(desc(mean_VI))

# Save & print
vi_table_unw <- vi_summary_unw %>%
  transmute(Variable = expl.var,
            `Mean VI` = round(mean_VI, 4),
            `SD`      = round(sd_VI, 4),
            `#Models` = n_models)

write.csv(vi_table_unw, file.path(out_dir, paste0(resp_name, "_VI_unweighted_table.csv")), row.names = FALSE)
print(vi_table_unw, n = Inf)

vi_plot_df <- vi_summary_unw %>%
  mutate(Variable = factor(expl.var, levels = vi_summary_unw$expl.var))

p <- ggplot(vi_plot_df, aes(x = Variable, y = mean_VI)) +
  geom_col(fill = "#2E86C1") +
  geom_errorbar(aes(ymin = mean_VI - sd_VI, ymax = mean_VI + sd_VI),
                width = 0.35, alpha = 0.6) +
  coord_flip() +
  labs(
    title = paste0(resp_name, " — Variable importance (mean ± SD across models)"),
    x = "Variable",
    y = "Importance"
  ) +
  theme_minimal(base_size = 12)

ggsave(file.path(out_dir, paste0(resp_name, "_VI_unweighted_bar.png")), p, width = 8, height = 6, dpi = 300)
ggsave(file.path(out_dir, paste0(resp_name, "_VI_unweighted_bar.pdf")), p, width = 8, height = 6)
p


K <- min(6, nrow(vi_summary_unw))
top_vars <- vi_summary_unw$expl.var[seq_len(K)]   # character vector of variable names

top_vars

#ensemble model
lc_BiomodEM <- BIOMOD_EnsembleModeling(
  bm.mod               = lc_BiomodModelOut,
  models.chosen        = mods.use,
  em.by                = 'all',
  em.algo              = c('EMmean', 'EMcv', 'EMci', 'EMmedian', 'EMca', 'EMwmean'),
  metric.select        = c('AUCroc', 'TSS'),
  metric.select.thresh = c(0.7, 0.7),
  metric.eval          = c('ROC', 'TSS'),  # excludes KAPPA, forces TSS threshold for EMca
  EMci.alpha           = 0.05,
  EMwmean.decay        = 'proportional'
)
# print summary
lc_BiomodEM

# get evaluation scores
EM <- get_evaluations(lc_BiomodEM)
EM
EMmods <- get_built_models(lc_BiomodEM)
EMmods


# ensemble projection
lc_BiomodEnsembleProj <- BIOMOD_EnsembleForecasting(
  bm.em = lc_BiomodEM,
  bm.proj = lc_BiomodModelProj,
  do.stack = TRUE)


plot(lc_BiomodEnsembleProj)

myBiomodEnsembleProj <- get_predictions(lc_BiomodEnsembleProj) 

#compare relative performance of the EMs and select the best performing one for plotting prediction and response curves
# Start from the biomod2 evaluations data.frame
em_raw <- EM
select <- dplyr::select
# Keep predictive EMs and ROC/TSS only
em_df <- em_raw %>%
  filter(str_starts(algo, "EM")) %>%
  filter(!algo %in% c("EMcv", "EMci")) %>%
  mutate(metric = case_when(
    toupper(metric.eval) == "AUCROC" ~ "ROC",
    toupper(metric.eval) == "TSS"    ~ "TSS",
    TRUE ~ toupper(metric.eval)
  )) %>%
  filter(metric %in% c("ROC", "TSS")) %>%
  select(full.name, algo, metric, calibration, sensitivity, specificity, cutoff)

# Collapse duplicates per algo × metric (averages and median cutoff)
em_collapsed <- em_df %>%
  group_by(full.name, algo, metric) %>%
  summarize(
    calibration = mean(calibration, na.rm = TRUE),
    sensitivity = mean(sensitivity, na.rm = TRUE),
    specificity = mean(specificity, na.rm = TRUE),
    cutoff      = median(cutoff, na.rm = TRUE),
    .groups = "drop"
  )

# Wide form: one row per EM with columns for ROC & TSS stats
pref <- em_collapsed %>%
  pivot_wider(
    names_from  = metric,
    values_from = c(calibration, sensitivity, specificity, cutoff)
  ) %>%
  mutate(
    # Balanced performance score
    perf_balanced = (calibration_ROC + calibration_TSS) / 2,
    
    # Sensitivity-first: prioritize sensitivity at ROC operating point
    sens_primary  = sensitivity_ROC,
    tie_bal       = perf_balanced
  )

# Balanced: Select based on model performance (mean of ROC & TSS), then better specificity, then sensitivity
# 
rank_balanced <- pref %>%
  arrange(desc(perf_balanced), desc(specificity_ROC), desc(sensitivity_ROC)) %>%
  select(full.name, algo, perf_balanced,
         calibration_ROC, calibration_TSS,
         sensitivity_ROC, specificity_ROC,
         cutoff_ROC, cutoff_TSS)

# Sensitivity-first: prioritize sensitivity (ROC), tie-break with balanced perf
rank_sensitivity_first <- pref %>%
  arrange(desc(sens_primary), desc(tie_bal)) %>%
  select(full.name, algo, sens_primary, tie_bal,
         calibration_ROC, calibration_TSS,
         sensitivity_ROC, specificity_ROC,
         cutoff_ROC, cutoff_TSS)

# Inspect the results. Include tables in results to justify selection
rank_balanced
rank_sensitivity_first 


# Balanced: algorithm performance ranked by average of ROC and TSS (ROC + TSS)/2
# EM weighted mean by TSS
plot(myBiomodEnsembleProj$deer_EMwmeanByTSS_mergedData_mergedRun_mergedAlgo)
plot(lc_shp, add=T)

setwd('/Users/hamn0008/Documents/Local_R/DeerSDM_local_regional/LimestoneCoast/outputs') # use local storage to avoid cloud dramas
writeRaster(myBiomodEnsembleProj$deer_EMwmeanByTSS_mergedData_mergedRun_mergedAlgo,
            "EMwmean_by_TSS_balanced.tif", overwrite=T)


# sensitive: algorithm perfomance ranked by ROC sensitivity 
# EM committee average by ROC
plot(myBiomodEnsembleProj$deer_EMwmeanByTSS_mergedData_mergedRun_mergedAlgo)
plot(lc_shp, add=T)


setwd('/Users/hamn0008/Documents/Local_R/DeerSDM_local_regional/LimestoneCoast/outputs') # local option to avoid cloud dramas
writeRaster(myBiomodEnsembleProj$deer_EMwmeanByAUCroc_mergedData_mergedRun_mergedAlgo,
            "EM_wmean_By_ROC_sensitive.tif", overwrite=T)

# response plot GGPlot

library(ggplot2)

rc_plot <- bm_PlotResponseCurves(
  bm.out = lc_BiomodEM,
  models.chosen = c(
    "deer_EMmeanByROC_mergedData_mergedRun_mergedAlgo",
    "deer_EMmeanByTSS_mergedData_mergedRun_mergedAlgo",
    "deer_EMwmeanByROC_mergedData_mergedRun_mergedAlgo",
    "deer_EMwmeanByTSS_mergedData_mergedRun_mergedAlgo",
    "deer_EMmedianByROC_mergedData_mergedRun_mergedAlgo",
    "deer_EMmedianByTSS_mergedData_mergedRun_mergedAlgo"
  ),
  fixed.var = "mean",
  do.plot   = FALSE  # suppress auto-plot, capture data instead
)

library(dplyr)

rc_plot$tab <- rc_plot$tab %>%
  mutate(pred.name = case_when(
    grepl("EMmeanByROC",    pred.name) ~ "EMmean (ROC)",
    grepl("EMmeanByTSS",    pred.name) ~ "EMmean (TSS)",
    grepl("EMwmeanByROC",   pred.name) ~ "EMwmean (ROC)",
    grepl("EMwmeanByTSS",   pred.name) ~ "EMwmean (TSS)",
    grepl("EMmedianByROC",  pred.name) ~ "EMmedian (ROC)",
    grepl("EMmedianByTSS",  pred.name) ~ "EMmedian (TSS)",
    TRUE ~ pred.name
  ))

# rc_plot$tab contains the underlying data
ggplot(rc_plot$tab, aes(x = expl.val, y = pred.val, colour = pred.name)) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~ expl.name, scales = "free_x") +
  labs(
    x      = "Variable value",
    y      = "Habitat suitability",
    colour = "Ensemble model",
    title  = "Ensemble model response curves"
  ) +
  theme_bw()

# response curves for the best performing EMs
# Response curves for EMcaByTSS
rc_ca <- bm_PlotResponseCurves(
  bm.out        = lc_BiomodEM,
  models.chosen = "deer_EMwmenaByTSS_mergedData_mergedRun_mergedAlgo",
  fixed.var     = "mean",
  do.plot       = TRUE
)

# export as png
ggsave(
  filename = "/Users/hamn0008/Documents/Local_R/DeerSDM_local_regional/LimestoneCoast/outputs/deer/rc_ca.png",
  plot     = rc_ca$plot,
  width    = 10,
  height   = 8,
  dpi      = 300,
  units    = "in"
)

# Response curves for EMwmeanByAUCroc
rc_wm <- bm_PlotResponseCurves(
  bm.out        = lc_BiomodEM,
  models.chosen = "deer_EMwmeanByTSS_mergedData_mergedRun_mergedAlgo",
  fixed.var     = "mean",
  do.plot       = TRUE
)

# export as png
ggsave(
  filename = "/Users/hamn0008/Documents/Local_R/DeerSDM_local_regional/LimestoneCoast/outputs/deer/rc_wm.png",
  plot     = rc_wm$plot,
  width    = 10,
  height   = 8,
  dpi      = 300,
  units    = "in"
)


# RCs with variable distributions and 95th percentiles

library(patchwork)

rc <- bm_PlotResponseCurves(
  bm.out = lc_BiomodEM,
  models.chosen = c(
    "deer_EMmeanByAUCroc_mergedData_mergedRun_mergedAlgo",
    "deer_EMmeanByTSS_mergedData_mergedRun_mergedAlgo",
    "deer_EMwmeanByAUCroc_mergedData_mergedRun_mergedAlgo",
    "deer_EMwmeanByTSS_mergedData_mergedRun_mergedAlgo",
    "deer_EMmedianByAUCroc_mergedData_mergedRun_mergedAlgo",
    "deer_EMmedianByTSS_mergedData_mergedRun_mergedAlgo"
  ),
  fixed.var = "mean",
  do.plot   = FALSE
)

env_df <- as.data.frame(lc_envVars, na.rm = TRUE) %>%
  pivot_longer(everything(), names_to = "expl.name", values_to = "value")

p95 <- as.data.frame(lc_envVars, na.rm = TRUE) %>%
  summarise(across(everything(), ~ quantile(.x, 0.95))) %>%
  pivot_longer(everything(), names_to = "expl.name", values_to = "p95")

rc_data <- rc$tab %>%
  mutate(
    expl.name = as.character(expl.name),
    model = case_when(
      grepl("EMmeanByAUCroc",   pred.name) ~ "EMmean (AUCroc)",
      grepl("EMmeanByTSS",      pred.name) ~ "EMmean (TSS)",
      grepl("EMwmeanByAUCroc",  pred.name) ~ "EMwmean (AUCroc)",
      grepl("EMwmeanByTSS",     pred.name) ~ "EMwmean (TSS)",
      grepl("EMmedianByAUCroc", pred.name) ~ "EMmedian (AUCroc)",
      grepl("EMmedianByTSS",    pred.name) ~ "EMmedian (TSS)"
    )
  )

# Get list of unique variables
vars <- unique(rc_data$expl.name)

# Function to create paired plots for each variable
plot_var <- function(var) {
  
  # Top plot: histogram
  p1 <- ggplot(env_df %>% filter(expl.name == var),
               aes(x = value, y = after_stat(density))) +
    geom_histogram(bins = 50, fill = "grey80", colour = "white") +
    geom_vline(data = p95 %>% filter(expl.name == var),
               aes(xintercept = p95),
               linetype = "dashed", colour = "orange", linewidth = 0.6) +
    labs(x = NULL, y = "Density", title = var) +
    theme_bw() +
    theme(axis.text.x = element_blank(),
          axis.ticks.x = element_blank())
  
  # Bottom plot: response curves
  p2 <- ggplot(rc_data %>% filter(expl.name == var),
               aes(x = expl.val, y = pred.val, colour = model, linetype = model)) +
    geom_line(linewidth = 0.8) +
    geom_vline(data = p95 %>% filter(expl.name == var),
               aes(xintercept = p95),
               linetype = "dashed", colour = "orange", linewidth = 0.6) +
    scale_colour_manual(values = c(
      "EMmean (AUCroc)"   = "#E41A1C",
      "EMmean (TSS)"      = "#E41A1C",
      "EMwmean (AUCroc)"  = "#377EB8",
      "EMwmean (TSS)"     = "#377EB8",
      "EMmedian (AUCroc)" = "#4DAF4A",
      "EMmedian (TSS)"    = "#4DAF4A"
    )) +
    scale_linetype_manual(values = c(
      "EMmean (AUCroc)"   = "solid",
      "EMmean (TSS)"      = "dashed",
      "EMwmean (AUCroc)"  = "solid",
      "EMwmean (TSS)"     = "dashed",
      "EMmedian (AUCroc)" = "solid",
      "EMmedian (TSS)"    = "dashed"
    )) +
    labs(x = var, y = "Suitability (0–1)",
         colour = "Ensemble model", linetype = "Ensemble model") +
    theme_bw() +
    theme(legend.position = "none")
  
  p1 / p2 + plot_layout(heights = c(1, 2))
}

# Generate all variable plots
all_plots <- lapply(vars, plot_var)

# Extract shared legend from one plot
legend_plot <- ggplot(rc_data %>% filter(expl.name == vars[1]),
                      aes(x = expl.val, y = pred.val, 
                          colour = model, linetype = model)) +
  geom_line() +
  scale_colour_manual(values = c(
    "EMmean (AUCroc)"   = "#E41A1C",
    "EMmean (TSS)"   = "#E41A1C",
    "EMwmean (AUCroc)"  = "#377EB8",
    "EMwmean (TSS)"  = "#377EB8",
    "EMmedian (AUCroc)" = "#4DAF4A",
    "EMmedian (TSS)" = "#4DAF4A"
  )) +
  scale_linetype_manual(values = c(
    "EMmean (AUCroc)"   = "solid",
    "EMmean (TSS)"   = "dashed",
    "EMwmean (AUCroc)"  = "solid",
    "EMwmean (TSS)"  = "dashed",
    "EMmedian (AUCroc)" = "solid",
    "EMmedian (TSS)" = "dashed"
  )) +
  theme_bw() +
  theme(legend.position = "bottom")

shared_legend <- cowplot::get_legend(legend_plot)

# Combine all variable plots into grid + shared legend
wrap_plots(all_plots) / 
  wrap_elements(shared_legend) + 
  plot_layout(heights = c(20, 1)) +
  plot_annotation(title = "Response curves with predictor distributions: Limestone Coast")
