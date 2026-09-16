## deer cull/obs SDM
## Peter Hamnett and Corey Bradshaw
## February 2026

## remove everything

rm(list = ls())
gc()

if (!requireNamespace("mgcv", quietly = TRUE)) install.packages("mgcv")

# libraries
install.packages(c("gam", "xgboost","mda"))
install.packages("sf", type = "binary")
install.packages("terra", type = "binary")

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
getwd()

## Import deer presence records
setwd('/Users/hamn0008/Documents/Local_R/DeerSDM_local')
datOrig <- read.csv("AllDeerPresence.csv", sep=",", header=T) # this is the most recent consolidated list of deer presence records to Feb 2026
head(datOrig)
dim(datOrig)
str(datOrig)

## missing geography
# check for rows with na lat or lon values and remove them. Only 1 row was missing lat and/or lon
which(is.na(datOrig$lon) == T)
which(is.na(datOrig$lat) == T)
dat <- datOrig[-which(is.na(datOrig$lat) == T),]

# set project CRS
crsUse <- "EPSG:4326"
# define bounding box for South Australia (latitude and longitude in decimal degrees)
SAbbox <- c(-38.0646629333496094, 128.9898529052734375, -25.9984207153320313, 141.0009613037109375) # minlat, minlon, maxlat, maxlon

# load South Australia shapefile and extract spatial extent for cropping rasters
SAshp <- vect("SDM_250m/sa.shp")
SAshp <- project(SAshp, crsUse) # reproject to project CRS
SAext <- ext(SAshp) #ext() returns the spatial extent of a spatial object (xmin, xmax, ymin, ymax)


## create a table with just lon and lat for each record
occur <- dat[,c(1, 2, 3)]
colnames(occur)[1] <- "ID"
head(occur)

# crop any erroneous points outside of the SAshp boundary. Convert "occur" to spatial vector then back to dataframe

pts <- vect(occur, geom = c("lon","lat"), crs = "EPSG:4326", keepgeom = TRUE)
pts_bbox <- crop(pts, SAshp)
occur <- values(pts_bbox)


# geographic extent of deer records
## define objects (values) for the lat/lon min/max extent of deer occurrences. Note these are given as integers (numeric class)
max.lat <- ceiling(max(occur$lat, na.rm=T))
min.lat <- floor(min(occur$lat, na.rm=T))
max.lon <- ceiling(max(occur$lon, na.rm=T))
min.lon <- floor(min(occur$lon, na.rm=T))

# store boundaries in a single extent object
geogr.extent <- ext(x = c(min.lon, max.lon, min.lat, max.lat))
  

# landcover variables

    # simpson diversity index within 1250m radius moving window
    lc_sidi <- rast('SDM_250m/SA_lc_sidi_257.tif')
    lc_sidi <- project(lc_sidi, crsUse)
    lc_sidi <- crop(lc_sidi, y=SAext)
    
    # woodland edge density within 1250m radius moving window
    wood_ed <- rast('SDM_250m/SA_lc_ed_257.tif')
    wood_ed <- project(wood_ed, crsUse)
    wood_ed <- crop(wood_ed, y=SAext)
    
    p_wood <- rast('SDM_250m/SA_lc_pwood_257.tif')
    p_wood <- project(p_wood, crsUse)
    p_wood <- crop(p_wood, y = SAext)
    
    # distance to woodland
    d2wood <- rast('SDM_250m/SA_d2wood_257.tif')
    d2wood <- project(d2wood, crsUse)
    d2wood <- crop(d2wood, y=SAext)
    
  
# soil properties

  # total fraction Nitrogen 0-15cm soil depth
  N0_15cm <- rast('SDM_250m/SA_soil_covs_aea_total_nitrogen_0_15cm_pct_weight.tif')
  N0_15cm <- project(N0_15cm, crsUse)
  N0_15cm <- crop(N0_15cm, y=SAext)

  # total fraction Phosphorus 0-15cm soil depth
  P0_15cm <- rast('SDM_250m/SA_soil_covs_aea_total_phosphorus_0_15cm_pct_weight.tif')
  P0_15cm <- project(P0_15cm, crsUse)
  P0_15cm <- crop(P0_15cm, y=SAext)
  
  # fraction of bare soil in 250m cell
  baresoil <- rast('SDM_250m/SA_soil_covs_aea_baresoil_FC_mean.tif')
  baresoil <- project(baresoil, crsUse)
  baresoil <- crop(baresoil, y=SAext)
  
# elevation and terrain ruggedness index
  #TRI
  SATRI <- rast('SDM_250m/SAruggedness.tif')
  SATRI <- project(SATRI, lc_sidi, method='bilinear')
  SATRI <- crop(SATRI, y=SAext)
  
# soil miosture index
  
  Prescott <- rast('SDM_250m/SA_Prescott.tif')
  Prescott <- project(Prescott, lc_sidi, method='bilinear')
  Prescott <- crop(Prescott, y=SAext)
  
  # distance to current deer farms
  d2dfarm <- rast("SDM_250m/new_d2df.tif")
  d2dfarm.rprj <- project(d2dfarm, lc_sidi, method='bilinear')
  d2dfarm.rsmp <- crop(d2dfarm.rprj, SAshp)
  
      # reproject to EPSG:
      
      plot(d2dfarm.rsmp)
      crs(d2dfarm.rsmp)
      res(d2dfarm.rsmp)
  
# climatic variables
  maxtemp <- rast('/Users/hamn0008/Documents/Local_R/GIS_raw/Clim_maxann.tif')
  mintemp <- rast('/Users/hamn0008/Documents/Local_R/GIS_raw/Clim_minann.tif')
  prcp <- rast('/Users/hamn0008/Documents/Local_R/GIS_raw/Clim_rainan.tif')
  prcpCV <- rast('/Users/hamn0008/Documents/Local_R/GIS_raw/Clim_prcpCV.tif')
  
  
  bioclim<- c(maxtemp, mintemp, prcp, prcpCV)
  bioclim <- resample(bioclim, lc_sidi, method = "bilinear")
  
  # crop to SA extent
  bioclim.crp <- crop(bioclim, SAshp) 
  set.names(bioclim.crp, c("maxtemp", "mintemp", "prcp", "prcpCV"))
  plot(bioclim.crp)
  
  res(bioclim.crp)
  res(lc_sidi)
  

  #elevation: create a raster layer using AusElevation.tif, and crop to SA geographic extent
  dem_path <- file.path('/Users/hamn0008/Documents/Local_R/GIS_raw/3secSRTM_DEM/DEM_ESRI_GRID_16bit_Integer/dem3s_int')
  elev <- rast(dem_path)
  plot(elev)
  elev <- resample(elev, lc_sidi, method = "bilinear")
  elev <- crop(elev, SAshp)
  
  
  # # reproject to project CRS
  # elev <- project(elev, crsUse)
  # # crop to SA extent
  # elev.crp <- crop(elev, y=SAshp)
  # # resample to standardise res
  # elev.rsmp <- resample(elev.crp, bioclim.crp)
  # plot(elev.rsmp)
  
  ext(bioclim.crp$maxtemp)
  ext(bioclim.crp$mintemp)
  ext(bioclim.crp$prcp)
  ext(bioclim.crp$prcpCV)
  ext(elev)
  ext(SATRI)
  ext(Prescott)
  ext(d2dfarm.rsmp)
  ext(wood_ed)
  ext(d2wood)
  ext(p_wood)
  ext(N0_15cm)
  ext(P0_15cm)
  ext(baresoil)

  

# envVars <- c(bioclim.crp$maxtemp, bioclim.crp$mintemp, bioclim.crp$prcpCV, SATRI, Prescott, d2dfarm.rsmp, lc_sidi, wood_ed, d2wood, p_wood, N0_15cm, P0_15cm, baresoil)
envVars <- c(bioclim.crp$maxtemp, bioclim.crp$mintemp, bioclim.crp$prcp,bioclim.crp$prcpCV, 
             elev, SATRI, Prescott, d2dfarm.rsmp, wood_ed, d2wood, p_wood, N0_15cm, P0_15cm, baresoil)

names(envVars)
#set.names(envVars, c("isotherm", "maxtemp", "mintemp", "prcp", "prcpCV", "elev", "d2sr", "d2dfarm", "d2w", "NV"))
set.names(envVars, c("maxtemp", "mintemp", "prcp", "prcpCV", "elev", "TRI", "PrescottIndex", 
                      "d2dfarm", "wood_ed", "d2wood", "p_wood", "N", "P", "baresoil"))
#set.names(envVars, c("isotherm", "maxtemp", "mintemp", "prcp", "prcpCV", "elev", "d2sr", "d2Alldfarm", "d2w"))
#set.names(envVars, c("isotherm", "maxtemp", "mintemp", "prcp", "prcpCV", "elev", "d2sr", "dwsDF", "d2w"))
#set.names(envVars, c("isotherm", "maxtemp", "mintemp", "prcp", "prcpCV", "elev", "PA"))
#set.names(envVars, c("isotherm", "maxtemp", "mintemp", "prcp", "prcpCV", "elev", "PA", "LC"))



envVars <- mask(envVars, SAshp)
envVars
plot(envVars)
writeRaster(envVars,'SDM_250m/envVars.tif', overwrite = TRUE )

# variance inflation factor: check for multicollinearity
vif(envVars)
# Variables       VIF
# 1        maxtemp 17.766511
# 2        mintemp  8.402883
# 3           prcp 21.959270
# 4         prcpCV  2.344223
# 5           elev  3.353815
# 6            TRI  1.580077
# 7  PrescottIndex 18.245983
# 8        d2dfarm  6.099499
# 9        wood_ed  1.790480
# 10        d2wood  1.355079
# 11        p_wood  1.955457
# 12             N  2.524682
# 13             P  1.645884
# 14      baresoil  1.930482

# perform stepwise elimination of collinear variables until all remaining variables have a VIF < 5
vifstep(envVars, th = 5)

# 3 variables from the 14 input variables have collinearity problem: 

# prcp maxtemp mintemp 
# 
# After excluding the collinear variables, the linear correlation coefficients ranges between: 
#   min correlation ( TRI ~ prcpCV ):  0.005198803 
# max correlation ( N ~ PrescottIndex ):  0.5957869 
# 
# ---------- VIFs of the remained variables -------- 
#   Variables      VIF
# 1         prcpCV 1.827795
# 2           elev 2.330192
# 3            TRI 1.392723
# 4  PrescottIndex 3.159294
# 5        d2dfarm 3.603245
# 6        wood_ed 1.672271
# 7         d2wood 1.341401
# 8         p_wood 1.796896
# 9              N 2.380444
# 10             P 1.494162
# 11      baresoil 1.873851

######################################

envVars <- dplyr::select(envVars, prcpCV, elev, TRI, PrescottIndex, d2dfarm, wood_ed, d2wood, p_wood, N, P, baresoil)
                                          

# Double-check
names(envVars)

summary (envVars)

as.data.frame(envVars, na.rm = TRUE) %>%
  pivot_longer(everything(), names_to = "variable", values_to = "value") %>%
  ggplot(aes(x = value)) +
  geom_histogram(bins = 50, fill = "steelblue", colour = "white") +
  facet_wrap(~ variable, scales = "free") +
  theme_bw() +
  labs(title = "Distribution of environmental predictors: South Australia",
       x = "Value", y = "Count")

# presences/absences
locs <- data.frame(as.numeric(occur$lon),as.numeric(occur$lat))## create a dataframe of lat/lon data for occurences
colnames(locs) <- c("lon","lat")
plot(SAshp) # plot the SAshp outline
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
abs.crp <- crop(vect(absall), SAshp) # use the SA outline to crop the PAs to only include the ones over land

# plot the randomly generated absence data onto the SA outline
plot(SAshp)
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

locs <- data.frame(as.numeric(occur$lon),as.numeric(occur$lat))
colnames(locs) <- c("lon","lat")
plot(locs$lon, locs$lat, col = 'red', pch=4, cex=0.5)
plot(SAshp, add=T)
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

deerXY <- rbind(occur[,c(2,3)], PSabs)
head(PSabs)
deerResp <- as.numeric(c(rep(1, dim(occur)[1]), rep(0, dim(PSabs)[1])))

deerPresOnly <- as.numeric(pres.dat$pres)
deerPresOnlyXY <- pres.dat[, c('lon', 'lat')]

# studied species
RespName <- 'deer'
# set directory for all model outputs
# setwd('/Users/hamn0008/Library/CloudStorage/OneDrive-Flinders/Documents/PhD/R project/Deer SDM/Outputs/SA Deer SDM') 
setwd('/Users/hamn0008/Documents/Local_R/DeerSDM_local/outputs')

######
# format BIOMOD data
BiomodData <- BIOMOD_FormatingData(
  resp.var = deerPresOnly,##response variable i.e., deer presence, based on the explanatory variables provided in "envVars"
  expl.var = envVars,# "envVars is a SpatialRaster and biomod2 is able to extract the xy coordinates from resp.xy (the next row).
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
summary(BiomodData)
plot(BiomodData)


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

# maxent.path <- "/Users/hamn0008/OneDrive - Flinders/Documents/PhD/R project/Data/maxent"
maxent.dir <- "/Users/hamn0008/Documents/Local_R/DeerSDM_local/outputs/maxent" 
stopifnot(file.exists(file.path(maxent.dir, 'maxent.jar')))

user.MAXENT <- list('_allData_allRun' = list(path_to_maxent.jar = maxent.dir,
                                             memory_allocated=2048, visible=F, quadratic=T, hinge=F,
                                             beta_categorical=-1, beta_lqp=-1))


user.val <- list(RF.binary.randomForest.randomForest = replicate_to_all_datasets(user.RF),
                 GBM.binary.gbm.gbm = replicate_to_all_datasets(user.GBM),
                 GLM.binary.stats.glm = replicate_to_all_datasets(user.GLM),
                 MAXENT.binary.MAXENT.MAXENT = replicate_to_all_datasets(user.MAXENT),
                 GAM.binary.mgcv.gam = replicate_to_all_datasets(user.GAM.mgcv_fast))

# user.val[['RF.binary.randomForest.randomForest']] <- replicate_to_all_datasets(user.GBM)

BiomodOptionsSet <- bm_ModelingOptions(data.type='binary',
                                       models=c('RF','GBM','GLM','GAM','MAXENT'),
                                       strategy='user.defined',
                                       user.val = user.val,
                                       bm.format = BiomodData)

# Define models options and training models
# Run models
BiomodModelOut <- BIOMOD_Modeling(
  bm.format = BiomodData,
  modeling.id = "AllModels",
  models = c('RF', 'GBM', 'GLM', 'GAM', 'MAXENT'),
  OPT.user = BiomodOptionsSet,
  CV.strategy = 'random',
  CV.nb.rep = 2, # number of cross validation repetitions
  CV.perc = 0.7, # % of data set aside for cross validation
  OPT.strategy = "user.defined", 
  metric.eval = c('TSS', 'ROC'), # Evaluation metrics to be used. Here we are using 'True Skill Statistic' and 'Relative Operating Characteristic'
  var.import = 2, # number of permutations done to each variable to estimate variable importance
  seed.val = 42,# seed value for random number generation.
  do.progress=T # includes a progress bar in the console
)

mods <- get_built_models(BiomodModelOut)
mods
mods.use <- mods

# Project models
BiomodModelProj <- BIOMOD_Projection(bm.mod = BiomodModelOut, 
                                     modeling.output = BiomodModelOut, 
                                     new.env = envVars, 
                                     proj.name = "alldat", 
                                     binary.meth = "ROC", 
                                     output.format = ".img", 
                                     do.stack = FALSE,
                                     models.chosen = mods.use)
# plot(BiomodModelProj)

# get all model evaluations
BiomodModelEval <- get_evaluations(BiomodModelOut, metric.eval=c("ROC","TSS"))

# model evaluation: by models 
bm_PlotEvalMean(BiomodModelOut)

# print the ROC scores
ROC.data <- subset(BiomodModelEval, metric.eval == "ROC")
ROC.average <- aggregate(ROC.data$validation, by = list(PA = ROC.data$PA, run = ROC.data$run), FUN = mean, na.rm = TRUE)
colnames(ROC.average) <- c("PA", "run", "Average_ROC")
print(ROC.average)

# print the TSS scores 
TSS.data <- subset(BiomodModelEval, metric.eval == "TSS")
TSS.average <- aggregate(TSS.data$validation, by = list(PA = TSS.data$PA, run = TSS.data$run), FUN = mean, na.rm = TRUE)
colnames(TSS.average) <- c("PA", "run", "Average_TSS")
print(TSS.average)
get_built_models(BiomodModelOut)


#create Variable Importance Plots and response plots for individual models

# Packages
library(biomod2)
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(stringr)

# Outputs folder 
out_dir <- "/Users/hamn0008/Documents/Local_R/DeerSDM_local/biomod_reports"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# Inputs 
mod_out <- BiomodModelOut   # BIOMOD_Modeling() result from all individual models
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




# ensemble modelling# 
BiomodEM <- BIOMOD_EnsembleModeling(
  bm.mod               = BiomodModelOut,
  models.chosen        = mods.use,
  em.by                = 'all',
  em.algo              = c('EMmean', 'EMcv', 'EMci', 'EMmedian', 'EMca', 'EMwmean'),
  metric.select        = c('ROC', 'TSS'),
  metric.select.thresh = c(0.7, 0.7),
  metric.eval          = c('ROC', 'TSS'),  # excludes KAPPA, forces TSS threshold for EMca
  EMci.alpha           = 0.05,
  EMwmean.decay        = 'proportional'
)

# print summary
BiomodEM

# get evaluation scores
EM <- get_evaluations(BiomodEM)
EM
EMmods <- get_built_models(BiomodEM)
EMmods

# project EM models
BiomodEnsembleProj <- BIOMOD_EnsembleForecasting(
  bm.em         = BiomodEM,
  bm.proj       = BiomodModelProj,
  do.stack      = TRUE
)

# Check values look sensible across all ensemble models
myBiomodEnsembleProj <- get_predictions(BiomodEnsembleProj)
summary(values(myBiomodEnsembleProj))


plot(BiomodEnsembleProj)

myBiomodEnsembleProj <- get_predictions(BiomodEnsembleProj) 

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
rank_balanced # ...EMwmeanByTSS...
rank_sensitivity_first # ...EMmedianByROC...


# Balanced: algorithm performance ranked by average of ROC and TSS (ROC + TSS)/2
# EM committee average by TSS
plot(myBiomodEnsembleProj$deer_EMwmeanByTSS_mergedData_mergedRun_mergedAlgo)
plot(SAshp, add=T)

setwd('/Users/hamn0008/Documents/Local_R/DeerSDM_local/outputs') # local option to avoid cloud dramas
writeRaster(myBiomodEnsembleProj$deer_EMwmeanByTSS_mergedData_mergedRun_mergedAlgo,
            "EMwmean_By_TSS_balanced.tif", overwrite=T)

# Extract the raster layer
hs_raster <- myBiomodEnsembleProj[["deer_EMwmeanByTSS_mergedData_mergedRun_mergedAlgo"]]

# Make sure SAshp is in the same CRS as the raster
SAshp_proj <- project(SAshp, crs(hs_raster))

# Mask to SA boundary (sets ocean/outside cells to NA)
hs_masked <- mask(hs_raster, SAshp_proj)

# Check it looks right
plot(hs_masked)

writeRaster(hs_masked, "EMwmean_By_TSS_balanced_SAmask.tif", overwrite = TRUE)

# sensitive: algorithm perfomance ranked by ROC sensitivity 
# EM committee average by ROC
plot(myBiomodEnsembleProj$deer_EMwmeanByROC_mergedData_mergedRun_mergedAlgo)
plot(SAshp, add=T)


setwd('/Users/hamn0008/Documents/Local_R/DeerSDM_local/outputs') # local option to avoid cloud dramas
writeRaster(myBiomodEnsembleProj$deer_EMwmeanByROC_mergedData_mergedRun_mergedAlgo,
            "EMwmean_By_ROC_sensitive.tif", overwrite=T)

# Extract the raster layer
hs_raster <- myBiomodEnsembleProj[["deer_EMwmeanByROC_mergedData_mergedRun_mergedAlgo"]]

# Make sure SAshp is in the same CRS as the raster
SAshp_proj <- project(SAshp, crs(hs_raster))

# Mask to SA boundary (sets ocean/outside cells to NA)
hs_masked <- mask(hs_raster, SAshp_proj)

# Check it looks right
plot(hs_masked)

writeRaster(hs_masked, "EMwmean_By_ROC_balanced_SAmask.tif", overwrite = TRUE)


# response plots
bm_PlotResponseCurves(
  bm.out    = BiomodEM,
  models.chosen = c(
    "deer_EMmeanByROC_mergedData_mergedRun_mergedAlgo",
    "deer_EMmeanByTSS_mergedData_mergedRun_mergedAlgo",
    "deer_EMwmeanByROC_mergedData_mergedRun_mergedAlgo",
    "deer_EMwmeanByTSS_mergedData_mergedRun_mergedAlgo",
    "deer_EMmedianByROC_mergedData_mergedRun_mergedAlgo",
    "deer_EMmedianByTSS_mergedData_mergedRun_mergedAlgo"
  ),
  fixed.var = "mean",
  do.plot   = TRUE
)

library(ggplot2)

rc_plot <- bm_PlotResponseCurves(
  bm.out = BiomodEM,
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

######. Extract and plot variable importance for my preferred EM models ##########
# note, VI permutations weren't requested when running BIOMOD_EnsembleModeling (above), so VI values are calculated post-hoc using Weighted means by TSS and ROC.

library(dplyr)
library(tidyr)
library(ggplot2)
library(scales)

# ---- Base-model evaluations to replicate ensemble inclusion thresholds ----
# Expected columns in recent biomod2: full.name, algo, metric.eval, calibration, ...
ev_base <- biomod2::get_evaluations(mod_out)
stopifnot(is.data.frame(ev_base))

ev_use <- ev_base %>%
  select(full.name, algo, metric.eval, calibration) %>%
  mutate(metric = toupper(metric.eval))

# ROC & TSS per base model (averaged across any duplicates)
ev_wide <- ev_use %>%
  filter(metric %in% c("ROC","TSS")) %>%
  group_by(full.name, algo, metric) %>%
  summarise(cal = mean(calibration, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = metric, values_from = cal, names_prefix = "cal_")

# Ensemble inclusion thresholds (same as in EnsembleModeling call)
roc_thr <- 0.7
tss_thr <- 0.7

included_models <- ev_wide %>%
  mutate(pass = (cal_ROC >= roc_thr) & (cal_TSS >= tss_thr)) %>%
  filter(pass) %>%
  pull(full.name) %>%
  unique()

message("Base models passing ROC & TSS thresholds: ", length(included_models))

# ---- Restrict base-model VI to included base models ----
# vi_by_model columns from your script: full.name, PA, run, algo, expl.var, VI
vi_inc <- vi_by_model %>%
  filter(full.name %in% included_models) %>%
  rename(model_full = full.name, variable = expl.var, importance = VI)

# ---------- Utilities ----------
# Weighted mean and (approximately unbiased) weighted SD
w_stats <- function(x, w) {
  w <- ifelse(is.na(w), 0, w)
  sw <- sum(w)
  if (sw <= 0 || all(!is.finite(x))) {
    return(list(mean = NA_real_, sd = NA_real_))
  }
  w <- w / sw
  mu <- sum(w * x, na.rm = TRUE)
  eff_n <- 1 / sum(w^2)                # effective sample size
  var_pop <- sum(w * (x - mu)^2, na.rm = TRUE)
  var_unb <- if (is.finite(eff_n) && eff_n > 1) var_pop * (eff_n / (eff_n - 1)) else NA_real_
  list(mean = mu, sd = sqrt(var_unb))
}

# ---- EMwmeanByTSS: TSS-weighted mean & weighted SD ----
# Build normalized TSS weights among included base models
w_emwmean_tss <- ev_wide %>%
  filter(full.name %in% included_models) %>%
  transmute(model_full = full.name,
            w_raw = ifelse(is.finite(cal_TSS), pmax(cal_TSS, 0), 0)) %>%
  mutate(w = ifelse(sum(w_raw, na.rm = TRUE) > 0, w_raw / sum(w_raw, na.rm = TRUE), 0)) %>%
  select(model_full, w)

vi_emwmean_tss_stats <- vi_inc %>%
  left_join(w_emwmean_tss, by = "model_full") %>%
  group_by(variable) %>%
  summarise({
    s <- w_stats(x = importance, w = w)
    tibble(mean_importance = s$mean, sd_importance = s$sd)
  },
  .groups = "drop"
  ) %>%
  mutate(model = "EMwmeanByTSS")

# ---- EMmedianByROC: unweighted mean & SD across included base models ----
vi_emmed_roc_stats <- vi_inc %>%
  group_by(variable) %>%
  summarise(
    mean_importance = mean(importance, na.rm = TRUE),
    sd_importance   = sd(importance,   na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(model = "EMmedianByROC")

# ---- Combine & compute relative VI (sum to 1 within each ensemble) ----
vi_ens_stats <- bind_rows(vi_emwmean_tss_stats, vi_emmed_roc_stats) %>%
  group_by(model) %>%
  mutate(
    mean_rel     = mean_importance / sum(mean_importance, na.rm = TRUE),
    mean_rel_pct = 100 * mean_rel
  ) %>%
  ungroup()

# ---- Save CSV with mean, SD, and relative VI ----
vi_ens_stats_csv <- file.path(out_dir, paste0(resp_name, "_VI_ensembles_mean_sd_relative_EMwmeanByTSS_EMmedianByROC.csv"))
write.csv(vi_ens_stats, vi_ens_stats_csv, row.names = FALSE)
message("Ensemble VI (mean, SD, relative) saved: ", vi_ens_stats_csv)

# ---- Plots (optional) ----
# Order variables by average mean importance across ensembles
var_levels <- vi_ens_stats %>%
  group_by(variable) %>%
  summarise(m = mean(mean_importance, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(m)) %>%
  pull(variable)
vi_ens_stats$variable <- factor(vi_ens_stats$variable, levels = var_levels)

# Absolute mean ± SD
p_ens_abs <- ggplot(vi_ens_stats, aes(x = variable, y = mean_importance)) +
  geom_col(fill = "#2E86C1", width = 0.7) +
  geom_errorbar(aes(ymin = mean_importance - sd_importance,
                    ymax = mean_importance + sd_importance),
                width = 0.35, alpha = 0.7) +
  coord_flip() +
  facet_wrap(~ model, scales = "free_y") +
  labs(
    title = paste0(resp_name, " — Ensemble variable importance (mean ± SD)"),
    x = "Variable",
    y = "Importance (permutation-based)"
  ) +
  theme_minimal(base_size = 12)

ggsave(file.path(out_dir, paste0(resp_name, "_VI_ensembles_mean_sd_bar.png")),
       p_ens_abs, width = 10, height = 7, dpi = 300)
ggsave(file.path(out_dir, paste0(resp_name, "_VI_ensembles_mean_sd_bar.pdf")),
       p_ens_abs, width = 10, height = 7)

# Relative (sum to 1 per ensemble)
p_ens_rel <- ggplot(vi_ens_stats, aes(x = variable, y = mean_rel)) +
  geom_col(fill = "#17A589", width = 0.7) +
  coord_flip() +
  facet_wrap(~ model, scales = "free_y") +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(
    title = paste0(resp_name, " — Ensemble variable importance (relative)"),
    x = "Variable",
    y = "Relative importance"
  ) +
  theme_minimal(base_size = 12)

ggsave(file.path(out_dir, paste0(resp_name, "_VI_ensembles_relative_bar.png")),
       p_ens_rel, width = 10, height = 7, dpi = 300)
ggsave(file.path(out_dir, paste0(resp_name, "_VI_ensembles_relative_bar.pdf")),
       p_ens_rel, width = 10, height = 7)

# ---- Return key object (in case you knit/source) ----
vi_ens_stats



# ========= ENSEMBLE RESPONSE CURVES (one PDF per ensemble) =========
# Reuses: BiomodEM, mod_out <- BiomodModelOut, top_vars, out_dir

library(biomod2)
library(stringr)

# Output folder for ensemble response curves
out_resp <- file.path(out_dir, "response_curves_ensembles")
dir.create(out_resp, showWarnings = FALSE, recursive = TRUE)

# 1) Get full ensemble model names from BiomodEM
ens_all <- get_built_models(BiomodEM)

# 2) Robustly pick the full names for EMwmeanByTSS and EMcaByROC
pick_ens <- function(pattern, pool) {
  hit <- grep(pattern, pool, value = TRUE)
  if (length(hit) == 0) stop("No ensemble found matching pattern: ", pattern,
                             "\nAvailable:\n", paste(pool, collapse = "\n"))
  # If multiple, pick the first; adjust if you want ByROC vs ByTSS explicitly
  hit[1]
}

emw_tss_full <- pick_ens("_EMwmeanByTSS_", ens_all)
emca_roc_full <- pick_ens("_EMcaByROC_",   ens_all)

message("Selected ensembles:\n  ", emw_tss_full, "\n  ", emca_roc_full)

# 3) Ensure variables exist in the modeling data
vars_available <- get_formal_data(mod_out, "expl.var.names")
vars_use <- intersect(top_vars, vars_available)
if (length(vars_use) == 0) stop("None of top_vars found in expl.var.names.\n",
                                "top_vars: ", paste(top_vars, collapse=", "),
                                "\nexpl.var.names: ", paste(vars_available, collapse=", "))
if (length(vars_use) < length(top_vars)) {
  warning("Some top_vars are not in expl.var.names and will be skipped: ",
          paste(setdiff(top_vars, vars_use), collapse=", "))
}

# 4) Plot & save: one PDF per ensemble (faceted by variable)
# NOTE: In your biomod2 version, bm_PlotResponseCurves expects bm.out for both base & ensembles.
#       Pass BiomodEM as bm.out when plotting ensembles.
for (em_full in c(emw_tss_full, emca_roc_full)) {
  invisible(
    bm_PlotResponseCurves(
      bm.out           = BiomodEM,       # <-- pass the ENSEMBLE object here in this version
      models.chosen    = em_full,        # full ensemble name with species prefix
      show.variables   = vars_use,       # variables to plot
      fixed.var        = "mean",
      do.bivariate     = FALSE,
      do.plot          = TRUE,           # also show in Plots pane
      save             = TRUE,           # write to disk
      output.format    = ".pdf",
      out.dir.path     = out_resp
      # You can add main = "Title" here if you like
    )
  )
}

message("Ensemble response curve PDFs written to: ", out_resp)

# =========================================================
# RESPONSE CURVES
#   A) Per-algorithm family (included base models only) + family average overlay
#   B) Cross-algorithm "modelled average" overlay (allData_allRun_* models)
# Reuses: mod_out <- BiomodModelOut, BiomodEM, top_vars, out_dir
# =========================================================

# ---------- Output dir ----------
out_resp <- file.path(out_dir, "response_curves_families")
dir.create(out_resp, showWarnings = FALSE, recursive = TRUE)

# ---------- 1) Build inclusion set (ROC & TSS thresholds) ----------
# Base-model evaluations (data.frame in your setup)
ev_base <- biomod2::get_evaluations(mod_out)
stopifnot(is.data.frame(ev_base))

ev_use <- ev_base %>%
  select(full.name, algo, metric.eval, calibration) %>%
  mutate(metric = toupper(metric.eval))

# ROC & TSS per base model
ev_wide <- ev_use %>%
  filter(metric %in% c("ROC","TSS")) %>%
  group_by(full.name, algo, metric) %>%
  summarise(cal = mean(calibration, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = metric, values_from = cal, names_prefix = "cal_")

roc_thr <- 0.7; tss_thr <- 0.7

included_models <- ev_wide %>%
  mutate(pass = (cal_ROC >= roc_thr) & (cal_TSS >= tss_thr)) %>%
  filter(pass) %>%
  pull(full.name) %>%
  unique()

message("Included base models (passing ROC & TSS): ", length(included_models))

# ---------- 2) Algorithm-family lookup (only included models) ----------
algo_lookup <- ev_wide %>%
  filter(full.name %in% included_models) %>%
  arrange(algo, full.name) %>%
  group_by(algo) %>%
  summarise(models = list(full.name), .groups = "drop")

# (Optional) Also find the "modelled average" single models per algorithm
# These are typically named like: "<species>_allData_allRun_<ALGO>"
base_built <- get_built_models(mod_out)
avg_models_all <- base_built[grepl("_allData_allRun_", base_built)]
# Intersect with included_models if you want them to satisfy thresholds too:
avg_models_included <- intersect(avg_models_all, included_models)

if (length(avg_models_all) == 0) {
  warning("No 'allData_allRun' models found; per-algorithm average overlays will be skipped.")
}

# ---------- 3A) PER-FAMILY curves (one PDF per algorithm) ----------
# For each algorithm family:
#  - plot all included models in that family (multi-line)
#  - if a corresponding allData_allRun model exists, include it to serve as the family "average" line

for (i in seq_len(nrow(algo_lookup))) {
  fam <- algo_lookup$algo[i]
  fam_models <- intersect(algo_lookup$models[[i]], base_built)
  if (length(fam_models) == 0) next
  
  # Family "average" model if present (e.g., deer_allData_allRun_GBM)
  fam_avg <- avg_models_all[grepl(paste0("_allData_allRun_", fam, "$"), avg_models_all)]
  models_to_plot <- unique(c(fam_models, fam_avg))
  
  # Safe label
  fam_tag <- gsub("[^A-Za-z0-9_\\-]+", "_", fam)
  
  # Plot: one PDF per algorithm family
  invisible(
    bm_PlotResponseCurves(
      bm.out           = mod_out,
      models.chosen    = models_to_plot,
      show.variables   = top_vars,     # (uses training means for other vars)
      fixed.var        = "mean",
      do.bivariate     = FALSE,
      do.plot          = TRUE,
      save             = TRUE,
      output.format    = ".pdf",
      out.dir.path     = out_resp,
      main             = paste0("Response curves — ", fam, " (included models",
                                ifelse(length(fam_avg)>0, " + family average", ""),
                                ")")
    )
  )
  message("Saved family response curves: ", fam, " → ", out_resp)
}

# ---------- 3B) Cross‑algorithm "modelled average" overlay ----------
# Overlay only the per‑algorithm 'allData_allRun' models in one combined PDF:
avg_overlay <- avg_models_all
if (length(avg_overlay) >= 2) {
  invisible(
    bm_PlotResponseCurves(
      bm.out           = mod_out,
      models.chosen    = avg_overlay,     # each is one algorithm's average model
      show.variables   = top_vars,
      fixed.var        = "mean",
      do.bivariate     = FALSE,
      do.plot          = TRUE,
      save             = TRUE,
      output.format    = ".pdf",
      out.dir.path     = out_resp,
      main             = "Response curves — per‑algorithm modelled averages (allData_allRun)"
    )
  )
  message("Saved cross‑algorithm average overlay to: ", out_resp)
} else {
  message("Not enough 'allData_allRun' models to build a cross‑algorithm overlay (need ≥ 2).")
}
# Response curves for EMcaByTSS
rc_d2dfarm <- bm_PlotResponseCurves(
  bm.out        = BiomodEM,
  models.chosen = "deer_EMcaByROC_mergedData_mergedRun_mergedAlgo",
  fixed.var     = "median",
  variables = "d2dfarm",
  do.plot       = TRUE
)

# Response curves for EMwmeanByAUCroc
rc_wm <- bm_PlotResponseCurves(
  bm.out        = BiomodEM,
  models.chosen = "deer_EMwmeanByTSS_mergedData_mergedRun_mergedAlgo",
  fixed.var     = "mean",
  variables = "d2dfarm",
  do.plot       = TRUE
)
