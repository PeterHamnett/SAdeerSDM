library(terra)

#### calculate summary stats, median and quartile values for d2wood rasters

# Model A: SA
r <- rast("/Users/hamn0008/Documents/Local_R/Outputs_for_analysis/clipped_d2wood.tif")

samp <- spatSample(r, size = 5e6, method = "regular", na.rm = TRUE, values = TRUE)
vals <- samp[[1]]

median(vals, na.rm = TRUE)
quantile(vals, probs = c(0.25, 0.5, 0.75), na.rm = TRUE)

# Model B: LC
r2 <- rast("/Users/hamn0008/Documents/Local_R/Outputs_for_analysis/lc_d2wood_albers.tif")

samp2 <- spatSample(r2, size = 5e6, method = "regular", na.rm = TRUE, values = TRUE)
vals2 <- samp2[[1]]

median(vals2, na.rm = TRUE)
quantile(vals2, probs = c(0.25, 0.5, 0.75), na.rm = TRUE)

# model C: GAHFNY
r3 <- rast("/Users/hamn0008/Documents/Local_R/Outputs_for_analysis/gahfny_d2wood_albers.tif")

samp3 <- spatSample(r3, size = 5e6, method = "regular", na.rm = TRUE, values = TRUE)
vals3 <- samp3[[1]]

median(vals3, na.rm = TRUE)
quantile(vals3, probs = c(0.25, 0.5, 0.75), na.rm = TRUE)
