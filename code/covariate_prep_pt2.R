# Prepare used/available points for lesser long-nosed bats and scale optimize environmental rasters for the bat SDM

# Load packages
library(tidyterra)
library(tidyverse)
library(terra)
library(usdm)
library(MuMIn)

### PREPARE RASTER LAYERS ###

# Read in data
  
## Arizona Polygons
az <- vect("data_processed/az_boundary.shp")
az_buffer <- vect("data_processed/az_buffer.shp")
  
## Species occurrence points
leye_occ <- read_csv("data_processed/leye_occ.csv")
cagi_pts <- read_csv("data_processed/cagi_used.csv")
stth_pts <- read_csv("data_processed/stth_used.csv")
agave_pts <- read_csv("data_processed/agave_used.csv")

## Create SpatRaster object of covariate data used in forage SDMs 
envs <- rast("data_processed/covs4foragesdms_buffer.tif")
envs
plot(envs) 
proj <- crs(envs) # Store CRS/projection
proj 

## Add in a few more bioclimatic covariates
bioclim_raw <- rast(c("data_raw/bioclim/bio4.tif", # Temperature seasonality
                        "data_raw/bioclim/bio10.tif")) # Mean temp of warmest quarter

## Give bioclim layers more descriptive names
bioclim_raw <- bioclim_raw |> 
  rename(season_temp = bio4, # Temperature seasonality
         max_temp_wq = bio10) # Max temp warmest quarter
plot(bioclim_raw)

## Resample and reproject bioclim layers based on envs template raster
bioclim <- project(bioclim_raw, envs, method = "bilinear")
plot(bioclim)
bioclim

# Prepare karst geology layers

## Read in karst and pseudokarst polygons and create SpatVector object
karst_raw <- vect("data_raw/karst.geojson") 
karst_raw
#plot(karst_raw) 
karst_project <- project(karst_raw, proj) # Reproject to Lambert Equal Area
karst_project 
#plot(karst_project) 

## Convert the karst polygon into a raster
karst_rast <- rasterize(karst_project, envs, 
                        field = "OBJECTID",
                        cover = TRUE)
karst_rast
plot(karst_rast)
summary(karst_rast)
writeRaster(karst_rast, "data_processed/karst_rast.tif", overwrite = TRUE) # Save output

## Create karst density raster
karst_dens <- subst(karst_rast, NA, 0)
names(karst_dens) <- "karstdens"
karst_dens <- crop(karst_dens, az_buffer, mask = TRUE)
plot(karst_dens)
ext(karst_dens) == ext(envs) # Check that extent matches other covariates
writeRaster(karst_dens, "data_processed/karst_density.tif", overwrite = TRUE) # Save output

## Create karst distance raster
karst_binary <- karst_rast
karst_binary[karst_binary > 0] <- 1 # Convert values > 0 to 1s
plot(karst_binary, colNA = "gray")
karst_dist <- terra::distance(karst_binary)
karst_dist <- crop(karst_dist, az_buffer, mask = TRUE)
names(karst_dist) <- "karstdist"
plot(karst_dist)
ext(karst_dist) == ext(envs) # Check that extent matches other covariates
writeRaster(karst_dist, "data_processed/karst_distance.tif", overwrite = TRUE) # Save output

## Add to covariate raster stack
envs <- c(envs, karst_dens, karst_dist, bioclim)
plot(envs)

# Prepare forage richness surface

## Read in forage RSS surfaces
indiv_rss_paths <- c("outputs/cagi_selection_surface.tif",
"outputs/stth_selection_surface.tif",
"outputs/agave_selection_surface.tif")
indiv_rss <- rast(indiv_rss_paths) # Create SpatRaster object
plot(indiv_rss)
sum_rss <- sum(indiv_rss, na.rm = TRUE) # Sum selection surfaces for cagi, stth, agave
plot(sum_rss)
names(sum_rss) <- "forage" # Rename layer
writeRaster(sum_rss, "data_processed/forage_selection_surface.tif", overwrite = TRUE) # Save output

## Combine all forage into a single SpatRaster
forage <- c(indiv_rss, sum_rss)
plot(forage)

## Check that extents and resolutions match
ext(envs) == ext(forage) 
res(envs) == res(forage)

## Deal with minor extent/alignment issue
envs_align <- crop(envs, forage)
envs_align <- extend(envs_align, forage)

## Recheck extents
ext(envs_align) == ext(forage)

## Add to covariate raster stack
envs <- c(envs_align, forage)
plot(envs) # Check full list
  
# Standardize naming conventions to all lowercase, no underscores
envs <- envs |> 
    rename(wetprecip = precip_wq, dryprecip = precip_dq, coldtemp = min_temp_cm, maxtemp = max_temp_wq, seasontemp = season_temp)
names(envs) 

## Save raster stack
writeRaster(envs, "data_processed/leye_envs_initial.tif", overwrite = TRUE)

### GENERATE USED/AVAILABLE POINTS ###

# If above steps are already complete: 
#envs <- rast("data_processed/leye_envs_initial.tif")
#proj <- crs(envs)


# Create SpatVector of leye used points
leye_used_sv <-  vect(leye_occ,
                    geom = c("longitude", "latitude"),
                    crs = proj) 
plot(envs[[1]]) # Plot one environmental raster
plot(az, add = TRUE) # Overlay study area polygon
plot(leye_used_sv, add = TRUE, pch = 1, cex = 0.75, col = "black") 

## Convert points to data frame objects
leye_used <- crds(leye_used_sv)
leye_used <- as.data.frame(leye_used) |> 
  rename("longitude" = "x", "latitude" = "y") |> 
  mutate(pa = 1) |>  # Populate presence/absence column 
  mutate(weight = 1)# Weight used points as 1
head(leye_used) # Preview object

# Create available polygon based on forage species
cagi_used_sv <- vect(cagi_pts,
                     geom = c("longitude", "latitude"),
                     crs = proj)
stth_used_sv <- vect(stth_pts,
                     geom = c("longitude", "latitude"),
                     crs = proj)
agave_used_sv <- vect(agave_pts,
                     geom = c("longitude", "latitude"),
                     crs = proj)
forage_used_sv <- cagi_used_sv + stth_used_sv + agave_used_sv # Combine all used forage points into a single SpatVector
forage_used_sv

## Visualize points
plot(envs[[1]])
plot(az, add = TRUE)
plot(forage_used_sv, add = TRUE, pch = 1, cex = 0.5)

## Buffer each used forage point by 50km
forage_buffer <- buffer(forage_used_sv, width = 50000)
plot(forage_buffer, add = TRUE)
forage_merge <- aggregate(forage_buffer, dissolve = TRUE) # Combine all buffers into one big polygon
forage_merge_az <- crop(forage_merge, az)

## Plot all of the forage species occurrence points + the forage availability polygon and the leye used points
plot(envs[[1]], col = gray.colors(100))
plot(az, add = TRUE)
plot(forage_merge_az, add = TRUE, col = "white")
plot(cagi_used_sv, add = TRUE, col = "#009E73", pch = 1, cex = 0.5, alpha = 0.75)
plot(agave_used_sv, add = TRUE, col = "#0072B2", pch = 2, cex = 0.5, alpha = 0.75)
plot(stth_used_sv, add = TRUE, col= "#D55E00", pch = 5, cex = 0.5, alpha = 0.75)
plot(leye_used_sv, add = TRUE, cex = 0.75, alpha = 0.75)

## Create buffered minimum convex polygons of leye points
leye_mcp <- hull(leye_used_sv) 
leye_mcp_50 <- buffer(leye_mcp, width = 50000) # 50km
leye_mcp_100 <- buffer(leye_mcp, width= 100000) # 100km

## Compare forage buffer vs mcp buffer polygons
plot(envs[[1]])
plot(az, add = TRUE)
plot(forage_merge_az, add = TRUE)
plot(leye_mcp, add = TRUE)
plot(leye_mcp_50, add = TRUE)
plot(leye_mcp_100, add = TRUE)
plot(leye_used_sv, add = TRUE, cex = 0.75)

## Save forage buffer polygon
writeVector(forage_merge_az, "data_processed/leye_avail_polygon.shp", overwrite = TRUE)

# Sample leye available points within the forage AZ buffer

## Set seed for random number generator
set.seed(1404)

## Read in background points (if already generated)

## Generate available (i.e., background) points
system.time(leye_avail_sv <- spatSample(forage_merge_az,
                                      size = 100000,
                                      method = "random"))

plot(envs[[1]]) # Plot one environmental raster
plot(az, add = TRUE) # Overlay study area polygon
plot(leye_avail_sv, add = TRUE, pch = 1, cex = 0.75, col = "white") # Add available points
plot(leye_used_sv, add = TRUE, cex = 0.75, col = "red") # Add used points

leye_avail <- crds(leye_avail_sv)
leye_avail <- as.data.frame(leye_avail)
leye_avail <- leye_avail |>
  rename("longitude" = "x", "latitude" = "y") |>
  mutate(pa = 0) |>
  mutate(weight = 5000) # weight available points as 5000
head(leye_avail) # Preview object

## Join used and available points into a single data frame
leye_pts <- rbind(leye_used, leye_avail)
head(leye_pts) # Preview object
table(leye_pts$pa) # Compare used/available point counts

## Save output
write_csv(leye_used, "data_processed/leye_used.csv") 
write_csv(leye_avail, "data_processed/leye_avail.csv") 

## SCALE OPTIMIZATION ## 

# Get covariate values for all used/available points at range of uniform kernel density buffers (1km-50km)

## Create focal matrices at different scales (2.5km, 5km, 10km, 25km, 50km)
buffer_2500 <- focalMat(envs,
                        d = 2500,
                        type = c('circle'))


buffer_5000 <- focalMat(envs,
                        d = 5000,
                        type = c('circle'))

buffer_10000 <- focalMat(envs,
                         d = 10000,
                         type = c('circle'))

buffer_25000 <- focalMat(envs,
                         d = 25000,
                         type = c('circle'))

buffer_50000 <- focalMat(envs,
                         d = 50000,
                         type = c('circle'))

## Smooth rasters using focal matrices
smooth_2500 <- focal(envs,
                     w = buffer_2500,
                     fun = "mean",
                     na.rm = TRUE)

smooth_5000 <- focal(envs,
                     w = buffer_5000,
                     fun = "mean",
                     na.rm = TRUE)

smooth_10000 <- focal(envs,
                      w = buffer_10000,
                      fun = "mean",
                      na.rm = TRUE)

smooth_25000 <- focal(envs,
                      w = buffer_25000,
                      fun = "mean",
                      na.rm = TRUE)

smooth_50000 <- focal(envs,
                      w = buffer_50000,
                      fun = "mean",
                      na.rm = TRUE)

## Save covariate base names
leye_covs_list <- names(envs)
leye_covs_list

## Add the scale name to the raster sets
names(envs) <- paste0(names(envs), "_1000")
names(envs)
names(smooth_2500) <- paste0(names(smooth_2500), "_2500")
names(smooth_2500)
names(smooth_5000) <- paste0(names(smooth_5000), "_5000")
names(smooth_5000)
names(smooth_10000) <- paste0(names(smooth_10000), "_10000")
names(smooth_10000)
names(smooth_25000) <- paste0(names(smooth_25000), "_25000")
names(smooth_25000)
names(smooth_50000) <- paste0(names(smooth_50000), "_50000")
names(smooth_50000)

## Combine into one giant SpatRaster
envs_smooth <- c(envs, smooth_2500, smooth_5000, smooth_10000,
                 smooth_25000, smooth_50000)
names(envs_smooth)

## Extract environmental covariate values from smoothed rasters at leye used/available point locations
envs_pts <- terra::extract(x = envs_smooth,
                           y = leye_pts[, c("longitude", "latitude")],
                           ID = FALSE)
head(envs_pts) # Preview object
 
## Combine presence/absence, weights, and covariate values into single data frame
leye_data <- bind_cols(leye_pts, envs_pts) |> 
  select(-latitude, -longitude)
head(leye_data)

## Create SpatVector object of used/available points
leye_pts_sv <- vect(leye_pts,
                  geom = c("longitude", "latitude"),
                  crs = proj)
leye_pts_sv # Preview object

## Prepare input variables
buffers <- c(1000, 2500, 5000, 10000, 25000, 50000) 
buffers # Preview object

## Prepare storage data frame
col_names <- c("covariate","scale","AIC","deltaAIC","AICw") # Create list of columns
scales <- as.data.frame(matrix(NA, nrow = ncol(leye_data) * length(buffers),
                               ncol = length(col_names)))
colnames(scales) <- col_names # Rename columns
head(scales)
i.row <- 1

##  Generate models and AIC values 
for(i in 1:length(leye_covs_list)){
  cov <- leye_covs_list[i]
  cat(paste0("Starting", cov, "\n"))
  data <- leye_data[, c("pa", "weight", paste0(cov,"_", buffers))]
  cov_cols <- paste0(cov, "_", buffers)
  
  for(j in cov_cols){
    temp_col <- j
    temp_data <- data[,c("pa", "weight", temp_col)]
    temp_model <- glm(temp_data[, 1] ~ temp_data[, 3], weights = temp_data[, 2], family = binomial)
    scales$covariate[i.row] <- cov
    scales$AIC[i.row] <- AIC(temp_model)
    scales$scale[i.row] <- as.numeric(strsplit(j, "_")[[1]][2])
    cat("Finished scale", as.numeric(strsplit(j, "_")[[1]][2], "\n"))
    i.row <- i.row + 1
  }
  min <- min(scales$AIC[which(scales$covariate == cov)])
  delta <- scales$AIC[which(scales$covariate == cov)] - min
  w <- Weights(scales$AIC[which(scales$covariate == cov)])
  scales$AICw[which(scales$covariate == cov)] <- w
  scales$deltaAIC[which(scales$covariate == cov)] <- delta
  
}

## Remove distance to karst covariate since it does not need to be pseudooptimized
scales <- scales |> 
  filter(!str_detect(covariate, "karstdist"))

## Look at overall results
scales_table <- scales |> 
  arrange(covariate, deltaAIC) 

write_csv(scales_table, "outputs/leye_scale_optimization_results.csv")

## Pull scale for each covariate where deltaAIC is 0
scales_optimal <- scales |> 
  group_by(covariate) |> 
  slice_min(deltaAIC) |> 
  mutate(layer_name = paste(covariate, scale, sep = "_"))

write_csv(scales_optimal, "outputs/leye_optimal_scales.csv") # Save output

# Create vector object of which layers to keep
scales_list <- scales_optimal |> 
  pull(layer_name)
scales_list <- c(scales_list, "karstdist_1000") # Add distance to karst back in manually
scales_list 

scale_plot <- ggplot(data = scales,
                     aes(x = scale, y = deltaAIC)) +
  geom_hline(yintercept = 0) +
  geom_line(aes(group = ''), color = "black") +
  geom_point(color = "black")+
  facet_wrap(~ covariate) +
  theme_bw() 
scale_plot

ggsave("outputs/leye_scales_of_effect.png") # Save output

## Pull covariates at their optimal scales of effect from smoothed stack
envs_scaled <- subset(envs_smooth, scales_list)
plot(envs_scaled)

## Save raster stack
writeRaster(envs_scaled, "data_processed/leye_envs_scaled.tif", overwrite = TRUE)

### TEST RASTER COLLINEARITY ###

# Crop smoothed rasters to forage polygon
envs_crop <- crop(envs_scaled, forage_merge_az, mask = TRUE)
plot(envs_crop)

# Compare composite vs individual forage rasters using GLMs

## Extract values for rasters at optimal scales
scaled_pts <- terra::extract(x = envs_scaled,
                             y = leye_pts[, c("longitude", "latitude")],
                             ID = FALSE)
head(scaled_pts)

## Add scaled covariate point values to data frame with leye lat/long, presence/absence
leye_scaled_data <- bind_cols(scaled_pts, leye_pts)
head(leye_scaled_data) # Preview object

## Model with individual rasters for cagi, stth, agave
indiv_mod <- glm(pa ~ agave_25000 + cagi_1000 + stth_50000 + aspect_1000 + coldtemp_50000 + dryprecip_50000 + karstdens_50000 + slope_5000 + tpi_1000 + wetprecip_25000 + karstdist_1000 + maxtemp_2500 + seasontemp_50000, data = leye_scaled_data,
                 weight = weight,
                 family = "binomial")
summary(indiv_mod)

## Model with composite forage raster
comp_mod <- glm(pa ~ forage_25000 + aspect_1000 + coldtemp_50000 + dryprecip_50000 + karstdens_50000 + slope_5000 + tpi_1000 + wetprecip_25000 + karstdist_1000 + maxtemp_2500 + seasontemp_50000, data = leye_scaled_data,
                weight = weight,
                family = "binomial")
summary(comp_mod)

## Look at AIC values
aic <- data.frame(
  mod = c("indiv_mod", "comp_mod"),
  AIC = c(AIC(indiv_mod), AIC(comp_mod)))
aic <-  aic |> 
  arrange(AIC) |>  
  mutate(dAIC = AIC - min(AIC)) # Calculate delta AIC
aic # Preview object

### Composite mod better by ~ 3 AIC values

### Remove individual forage rasters to reduce number of covariates in model and remove karst density because its highly correlated with many of the bioclimatic covariates
envs_crop <- envs_crop |> 
  select(-stth_50000, -cagi_1000, -agave_25000, -karstdens_50000)
plot(envs_crop)

# Test VIF
vif_test <- vifstep(envs_crop, th = 5, keep = c("wetprecip_25000"))
vif_test
keep <- vif_test@results$Variables # Pull list of covariates that passed
keep

# Pairwise (Pearson's correlation)
cor <- layerCor(envs_crop, fun = "cor") |> 
  as.data.frame() |>  # Create correlation matrix
  select(starts_with("correlation.")) |>  # Clean up columns
  rename_with(~ str_remove(., "^correlation\\."))
head(cor)

## Summarize highly correlated (cor > 0.7) covariates 
cor_df <- cor |> 
  rownames_to_column("cov1") |> 
  pivot_longer(aspect_1000:karstdist_1000, # Update this based on covariates included
               names_to = "cov2",
               values_to = "cor") |> 
  filter(cov1 != cov2) |> 
  mutate(cor = abs(cor)) |> 
  filter(cor >= 0.7) |> 
  mutate(cov_order = paste(cov1, cov2) |> # Start workflow to remove duplicates
           strsplit(split = ' ') |> 
           map_chr( ~ sort(.x) |>  
                      paste(collapse = ' '))) |> 
  mutate(count = 1) |> 
  group_by(cov_order) |> 
  mutate(num = row_number()) |> 
  filter(num != 2) |> 
  ungroup() |> 
  select(cov1, cov2, cor) |> 
  arrange(desc(cor))
cor_df # Preview object

## Subset covariates based on VIF results
covs4leyesdm <- subset(envs_smooth, keep) 

## Remove wetprecip_25000 since it's correlated with seasontemp_50000 at r > 0.7
covs4leyesdm <- covs4leyesdm |> 
  select(-wetprecip_25000)
names(covs4leyesdm)

## Crop to AZ boundary and z-score standardize final covariate set
covs4leyesdm <- crop(covs4leyesdm, az, mask = TRUE)
covs4leyesdm <- scale(covs4leyesdm)
summary(covs4leyesdm)
plot(covs4leyesdm)

## Save final raster stack
writeRaster(covs4leyesdm, "data_processed/covs4leyesdm.tif", overwrite = TRUE)
