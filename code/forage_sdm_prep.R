# Prepare environmental raster data for forage species SDMs
## Process bioclimatic and DEM rasters, calculate additional DEM covariates, test collinearity, and z-score standardize

# Load packages
library(tidyterra)
library(tidyverse)
library(terra)
library(usdm)
library(MuMIn)

# Read in, reproject, and crop environmental raster data

# Read in AZ boundary polygon (Lambert Equal Area)
az <- vect("data_raw/az_boundary_lambert.shp")
proj <- crs(az) # Store Lambert projecton
proj
writeVector(az, "data_processed/az_boundary.shp", overwrite = TRUE) # Save copy to processed data folder

# Create AZ polygon object buffered by 100km
az_buffer <- buffer(az, width = 100000)
plot(az)
plot(az_buffer)
writeVector(az_buffer, "data_processed/az_buffer.shp", overwrite = TRUE) # Save to processed data folder

# Create version of buffer for cropping EPSG:4326 layers
az_4326 <- vect("data_raw/az_boundary_4326.shp")
az_4326_buffer <- buffer(az_4326, width = 100000)
plot(az_4326)
plot(az_4326_buffer)

# Reproject, crop, resample where necessary

# DEM
## Read in DEM raster and create SpatRaster object
dem_raw <- rast("data_raw/elevation.tif")
dem_raw # Preview object
plot(dem_raw) # Plot DEM
dem_project <- project(dem_raw, proj) # Reproject to Lambert Equal Area
dem_project # Preview object
plot(dem_project) # Plot projected DEM

## Crop DEM
elev <- crop(dem_project, az_buffer) 
elev # Preview object
plot(elev) # Plot cropped DEM raster
plot(az, add = TRUE) # Overlay AZ boundary
writeRaster(elev, "data_processed/elev.tif", overwrite = TRUE) # Save output

## Generate additional covariates from DEM
### Slope
slope <- terrain(elev, 
                 v = "slope", 
                 unit = "degrees",
                 neighbors = 8)
slope # Preview object
plot(slope) # Plot slope raster
writeRaster(slope, "data_processed/slope.tif", overwrite = TRUE) # Save output

### Aspect
aspect <- terrain(elev, 
                  v = "aspect", 
                  unit = "degrees",
                  neighbors = 8)
aspect # Preview object
plot(aspect) # Plot aspect raster
writeRaster(aspect, "data_processed/aspect.tif", overwrite = TRUE) # Save output

### Terrain Ruggedness Index
tri <- terrain(elev, 
               v = "TRI")
tri # Preview object
plot(tri) # Plot TRI raster
writeRaster(tri, "data_processed/tri.tif", overwrite = TRUE) # Save output

### Topographic Positioning Index
tpi <- terrain(elev, 
               v = "TPI")
tpi # Preview object
plot(tpi) # Plot TRI raster
writeRaster(tpi, "data_processed/tpi.tif", overwrite = TRUE) # Save output

# Bioclimatic normals

## Read in bioclim normals rasters (2000-2021 from WorldClim)
bioclim_files <- list.files("data_raw/bioclim/") # Create list of bioclimatic normal rasters 

## Create multi-layer SpatRaster object for bioclim variables
bioclim_raw <- rast(paste0("data_raw/bioclim/", bioclim_files))
bioclim_raw # Preview object

## Give bioclim layers more descriptive names
bioclim_raw <- bioclim_raw |> 
  rename(max_temp_wm = bio5, # Max temp of warmest month
         min_temp_cm = bio6, # Min temp of coldest month
         precip_wq = bio16, # Precipitation of wettest quarter
         precip_dq = bio17) # Precipitation of coldest quarter
plot(bioclim_raw)

## Resample and reproject bioclim layers based on DEM template raster
bioclim <- project(bioclim_raw, elev, method = "bilinear")
plot(bioclim)
bioclim
plot(bioclim[[1]])
plot(az, add = TRUE)
writeRaster(bioclim, "data_processed/bioclim.tif", overwrite = TRUE) # Save output

# Test collinearity and select covariates

## Combine rasters
envs <- c(bioclim, elev, slope, aspect, tpi, tri)
envs
plot(envs)

## Crop to masked AZ extent
envs_az <- crop(envs, az, mask = TRUE)
plot(envs_az)

## Crop to masked AZ buffer extent
envs_az_buffer <- crop(envs, az_buffer, mask = TRUE)
plot(envs_az_buffer)

## Test layer collinearity using VIF
vif_test <- vifstep(envs_az)
vif_test
envs_subset <- usdm::exclude(envs_az, vif_test) # Get subset of non-collinear covariates for az masked raster
envs_buffer_subset <- usdm::exclude(envs_az_buffer, vif_test) # Get subset for AZ buffered raster
plot(envs_subset) 
plot(envs_buffer_subset)

## Test pairwise collinearity of subset using a Pearson's correlation
cor <- layerCor(envs_subset, fun = "cor") |> 
  as.data.frame() |>  # Create correlation matrix
  select(starts_with("correlation.")) |>  # Clean up columns
  rename_with(~ str_remove(., "^correlation\\."))
head(cor)

## Summarize highly correlated (cor > 0.75) covariates 
cor_df <- cor |> 
  rownames_to_column("cov1") |> 
  pivot_longer(precip_wq:TRI, # Update this based on covariates included
               names_to = "cov2",
               values_to = "cor") |> 
  filter(cov1 != cov2) |> 
  mutate(cor = abs(cor)) |> 
  filter(cor >= 0.75) |> 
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

### Remove TRI since it is highly correlated with slope (r ~ 0.9)
envs_subset <- envs_subset |> 
  select(-TRI)
names(envs_subset)

envs_buffer_subset <- envs_buffer_subset |> 
  select(-TRI)
names(envs_buffer_subset)

## Retest VIF
vif(envs_subset)

## Z-score standardize
covs4foragesdms <- scale(envs_subset) |> 
  rename(tpi = TPI)
summary(covs4foragesdms)
plot(covs4foragesdms)

covs4foragesdms_buffer <- scale(envs_buffer_subset) |> 
  rename(tpi = TPI)
summary(covs4foragesdms_buffer)
plot(covs4foragesdms_buffer)

## Save output
writeRaster(covs4foragesdms, "data_processed/covs4foragesdms.tif", overwrite = TRUE)
writeRaster(covs4foragesdms_buffer, "data_processed/covs4foragesdms_buffer.tif", overwrite = TRUE)

# Sample available points for forage species

## Define species
#sp <- "cagi"
#sp <- "stth"
sp <- "agave"

## Read in species data
sp_raw <- read_csv(paste0("data_processed/", sp, "_occ.csv"))

## Create SpatVector object of occurrence points
sp_used_sv <-  vect(sp_raw,
                    geom = c("longitude", "latitude"),
                            crs = proj) 
sp_used_sv
plot(envs[[1]]) # Plot one environmental raster
plot(az, add = TRUE) # Overlay study area polygon
plot(sp_used_sv, add = TRUE, pch = 1, cex = 0.75, col = "red") # Plot used points

## Convert points to data frame objects
sp_used <- crds(sp_used_sv)
sp_used <- as.data.frame(sp_used) |> 
  rename("longitude" = "x", "latitude" = "y") |> 
  mutate(pa = 1) |>  # Populate presence/absence column 
  mutate(weight = 1)# Weight used points as 1
head(sp_used) # Preview object

## Set seed for random number generator
set.seed(1404)

## Read in background points (if already generated)
#sp_avail <- read.csv(paste0("data_processed/", sp, "_avail.csv"))

## Generate available (i.e., background) points
system.time(sp_avail_sv <- spatSample(az,
                                      size = 100000,
                                      method = "random"))

plot(envs[[1]]) # Plot one environmental raster
plot(az, add = TRUE) # Overlay study area polygon
plot(sp_avail_sv, add = TRUE, pch = 1, cex = 0.75, col = "white") # Add available points
plot(sp_used_sv, add = TRUE, cex = 0.75, col = "red") # Add used points

sp_avail <- crds(sp_avail_sv)
sp_avail <- as.data.frame(sp_avail)
sp_avail <- sp_avail |>
  rename("longitude" = "x", "latitude" = "y") |>
  mutate(pa = 0) |>
  mutate(weight = 5000) # weight available points as 5000
head(sp_avail) # Preview object

## Join used and available points into a single data frame
sp_pts <- rbind(sp_used, sp_avail)
head(sp_pts) # Preview object
table(sp_pts$pa) # Compare used/available point counts

## Save output
write_csv(sp_used, paste0("data_processed/", sp, "_used.csv")) 
write_csv(sp_avail, paste0("data_processed/", sp, "_avail.csv")) 
