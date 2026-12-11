# Visualize data partitions, build MaxEnt models, and save raw model output

# Load packages
library(tidyverse)
library(terra)
library(ENMeval)
library(ecospat)

# Define species
#sp <- "cagi"
#sp <- "stth"
#sp <- "agave"
sp <- "leye"
  
# Create list of forage species
if (sp == "cagi" | sp == "stth" | sp == "agave") {
  forage <- TRUE 
  } else {
  forage <- FALSE
}
  
# Read in data

## Species points (used/available)
occs_pa <- read_csv(paste0("data_processed/", sp, "_used.csv"))
occs <- occs_pa |> 
  select(-pa, -weight) # Create smaller df with just lat/long
bg_pa <- read_csv(paste0("data_processed/", sp, "_avail.csv"))
bg <- bg_pa |> # Create smaller df with just lat/long
  select(-pa, -weight)

## Study area polygon/environmental covariate rasters
az <- vect("data_processed/az_boundary.shp")
az_buffer <- vect("data_processed/az_buffer.shp")

if(forage == TRUE) {
  envs <- rast("data_processed/covs4foragesdms_buffer.tif")
  proj <- crs(envs) # Store projection
  envs <- crop(envs, az_buffer, mask = TRUE) # Crop environmental rasters to buffered AZ extent
} else if (sp == "leye") {
  envs <- rast("data_processed/covs4leyesdm.tif")
} else {
  warning("Species not defined.")
}

# Check raster covriate data input is correct
plot(envs)

# Partition used/available data into validation and training bins for k-fold cross-validation (spatial block)

## Generate SpatVectors of used/available points
used_sv <- vect(occs,
              geom = c("longitude", "latitude"),
              crs = proj)
used_sv # Preview object

## Generate SpatVector of used points
avail_sv <- vect(bg,
                geom = c("longitude", "latitude"),
                crs = proj)
avail_sv # Preview object

## Visualize used and available points
plot(envs[[1]])
plot(avail_sv, add = TRUE, col = "white", pch = 1) # Overlay available points
plot(used_sv, add = TRUE, col = "red", pch = 1) # Overlay used points
plot(az, add = TRUE) # Overlay AZ boundary

## Create blocks
block <- get.block(occs, bg, orientation = "lat_lon")
table(block$occs.grp) # Preview block sizes

## Visualize blocks
evalplot.grps(pts = occs, pts.grp = block$occs.grp, envs = envs) +
   ggplot2::ggtitle("Spatial block partitions: occurrences")
ggsave(paste0("outputs/", sp, "_occ_blocks.png"), width = 5, height = 5, dpi = 300) # PNG
ggsave(paste0("outputs/", sp, "_occ_blocks.pdf"), width = 5, height = 5, dpi = 300) # PDF

evalplot.grps(pts = bg, pts.grp = block$bg.grp, envs = envs) +
   ggplot2::ggtitle("Spatial block partitions: background")
ggsave(paste0("outputs/", sp, "_bg_blocks.png"), width = 5, height = 5, dpi = 300) # PNG
ggsave(paste0("outputs/", sp, "_bg_blocks.pdf"), width = 5, height = 5, dpi = 300) # PDF

## Create histogram to compare how the different the environment in each partition is from the others by generating MESS predictions with each partition as the reference
occs.z <- cbind(occs, terra::extract(envs, occs, ID = FALSE))
bg.z <- cbind(bg, terra::extract(envs, bg, ID = FALSE))
evalplot.envSim.hist(occs.z = occs.z, bg.z = bg.z, occs.grp = block$occs.grp,
                      bg.grp = block$bg.grp, ref.data = "occs")
ggsave(paste0("outputs/", sp, "_blocks_mess.png"), width = 3, height = 4, dpi = 300)

# Build candidate models

## Define tuning parameters
tune.args <- list(fc = c("L", "LQ"), rm = 1:3) # Linear and quadratic functional forms with regularization multipliers of 1, 2, 3

## Fit models
system.time(mod <- ENMevaluate(occs = occs, 
                   envs = envs, 
                   bg = bg, 
                   doClamp = TRUE,
                   algorithm = 'maxnet', 
                   partitions = 'block',
                   tune.args = tune.args,
                   parallel = FALSE))
  
# Save raw model output
saveENMevaluation(mod, paste0("outputs/", sp, "_maxent_mod.rds"))

