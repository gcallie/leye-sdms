# Clean, visualize, and thin raw occurrence data downloaded via gbif_extraction.R

# Load packages
library(tidyverse)
library(terra)
library(tidyterra)
library(CoordinateCleaner)
library(sf)
library(rnaturalearth)

# List of species codes
# leye (lesser long-nosed bats)
# cagi (saguaros)
# stth (organ pipes)
# agave (agave sp.)

# Define species 
#sp <- "cagi"
#sp <- "stth"
sp <- "agave"
#sp <- "leye"

# Read in and prepare boundary polygons

## Create sf object of AZ boundary for use in ggplots
az_sf <- st_read("data_raw/az_boundary_4326.shp")

## Create SpatVector object of AZ in both WGS84 and Lambert Equal Area projections
az_sv <- vect("data_raw/az_boundary_4326.shp")
plot(az_sv)

az_sv_lambert <- vect("data_raw/az_boundary_lambert.shp")
proj <- crs(az_sv_lambert) # PStore projection for Lambert equal area

# Read in raw GBIF download data from gbif_extraction.R
gbif_raw <- readRDS(paste0("data_raw/species/", sp, "_occ_raw.rds"))

# Deal with common quality issues for all species
clean_step1 <- gbif_raw |> 
  filter(basisOfRecord %in% c("HUMAN_OBSERVATION")) |> 
  filter(!is.na(decimalLatitude), !is.na(decimalLongitude)) |> # remove NA lat/long values
  cc_dupl() |> # Remove distinct records with identical coordinates 
  cc_zero() |> # Remove records with zeros in coordinates
  cc_equ() |> # Remove records where the lat/long are equal
  cc_val() |> # Remove records outside lat/long coordinate system (i.e., data entry errors)
  cc_sea() |> # Remove records within oceans
  cc_cen(buffer = 2000) |> 
  cc_urb(ref = rnaturalearth::ne_download(scale = 50L, type = 'urban_areas', returnclass = "sf")) |> # Remove records from urban areas
  filter(is.na(coordinateUncertaintyInMeters) |
           coordinateUncertaintyInMeters < 500) # Remove records with coordinate uncertainty > 500m

print(paste0(nrow(gbif_raw) - nrow(clean_step1), " records deleted; ",
             nrow(clean_step1), " records remaining."))

# Check year distribution
table(clean_step1$year)

# Plot initial gbif_raw vs clean_step1 data
# Red points have been removed from the data set
ggplot() +
  geom_sf(data = az_sf) +
  geom_point(data = gbif_raw,
             aes(x = decimalLongitude,
                 y = decimalLatitude),
             color = "red", size = 1.5) +
  geom_point(data = clean_step1,
             aes(x = decimalLongitude,
                 y = decimalLatitude),
             color = "black", size = 1.5) +
  theme_bw()

# Manually address other outliers and quality issues by species

## Saguaros
if(sp == "cagi") {
  
cagi_outlier <- clean_step1 |> 
  slice_max(decimalLatitude) |> 
  pull(occurrenceID)

clean_step2 <- clean_step1 |> 
  filter(occurrenceID != cagi_outlier)

## Organ pipes
} else if(sp == "stth") {

# Read in NPS boundary polygons and create SpatVector object of ORPI boundary
  nps <- vect("data_raw/NPS_Boundaries.shp")
  orpi <- nps |> 
    filter(UNIT_CODE == "ORPI")
  orpi <- project(orpi, "epsg:4326")
  plot(orpi)
  
  ## Project used points to Lambert Equal Area
  clean1_sv <- vect(clean_step1,
                             geom = c("decimalLongitude", "decimalLatitude"),
                             crs = "epsg:4326")
  
  ## Only keep points inside the ORPI polygon
  clean2_sv <- crop(clean1_sv, orpi)
  plot(orpi)
  plot(clean2_sv, add = TRUE)
  
  ## Change back into dataframe
  clean_step2 <- clean2_sv |> 
    crds(df = TRUE) |> 
    rename(decimalLongitude = x, decimalLatitude = y)

## Species without extra cleaning steps
} else {
  clean_step2 <- clean_step1
}

# Plot clean_step1 vs clean_step2 data
# Red points have been removed from the data set
ggplot() +
  geom_sf(data = az_sf) +
  geom_point(data = clean_step1,
             aes(x = decimalLongitude,
                 y = decimalLatitude),
             color = "red", size = 1.5) +
  geom_point(data = clean_step2,
             aes(x = decimalLongitude,
                 y = decimalLatitude),
             color = "black", size = 1.5) +
  theme_bw()

# Thin points to 1 point per 1km grid cell

## Project points to Lambert Equal Area
clean_proj <- project(vect(clean_step2,
                   geom = c("decimalLongitude", "decimalLatitude"),
                   crs = "epsg:4326"), proj)
clean_proj
clean_xy <- crds(clean_proj, df = TRUE)
head(clean_xy)

## Read in one Lambert Equal Area raster layer (produced by covariate_prep_pt1.R)
elev <- rast("data/processed/elev_az.tif")
elev

## Find and remove duplicated points
used.cells <- terra::extract(elev, clean_xy, cellnumbers = TRUE, ID = FALSE) # Number raster cells
used.cell.dups <- duplicated(used.cells[, 1]) # Find cases where cells contain more than one used point
clean_thin <- clean_xy[!used.cell.dups, ] # Remove extra points
head(clean_thin)

# Convert year column to numeric (for histogram) and standardize column naming conventions
gbif_clean <- clean_thin |>
  rename(longitude = x, latitude = y)
head(gbif_clean)

# Plot the AZ boundary SpatVector object (Lambert Equal Area)
terra::plot(az_sv_lambert)

# Build a SpatVector object of cleaned occurrence points and plot
occ_map <- vect(gbif_clean, 
                geom = c("longitude", "latitude"),
                crs = proj)
points(occ_map, cex = 0.7) # Overlay points over AZ map

# Save cleaned occurrence data as .rds
saveRDS(gbif_clean, paste0("data_processed/", sp, "_occ.rds"))
write.csv(gbif_clean, paste0("data_processed/", sp, "_occ.csv"))

