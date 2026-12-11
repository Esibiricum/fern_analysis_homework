# set up folders
dir.create("data_raw", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

# load packages
library(tidyverse)
library(rgbif)

# GBIF record search
ferns_gbif <- occ_search(
  scientificName = "Thelypteridaceae",
  country = "MX;GT;BZ;SV;HN;NI;CR;PA", # Middle America
  hasCoordinate = TRUE,
  basisOfRecord = "PRESERVED_SPECIMEN",
  year = "1980,2026",
  limit = 10000
)

# select data
ferns_raw <- ferns_gbif$data
ferns_raw <- ferns_raw |>
  select(
    key, species, scientificName, taxonRank,
    decimalLatitude, decimalLongitude, coordinateUncertaintyInMeters,
    year, institutionCode, catalogNumber
  )

# save raw data
write_csv(ferns_raw, "data_raw/Thelypteridaceae_MiddleAmerica_gbif.csv")

# read raw data
ferns_raw <- read_csv("data_raw/Thelypteridaceae_MiddleAmerica_gbif.csv")

# wrangle data
ferns <- ferns_raw |>
  filter(!is.na(species)) |>
  mutate(coordinateUncertaintyInMeters =
           replace_na(coordinateUncertaintyInMeters, 0)) |>
  filter(coordinateUncertaintyInMeters <= 20000) |>
  select(species, lat = decimalLatitude, long = decimalLongitude) |>
  distinct()

# decide grid size
grid_size <- 0.4

# grid
ferns_grid <- ferns |>
  mutate(
    lat_cell = floor(lat / grid_size) * grid_size + grid_size / 2,
    long_cell = floor(long / grid_size) * grid_size + grid_size / 2
  ) |>
  distinct(species, lat_cell, long_cell) |>
  mutate(present =  1)

# comm matrix
comm_matrix <- ferns_grid |>
  pivot_wider(names_from = species, values_from = present, values_fill = 0)




