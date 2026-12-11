# set up folders
dir.create("data_raw", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

# load packages
library(tidyverse)
library(rgbif)

# GBIF record search
ferns_gbif <- occ_search(
  scientificName = "Thelypteridaceae",
  country = "MX;GT;BZ;SV;HN;NI;CR;PA",
  hasCoordinate = TRUE,
  basisOfRecord = "PRESERVED_SPECIMEN",
  year = "1980,2026",
  limit = 10000
)





