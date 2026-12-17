# 1. prepare for analysis

# set up folders
dir.create("data_raw", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

# load packages
library(tidyverse)
library(rgbif)
library(ftolr)
library(ape)
library(sf)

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
    year, country, institutionCode, catalogNumber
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
  select(species, lat = decimalLatitude, long = decimalLongitude, country) |>
  distinct()

ferns |>
  count(country)


# 2. make grid

# decide grid size
grid_size <- 0.4

# species grid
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


# 3. calculate species richness and phylogenetic diversity

# species richness
richness <- ferns_grid |>
  count(lat_cell, long_cell, name = "richness")

# download FTOL tree
fern_tree <- ft_tree(drop_og = TRUE)

ferns_grid <- ferns_grid |>
  mutate(species_tree = str_replace(species, " ", "_"))

# count species overall (not per grid cell) in ferns_grid and fern_tree
ferns_grid |>
  distinct(species_tree) |>
  summarize(
    total = n(),
    in_tree = sum(species_tree %in% fern_tree$tip.label),
    not_in_tree = sum(!species_tree %in% fern_tree$tip.label)
  )

# make species list of ferns from GBIF
species_list <- ferns_grid |>
  distinct(species_tree) |>
  mutate(in_tree = species_tree %in% fern_tree$tip.label)

thely_tree <- keep.tip(
  fern_tree,
  species_list |>
    filter(in_tree) |>
    pull(species_tree)
)

# make my function for PD
calc_pd <- function(species, tree){
  sub_tree <- keep.tip(tree, species)
  sum(sub_tree$edge.length)
}

# calculate species richness and PD
pd_by_cell <- ferns_grid |>
  filter(species_tree %in% thely_tree$tip.label) |>
  group_by(lat_cell, long_cell) |>
  filter(n() >= 2) |>
  summarize(
    richness = n(),
    pd = calc_pd(species_tree, thely_tree),
    .groups = "drop"
  )

r_spearman <- cor(pd_by_cell$richness, pd_by_cell$pd, method = "spearman")


# 4. make figures

# prepare map
country_list <- c(
  "Mexico", "Guatemala", "Belize", "El Salvador",
  "Honduras", "Nicaragua", "Costa Rica", "Panama"
)

mid_america <- rnaturalearth::ne_countries(
  country = country_list,
  scale = "medium",
  returnclass = "sf"
)


# figure 1 : species richness map
richness_map <- ggplot() +
  geom_sf(data =mid_america,
          fill = "grey90",
          color = "grey60") +
  geom_tile(
    data = richness,
    aes(
      x = long_cell,
      y = lat_cell,
      fill = richness
    )
  ) +
  scale_fill_viridis_c() +
  # Keep the western extent automatic; cap the east at 60°W
  coord_sf(xlim = c(NA, -70)) +
  labs(
    x = NULL,
    y = NULL,
    fill = "Richness"
  ) +
  theme_bw()

ggsave("results/richness_map.png", richness_map)


# figure 2 : richness vs PD by grid cell
pd_richness_plot <- ggplot(
  pd_by_cell,
  aes(
    x = richness,
    y = pd
  )
) +
  geom_point()+
  geom_smooth()+
  annotate(
    "text", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.5,
    label = paste0("Spearman r = ", round(r_spearman, 2))
  )+
  labs(
    x = "Species richness",
    y = "Phylogenetic diversity (PD)"
  )+
  theme_bw()

ggsave("results/pd_richness_plot.png", pd_richness_plot)


# figure 3 : phylogenetic diversity map
pd_map <- ggplot()+
  geom_sf(
    data = mid_america,
    fill = "grey90",
    color = "grey60"
  )+
  geom_tile(
    data = pd_by_cell,
    aes(
      x = long_cell,
      y = lat_cell,
      fill = pd
    )
  )+
  scale_fill_viridis_c()+
  coord_sf(xlim = c(NA, -70))+
  labs(
    x = NULL,
    y = NULL,
    fill = "Phylogenetic diversity"
  )+
  theme_bw()

ggsave("results/pd_map.png", pd_map)





