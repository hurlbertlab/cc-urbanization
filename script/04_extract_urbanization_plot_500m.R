
rm(list = ls())
set.seed(999)
library(rnaturalearth)
library(terra)
library(sf)
library(tidyverse)
library(viridis)

# -----------------------------
# 1. LOAD URBANIZATION DATA
# -----------------------------

sites_final <- read.csv(
  "data/urbanization_USA_Canada_500m.csv"
)

# Remove the extra row-number column if present
sites_final <- sites_final %>%
  select(-any_of("X"))

# -----------------------------
# 2. CREATE SPATIAL OBJECTS
# -----------------------------

northAmerica <- rnaturalearth::ne_countries(
  country = c("United States of America", "Canada"),
  returnclass = "sf"
)

sites_urban_sf <- st_as_sf(
  sites_final,
  coords = c("Longitude", "Latitude"),
  crs = 4326,
  remove = FALSE
)

# -----------------------------
# 3. STATES + PROVINCES
# -----------------------------

states <- rnaturalearth::ne_states(
  country = "United States of America",
  returnclass = "sf"
)

provinces <- rnaturalearth::ne_states(
  country = "Canada",
  returnclass = "sf"
)

# -----------------------------
# 4. DEFINE STUDY AREA
# -----------------------------

crop_bbox <- st_bbox(
  c(
    xmin = -100,
    xmax = -65,
    ymin = 25,
    ymax = 50
  ),
  crs = st_crs(northAmerica)
)

crop_poly <- st_as_sfc(crop_bbox)

# -----------------------------
# 5. CROP SPATIAL OBJECTS
# -----------------------------

states_crop <- st_intersection(states, crop_poly)

provinces_crop <- st_intersection(provinces, crop_poly)

sites_crop <- st_intersection(
  sites_urban_sf,
  crop_poly
)

na_crop <- st_intersection(
  northAmerica,
  crop_poly
)

# -----------------------------
# 6. MAP URBANIZATION
# -----------------------------

mapUrban <- ggplot() +
  geom_sf(
    data = na_crop,
    fill = "gray95",
    color = "white"
  ) +
  geom_sf(
    data = states_crop,
    fill = NA,
    color = "gray70",
    linewidth = 0.3
  ) +
  geom_sf(
    data = provinces_crop,
    fill = NA,
    color = "gray50",
    linewidth = 0.3
  ) +
  geom_sf(
    data = sites_crop[order(sites_crop$urban_percent, na.last = TRUE), ],
    aes(color = urban_percent),
    size = 3
  ) +
  scale_color_gradientn(
    colors = c("#006400", "#90EE90", "blue", "#00008B"),
    na.value = "transparent"
  ) +
  coord_sf(
    xlim = c(-100, -65),
    ylim = c(25, 50),
    expand = FALSE
  ) +
  theme_classic(base_size = 18) +
  labs(
    color = "Urban (%)",
    title = ""
  )

ggsave(
  "images/mapUrban.jpeg",
  plot = mapUrban,
  width = 7,
  height = 7,
  units = "in",
  dpi = 600
)

# -----------------------------
# 7. FINAL CHECKS
# -----------------------------

sum(is.na(sites_crop$urban_percent))

table(is.na(sites_crop$urban_percent))

lost_sites <- sites_urban_sf %>%
  anti_join(
    st_drop_geometry(sites_crop),
    by = "ID"
  )

lost_sites %>%
  select(Name, Region)

