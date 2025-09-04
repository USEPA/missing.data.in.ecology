# vmmi figures
library(tidyverse)
library(here)
library(sf)
library(cowplot)

dat_full <- read_csv(here("inst", "data", "nwca2016.csv"), guess_max = Inf)

dat <- dat_full %>%
  mutate(SAMPLEABLE_WATER = if_else(SAMPLEABLE_H2O == "Yes", 1, 0)) %>%
  mutate(IS_WOODY = if_else(WT %in% c("Woody"), 1, 0)) %>%
  mutate(NTL_RESULT = if_else(is.na(NTL_RESULT), 0, log(NTL_RESULT))) %>%
  select(VMMI, IS_WOODY, SAMPLEABLE_WATER, NTL_RESULT,
         SH, LON_DD83, LAT_DD83, XCOORD, YCOORD)

# map of vmmi
dat_sf <- dat %>%
  st_as_sf(coords = c("LON_DD83", "LAT_DD83"), crs = 4269)

usa <- map_data("usa")
usa_sf <- usa %>%
  st_as_sf(crs = 4326, coords = c("long", "lat")) %>%
  st_transform(crs = 4269)
usa_sf_coords <- st_coordinates(usa_sf)
usa_sf$long <- usa_sf_coords[, 1]
usa_sf$lat <- usa_sf_coords[, 2]



vmmi_sf_plot <- ggplot(dat_sf, aes(color = VMMI)) +
  # group aesthetic needed so points are connected
  geom_path(data = usa_sf, aes(x = long, y = lat, group = group), color = "black", inherit.aes = FALSE, alpha = 0.4) +
  geom_sf(size = 1) +
  scale_color_viridis_c(name = "VMMI", option = "H", begin = 0, end = 1) +
  theme_bw(base_size = 12) +
  labs(x = "", y = "") +
  theme(
    legend.position = "right",
    axis.text.y = element_blank(),
    axis.text.x = element_blank(),
    panel.grid = element_blank(),
    axis.ticks = element_blank()
  )

# default 6.03 x 4.97 in
ggsave(
  filename = here("inst", "figures", "figure-7.png"),
  plot = vmmi_sf_plot,
  dpi = 600,
  units = "in",
  width = 6.03,
  height = 4.97
)
