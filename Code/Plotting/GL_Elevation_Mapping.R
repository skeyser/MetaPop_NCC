## -------------------------------------------------------------
##
## Script name: Study area map for Sierra
##
## Script purpose: Generating a nice looking hillshade map
## for the Sierra Nevada for Fig. 1 of Beta Diversity paper.
##
## Author: Spencer R Keyser
##
## Date Created: 2025-05-20
##
## Email: srk252@cornell.edu
##
## Github: https://github.com/skeyser
##
## -------------------------------------------------------------
##
## Notes:
##
##
## -------------------------------------------------------------

## Defaults
options(scipen = 10, digits = 10)

## -------------------------------------------------------------

## Package Loading
library(dplyr)
library(ggplot2)
library(here)
library(terra)
library(sf)
library(elevatr)
library(tidyterra)
library(whitebox)
library(ggnewscale)
library(ggblend)
library(giscoR)
library(tidyverse)
library(rnaturalearth)

## -------------------------------------------------------------

sf::sf_use_s2(FALSE)

## -------------------------------------------------------------
##
## Begin Section: Load in the data necessary for plotting
##
## -------------------------------------------------------------

## Define the projected coordinate system
gl.proj <- "EPSG:4326"
gl.proj <- paste(
  "+proj=lcc",
  "+lat_1=42",
  "+lat_2=48",
  "+lat_0=45",
  "+lon_0=-88",
  "+datum=NAD83",
  "+units=m",
  "+no_defs"
)
## Map Layers
patchShp <- st_read(here("./Data/MartenPatchPolygons_NoAreaThresh.shp"))
patchShp <- st_transform(patchShp, crs = gl.proj)
roi <- st_as_sf(st_as_sfc(st_bbox(patchShp)))
mpts <- read.csv(here("./Data/Individuals/dapc_dat.csv"))
mpts <- st_as_sf(mpts, coords = c("longitude.Location", "latitude.Location"), crs = 4326) |> 
  st_transform(crs = gl.proj) |> 
  filter(RecoveryArea != "DouglasCo WI")

## Full United States Map
# us.map <- st_read(here("./Data/US_Map/states.shp"))
# gl.states <- us.map |>
#   filter(STATE_NAME %in% c("Minnesota", "Michigan", "Wisconsin")) |>
#   st_transform(crs = gl.proj)
gl.states <- ne_states(country = c("united states of america", "canada"),
                       returnclass = "sf") |> filter(name %in% c("Michigan", "Wisconsin", "Minnesota", "Ontario", "Manitoba"))
gl.states <- st_transform(gl.states, crs = gl.proj)

## Great Lakes for cropping
lakes <- rnaturalearth::ne_download(scale = 50, type = "lakes", category = "physical",
                                    returnclass = "sf")

great_lakes <- lakes %>%
  filter(name %in% c("Lake Superior", "Lake Michigan", "Lake Huron", "Lake Erie", "Lake Ontario")) %>%
  st_transform(crs = gl.proj) |> 
  st_make_valid()

## -------------------------------------------------------------
##
## End Section: End data loading
##
## -------------------------------------------------------------

## -------------------------------------------------------------
##
## Begin Section: Extract Elevation for relief mapping
##
## -------------------------------------------------------------

## Bounding box for California
gl.bbox <- st_as_sf(roi)

## Add a 10km buffer for better regional view
gl.bbox <- st_buffer(gl.bbox, dist = 20000)

## Crop the state boundaries
gl.states <- st_crop(gl.states, gl.bbox)
great_lakes <- st_crop(great_lakes, gl.bbox)

## Query the elevation data at 100m resolution
gl.bbox.ele <- st_buffer(gl.bbox, dist = 50000)
gl.ele.r <- elevatr::get_elev_raster(gl.bbox.ele,
                                     z = 8,
                                     prj = gl.proj,
                                     src = "srtm15plus")

## Make the elevation data a raster and mask by CA polygon
gl.ele <- rast(gl.ele.r)
plot(gl.ele)

## Reproject to the correct PCS
gl.ele <- project(gl.ele, gl.proj)
plot(gl.ele)
gl.ele <- crop(gl.ele, vect(gl.bbox), mask = T)
plot(gl.ele)

## Make a df with the altitude
ele.df <- as.data.frame(gl.ele, xy = TRUE)
names(ele.df)[3] <- "alt"

## -------------------------------------------------------------
##
## End Section: End elevation prep
##
## -------------------------------------------------------------

## -------------------------------------------------------------
##
## Begin Section: Estimate hillshade
##
## -------------------------------------------------------------

## Calculate slope
sl.gl <- terrain(gl.ele, "slope", unit = "radians")

## Calculate apsect
asp.gl <- terrain(gl.ele, "aspect", unit = "radians")

## Multi-Hillshade
hillmulti.gl <- purrr::map(c(270, 15, 60, 330), function(dir) {
  shade(sl.gl, asp.gl,
        angle = 45,
        direction = dir,
        normalize = TRUE
  )
})

## Combine multi-hillshade
hillmulti.gl <- rast(hillmulti.gl) |> sum()
plot(hillmulti.gl, col = gray(1:100 / 100))
## -------------------------------------------------------------
##
## End Section: Hillshade calculation
##
## -------------------------------------------------------------

## -------------------------------------------------------------
##
## Begin Section: Plotting hillshade map
##
## -------------------------------------------------------------

## Make the hillshade map a df
hillmultidf <- as.data.frame(hillmulti.gl,
                             xy = TRUE)

## Sierra Map
gl.m <- ggplot() +
  list(
    geom_raster(
      data = hillmultidf,
      aes(x, y, fill = sum),
      show.legend = FALSE
    ),
    scale_fill_distiller(palette = "Greys"),
    new_scale_fill(),
    geom_raster(
      data = ele.df,
      aes(x, y, fill = alt),
      alpha = 0.7
    ),
    scale_fill_hypso_c(
      breaks = c(
        0,
        100,
        200,
        300,
        400,
        500,
        600,
        700
      ),
      palette = "nordisk-familjebok")
  ) |> blend("multiply") +
  # geom_sf(
  #   data = ca.cut,
  #   fill = "lightgray", colour = NA,
  #   alpha = 0.6
  # ) +
  geom_sf(
    data = gl.states,
    fill = NA,
    color = "black"
  ) + 
  geom_sf(
    data = great_lakes,
    fill = "#badff0",
    color = NA
  ) +
  geom_sf(
    data = patchShp,
    fill = "lightgray",
    alpha = 0.3,
    colour = "black"
  ) +
  geom_sf(
    data = mpts,
    aes(shape = "Genotyped Samples"),
    color = "black",
    size = 0.75
  ) +
  scale_shape_manual(values = 16) +  # 16 is a solid circle
  guides(
    fill = guide_colorbar(
      barwidth = 20,
      barheight = .5,
      title.position = "bottom",
      title.hjust = 0.5
    ),
    shape = guide_legend(title = NULL,
                         title.position = "bottom",
                         label.hjust = 0.5)  # This removes the title for the point legend
  ) +
  guides(fill = guide_colorsteps(
    barwidth = 20,
    barheight = .5,
    title.position = "right"
  )) +
  labs(fill = "meters") +
  coord_sf() +
  theme_void() +
  # theme(
  #   legend.position.inside = c(0.7, 0.1),
  #   legend.direction = "horizontal",
  #   legend.box = "vertical",
  #   legend.margin = margin(0, 0, 0, 0),
  #   legend.spacing = unit(0.1, "cm"),
  #   legend.box.just = "center"
  # )
  theme(
    legend.position = "bottom",
    legend.box = "vertical",
    legend.margin = margin(0, 0, 0, 0),
    legend.spacing = unit(0.1, "cm"),
    legend.box.just = "center"
  )

gl.m <- gl.m +
  ggspatial::annotation_scale(
    location = "bl",
    bar_cols = c("black", "white"),
    text_family = "serif"
  ) +
  ggspatial::annotation_north_arrow(
    location = "tr",
    which_north = "true",
    pad_x = unit(0.25, "in"),
    pad_y = unit(0.25, "in"),
    style = ggspatial::north_arrow_fancy_orienteering(
      fill = c("black", "white"),
      text_family = "serif"
    )
  )

ggsave(here("./Figures/StudyMap_V2.png"),
       gl.m,
       width = 8,
       height = 10,
       unit = "in",
       device = png,
       type = "cairo",
       bg = "white"
)


