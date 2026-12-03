dirs <- c("data", "output", "figures")

for (d in dirs) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

water_years <- 2011L:2024L

wyt <- read.csv(
  "https://raw.githubusercontent.com/EnvironmentalScienceAssociates/esaRmisc/master/data-raw/WaterYearType.csv"
) |>
  # using Sacramento indices
  dplyr::select(water_year = WaterYear, wyt = SAC) |>
  dplyr::filter(water_year %in% water_years) |>
  dplyr::mutate(wet = ifelse(wyt %in% c("W", "AN"), "Wet", "Dry"))

strata_sf <- deltamapr::R_EDSM_Strata_1718P1
crs_m <- sf::st_crs(strata_sf)

# Functions --------------------------------------------------------------

# assign points (lon/lat, WGS84) to strata_sf; NA if outside every stratum
assign_stratum <- function(data, coords) {
  sf::st_as_sf(data, coords = coords, crs = 4326) |>
    sf::st_transform(crs_m) |>
    sf::st_join(strata_sf, join = sf::st_within)
}

water_year <- function(x) {
  x_lt <- as.POSIXlt(x)
  x_lt$year + 1900L + ifelse(x_lt$mon + 1L >= 10L, 1L, 0L)
}
