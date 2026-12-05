library(sf)
library(dplyr)
library(lubridate)
library(ggplot2)

dirs <- c("data", "output", "figures")

for (d in dirs) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

chn_runs <- c("Winter", "Spring", "Fall")
chemicals <- c("bifenthrin", "imidacloprid", "diuron")

# lowest US EPA aquatic life benchmarks (ug/L) as tabulated by DPR
# (Study 321 2024 report, Table 1); all three are freshwater invertebrate chronic
benchmarks <- c(
  "bifenthrin" = 0.00005,
  "imidacloprid" = 0.01,
  "diuron" = 0.83
)

water_years <- 2011L:2024L
wyt <- read.csv(
  "https://raw.githubusercontent.com/EnvironmentalScienceAssociates/esaRmisc/master/data-raw/WaterYearType.csv"
) |>
  # using Sacramento indices
  select(water_year = WaterYear, wyt = SAC) |>
  filter(water_year %in% water_years) |>
  mutate(wet = ifelse(wyt %in% c("W", "AN"), "Wet", "Dry"))

strata_levels <- c(
  "Cache Slough/Liberty Island",
  "Sac Deep Water Shipping Channel",
  "Upper Sacramento",
  "Eastern Delta",
  "Southern Delta",
  "Lower San Joaquin",
  "Lower Sacramento",
  "Suisun Bay"
)

strata_sf <- deltamapr::R_EDSM_Strata_1718P1 |>
  rename(stratum = Stratum) |>
  filter(!stratum %in% c("Suisun Marsh", "Western Delta")) |>
  mutate(stratum = factor(stratum, levels = strata_levels))
crs_m <- st_crs(strata_sf)

# Functions --------------------------------------------------------------

# assign points (lon/lat, WGS84) to strata_sf; NA if outside every stratum
assign_stratum <- function(data, coords) {
  st_as_sf(data, coords = coords, crs = 4326) |>
    st_transform(crs_m) |>
    st_join(strata_sf, join = st_within)
}

water_year <- function(x) {
  x_lt <- as.POSIXlt(x)
  x_lt$year + 1900L + ifelse(x_lt$mon + 1L >= 10L, 1L, 0L)
}

wy_yday <- function(x) {
  if (any(is.numeric(x))) {
    stop("x must be date-time object or character string in unambiguous format")
  }

  is_leap_year <- function(year) {
    year %% 400 == 0 | (year %% 4 == 0 & year %% 100 != 0)
  }

  x_lt <- as.POSIXlt(x)
  x_lt$yday +
    ifelse(
      x_lt$mon + 1L < 10L,
      93,
      ifelse(is_leap_year(x_lt$year + 1900L), -273, -272)
    )
}

# decimal water year: the integer part is the water year and October 1 is .000,
# e.g., 2011-04-01 (WY2011) is 2011.499
wy_dd <- function(x) {
  wy <- water_year(x)
  wy + (wy_yday(x) - 1) / ifelse(leap_year(wy), 366, 365)
}
