# library(readnoaa)
library(prism)
library(dplyr)
library(lubridate)

source("00_setup.R")

prism_set_dl_dir("~/prismtmp")

# start two days early so rain3 is complete on the first day of the study period
rain_start <- ymd(paste0(min(water_years) - 1, "-10-01")) - days(2)
rain_end <- ymd(paste0(max(water_years), "-09-30"))

get_prism_dailys(
  type = "ppt",
  minDate = rain_start,
  maxDate = rain_end,
  keepZip = FALSE,
  resolution = "4km"
)

prism_archive_clean(
  "ppt",
  "daily",
  minDate = rain_start,
  maxDate = rain_end,
  resolution = "4km"
)

pd <- prism_archive_subset(
  "ppt",
  "daily",
  minDate = rain_start,
  maxDate = rain_end,
  resolution = "4km"
)

ppt_files <- pd_to_file(pd)
ppt_dates <- ymd(pd_get_date(pd))

# strata in the raster's CRS (transform the polygons, not the raster, so cell values aren't resampled)
r1 <- terra::rast(ppt_files[1])
strata_v <- terra::vect(sf::st_transform(strata_sf, terra::crs(r1)))
bbox <- terra::ext(strata_v)

# Extract one water year at a time: crop each day to the strata, then take the coverage-weighted mean.
stratum_means <- function(idx) {
  rc <- terra::crop(terra::rast(ppt_files[idx]), bbox, snap = "out")
  m <- terra::extract(
    rc,
    strata_v,
    fun = mean,
    exact = TRUE,
    na.rm = TRUE,
    ID = FALSE
  )
  data.frame(
    stratum = rep(strata_v$Stratum, times = length(idx)),
    date = rep(ppt_dates[idx], each = nrow(strata_v)),
    prcp_mm = as.vector(as.matrix(m))
  )
}

chunks <- split(seq_along(ppt_files), water_year(ppt_dates))
prism_daily <- bind_rows(lapply(chunks, stratum_means))
saveRDS(prism_daily, file.path("data", "precip_data.rds")) # keep this; the rasters can go
