# PRISM day is defined as 1200 UTC-1200 UTC (e.g., 7 AM-7AM EST) and
# uses a day-ending naming convention, e.g., a day ending at 1200 UTC on 1 January is labeled 1 January
# 12:00 UTC is 4 AM PST (winter) or 5 AM PDT (summer)
# the value labeled October 25 covers about 4 AM October 24 to 4 AM October 25
# thus, date reflects previous day's precip

source("00_setup.R")

prcp_start <- ymd(paste0(min(water_years) - 1, "-10-01"))
prcp_end <- ymd(paste0(max(water_years), "-09-30"))

# downloads >20GB of data
get_prism_dailys(
  type = "ppt",
  minDate = prcp_start,
  maxDate = prcp_end,
  keepZip = FALSE,
  resolution = "4km"
)

prism_archive_clean(
  "ppt",
  "daily",
  minDate = prcp_start,
  maxDate = prcp_end,
  resolution = "4km"
)

pd <- prism_archive_subset(
  "ppt",
  "daily",
  minDate = prcp_start,
  maxDate = prcp_end,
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
    stratum = rep(strata_v$stratum, times = length(idx)),
    date = rep(ppt_dates[idx], each = nrow(strata_v)),
    prcp_mm = as.vector(as.matrix(m))
  )
}

chunks <- split(seq_along(ppt_files), water_year(ppt_dates))
prism_daily <- bind_rows(lapply(chunks, stratum_means))
saveRDS(prism_daily, file.path("data", "prism_data.rds"))
