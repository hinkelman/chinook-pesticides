library(prism)
library(dplyr)
library(lubridate)
library(ggplot2)

source("00_setup.R")

prism_set_dl_dir("~/prismtmp")

# start two days early so prcp3 is complete on the first day of the study period
prcp_start <- ymd(paste0(min(water_years) - 1, "-10-01")) - days(2)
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
    stratum = rep(strata_v$Stratum, times = length(idx)),
    date = rep(ppt_dates[idx], each = nrow(strata_v)),
    prcp_mm = as.vector(as.matrix(m))
  )
}

chunks <- split(seq_along(ppt_files), water_year(ppt_dates))
prism_daily <- bind_rows(lapply(chunks, stratum_means))

# prcp3: precipitation on the day and the two days before (mm). Missing days stay missing.
prcp <- prism_daily |>
  arrange(stratum, date) |>
  group_by(stratum) |>
  tidyr::complete(date = seq(prcp_start, prcp_end, by = "day")) |>
  mutate(prcp3 = prcp_mm + lag(prcp_mm, 1) + lag(prcp_mm, 2)) |>
  ungroup() |>
  filter(date >= prcp_start + 2)

saveRDS(prcp, file.path("data", "prcp_data.rds"))

# Figure showing PRISM data for a selected date

date_sel <- ymd("2010-10-25")

f <- pd_to_file(
  prism_archive_subset(
    "ppt",
    "daily",
    dates = date_sel,
    resolution = "4km"
  )
)

r <- terra::rast(f)
strata_r <- sf::st_transform(strata_sf, terra::crs(r)) |> # polygons to the raster's CRS (NAD83 lon/lat)
  # add means to use as labels
  left_join(
    filter(prism_daily, date == date_sel),
    by = join_by(Stratum == stratum)
  )

lab <- sf::st_point_on_surface(strata_r)

# crop to the strata with a margin of a few cells so the edges show context
win <- terra::ext(terra::vect(strata_r)) + 0.05
rc <- terra::crop(r, win, snap = "out")
df <- terra::as.data.frame(rc, xy = TRUE, na.rm = TRUE) |>
  setNames(c("x", "y", "ppt"))

ggplot() +
  geom_tile(data = df, aes(x, y, fill = ppt), linewidth = 0.15) +
  geom_sf(data = strata_r, fill = NA, linewidth = 0.6, colour = "black") +
  geom_sf_label(
    data = lab,
    aes(label = paste(round(prcp_mm), "mm")),
    size = 2.5,
    label.size = 0,
    fill = alpha("white", 0.8)
  ) +
  scale_fill_viridis_c(
    option = "mako",
    direction = -1,
    name = "Precip. \n(mm)"
  ) +
  coord_sf(crs = sf::st_crs(strata_r), expand = FALSE) +
  labs(
    title = paste("PRISM daily precipitation,", format(date_sel, "%B %d, %Y")),
    x = NULL,
    y = NULL
  ) +
  theme_minimal() +
  theme(panel.grid = element_blank())

ggsave(
  "figures/prism_example_2010-10-25.png",
  width = 8,
  height = 7.5
)
