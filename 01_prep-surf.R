source("00_setup.R")

base_url <- "https://www.cdpr.ca.gov/wp-content/uploads/2026/06/"

surf_files <- paste0("surf_water_data_", c("2010-2017", "2018-2025"), ".xlsx")

temp_dir <- tempdir()

for (i in surf_files) {
  download.file(paste0(base_url, i), destfile = file.path(temp_dir, i))
}

read_surf <- function(pth) {
  readxl::read_xlsx(pth, skip = 1, na = c("", " ", "NA"), guess_max = 50000) |>
    janitor::clean_names()
}

water <- lapply(surf_files, function(f) {
  read_surf(file.path(temp_dir, f)) |>
    mutate(
      sample_date = as.Date(sample_date),
      water_year = water_year(sample_date)
    ) |>
    filter(water_year %in% water_years & chemical_name %in% chemicals)
}) |>
  bind_rows()

sites_sf <- water |>
  select(county, site_code, site_name, latitude, longitude) |>
  distinct() |>
  filter(!is.na(longitude) & !is.na(latitude)) |>
  assign_stratum(coords = c("longitude", "latitude")) |>
  filter(!is.na(stratum))

# One row per sample, with censoring bounds.
# status: "quantified" (conc > 0), "trace" (detected between MDL and LOQ; SURF records conc = 0 with
# trace_flag), or "nondetect" (below the MDL).
water_dedup <- water |>
  filter(site_code %in% sites_sf$site_code) |>
  mutate(
    mdl = na_if(method_detection_level_ppb, -999), # -999 is a missing-value code
    loq = na_if(level_of_quantification_ppb, -999),
    mdl = coalesce(mdl, loq), # no MDL: censor at the LOQ
    status = case_when(
      concentration_ppb > 0 ~ "quantified",
      trace_flag == "t" ~ "trace",
      .default = "nondetect"
    ),
    rank = match(status, c("quantified", "trace", "nondetect"))
  ) |>
  group_by(site_code, sample_date, chemical_name) |> # not sample_type: CEDEN has some different labels from USGS samples
  mutate(has_usgs = any(data_source == "USGS")) |>
  filter(!has_usgs | data_source == "USGS") |> # same sample via CEDEN and USGS: keep USGS
  arrange(rank, desc(concentration_ppb), loq, mdl, .by_group = TRUE) |> # most informative copy first
  mutate(n_copies = n()) |>
  slice(1) |>
  ungroup() |>
  mutate(
    lower = case_when(
      status == "quantified" ~ concentration_ppb,
      status == "trace" ~ mdl,
      status == "nondetect" ~ 0
    ),
    upper = case_when(
      status == "quantified" ~ concentration_ppb,
      status == "trace" ~ loq,
      status == "nondetect" ~ mdl
    )
  ) |>
  select(-rank, -has_usgs)

saveRDS(
  list("water" = water_dedup, "sites_sf" = sites_sf),
  file.path("data", "surf_data.rds")
)

# Sites Map --------------------------------------------------------------

ggplot() +
  geom_sf(data = strata_sf, aes(fill = stratum)) +
  geom_sf(
    data = sites_sf,
    alpha = 0.8,
    shape = 21,
    color = "black",
    fill = "white"
  ) +
  scale_fill_brewer(name = "", type = "qual", palette = "Set2") +
  coord_sf(crs = st_crs(sites_sf), expand = TRUE) +
  theme_void()

ggsave(
  "figures/surf_sites.png",
  width = 6,
  height = 8,
  bg = "white"
)
