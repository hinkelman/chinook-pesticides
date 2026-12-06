# Source: EDI package edi.244 ("Interagency Ecological Program: Over four decades of juvenile fish
# monitoring data from the San Francisco Estuary"), revision 17, data through 2026.
# https://portal.edirepository.org/nis/mapbrowse?scope=edi&identifier=244

# Download: since July 30, 2026 EDI's API requires an access key. Create one at
# https://auth.edirepository.org (sign in, then create an API key in your profile) and put it in
# ~/.Renviron as a line EDI_KEY=<your key>, then restart R. Never put the key in a script or share it.
# Without a key, download the files from
# the EDI portal in a browser and put them in the data folder with their original names:
#   1976-2026_DJFMP_beach_seine_fish_and_water_quality_data.csv
#   DJFMP_Site_Locations.csv

source("00_setup.R")

edi_key <- Sys.getenv("EDI_KEY") # alternatively, can replace Sys.getenv("EDI_KEY") with text string of your key

if (edi_key == "") {
  stop(
    paste0(
      "A VALID EDI ACCESS KEY IS REQUIRED FOR THIS CODE TO DOWNLOAD THE NEEDED DATA \n",
      "Please set the edi_key variable to a valid key and rerun this script"
    )
  )
}

options(HTTPUserAgent = "EDI_CodeGen")

base <- "https://pasta.lternet.edu/package/data/eml/edi/244/17/"

slugs <- c(
  "seine" = "bf2eb1ad532a76b3d5a0eb3ada50ca8f",
  "sites" = "99a038d691f27cd306ff93fdcbc03b77"
)

fetch_data <- function(slug, base_url = base, key = edi_key) {
  inurl <- paste0(base_url, slug, "?key=", key)
  infile <- tempfile()

  try(
    download.file(
      inurl,
      infile,
      method = "curl",
      extra = paste0(' -A "', getOption("HTTPUserAgent"), '"')
    )
  )

  if (is.na(file.size(infile))) {
    download.file(inurl, infile, method = "auto")
  }

  out <- janitor::clean_names(read.csv(infile))

  if (names(slugs)[slugs == slug] != "sites") {
    out <- out |>
      mutate(
        sample_date = as.Date(sample_date),
        water_year = water_year(sample_date)
      ) |>
      filter(water_year %in% water_years)
  }
  out
}

djfmp <- lapply(slugs, fetch_data) |>
  setNames(names(slugs))

djfmp_sub <- djfmp

djfmp_sub$seine <- filter(
  djfmp_sub$seine,
  gear_condition_code != 3 & volume > 0
)

sites_sf <- djfmp_sub$sites |>
  filter(
    !is.na(longitude) &
      !is.na(latitude) &
      station_code %in% djfmp_sub$seine$station_code
  ) |>
  assign_stratum(coords = c("longitude", "latitude")) |>
  filter(!is.na(stratum))

common_cols <- c(
  "location",
  "region_code",
  "station_code",
  "water_year",
  "sample_date",
  "method_code"
)

effort <- djfmp_sub$seine |>
  distinct(across(all_of(c(common_cols, "sample_time", "volume")))) |>
  summarise(volume = sum(volume), .by = all_of(common_cols))

catch <- djfmp_sub$seine |>
  filter(
    organism_code == "CHN" &
      mark_code == "None" &
      race_by_length %in% chn_runs
  ) |>
  summarise(
    count = sum(count, na.rm = TRUE),
    .by = all_of(c(common_cols, "race_by_length"))
  ) |>
  tidyr::pivot_wider(
    names_from = "race_by_length",
    values_from = "count",
    values_fill = 0
  )

saveRDS(
  list("effort" = effort, "catch" = catch, "sites_sf" = sites_sf),
  file.path("data", "djfmp_data.rds")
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
  scale_fill_brewer(name = "", type = "qual", palette = "Set3") +
  coord_sf(crs = st_crs(sites_sf), expand = TRUE) +
  theme_void()

ggsave(
  "figures/djfmp_sites.png",
  width = 6,
  height = 8,
  bg = "white"
)
