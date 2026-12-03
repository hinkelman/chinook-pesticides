library(dplyr)

base_url <- "https://www.cdpr.ca.gov/wp-content/uploads/2026/06/"

surf_files <- c(
  "surf_water_data_1950-2009.xlsx",
  "surf_water_data_2010-2017.xlsx",
  "surf_water_data_2018-2025.xlsx",
  "surf_sediment_data_all.xlsx",
  "table_of_dpr_sampling_site_june_15_2026.xlsx"
)

temp_dir <- tempdir()

for (i in surf_files) {
  download.file(paste0(base_url, i), destfile = file.path(temp_dir, i))
}

data_types <- c("water", "sediment", "site")

read_surf <- function(pth) {
  readxl::read_xlsx(pth, skip = 1, na = c("", " ", "NA"), guess_max = 50000) |>
    janitor::clean_names()
}

surf_data <- lapply(data_types, function(x) {
  files <- list.files(path = temp_dir, pattern = x)
  lapply(files, function(f) {
    read_surf(file.path(temp_dir, f))
  }) |>
    bind_rows()
}) |>
  setNames(data_types)

if (!dir.exists("data")) {
  dir.create("data")
}

saveRDS(surf_data, file.path("data", "surf_data.rds"))
