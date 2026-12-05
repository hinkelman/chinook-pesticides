source("00_setup.R")

djfmp <- readRDS(file.path("data", "djfmp_data.rds"))

# one gear per stratum so a stratum's timing curves are comparable across years:
# Chipps Island midwater trawl (Suisun Bay) and Mossdale Kodiak trawl (Southern
# Delta) sample year-round; beach seines everywhere else. Sherwood Harbor trawls
# switch gear seasonally (KDTR Oct-Apr, MWTR Apr-Sep), so they aren't used.
stratum_gear <- data.frame(stratum = strata_levels) |>
  mutate(
    method_code = case_when(
      stratum == "Suisun Bay" ~ "MWTR",
      stratum == "Southern Delta" ~ "KDTR",
      .default = "SEIN"
    ),
    stratum = factor(stratum, levels = strata_levels)
  )

station_strata <- djfmp$sites_sf |>
  st_drop_geometry() |>
  distinct(station_code, stratum)

# stratum, water year, and week for each station-day, keeping only the chosen gear in each stratum
add_weeks <- function(data) {
  data |>
    inner_join(station_strata, by = "station_code") |>
    semi_join(stratum_gear, by = c("stratum", "method_code")) |>
    mutate(week = floor_date(sample_date, "week"))
}

# volume sampled by station-week
effort_weekly <- djfmp$effort |>
  bind_rows() |>
  add_weeks() |>
  group_by(stratum, station_code, method_code, water_year, week) |>
  summarise(volume = sum(volume))

# unmarked Chinook by station-week and run
catch_weekly <- djfmp$catch |>
  bind_rows() |>
  add_weeks() |>
  group_by(stratum, station_code, method_code, water_year, week) |>
  summarise(across(any_of(chn_runs), \(x) sum(x, na.rm = TRUE)))

# Weekly shares --------------------------------------------------------

# Gear efficiency is unknown, so CPUE is only used for relative timing: each
# week's share of a run's season, computed within a station and then averaged
# across the stratum's stations. Assumes efficiency is roughly constant within a
# season at a station.
min_station_catch <- 5 # a station needs this many fish in a run-year to contribute a timing curve

# weekly CPUE as total catch / total volume (volume-weighted), not the mean of
# daily CPUE, so small samples that happen to catch a fish don't dominate.
station_weekly <- effort_weekly |>
  left_join(catch_weekly) |>
  tidyr::pivot_longer(
    cols = any_of(chn_runs),
    names_to = "run",
    values_to = "count"
  ) |>
  group_by(stratum, station_code, run, water_year) |>
  mutate(
    count = tidyr::replace_na(count, 0),
    cpue = count / volume * 10000, # catch per 10,000 m3
    station_catch = sum(count),
    share = cpue / sum(cpue)
  ) |>
  filter(station_catch >= min_station_catch)

weekly <- station_weekly |>
  group_by(stratum, run, water_year, week) |>
  summarise(
    share = mean(share),
    catch = sum(count),
    n_stations = n()
  ) |>
  group_by(stratum, run, water_year) |>
  mutate(share = share / sum(share))

# a stratum-run-year needs enough fish and enough weeks sampled to describe timing
usable <- weekly |>
  group_by(stratum, run, water_year) |>
  summarise(
    catch = sum(catch),
    weeks = n_distinct(week)
  ) |>
  mutate(usable = catch >= 20 & weeks >= 26)

weekly <- weekly |>
  left_join(select(ungroup(usable), stratum, run, water_year, usable))

# Timing summary -------------------------------------------------------

# dates by which 10%, 50%, and 90% of each run's season had passed, per usable
# year, then the median across years
date_at <- function(week, share, p) {
  week[which(cumsum(share) >= p)[1]] + days(3) # mid-week
}

passage <- weekly |>
  filter(usable) |>
  arrange(week) |>
  group_by(stratum, run, water_year) |>
  summarise(
    q10 = date_at(week, share, 0.1),
    q50 = date_at(week, share, 0.5),
    q90 = date_at(week, share, 0.9)
  ) |>
  # day of water year so medians work across calendar years
  mutate(
    across(
      c(q10, q50, q90),
      \(x) as.integer(x - ymd(paste0(water_year - 1, "-10-01")))
    )
  ) |>
  group_by(stratum, run) |>
  summarise(
    across(c(q10, q50, q90), median),
    years = n()
  ) |>
  mutate(
    across(
      c(q10, q50, q90),
      \(x) format(ymd("2001-10-01") + x, "%b %d") # a non-leap water year for labels
    )
  ) |>
  arrange(stratum, run)

saveRDS(
  list("weekly" = weekly, "usable" = usable, "passage" = passage),
  file.path("data", "fish_timing.rds")
)

write.csv(
  usable,
  file.path("output", "fish_coverage.csv"),
  row.names = FALSE
)

write.csv(
  passage,
  file.path("output", "run_passage_dates.csv"),
  row.names = FALSE
)
