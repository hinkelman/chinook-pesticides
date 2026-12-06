source("00_setup.R")

djfmp <- readRDS(file.path("data", "djfmp_data.rds"))

set.seed(20261207)
n_draws <- 200

station_strata <- djfmp$sites_sf |>
  st_drop_geometry() |>
  distinct(station_code, stratum)

# Station-days ---------------------------------------------------------

# catch by run and volume sampled for every station-day
# station-days with no Chinook of a run get zero
station_days <- djfmp$effort |>
  left_join(
    djfmp$catch,
    by = c(
      "location",
      "region_code",
      "station_code",
      "water_year",
      "sample_date",
      "method_code"
    )
  ) |>
  inner_join(station_strata, by = "station_code") |>
  tidyr::pivot_longer(
    any_of(chn_runs),
    names_to = "run",
    values_to = "count"
  ) |>
  mutate(
    count = tidyr::replace_na(count, 0),
    wy_day = wy_yday(sample_date),
    station_code = factor(station_code)
  )

# Which stratum-run combinations can support a curve -------------------

# one timing curve per stratum and run, pooled across water years; a stratum-run
# gets a curve only with enough fish across enough years
min_fish <- 50
min_years <- 3

coverage <- station_days |>
  group_by(stratum, run, water_year) |>
  summarise(fish = sum(count)) |>
  group_by(stratum, run) |>
  summarise(
    years_with_fish = sum(fish > 0),
    fish = sum(fish)
  ) |>
  mutate(enough = fish >= min_fish & years_with_fish >= min_years)

modeled <- coverage |>
  filter(enough) |>
  select(stratum, run)

# Timing models --------------------------------------------------------

# Catch per volume over the water year, one GAM per stratum and run: a cyclic
# smooth of day of water year (pooled across years), a station random effect
# (absorbs differences in catchability among stations, which cancel when the
# curve is turned into shares), and volume as an offset. Negative binomial for
# overdispersed counts with many zeros. Gear efficiency is assumed constant
# within a season at a station, so the curve describes relative timing only.
fit_timing <- function(strat, chn_run) {
  d <- station_days |>
    filter(stratum == strat & run == chn_run) |>
    mutate(station_code = droplevels(station_code))

  form <- count ~ s(wy_day, bs = "cc", k = 10) + offset(log(volume))

  if (nlevels(d$station_code) > 1) {
    form <- update(form, . ~ . + s(station_code, bs = "re"))
  }

  gam(
    form,
    family = nb(),
    data = d,
    method = "REML",
    knots = list(wy_day = c(0.5, 366.5))
  )
}

# Daily share of each run's season from n_draws draws of the model
# coefficients. Station effects are left out, so the curve is for a
# typical station; the offset is constant, so it cancels when normalized.
timing_draws <- function(m, strat, chn_run) {
  grid <- data.frame(wy_day = 1:366, volume = 1)

  # any station works as a placeholder; its random effect is excluded below
  if ("station_code" %in% names(m$model)) {
    grid$station_code <- factor(
      levels(m$model$station_code)[1],
      levels = levels(m$model$station_code)
    )
  }

  re_term <- intersect("s(station_code)", sapply(m$smooth, \(s) s$label))
  X <- predict(
    m,
    grid,
    type = "lpmatrix",
    exclude = if (length(re_term) > 0) re_term else NULL
  )
  B <- MASS::mvrnorm(n_draws, coef(m), vcov(m))
  rate <- exp(X %*% t(B)) # days x draws, relative catch per volume

  # normalize so every draw's curve sums to 1
  share <- sweep(rate, 2, colSums(rate), "/")

  list(
    "keys" = grid |>
      select(wy_day) |>
      mutate(
        stratum = factor(strat, levels = strata_levels),
        run = chn_run
      ),
    "draws" = share
  )
}

models <- lapply(seq_len(nrow(modeled)), function(i) {
  fit_timing(modeled$stratum[i], modeled$run[i])
}) |>
  setNames(paste(modeled$stratum, modeled$run, sep = " | "))

timing <- lapply(seq_len(nrow(modeled)), function(i) {
  timing_draws(models[[i]], modeled$stratum[i], modeled$run[i])
}) |>
  setNames(names(models))

# mean daily share with 95% interval, for figures
daily_share <- lapply(timing, function(tm) {
  tm$keys |>
    mutate(
      share = rowMeans(tm$draws),
      share_lower = apply(tm$draws, 1, quantile, 0.025),
      share_upper = apply(tm$draws, 1, quantile, 0.975)
    )
}) |>
  bind_rows() |>
  mutate(run = factor(run, levels = chn_runs))

# Timing summary -------------------------------------------------------

# dates by which 10%, 50%, and 90% of each run's season has passed, from the
# mean curve (day 366 only exists in leap years, so it's dropped here)
day_at <- function(wy_day, share, p) {
  wy_day[which(cumsum(share) / sum(share) >= p)[1]]
}

passage <- daily_share |>
  filter(wy_day <= 365) |>
  arrange(wy_day) |>
  group_by(stratum, run) |>
  summarise(
    q10 = day_at(wy_day, share, 0.1),
    q50 = day_at(wy_day, share, 0.5),
    q90 = day_at(wy_day, share, 0.9)
  ) |>
  mutate(
    across(
      c(q10, q50, q90),
      \(x) format(ymd("2001-10-01") + x - 1, "%b %d") # a non-leap water year for labels
    )
  ) |>
  arrange(stratum, run)

model_summary <- lapply(seq_len(nrow(modeled)), function(i) {
  m <- models[[i]]
  data.frame(
    stratum = modeled$stratum[i],
    run = modeled$run[i],
    station_days = nrow(m$model),
    stations = if ("station_code" %in% names(m$model)) {
      nlevels(droplevels(m$model$station_code))
    } else {
      1
    },
    dev_expl = summary(m)$dev.expl,
    converged = m$outer.info$conv
  )
}) |>
  bind_rows()

saveRDS(
  list(
    "timing" = timing,
    "daily_share" = daily_share,
    "coverage" = coverage,
    "passage" = passage,
    "models" = models
  ),
  file.path("data", "fish_timing.rds")
)

write.csv(coverage, file.path("output", "fish_coverage.csv"), row.names = FALSE)

write.csv(
  passage,
  file.path("output", "run_passage_dates.csv"),
  row.names = FALSE
)

write.csv(
  model_summary,
  file.path("output", "timing_models.csv"),
  row.names = FALSE
)
