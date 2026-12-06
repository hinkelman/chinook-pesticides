source("00_setup.R")

set.seed(20051020)

pm <- readRDS(file.path("data", "pesticide_models.rds"))
fish <- readRDS(file.path("data", "fish_timing.rds"))
prism <- readRDS(file.path("data", "prism_data.rds"))

# every day of the study period in every stratum, with that day's rainfall in the stratum
# predictions are for an unfiltered sample
days <- prism |>
  mutate(water_year = water_year(date)) |>
  filter(water_year %in% water_years) |>
  mutate(
    date_dec = wy_dd(date),
    wy_day = wy_yday(date),
    lprcp = log1p(prcp_mm),
    filtered = factor(FALSE, levels = c(FALSE, TRUE))
  )

# Daily chance of exceedance -------------------------------------------

# P(exceed) for each day and stratum from n_draws draws of the model
# coefficients. Returns the day keys and a days x draws matrix.
daily_exceedance <- function(chem) {
  fit <- pm$models[[chem]]
  threshold <- pm$thresholds$threshold[pm$thresholds$chemical_name == chem]

  grid <- days |>
    filter(stratum %in% fit$strata) |>
    mutate(stratum = factor(stratum, levels = fit$strata))

  X <- predict(
    fit$model,
    grid,
    type = "lpmatrix"
  )
  B <- MASS::mvrnorm(n_draws, coef(fit$model), vcov(fit$model))
  mu <- X %*% t(B) # days x draws, log10 ug/L
  p <- 1 - pnorm((log10(threshold) - mu) / fit$sigma)

  list(
    "keys" = grid |>
      select(stratum, water_year, date, wy_day) |>
      mutate(stratum = factor(as.character(stratum), levels = strata_levels)),
    "draws" = p
  )
}

# Overlap --------------------------------------------------------------

# For each stratum, run, and water year: overlap = sum over days of (the run's
# daily share of its season, from its pooled timing curve) x (daily
# P(exceed)), i.e., the expected share of the run's time in the stratum spent in
# water above the threshold. Timing draw i is paired with exceedance draw i, so
# the interval includes uncertainty in both. Shares are renormalized to the
# days in the year (day 366 only exists in leap years).
calc_overlap <- function(chem, ex) {
  lapply(fish$timing, function(tm) {
    strat <- as.character(tm$keys$stratum[1])
    chn_run <- tm$keys$run[1]
    in_stratum <- as.character(ex$keys$stratum) == strat
    if (!any(in_stratum)) {
      return(NULL) # chemical not modeled in this stratum
    }

    lapply(unique(ex$keys$water_year[in_stratum]), function(y) {
      i <- which(in_stratum & ex$keys$water_year == y)

      share <- tm$draws[
        match(ex$keys$wy_day[i], tm$keys$wy_day),
        ,
        drop = FALSE
      ]

      share <- sweep(share, 2, colSums(share), "/")
      od <- colSums(share * ex$draws[i, , drop = FALSE])

      tibble(
        chemical_name = chem,
        stratum = strat,
        run = chn_run,
        water_year = y,
        overlap = mean(od),
        overlap_lower = unname(quantile(od, 0.025)),
        overlap_upper = unname(quantile(od, 0.975)),
        draws = list(od) # kept so summaries across years get proper intervals
      )
    }) |>
      bind_rows()
  }) |>
    bind_rows() |>
    mutate(stratum = factor(stratum, levels = strata_levels))
}

overlap <- list()
daily_p <- list()

for (chem in names(pm$models)) {
  ex <- daily_exceedance(chem)
  overlap[[chem]] <- calc_overlap(chem, ex)
  daily_p[[chem]] <- ex$keys |>
    mutate(
      chemical_name = chem,
      p = rowMeans(ex$draws),
      p_lower = apply(ex$draws, 1, quantile, 0.025),
      p_upper = apply(ex$draws, 1, quantile, 0.975)
    )
}

overlap <- bind_rows(overlap)
daily_p <- bind_rows(daily_p)

# Summaries ------------------------------------------------------------

# Averages across rows (years or strata) are taken draw by draw, then the 95%
# interval comes from the averaged draws. Intervals reflect uncertainty in the
# pesticide and timing models for these years; they don't treat the years
# themselves as a sample.
mean_draws <- function(draws) {
  rowMeans(do.call(cbind, draws))
}

summarise_draws <- function(draws) {
  d <- mean_draws(draws)
  tibble(
    overlap = mean(d),
    overlap_lower = unname(quantile(d, 0.025)),
    overlap_upper = unname(quantile(d, 0.975))
  )
}

overlap_by_stratum <- overlap |>
  group_by(chemical_name, run, stratum) |>
  summarise(years = n(), summarise_draws(draws))

# Rain effect ----------------------------------------------------------

# Chance a sample exceeds the threshold with no rain vs. after a storm, on one
# day inside the fall- and spring-run passage windows (March 1, mid-period
# year), for each chemical and modeled stratum. PRISM labels a day by when it
# ends (12:00 UTC), so "rain" is the 24 hours before early morning of that day.
# Computed after the overlap draws so it doesn't change them.
rain_example <- c("none" = 0, "storm" = 10) # mm; a moderate storm, well within the data
rain_date <- ymd("2018-03-01")

rain_effect <- lapply(names(pm$models), function(chem) {
  fit <- pm$models[[chem]]
  threshold <- pm$thresholds$threshold[pm$thresholds$chemical_name == chem]

  grid <- expand.grid(
    stratum = factor(fit$strata, levels = fit$strata),
    rain = names(rain_example)
  ) |>
    mutate(
      prcp_mm = rain_example[rain],
      lprcp = log1p(prcp_mm),
      date_dec = wy_dd(rain_date),
      wy_day = wy_yday(rain_date),
      filtered = factor(FALSE, levels = c(FALSE, TRUE))
    )

  X <- predict(fit$model, grid, type = "lpmatrix")
  B <- MASS::mvrnorm(n_draws, coef(fit$model), vcov(fit$model))
  p <- 1 - pnorm((log10(threshold) - X %*% t(B)) / fit$sigma)

  # rows are strata within rain level; difference storm minus none, by draw
  none <- p[grid$rain == "none", , drop = FALSE]
  storm <- p[grid$rain == "storm", , drop = FALSE]
  storm_minus_none <- storm - none

  tibble(
    chemical_name = chem,
    stratum = factor(fit$strata, levels = strata_levels),
    p_none = rowMeans(none),
    p_storm = rowMeans(storm),
    diff = rowMeans(storm_minus_none),
    diff_lower = apply(storm_minus_none, 1, quantile, 0.025),
    diff_upper = apply(storm_minus_none, 1, quantile, 0.975)
  )
}) |>
  bind_rows()

saveRDS(
  list(
    "overlap" = overlap,
    "daily_p" = daily_p,
    "rain_effect" = rain_effect
  ),
  file.path("data", "overlap.rds")
)

write.csv(
  overlap_by_stratum,
  file.path("output", "overlap_by_stratum.csv"),
  row.names = FALSE
)

write.csv(
  rain_effect,
  file.path("output", "rain_effect.csv"),
  row.names = FALSE
)
