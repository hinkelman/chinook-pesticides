source("00_setup.R")

pm <- readRDS(file.path("data", "pesticide_models.rds"))
fish <- readRDS(file.path("data", "fish_timing.rds"))
prism <- readRDS(file.path("data", "prism_data.rds"))

set.seed(20261207)
n_draws <- 200 # must match 04_fish-timing.R; draw i of timing is paired with draw i of exceedance

# every day of the study period in every stratum, with that day's rainfall in
# the stratum and the water year's type; predictions are for an unfiltered sample
days <- prism |>
  mutate(water_year = water_year(date)) |>
  filter(water_year %in% water_years) |>
  left_join(select(wyt, water_year, wet), by = "water_year") |>
  mutate(
    date_dec = wy_dd(date),
    wy_day = wy_yday(date),
    lprcp = log1p(prcp_mm),
    filtered = factor(FALSE, levels = c(FALSE, TRUE))
  )

# Daily chance of exceedance -------------------------------------------

# P(exceed) for each day and stratum from n_draws draws of the model
# coefficients. Returns the day keys and a days x draws matrix.
# no_trend: if TRUE, the long-term trend term is left out of the predictions.
# Smooths are centered on the data, so this holds the trend at its average level
# and predictions vary only with stratum, season, and rainfall.
daily_exceedance <- function(chem, no_trend = FALSE) {
  fit <- pm$models[[chem]]
  threshold <- pm$thresholds$threshold[pm$thresholds$chemical_name == chem]

  grid <- days |>
    filter(stratum %in% fit$strata) |>
    mutate(stratum = factor(stratum, levels = fit$strata))

  # some models have no trend term (bifenthrin)
  has_trend <- "s(date_dec)" %in% sapply(fit$model$smooth, \(s) s$label)

  X <- predict(
    fit$model,
    grid,
    type = "lpmatrix",
    exclude = if (no_trend & has_trend) "s(date_dec)" else NULL
  )
  B <- MASS::mvrnorm(n_draws, coef(fit$model), vcov(fit$model))
  mu <- X %*% t(B) # days x draws, log10 ug/L
  p <- 1 - pnorm((log10(threshold) - mu) / fit$sigma)

  list(
    "keys" = grid |>
      select(stratum, water_year, wet, date, wy_day) |>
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
      w <- as.character(ex$keys$wet[i[1]])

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
        wet = w,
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

# Wet/dry years cluster in time (droughts in 2012-2016 and 2020-2022), so the
# long-term trend is confounded with water-year type. For the wet/dry
# comparison, the trend is held at its average level.

overlap <- list()
overlap_fixed <- list()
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

  ex_fixed <- daily_exceedance(chem, no_trend = TRUE)
  overlap_fixed[[chem]] <- calc_overlap(chem, ex_fixed) # trend at its average level
}

overlap <- bind_rows(overlap)
overlap_fixed <- bind_rows(overlap_fixed)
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

# trend held fixed; by stratum and year type
overlap_by_stratum_wet <- overlap_fixed |>
  group_by(chemical_name, run, stratum, wet) |>
  summarise(years = n(), summarise_draws(draws))

# trend held fixed; mean across strata within each year, then across years
overlap_year <- overlap_fixed |>
  group_by(chemical_name, run, water_year, wet) |>
  summarise(draws = list(mean_draws(draws)))

overlap_by_wet <- overlap_year |>
  group_by(chemical_name, run, wet) |>
  summarise(years = n(), summarise_draws(draws))

# wet minus dry, draw by draw, with the share of draws in which wet is higher
wet_dry_diff <- overlap_year |>
  group_by(chemical_name, run, wet) |>
  summarise(draws = list(mean_draws(draws))) |>
  group_by(chemical_name, run) |>
  summarise({
    d <- draws[[which(wet == "Wet")]] - draws[[which(wet == "Dry")]]
    tibble(
      diff = mean(d),
      diff_lower = unname(quantile(d, 0.025)),
      diff_upper = unname(quantile(d, 0.975)),
      p_wet_higher = mean(d > 0)
    )
  })

saveRDS(
  list(
    "overlap" = overlap,
    "overlap_fixed" = overlap_fixed,
    "daily_p" = daily_p
  ),
  file.path("data", "overlap.rds")
)

write.csv(
  overlap_by_stratum,
  file.path("output", "overlap_by_stratum.csv"),
  row.names = FALSE
)

write.csv(
  overlap_by_stratum_wet,
  file.path("output", "overlap_by_stratum_wet_dry.csv"),
  row.names = FALSE
)

write.csv(
  overlap_by_wet,
  file.path("output", "overlap_by_wet_dry.csv"),
  row.names = FALSE
)

write.csv(
  wet_dry_diff,
  file.path("output", "overlap_wet_minus_dry.csv"),
  row.names = FALSE
)
