library(mgcv)

source("00_setup.R")

pm <- readRDS(file.path("data", "pesticide_models.rds"))
fish <- readRDS(file.path("data", "fish_timing.rds"))
prism <- readRDS(file.path("data", "prism_data.rds"))

set.seed(20261207)
n_draws <- 200

# every day of the study period in every stratum, with that day's rainfall in the stratum
days <- prism |>
  mutate(water_year = water_year(date)) |>
  filter(water_year %in% water_years) |>
  mutate(
    week = floor_date(date, "week"),
    date_dec = wy_dd(date),
    wy_day = wy_yday(date),
    lprcp = log1p(prcp_mm),
    filtered = factor(FALSE, levels = c(FALSE, TRUE))
  )

# Weekly chance of exceedance ------------------------------------------

# P(exceed) for each day from 200 draws of the model coefficients, then the
# weekly mean of each draw. Returns the week keys and a weeks x draws matrix.
# trend_year: if given, the long-term trend is held at that decimal date, so
# predictions vary only with stratum, season, and rainfall.
weekly_exceedance <- function(chem, trend_year = NULL) {
  fit <- pm$models[[chem]]
  threshold <- pm$thresholds$threshold[pm$thresholds$chemical_name == chem]

  grid <- days |>
    filter(stratum %in% fit$strata) |>
    mutate(stratum = factor(stratum, levels = fit$strata))

  if (!is.null(trend_year)) {
    grid$date_dec <- trend_year
  }

  X <- predict(fit$model, grid, type = "lpmatrix")
  B <- MASS::mvrnorm(n_draws, coef(fit$model), vcov(fit$model))
  mu <- X %*% t(B) # days x draws, log10 ug/L
  p <- 1 - pnorm((log10(threshold) - mu) / fit$sigma)

  rows <- grid |>
    mutate(row = row_number()) |>
    select(stratum, water_year, week, row)

  idx <- split(
    rows$row,
    interaction(rows$stratum, rows$water_year, rows$week, drop = TRUE)
  )

  list(
    "keys" = rows[vapply(idx, `[`, integer(1), 1), ] |>
      select(-row) |>
      mutate(stratum = factor(as.character(stratum), levels = strata_levels)),
    "draws" = t(
      vapply(
        idx,
        \(i) colMeans(p[i, , drop = FALSE]),
        numeric(n_draws)
      )
    )
  )
}

exceedance <- lapply(names(pm$models), weekly_exceedance) |>
  setNames(names(pm$models))

# Wet/dry years cluster in time (droughts in 2012-2016 and 2020-2022), so the
# long-term trend is confounded with water-year type. For the wet/dry
# comparison, hold the trend at the middle of the study period.
trend_mid <- mean(range(days$date_dec))

exceedance_fixed <- lapply(
  names(pm$models),
  \(chem) weekly_exceedance(chem, trend_year = trend_mid)
) |>
  setNames(names(pm$models))

weekly_p <- lapply(names(exceedance), function(chem) {
  ex <- exceedance[[chem]]
  ex$keys |>
    mutate(
      chemical_name = chem,
      p = rowMeans(ex$draws),
      p_lower = apply(ex$draws, 1, quantile, 0.025),
      p_upper = apply(ex$draws, 1, quantile, 0.975)
    )
}) |>
  bind_rows()

# Overlap --------------------------------------------------------------

# overlap = sum over weeks of (run's weekly share x weekly P(exceed)), i.e., the
# expected share of a run's time in a stratum spent in water above the
# threshold. Shares are renormalized to the weeks with predictions.
presence <- filter(fish$weekly, usable)

calc_overlap <- function(ex_list) {
  lapply(names(ex_list), function(chem) {
    ex <- ex_list[[chem]]
    presence |>
      inner_join(
        mutate(ex$keys, row = row_number()),
        by = c("stratum", "water_year", "week")
      ) |>
      group_by(stratum, run, water_year) |>
      summarise(
        {
          od <- colSums(share * ex$draws[row, , drop = FALSE]) / sum(share)
          data.frame(
            overlap = mean(od),
            overlap_lower = unname(quantile(od, 0.025)),
            overlap_upper = unname(quantile(od, 0.975))
          )
        },
        weeks = n()
      ) |>
      mutate(chemical_name = chem)
  }) |>
    bind_rows() |>
    left_join(wyt, by = "water_year")
}

overlap <- calc_overlap(exceedance)
overlap_fixed <- calc_overlap(exceedance_fixed) # trend held at trend_mid

overlap_by_stratum <- overlap |>
  group_by(chemical_name, run, stratum) |>
  summarise(
    years = n(),
    overlap = mean(overlap),
    overlap_lower = mean(overlap_lower),
    overlap_upper = mean(overlap_upper)
  )

# trend held fixed; mean across strata within each year, then across years
overlap_by_wet <- overlap_fixed |>
  group_by(chemical_name, run, water_year, wet) |>
  summarise(
    overlap = mean(overlap)
  ) |>
  group_by(chemical_name, run, wet) |>
  summarise(
    years = n(),
    overlap = mean(overlap)
  )

saveRDS(
  list(
    "overlap" = overlap,
    "overlap_fixed" = overlap_fixed,
    "trend_mid" = trend_mid,
    "weekly_p" = weekly_p
  ),
  file.path("data", "overlap.rds")
)

write.csv(
  overlap_by_stratum,
  file.path("output", "overlap_by_stratum.csv"),
  row.names = FALSE
)

write.csv(
  overlap_by_wet,
  file.path("output", "overlap_by_wet_dry.csv"),
  row.names = FALSE
)
