source("00_setup.R")

surf <- readRDS(file.path("data", "surf_data.rds"))
prism <- readRDS(file.path("data", "prism_data.rds"))

site_strata <- surf$sites_sf |>
  st_drop_geometry() |>
  distinct(site_code, stratum)

# censored response on the log10 scale (see ?cnorm): equal columns are observed
# values, different columns are an interval, and -Inf in the second column is
# left-censored at the first
water <- surf$water |>
  # Regional San's bifenthrin results at Freeport (2012-2015 and a few later)
  # come from a method ~10x more sensitive than any other program (MDL 0.0001
  # ug/L); its detections created a spurious 2012-2015 trend shared across strata
  filter(
    !(chemical_name == "bifenthrin" &
      agency == "Sacramento Regional County Sanitation District")
  ) |>
  inner_join(site_strata, by = "site_code") |>
  left_join(
    select(prism, stratum, date, prcp_mm),
    by = c("stratum", "sample_date" = "date")
  ) |>
  mutate(
    detected = status != "nondetect",
    # filtered vs. not; "Sample-type unknown" (CEDEN programs that mostly sample
    # whole water) is grouped with whole water, which has too few samples from
    # too few sites to estimate on its own
    filtered = factor(
      sample_type == "Filtered water sample",
      levels = c(FALSE, TRUE)
    ),
    date_dec = wy_dd(sample_date),
    wy_day = wy_yday(sample_date),
    lprcp = log1p(prcp_mm),
    y1 = ifelse(status == "quantified", log10(concentration_ppb), log10(mdl)),
    y2 = case_when(
      status == "quantified" ~ y1,
      status == "trace" & loq > mdl ~ log10(loq),
      status == "trace" ~ y1, # MDL = LOQ: treated as a value at the limit
      .default = -Inf
    )
  ) |>
  filter(!is.na(prcp_mm) & is.finite(y1))

# Exceedance thresholds ------------------------------------------------

# Where the typical detection limit is above the benchmark (pyrethroids),
# exceedance below the limit can't be observed, so the threshold is the median
# detection limit instead ("detectable exceedance")
thresholds <- water |>
  group_by(chemical_name) |>
  summarise(median_mdl = median(mdl, na.rm = TRUE)) |>
  mutate(
    benchmark = unname(benchmarks[chemical_name]),
    threshold = pmax(benchmark, median_mdl),
    threshold_type = ifelse(
      median_mdl > benchmark,
      "median detection limit",
      "benchmark"
    )
  )

# Models ---------------------------------------------------------------

# One censored GAM per chemical: stratum, long-term trend (not bifenthrin), season, rainfall in the
# stratum, and filtered vs. not (not imidacloprid).
# No site random effect: most sites never detect and many were sampled once, so site effects aren't identifiable.
# Strata with too few samples or detections are left out rather than estimated at -Inf.
min_samples <- 30
min_detects <- 5

fit_model <- function(chem) {
  d <- filter(water, chemical_name == chem)

  strata_n <- d |>
    group_by(stratum) |>
    summarise(n = n(), detects = sum(detected))

  keep <- filter(strata_n, n >= min_samples & detects >= min_detects)$stratum

  d <- d |>
    filter(stratum %in% keep) |>
    mutate(
      stratum = droplevels(stratum),
      filtered = droplevels(filtered)
    )

  form <- cbind(y1, y2) ~
    stratum + s(wy_day, bs = "cc", k = 8) + s(lprcp, k = 5)

  # long-term trend, except bifenthrin: its trend was unstable, driven by a few
  # samples from single programs in sparse years (2012-2015)
  if (chem != "bifenthrin") {
    form <- update(form, . ~ . + s(date_dec, k = 8))
  }

  # filtered vs. not, except imidacloprid: it dissolves, so filtration removes
  # little, and the difference mostly reflected which programs and sites sampled
  # unfiltered water
  if (chem != "imidacloprid" & nlevels(d$filtered) > 1) {
    form <- update(form, . ~ . + filtered)
  }

  knots <- list(wy_day = c(0.5, 366.5))

  m <- gam(form, family = cnorm(), data = d, method = "REML", knots = knots)

  # stability check: refit with a second optimizer and compare predictions
  m_bfgs <- gam(
    form,
    family = cnorm(),
    data = d,
    method = "REML",
    knots = knots,
    optimizer = c("outer", "bfgs")
  )

  list(
    "model" = m,
    "data" = d,
    "strata" = levels(d$stratum),
    "strata_n" = mutate(
      strata_n,
      chemical_name = chem,
      modeled = stratum %in% keep
    ),
    "sigma" = exp(m$family$getTheta()),
    "optimizer_diff" = max(abs(predict(m) - predict(m_bfgs)))
  )
}

models <- lapply(chemicals, fit_model) |>
  setNames(chemicals)

model_summary <- lapply(chemicals, function(chem) {
  fit <- models[[chem]]
  s_table <- summary(fit$model)$s.table
  data.frame(
    chemical_name = chem,
    samples = nrow(fit$data),
    detects = sum(fit$data$detected),
    strata = length(fit$strata),
    sigma = fit$sigma,
    p_trend = if ("s(date_dec)" %in% rownames(s_table)) {
      s_table["s(date_dec)", "p-value"]
    } else {
      NA
    },
    p_season = s_table["s(wy_day)", "p-value"],
    p_rain = s_table["s(lprcp)", "p-value"],
    dev_expl = summary(fit$model)$dev.expl,
    converged = fit$model$outer.info$conv,
    optimizer_diff_log10 = fit$optimizer_diff
  )
}) |>
  bind_rows() |>
  left_join(thresholds, by = "chemical_name")

saveRDS(
  list("models" = models, "thresholds" = thresholds),
  file.path("data", "pesticide_models.rds")
)

write.csv(
  model_summary,
  file.path("output", "pesticide_models.csv"),
  row.names = FALSE
)

write.csv(
  bind_rows(lapply(models, \(x) x$strata_n)),
  file.path("output", "pesticide_strata_coverage.csv"),
  row.names = FALSE
)
