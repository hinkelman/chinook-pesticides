source("00_setup.R")

surf <- readRDS(file.path("data", "surf_data.rds"))
prism <- readRDS(file.path("data", "prism_data.rds"))
djfmp <- readRDS(file.path("data", "djfmp_data.rds"))
fish <- readRDS(file.path("data", "fish_timing.rds"))
ov <- readRDS(file.path("data", "overlap.rds"))

run_colors <- c("Winter" = "#2a78d6", "Spring" = "#1baf7a", "Fall" = "#eb6834")
chem_colors <- c(
  "Bifenthrin" = "#14213D",
  "Imidacloprid" = "#7A4FB5",
  "Diuron" = "#C24E1E"
)

# x axis in day of water year
wy_breaks <- c(1, 93, 183, 274)
wy_labels <- c("Oct", "Jan", "Apr", "Jul")

# Slide theme ----------------------------------------------------------

font_family <- "Arial"
ink <- "#14213D" # titles, strips, legend text
ink_soft <- "#3D4756" # axis text

theme_slide <- function(base_size = 15) {
  theme_minimal(base_size = base_size, base_family = font_family) +
    theme(
      plot.background = element_blank(), # transparent PNG
      text = element_text(colour = ink),
      axis.text = element_text(colour = ink_soft, size = rel(0.9)),
      axis.title = element_text(colour = ink_soft),
      strip.text = element_text(colour = ink, face = "bold", size = rel(1)),
      legend.text = element_text(colour = ink, size = rel(0.9)),
      legend.title = element_text(colour = ink, size = rel(0.95)),
      plot.title = element_text(colour = ink, face = "bold", size = rel(1.1)),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "grey80", linewidth = 0.4)
    )
}

# maps: no axes or grid, same text style
theme_slide_map <- function(base_size = 15) {
  theme_void(base_size = base_size, base_family = font_family) +
    theme(
      legend.text = element_text(colour = ink, size = rel(0.9)),
      legend.title = element_text(colour = ink, size = rel(0.95)),
      legend.key.size = unit(1.2, "lines")
    )
}

# ragg renders text and transparency the same on macOS, Windows, and Linux
save_slide <- function(file, width, height) {
  ggsave(
    file,
    width = width,
    height = height,
    dpi = 300,
    device = ragg::agg_png,
    bg = "transparent"
  )
}

# Surf Sites Map --------------------------------------------------------------

ggplot() +
  geom_sf(data = strata_sf, aes(fill = stratum)) +
  geom_sf(
    data = surf$sites_sf,
    alpha = 0.8,
    shape = 21,
    color = "black",
    fill = "white"
  ) +
  scale_fill_brewer(name = "", type = "qual", palette = "Set2") +
  coord_sf(crs = st_crs(surf$sites_sf), expand = TRUE) +
  theme_slide_map()

save_slide("figures/surf_sites.png", width = 6, height = 5)

# DJFMP Sites  -----------------------------------------------------------------

ggplot() +
  geom_sf(data = strata_sf, aes(fill = stratum)) +
  geom_sf(
    data = djfmp$sites_sf,
    alpha = 0.8,
    shape = 21,
    color = "black",
    fill = "white"
  ) +
  scale_fill_brewer(name = "", type = "qual", palette = "Set2") +
  coord_sf(crs = st_crs(djfmp$sites_sf), expand = TRUE) +
  theme_slide_map()

save_slide("figures/djfmp_sites.png", width = 6, height = 5)

# PRISM example figure --------------------------------------------------------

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
  left_join(filter(prism, date == date_sel))

lab <- sf::st_point_on_surface(strata_r)

# crop to the strata with a margin of a few cells so the edges show context
win <- terra::ext(terra::vect(strata_r)) + 0.02
rc <- terra::crop(r, win, snap = "out")
df <- terra::as.data.frame(rc, xy = TRUE, na.rm = TRUE) |>
  setNames(c("x", "y", "ppt"))

ggplot() +
  geom_tile(data = df, aes(x, y, fill = ppt), linewidth = 0.15) +
  geom_sf(data = strata_r, fill = NA, linewidth = 0.6, colour = "black") +
  geom_sf_label(
    data = lab,
    aes(label = paste(round(prcp_mm), "mm")),
    size = 12,
    size.unit = "pt",
    family = font_family,
    colour = ink,
    linewidth = 0,
    fill = alpha("white", 0.8)
  ) +
  scale_fill_viridis_c(
    option = "mako",
    direction = -1,
    name = "Precip. \n(mm)"
  ) +
  coord_sf(crs = sf::st_crs(strata_r), expand = FALSE) +
  theme_slide_map()

save_slide("figures/prism_example_2010-10-25.png", width = 4.42, height = 5.9)


# Run timing -----------------------------------------------------------

# smoothed timing curve for each run and stratum, pooled across years (04)
ggplot(
  fish$daily_share,
  aes(wy_day, share, color = run, fill = run)
) +
  geom_ribbon(
    aes(ymin = share_lower, ymax = share_upper),
    alpha = 0.15,
    color = NA
  ) +
  geom_line(linewidth = 1) +
  facet_wrap(~stratum) +
  scale_color_manual(name = "Chinook Salmon Run", values = run_colors) +
  scale_fill_manual(name = "Chinook Salmon Run", values = run_colors) +
  scale_x_continuous(breaks = wy_breaks, labels = wy_labels) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "", y = "Daily Percentage of Annual Catch") +
  theme_slide() +
  theme(
    legend.position = "inside",
    legend.position.inside = c(0.85, 0.25)
  )

save_slide("figures/run_timing.png", width = 8.4, height = 6)

# Seasonal exceedance --------------------------------------------------

exceed <- ov$daily_p |>
  filter(wy_day <= 365) |>
  group_by(chemical_name, stratum, wy_day) |>
  summarise(p = mean(p)) |>
  arrange(wy_day) |>
  group_by(chemical_name, stratum) |>
  mutate(
    # 7-day moving average; 2nd argument is weights (which are all same)
    p = as.numeric(stats::filter(p, rep(1 / 7, 7), sides = 2, circular = TRUE))
  ) |>
  ungroup() |>
  mutate(
    chemical_name = factor(
      chemical_name,
      levels = chemicals,
      labels = stringr::str_to_sentence(chemicals)
    )
  )

ggplot(exceed, aes(wy_day, p, color = stratum)) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~chemical_name, nrow = 1) +
  scale_color_brewer(name = "", type = "qual", palette = "Set2") +
  scale_x_continuous(breaks = wy_breaks, labels = wy_labels) +
  scale_y_continuous(breaks = seq(0, 1, 0.1), labels = scales::percent) +
  labs(
    x = "",
    y = "Daily Chance Sample Exceeds Threshold"
  ) +
  theme_slide() +
  theme(legend.position = "top") +
  # five regions don't fit on one line at this size
  guides(colour = guide_legend(nrow = 2, override.aes = list(linewidth = 2)))

save_slide("figures/seasonal_exceedance.png", width = 9.6, height = 6)

# Overlap --------------------------------------------------------------

# mean overlap across years with a 95% interval; years are averaged draw by
# draw before taking the interval (as in 06)
overlap_stratum <- ov$overlap |>
  group_by(chemical_name, run, stratum) |>
  summarise({
    d <- rowMeans(do.call(cbind, draws))
    tibble(
      overlap = mean(d),
      overlap_lower = unname(quantile(d, 0.025)),
      overlap_upper = unname(quantile(d, 0.975))
    )
  }) |>
  ungroup() |>
  mutate(
    chemical_name = factor(
      chemical_name,
      levels = chemicals,
      labels = stringr::str_to_sentence(chemicals)
    ),
    run = factor(run, levels = chn_runs),
    stratum = factor(stratum, levels = rev(strata_levels)),
    # the interval without its own % signs, so it fits in the cell
    label = paste0(
      scales::percent(overlap, accuracy = 1),
      "\n(",
      round(100 * overlap_lower),
      "-",
      round(100 * overlap_upper),
      ")"
    ),
    # white text on the darkest cells
    text_color = ifelse(overlap > 0.35, "white", ink)
  )

ggplot(overlap_stratum, aes(run, stratum, fill = overlap)) +
  geom_tile(color = "white", linewidth = 1) +
  geom_text(
    aes(label = label, color = text_color),
    size = 12,
    size.unit = "pt",
    family = font_family,
    lineheight = 0.9
  ) +
  scale_color_identity() +
  facet_wrap(~chemical_name, nrow = 1) +
  scale_fill_gradient(
    name = "Overlap",
    low = "#f2f0f7",
    high = "#756bb1",
    labels = scales::percent
  ) +
  labs(x = "Chinook Salmon Run", y = "") +
  theme_slide() +
  theme(panel.grid.major = element_blank()) +
  # tiles sit on a run x region grid, so the axis ticks aren't needed
  theme(axis.ticks = element_blank())

save_slide("figures/overlap.png", width = 9.6, height = 6)

# Overlap as a share of time: one stratum and run ----------------------

# grey: the run's timing curve (its time in the stratum, sums to 100%);
# colored: timing x daily chance of exceedance (the part of that time spent in
# water above the threshold). Overlap is the colored area / grey area; the label
# is the model value from 06.
example_stratum <- "Southern Delta"
example_run <- "Fall"

example <- fish$daily_share |>
  filter(stratum == example_stratum & run == example_run & wy_day <= 365) |>
  select(wy_day, share) |>
  inner_join(
    exceed |>
      filter(stratum == example_stratum) |>
      select(chemical_name, wy_day, p),
    by = "wy_day"
  ) |>
  mutate(share_exceed = share * p)

example_labels <- overlap_stratum |>
  filter(stratum == example_stratum & run == example_run) |>
  mutate(text = scales::percent(overlap, accuracy = 1))

ggplot(example, aes(wy_day)) +
  geom_area(aes(y = share), fill = "grey85") +
  geom_area(aes(y = share_exceed, fill = chemical_name)) +
  geom_text(
    data = example_labels,
    aes(
      x = 5,
      y = 0.05 * max(example$share),
      label = text,
      color = chemical_name
    ),
    hjust = 0,
    vjust = 1,
    size = 16,
    size.unit = "pt",
    family = font_family,
    fontface = "bold"
  ) +
  facet_wrap(~chemical_name, nrow = 1) +
  scale_fill_manual(values = chem_colors, guide = "none") +
  scale_colour_manual(values = chem_colors, guide = "none") +
  scale_x_continuous(breaks = wy_breaks, labels = wy_labels) +
  scale_y_continuous(breaks = seq(0, 0.02, 0.002), labels = scales::percent) +
  labs(
    x = "",
    y = "Daily Percentage of Annual Catch",
    title = paste0(example_stratum, " ", example_run, "-Run Chinook Salmon")
  ) +
  theme_slide()

save_slide("figures/overlap_area.png", width = 9.6, height = 6)

# Rain effect ----------------------------------------------------------

# chance a sample exceeds the threshold with no rain vs. after a moderate storm
# (10 mm in the previous ~24 hours), on March 1 (06)
# one panel: strata on the y axis, chemicals shifted up or down within each
# stratum so their lines don't overlap
chem_shift <- c("bifenthrin" = 0.2, "imidacloprid" = 0, "diuron" = -0.2)

rain <- ov$rain_effect |>
  mutate(
    stratum = factor(stratum, levels = rev(strata_levels)),
    y = as.numeric(stratum) + chem_shift[as.character(chemical_name)],
    chemical_name = factor(
      chemical_name,
      levels = chemicals,
      labels = stringr::str_to_sentence(chemicals)
    )
  )

ggplot(rain, aes(y = y, color = chemical_name)) +
  geom_segment(aes(x = p_none, xend = p_storm, yend = y), linewidth = 1.1) +
  geom_point(
    aes(x = p_none),
    shape = 21,
    fill = "white",
    size = 3.5,
    stroke = 1.1
  ) +
  geom_point(aes(x = p_storm), size = 3.5) +
  scale_color_manual(name = "", values = chem_colors) +
  scale_x_continuous(labels = scales::percent, breaks = seq(0, 1, 0.1)) +
  scale_y_continuous(
    breaks = seq_along(levels(rain$stratum)),
    labels = levels(rain$stratum),
    expand = expansion(add = 0.4)
  ) +
  labs(
    x = "Daily Chance Sample Exceeds Threshold",
    y = ""
  ) +
  theme_slide() +
  theme(legend.position = "top")

save_slide("figures/rain_effect.png", width = 7, height = 5)
