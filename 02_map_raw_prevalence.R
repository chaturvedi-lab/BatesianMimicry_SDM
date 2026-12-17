# Figure 1: NABA geographic coverage, sampling history, and focal-species prevalence (Base R)
args <- commandArgs(trailingOnly = TRUE)
input_csv <- if (length(args)) args[1] else "filtered_five_species.csv"
out_dir <- if (length(args) >= 2) args[2] else "02_raw_map_prevalence"

required_pkgs <- c("dplyr", "tidyr", "maps")
missing <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  stop("Install required packages: install.packages(c(", paste(sprintf('"%s"', missing), collapse = ","), "))")
}

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(maps)
})

if (!file.exists(input_csv)) stop("Input not found: ", input_csv)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

raw <- read.csv(input_csv, check.names = FALSE, stringsAsFactors = FALSE)
first_col <- function(candidates) {
  z <- intersect(candidates, names(raw))
  if (length(z)) z[1] else NA_character_
}

sp_col    <- first_col(c("ScientificName", "naba_species", "species"))
lat_col   <- first_col(c("lat", "Lat", "latitude", "Latitude"))
lon_col   <- first_col(c("lon", "Lng", "longitude", "Longitude", "Long"))
yr_col    <- first_col(c("Year", "year"))
site_col  <- first_col(c("CircleID", "site_id", "CountName"))
count_col <- first_col(c("NumSeen", "count", "n"))

if (anyNA(c(sp_col, lat_col, lon_col, yr_col))) {
  stop("Need species, latitude, longitude, and Year columns. Found: ", paste(names(raw), collapse = ", "))
}
if (is.na(site_col)) warning("No CircleID or CountName: using rounded coordinates as site ID.")

sp_names <- c(
  "Battus philenor",
  "Limenitis arthemis astyanax",
  "Papilio glaucus",
  "Papilio polyxenes",
  "Papilio troilus"
)
sp_short <- c("B. philenor", "L. a. astyanax", "P. glaucus", "P. polyxenes", "P. troilus")
sp_expr  <- expression(
  italic("B. philenor"),
  italic("L. a. astyanax"),
  italic("P. glaucus"),
  italic("P. polyxenes"),
  italic("P. troilus")
)

species_colors <- setNames(c("royalblue", "olivedrab", "magenta", "firebrick", "orange"), sp_names)
species_shapes <- setNames(c(21, 24, 22, 23, 25), sp_names)

dat <- raw %>%
  transmute(
    species = trimws(as.character(.data[[sp_col]])),
    lat     = suppressWarnings(as.numeric(.data[[lat_col]])),
    lon     = suppressWarnings(as.numeric(.data[[lon_col]])),
    year    = suppressWarnings(as.integer(.data[[yr_col]])),
    site    = if (!is.na(site_col)) as.character(.data[[site_col]]) else paste(round(lat, 4), round(lon, 4), sep = "_"),
    count   = if (!is.na(count_col)) suppressWarnings(as.numeric(.data[[count_col]])) else 1
  ) %>%
  filter(
    species %in% sp_names,
    is.finite(lat), is.finite(lon),
    between(lat, 24, 50), between(lon, -125, -66),
    !is.na(year), !is.na(site),
    is.finite(count), count > 0
  )

if (!nrow(dat)) stop("No valid focal records after filtering.")

positive <- dat %>% distinct(site, year, species)
site_coords <- dat %>%
  group_by(site) %>%
  summarise(lon = median(lon), lat = median(lat), .groups = "drop")
site_year <- positive %>% distinct(site, year)

site_year_sp <- tidyr::crossing(site_year, species = sp_names) %>%
  left_join(positive %>% mutate(present = 1L), by = c("site", "year", "species")) %>%
  mutate(present = tidyr::replace_na(present, 0L))

annual <- site_year %>%
  count(year, name = "focal_positive_site_years") %>%
  left_join(positive %>% count(year, name = "focal_species_site_year_detections"), by = "year")

site_prev <- site_year_sp %>%
  group_by(species) %>%
  summarise(
    n_positive_site_years = sum(present),
    n_focal_positive_site_years = n(),
    prevalence = 100 * mean(present),
    .groups = "drop"
  ) %>%
  mutate(species_short = factor(sp_short[match(species, sp_names)], levels = sp_short))

wide <- site_year_sp %>% tidyr::pivot_wider(names_from = species, values_from = present)
coocc <- lapply(sp_names[-1], function(mimic) {
  mimic_detected <- wide[[mimic]] == 1L
  data.frame(
    mimic = mimic,
    mimic_positive_site_years = sum(mimic_detected),
    joint_site_years = sum(mimic_detected & wide[["Battus philenor"]] == 1L),
    pct_mimic_site_years_with_battus = if (sum(mimic_detected)) {
      100 * mean(wide[["Battus philenor"]][mimic_detected] == 1L)
    } else {
      NA_real_
    }
  )
}) %>% dplyr::bind_rows()

write.csv(site_prev, file.path(out_dir, "Figure1_site_year_prevalence.csv"), row.names = FALSE)
write.csv(annual, file.path(out_dir, "Figure1_sampling_effort_by_year.csv"), row.names = FALSE)
write.csv(coocc, file.path(out_dir, "Figure1_mimic_Battus_cooccurrence.csv"), row.names = FALSE)
write.csv(site_coords, file.path(out_dir, "Figure1_site_coordinates.csv"), row.names = FALSE)

site_species <- positive %>%
  distinct(site, species) %>%
  left_join(site_coords, by = "site") %>%
  mutate(species = factor(species, levels = sp_names)) %>%
  arrange(site, species) %>%
  group_by(site) %>%
  mutate(
    n_sp_site = n(),
    idx_site  = row_number(),
    angle     = ifelse(n_sp_site == 1, 0, 2 * pi * (idx_site - 1) / n_sp_site),
    radius    = ifelse(n_sp_site == 1, 0, 0.22),
    lon_plot  = lon + radius * cos(angle),
    lat_plot  = lat + radius * sin(angle) * 0.85
  ) %>%
  ungroup()

write.csv(
  site_species %>% select(site, species, lon, lat),
  file.path(out_dir, "Figure1_site_species_occurrences.csv"),
  row.names = FALSE
)

# ==============================================================================
# Helper function to draw the 3-panel Base R figure
# ==============================================================================
draw_figure_1 <- function() {
  # 6-column grid:
  # Top row: empty margin (0), Panel A centered across middle 4 cols (1), empty margin (0)
  # Bottom row: Panel B across left 3 cols (2), Panel C across right 3 cols (3)
  layout(
    matrix(c(
      0, 1, 1, 1, 1, 0,
      2, 2, 2, 3, 3, 3
    ), nrow = 2, byrow = TRUE),
    heights = c(1.30, 1.0)
  )
  
  par(
    cex.lab  = 2,
    cex.axis = 1.5,
    las      = 1,
    mgp      = c(3.2, 0.8, 0)
  )
  
  # ----------------------------------------------------------------------------
  # PANEL A: Geographic records of focal species (centered, transparent points)
  # ----------------------------------------------------------------------------
  par(mar = c(4.6, 5.2, 3, 1.8))
  
  plot(
    NA,
    xlim = c(-125, -66), ylim = c(24, 50),
    xaxs = "i", yaxs = "i",
    xlab = "Longitude", ylab = "Latitude"
  )
  title("A)", adj = 0, line = 1.0, cex.main=2)
  
  
  maps::map("state", add = TRUE, fill = TRUE, col = "grey95", border = "grey70", lwd = 0.7)
  
  for (sp in sp_names) {
    sub <- site_species[site_species$species == sp, ]
    points(
      sub$lon_plot, sub$lat_plot,
      pch = species_shapes[sp],
      col = adjustcolor("grey15", alpha.f = 0.35),
      bg  = adjustcolor(species_colors[sp], alpha.f = 0.42),
      cex = 2,
      lwd = 0.55
    )
  }
  
  # Legend placed inside top-right corner of map
  legend(
    "bottomright",
    inset     = c(0.015, 0.025),
    legend    = sp_expr,
    pch       = species_shapes,
    col       = "grey15",
    pt.bg     = species_colors,
    pt.cex    = 2,
    pt.lwd    = 0.8,
    cex       = 1.5,
    y.intersp = 1.20,
    bty       = "o",
    bg        = adjustcolor("white", alpha.f = 0.92),
    box.col   = "grey60",
    box.lwd   = 0.8,
    title     = expression(bold("Focal Species"))
  )
  box(lwd = 1.1)
  
  # ----------------------------------------------------------------------------
  # PANEL B: Sampling coverage through time
  # ----------------------------------------------------------------------------
  par(mar = c(4.8, 5.6, 3, 1.5))
  
  all_years <- seq(min(annual$year), max(annual$year))
  annual_full <- tibble(year = all_years) %>%
    left_join(annual, by = "year") %>%
    mutate(focal_positive_site_years = tidyr::replace_na(focal_positive_site_years, 0L))
  
  bp_time <- barplot(
    annual_full$focal_positive_site_years,
    col    = "#5E8A98",
    border = "white",
    space  = 0.1,
    ylim   = c(0, max(annual_full$focal_positive_site_years) * 1.10),
    ylab   = "Site-years with \u22651 focal species",
    xlab   = "Year",
    axes   = TRUE
  )
  title("B)", adj = 0, line = 1.0, cex.main=2)
  
  
  tick_years <- pretty(all_years)
  tick_idx <- match(tick_years, annual_full$year)
  valid_ticks <- !is.na(tick_idx)
  axis(1, at = bp_time[tick_idx[valid_ticks]], labels = tick_years[valid_ticks])
  box(lwd = 1.1)
  
  # ----------------------------------------------------------------------------
  # PANEL C: Focal-species reporting frequency
  # ----------------------------------------------------------------------------
  par(mar = c(4.8, 13.5, 3, 3.2))
  
  prev_ordered <- site_prev[match(rev(sp_names), site_prev$species), ]
  rev_expr <- rev(sp_expr)
  rev_cols <- species_colors[rev(sp_names)]
  
  bp_freq <- barplot(
    prev_ordered$prevalence,
    horiz     = TRUE,
    col       = rev_cols,
    border    = NA,
    xlim      = c(0, 114),
    names.arg = rev_expr,
    cex.names = 1.80,
    xlab      = "% of focal-positive site-years"
  )
  title("C)", adj = 0, line = 1.0, cex.main=2)
  
  text(
    x      = prev_ordered$prevalence + 1.8,
    y      = bp_freq,
    labels = sprintf("%.1f%%", prev_ordered$prevalence),
    pos    = 4,
    cex    = 1.35,
    font   = 2,
    xpd    = TRUE
  )
  box(lwd = 1.1)
}

# Save high-resolution PDF and PNG outputs
pdf(file.path(out_dir, "Figure1_NABA_sampling_prevalence.pdf"), width = 14, height = 10.5)
draw_figure_1()
dev.off()
