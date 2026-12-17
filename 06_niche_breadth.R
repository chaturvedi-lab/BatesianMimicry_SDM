# Battus and mimics: climatic niche breadth, overlap, optima, and breadth (Grossman 2021)
# Updated from Pensylvanicum_Spicatum_niche_comparison_V1.R
# Requires: filtered_five_species.csv in working directory.
# R >= 4.2 recommended. Outputs are generated only when the script is run.

pkgs <- c("terra", "geodata", "ENMTools", "ggplot2", "dplyr", "tidyr")
for (p in pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    install.packages(p, type = "binary")
  }
}
invisible(lapply(pkgs, library, character.only = TRUE))


# -------- USER SETTINGS (EDIT THESE) --------
input_csv <- "filtered_five_species.csv"
out_dir <- "06_niche_results"
species_col <- "ScientificName"
lon_col <- "lon"
lat_col <- "lat"
count_col <- "NumSeen"
battus_name <- "Battus philenor"
mimic_names <- c(
  "Limenitis arthemis astyanax", "Papilio glaucus",
  "Papilio polyxenes", "Papilio troilus"
)
worldclim_resolution <- 2.5  # arc-minutes; geodata supported resolutions include 10, 5, 2.5, 0.5
study_extent <- c(-100, -67, 25, 49) # eastern North America; excludes AZ and CA
restrict_to_battus_buffer <- TRUE
battus_buffer_km <- 150 # shared modeling domain around eastern Battus occupied cells
require_shared_survey_sites <- FALSE # TRUE: only retain sites with Battus and a mimic recorded (across years)
n_background <- 2000
n_boot <- 1000              # 999+ recommended for publication
n_perm <- 1000              # 999+ recommended for publication
min_cells <- 15            # minimum distinct occupied climate cells per species
run_permutations <- TRUE   # computationally intensive
# -------------------------------------------

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
stopifnot(file.exists(input_csv))
dat <- read.csv(input_csv, check.names = FALSE)
required <- c(species_col, lon_col, lat_col, count_col)
if (!all(required %in% names(dat))) {
  stop(
    "Missing columns: ", paste(setdiff(required, names(dat)), collapse = ", "),
    "\nAvailable columns: ", paste(names(dat), collapse = ", ")
  )
}

# Treat zero counts as non-presences; retain the original counts for QC only.
# Repeated NABA visits are reduced to one presence per species per climate cell.
dat <- data.frame(
  species = trimws(as.character(dat[[species_col]])),
  lon     = as.numeric(dat[[lon_col]]),
  lat     = as.numeric(dat[[lat_col]]),
  site    = if ("CountName" %in% names(dat)) as.character(dat[["CountName"]]) else NA_character_,
  count   = as.numeric(dat[[count_col]])
)
dat <- dat[complete.cases(dat[, c("species", "lon", "lat", "count")]) &
             dat$count > 0 & dat$lon >= -180 & dat$lon <= 180 &
             dat$lat >= -90 & dat$lat <= 90, ]

selected <- c(battus_name, if (is.null(mimic_names)) setdiff(unique(dat$species), battus_name) else mimic_names)
dat <- dat[dat$species %in% selected, ]
if (!(battus_name %in% dat$species)) stop("Battus name not found. Check battus_name and species_col.")
missing_mimics <- setdiff(setdiff(selected, battus_name), unique(dat$species))
if (length(missing_mimics)) warning("Mimics absent from positive-count data: ", paste(missing_mimics, collapse = ", "))

# Optional stricter definition of sympatry: survey sites reporting both taxa.
if (require_shared_survey_sites) {
  if (all(is.na(dat$site))) stop("CountName required for shared-site restriction.")
  battus_sites <- unique(dat$site[dat$species == battus_name])
  mimic_sites <- unique(dat$site[dat$species != battus_name])
  shared_sites <- intersect(battus_sites, mimic_sites)
  dat <- dat[dat$site %in% shared_sites, ]
  if (!nrow(dat)) stop("No shared Battus/mimic survey sites in study region.")
}

# BIO6 = minimum temperature of coldest month (degrees C in WorldClim v2.1);
# BIO12 = annual precipitation (mm/year).
wc <- geodata::worldclim_global(
  var  = "bio",
  res  = worldclim_resolution,
  path = file.path(out_dir, "worldclim")
)
env <- terra::crop(wc[[c(6, 12)]], terra::ext(study_extent))
names(env) <- c("bio6", "bio12")
env <- terra::mask(env, env[[1]])

# Apply a common accessible-area mask to every species.
if (restrict_to_battus_buffer) {
  east_battus <- dat[dat$species == battus_name &
                       dat$lon >= study_extent[1] & dat$lon <= study_extent[2] &
                       dat$lat >= study_extent[3] & dat$lat <= study_extent[4], ]
  if (!nrow(east_battus)) stop("No Battus observations inside eastern study_extent.")
  battus_vect <- terra::vect(east_battus, geom = c("lon", "lat"), crs = "EPSG:4326")
  battus_m <- terra::project(battus_vect, "+proj=aeqd +lat_0=37 +lon_0=-85 +datum=WGS84 +units=m +no_defs")
  battus_zone <- terra::buffer(battus_m, width = battus_buffer_km * 1000)
  battus_zone <- terra::project(terra::aggregate(battus_zone), "EPSG:4326")
  env <- terra::mask(env, battus_zone)
}

valid_cells <- which(complete.cases(terra::values(env)))
if (length(valid_cells) < 100) stop("Too few valid WorldClim cells in study extent.")

# Presence locations: one per species per raster cell.
pts <- terra::vect(dat, geom = c("lon", "lat"), crs = "EPSG:4326")
dat$cell <- terra::cellFromXY(env, terra::crds(pts))
dat <- dat[!is.na(dat$cell) & dat$cell %in% valid_cells, ]
dat <- dat[!duplicated(dat[, c("species", "cell")]), ]
cell_data <- as.data.frame(terra::values(env))
dat$bio6 <- cell_data$bio6[dat$cell]
dat$bio12 <- cell_data$bio12[dat$cell]
dat <- dat[complete.cases(dat), ]
split_dat <- split(dat, dat$species)
split_dat <- split_dat[vapply(split_dat, nrow, integer(1)) >= min_cells]
if (!(battus_name %in% names(split_dat))) stop("Insufficient Battus occupied cells.")
if (length(split_dat) < 2) stop("Need Battus plus at least one mimic with enough occupied cells.")

# Shared background cells and common scaling
bg_cells <- sample(valid_cells, min(n_background, length(valid_cells)))
bg <- cell_data[bg_cells, c("bio6", "bio12")]
center <- colMeans(cell_data[valid_cells, c("bio6", "bio12")], na.rm = TRUE)
scale_sd <- apply(cell_data[valid_cells, c("bio6", "bio12")], 2, sd, na.rm = TRUE)
if (any(scale_sd <= 0)) stop("Climate predictor has zero variance.")

standardize <- function(x) {
  data.frame(
    t6  = (x$bio6 - center[["bio6"]]) / scale_sd[["bio6"]],
    p12 = (x$bio12 - center[["bio12"]]) / scale_sd[["bio12"]]
  )
}

fit_model <- function(pres) {
  train <- rbind(
    data.frame(y = 1, standardize(pres)),
    data.frame(y = 0, standardize(bg))
  )
  glm(y ~ t6 + p12 + I(t6^2) + I(p12^2) + t6:p12, data = train, family = binomial())
}

project_model <- function(mod) {
  terra::predict(env, mod, fun = function(model, data, ...) {
    x <- standardize(as.data.frame(data))
    as.numeric(predict(model, newdata = x, type = "response"))
  }, na.rm = TRUE)
}

metrics <- function(suit) {
  b <- ENMTools::raster.breadth(suit)
  c(B1 = as.numeric(b[["B1"]]), B2 = as.numeric(b[["B2"]]))
}

overlap <- function(a, b) {
  o <- ENMTools::raster.overlap(a, b)
  as.numeric(o$D)
}

get_prob <- function(suit) {
  x <- terra::values(suit, mat = FALSE)[valid_cells]
  x[!is.finite(x) | x < 0] <- 0
  if (sum(x) <= 0) stop("Zero suitability surface.")
  x / sum(x)
}
fast_B2 <- function(p) (1 / sum(p^2) - 1) / (length(p) - 1)
fast_D <- function(p, q) 1 - 0.5 * sum(abs(p - q))

species <- names(split_dat)
models <- lapply(split_dat, fit_model)
suit <- lapply(models, project_model)
probs <- lapply(suit, get_prob)
for (sp in species) {
  safe <- gsub("[^A-Za-z0-9]+", "_", sp)
  terra::writeRaster(suit[[sp]], file.path(out_dir, paste0("suitability_", safe, ".tif")), overwrite = TRUE)
}

point_b <- t(vapply(suit, metrics, numeric(2)))
summary_species <- data.frame(
  species = species,
  n_cells = vapply(split_dat, nrow, integer(1)),
  B1      = point_b[species, "B1"],
  B2      = point_b[species, "B2"]
)
write.csv(summary_species, file.path(out_dir, "species_Levins_B.csv"), row.names = FALSE)

pairs <- data.frame(battus = battus_name, mimic = setdiff(species, battus_name))
pairs$D <- vapply(pairs$mimic, function(sp) overlap(suit[[battus_name]], suit[[sp]]), numeric(1))
pairs$delta_B2 <- summary_species$B2[match(pairs$battus, summary_species$species)] -
  summary_species$B2[match(pairs$mimic, summary_species$species)]

# Nonparametric bootstrap
boot_B <- matrix(NA_real_, nrow = n_boot, ncol = length(species), dimnames = list(NULL, species))
boot_D <- matrix(NA_real_, nrow = n_boot, ncol = nrow(pairs))
boot_delta <- boot_D

for (i in seq_len(n_boot)) {
  bp <- lapply(split_dat, function(d) {
    d[sample.int(nrow(d), nrow(d), replace = TRUE), , drop = FALSE]
  })
  pp <- tryCatch(lapply(lapply(bp, fit_model), function(m) get_prob(project_model(m))), error = function(e) NULL)
  if (is.null(pp)) next
  boot_B[i, ] <- vapply(pp, fast_B2, numeric(1))
  for (j in seq_len(nrow(pairs))) {
    sp <- pairs$mimic[j]
    boot_D[i, j] <- fast_D(pp[[battus_name]], pp[[sp]])
    boot_delta[i, j] <- boot_B[i, battus_name] - boot_B[i, sp]
  }
  if (i %% 25 == 0) message("Bootstrap: ", i, " / ", n_boot)
}

ci <- function(x) {
  if (sum(is.finite(x)) < 10) return(c(NA_real_, NA_real_))
  unname(quantile(x, c(0.025, 0.975), na.rm = TRUE))
}
BCI <- t(apply(boot_B, 2, ci))
summary_species$B2_CI_low <- BCI[species, 1]
summary_species$B2_CI_high <- BCI[species, 2]
for (nm in c("D", "delta_B2")) {
  x <- if (nm == "D") boot_D else boot_delta
  cis <- t(apply(x, 2, ci))
  pairs[[paste0(nm, "_CI_low")]] <- cis[, 1]
  pairs[[paste0(nm, "_CI_high")]] <- cis[, 2]
}
pairs$delta_B2_CI_excludes_zero <- pairs$delta_B2_CI_low > 0 | pairs$delta_B2_CI_high < 0

# Permutation null for ENM B2 and D
perm_delta <- matrix(NA_real_, nrow = n_perm, ncol = nrow(pairs))
perm_D <- perm_delta
if (run_permutations) {
  for (j in seq_len(nrow(pairs))) {
    sp <- pairs$mimic[j]
    pooled <- rbind(split_dat[[battus_name]], split_dat[[sp]])
    nA <- nrow(split_dat[[battus_name]])
    for (i in seq_len(n_perm)) {
      idx <- sample.int(nrow(pooled), nrow(pooled), replace = FALSE)
      pp <- tryCatch({
        a <- get_prob(project_model(fit_model(pooled[idx[seq_len(nA)], , drop = FALSE])))
        b <- get_prob(project_model(fit_model(pooled[idx[-seq_len(nA)], , drop = FALSE])))
        list(a = a, b = b)
      }, error = function(e) NULL)
      if (is.null(pp)) next
      perm_delta[i, j] <- fast_B2(pp$a) - fast_B2(pp$b)
      perm_D[i, j] <- fast_D(pp$a, pp$b)
    }
    message("Permutation completed: ", sp)
  }
  pairs$p_delta_B2 <- vapply(seq_len(nrow(pairs)), function(j) {
    x <- perm_delta[, j]
    x <- x[is.finite(x)]
    (1 + sum(abs(x) >= abs(pairs$delta_B2[j]))) / (1 + length(x))
  }, numeric(1))
  pairs$p_D_divergence <- vapply(seq_len(nrow(pairs)), function(j) {
    x <- perm_D[, j]
    x <- x[is.finite(x)]
    (1 + sum(x <= pairs$D[j])) / (1 + length(x))
  }, numeric(1))
  pairs$p_delta_B2_FDR <- p.adjust(pairs$p_delta_B2, method = "BH")
  pairs$p_D_FDR <- p.adjust(pairs$p_D_divergence, method = "BH")
}

#TABLE 1 (ENM Levins B2 & Schoener's D)

format_B <- function(sp) {
x <- boot_B[, sp]
x <- x[is.finite(x)]
if (!length(x)) return(NA_character_)
sprintf("%.3f (%.3f–%.3f)", mean(x), min(x), max(x))
}
format_p <- function(p) {
if (!is.finite(p)) return(NA_character_)
if (p < 0.001) return("<0.001")
sprintf("%.3f", p)
}
Table1 <- data.frame(
"Species Pair (Battus / Mimic)" = paste(pairs$battus, pairs$mimic, sep = " / "),
"Battus Niche Breadth (Levins B2) Mean, Range" = vapply(pairs$battus, format_B, character(1)),
"Mimic Niche Breadth (Levins B2) Mean, Range" = vapply(pairs$mimic, format_B, character(1)),
"P-value (Difference in Levins B2)" = if ("p_delta_B2" %in% names(pairs)) {
vapply(pairs$p_delta_B2, format_p, character(1))
} else {
rep(NA_character_, nrow(pairs))
},
"Niche Overlap (Schoeners D)" = sprintf("%.3f", pairs$D),
check.names = FALSE
)
write.csv(Table1, file.path(out_dir, "Table1_Battus_Mimic_Niche_Comparison.csv"), row.names = FALSE, na = "")
write.csv(summary_species, file.path(out_dir, "Table1_species.csv"), row.names = FALSE)
write.csv(pairs, file.path(out_dir, "Table1_pairwise_Battus_mimics.csv"), row.names = FALSE)
write.csv(as.data.frame(boot_B), file.path(out_dir, "bootstrap_B2.csv"), row.names = FALSE)
write.csv(as.data.frame(boot_D), file.path(out_dir, "bootstrap_D.csv"), row.names = FALSE)
write.csv(as.data.frame(boot_delta), file.path(out_dir, "bootstrap_delta_B2.csv"), row.names = FALSE)
if (run_permutations) {
write.csv(as.data.frame(perm_D), file.path(out_dir, "permutation_D.csv"), row.names = FALSE)
write.csv(as.data.frame(perm_delta), file.path(out_dir, "permutation_delta_B2.csv"), row.names = FALSE)
}

==============================================================================
##GROSSMAN (2021) NICHE OPTIMA & BREADTH TABLES
##Optimum = Median; Breadth = 95th percentile - 5th percentile
==============================================================================

calc_opt_breadth <- function(x) {
x <- x[is.finite(x)]
opt <- median(x)
q <- unname(quantile(x, probs = c(0.05, 0.95), na.rm = TRUE))
breadth <- q[2] - q[1]
c(optimum = opt, breadth = breadth, q05 = q[1], q95 = q[2])
}

#1. Per-species Optima and Breadth (analogous to Table S5 in Grossman 2021)

species_niche_axes <- do.call(rbind, lapply(species, function(sp) {
d <- split_dat[[sp]]
t6  <- calc_opt_breadth(d$bio6)
p12 <- calc_opt_breadth(d$bio12)
data.frame(
Species            = sp,
Group              = ifelse(sp == battus_name, "Model (Battus)", "Mimic"),
N_Cells            = nrow(d),
BIO6_Optimum_C     = round(t6["optimum"], 2),
BIO6_Breadth_C     = round(t6["breadth"], 2),
BIO6_Range_5_95    = sprintf("%.1f to %.1f", t6["q05"], t6["q95"]),
BIO12_Optimum_mm   = round(p12["optimum"], 0),
BIO12_Breadth_mm   = round(p12["breadth"], 0),
BIO12_Range_5_95   = sprintf("%.0f to %.0f", p12["q05"], p12["q95"]),
stringsAsFactors   = FALSE
)
}))
rownames(species_niche_axes) <- NULL
write.csv(
species_niche_axes,
file.path(out_dir, "Table_Species_Optima_Breadth.csv"),
row.names = FALSE
)

#2. Table 1-style summary: Minima and Maxima of Optima & Breadths by Group

fmt_minmax <- function(vals, digits = 1) {
fmt <- paste0("(%.", digits, "f, %.", digits, "f)")
sprintf(fmt, min(vals, na.rm = TRUE), max(vals, na.rm = TRUE))
}
Table1_Optima_Breadth <- do.call(rbind, lapply(c("Model (Battus)", "Mimic"), function(grp) {
sub <- species_niche_axes[species_niche_axes$Group == grp, ]
data.frame(
Taxon_Group          = grp,
N_Taxa               = nrow(sub),
BIO6_Optimum_C       = fmt_minmax(sub$BIO6_Optimum_C, 1),
BIO6_Breadth_C       = fmt_minmax(sub$BIO6_Breadth_C, 1),
BIO12_Optimum_mm     = fmt_minmax(sub$BIO12_Optimum_mm, 0),
BIO12_Breadth_mm     = fmt_minmax(sub$BIO12_Breadth_mm, 0),
stringsAsFactors     = FALSE
)
}))
write.csv(
Table1_Optima_Breadth,
file.path(out_dir, "Table1_Style_Optima_Breadth_Summary.csv"),
row.names = FALSE
)

#3. Pairwise Permutation Tests (Battus vs. Each Mimic; Grossman 2021 Sec. 2.4)

perm_axes_results <- do.call(rbind, lapply(pairs$mimic, function(mimic_sp) {
d_bat <- split_dat[[battus_name]]
d_mim <- split_dat[[mimic_sp]]
n_bat <- nrow(d_bat)
n_tot <- n_bat + nrow(d_mim)
obs_t6_opt  <- median(d_bat$bio6) - median(d_mim$bio6)
obs_t6_brd  <- diff(quantile(d_bat$bio6, c(0.05, 0.95))) - diff(quantile(d_mim$bio6, c(0.05, 0.95)))
obs_p12_opt <- median(d_bat$bio12) - median(d_mim$bio12)
obs_p12_brd <- diff(quantile(d_bat$bio12, c(0.05, 0.95))) - diff(quantile(d_mim$bio12, c(0.05, 0.95)))
pool_t6  <- c(d_bat$bio6, d_mim$bio6)
pool_p12 <- c(d_bat$bio12, d_mim$bio12)
null_diffs <- replicate(n_perm, {
idx <- sample.int(n_tot, n_bat, replace = FALSE)
c(
t6_opt  = median(pool_t6[idx]) - median(pool_t6[-idx]),
t6_brd  = unname(diff(quantile(pool_t6[idx], c(0.05, 0.95))) - diff(quantile(pool_t6[-idx], c(0.05, 0.95)))),
p12_opt = median(pool_p12[idx]) - median(pool_p12[-idx]),
p12_brd = unname(diff(quantile(pool_p12[idx], c(0.05, 0.95))) - diff(quantile(pool_p12[-idx], c(0.05, 0.95))))
)
})
p_val <- function(null_vec, obs) (1 + sum(abs(null_vec) >= abs(obs))) / (1 + length(null_vec))
data.frame(
Species_Pair        = paste(battus_name, mimic_sp, sep = " vs. "),
Delta_BIO6_Opt_C    = round(obs_t6_opt, 2),
p_BIO6_Optimum      = format_p(p_val(null_diffs["t6_opt", ], obs_t6_opt)),
Delta_BIO6_Brd_C    = round(obs_t6_brd, 2),
p_BIO6_Breadth      = format_p(p_val(null_diffs["t6_brd", ], obs_t6_brd)),
Delta_BIO12_Opt_mm  = round(obs_p12_opt, 1),
p_BIO12_Optimum     = format_p(p_val(null_diffs["p12_opt", ], obs_p12_opt)),
Delta_BIO12_Brd_mm  = round(obs_p12_brd, 1),
p_BIO12_Breadth     = format_p(p_val(null_diffs["p12_brd", ], obs_p12_brd)),
stringsAsFactors    = FALSE
)
}))
write.csv(
perm_axes_results,
file.path(out_dir, "Table2_Style_Optima_Breadth_Permutations.csv"),
row.names = FALSE
)
cat("\n--- Per-Species Optima & Breadth (Table S5 style) ---\n")
print(species_niche_axes)
cat("\n--- Grouped Min-Max Summary (Table 1 style) ---\n")
print(Table1_Optima_Breadth)
cat("\n--- Pairwise Permutation Tests (Table 2 style) ---\n")
print(perm_axes_results)

==============================================================================
##PLOTS: Levins' B2 & Schoener's D
==============================================================================

if (!requireNamespace("scales", quietly = TRUE)) install.packages("scales")
plot_pairs <- pairs$mimic
Bplot <- do.call(rbind, lapply(plot_pairs, function(sp) {
data.frame(
mimic   = sp,
species = rep(c(battus_name, sp), each = n_boot),
group   = rep(c("Battus philenor", "Mimic"), each = n_boot),
B2      = c(boot_B[, battus_name], boot_B[, sp])
)
}))
Bplot <- Bplot[is.finite(Bplot$B2), ]
Bplot$group <- factor(Bplot$group, levels = c("Battus philenor", "Mimic"))
Bplot$mimic <- factor(Bplot$mimic, levels = plot_pairs)
p_label <- function(p) {
ifelse(is.na(p), "p = NA", ifelse(p < 0.001, "p < 0.001", paste0("p = ", formatC(p, format = "f", digits = 3))))
}
pB <- if ("p_delta_B2" %in% names(pairs)) pairs$p_delta_B2 else rep(NA_real_, nrow(pairs))
annB <- data.frame(
mimic = factor(plot_pairs, levels = plot_pairs),
label = paste0("\u0394B2 = ", sprintf("%.3f", pairs$delta_B2), "\n", p_label(pB))
)
Dplot <- do.call(rbind, lapply(seq_along(plot_pairs), function(j) {
data.frame(
mimic = plot_pairs[j],
D = c(boot_D[, j], if (run_permutations) perm_D[, j] else numeric(0)),
distribution = c(
rep("Bootstrap", n_boot),
if (run_permutations) rep("Permutation null", n_perm) else character(0)
)
)
}))
Dplot <- Dplot[is.finite(Dplot$D), ]
Dplot$mimic <- factor(Dplot$mimic, levels = plot_pairs)
pD <- if ("p_D_divergence" %in% names(pairs)) pairs$p_D_divergence else rep(NA_real_, nrow(pairs))
annD <- data.frame(
mimic = factor(plot_pairs, levels = plot_pairs),
D     = pairs$D,
label = paste0("D = ", sprintf("%.3f", pairs$D), "\n", p_label(pD))
)
theme_niche <- theme_bw(base_size = 16) +
theme(
panel.grid.major    = element_blank(),
panel.grid.minor    = element_blank(),
panel.background    = element_rect(fill = "white", color = NA),
panel.border        = element_rect(color = "black", fill = NA, linewidth = 0.8),
strip.background    = element_rect(fill = "white", color = "black", linewidth = 0.8),
strip.text          = element_text(size = 17, face = "italic", color = "black"),
axis.title          = element_text(size = 19, color = "black"),
axis.text           = element_text(size = 16, color = "black"),
axis.ticks          = element_line(color = "black"),
legend.position     = "top",
legend.justification = "right",
legend.text         = element_text(size = 15),
legend.key.size     = grid::unit(0.7, "cm"),
plot.title          = element_blank(),
plot.subtitle       = element_blank(),
panel.spacing       = grid::unit(0.25, "cm")
)
p1 <- ggplot(Bplot, aes(x = B2, fill = group, color = group)) +
geom_density(alpha = 0.30, linewidth = 1, na.rm = TRUE) +
facet_wrap(~mimic, ncol = 2, scales = "free_y") +
geom_text(
data = annB, aes(x = -Inf, y = Inf, label = label),
inherit.aes = FALSE, hjust = -0.15, vjust = 1.3, size = 5
) +
scale_fill_manual(values = c("Battus philenor" = "#2878B5", "Mimic" = "red4")) +
scale_color_manual(values = c("Battus philenor" = "#2878B5", "Mimic" = "red4")) +
scale_x_continuous(breaks = seq(0.7, 1, 0.1), expand = expansion(mult = c(0.01, 0.01))) +
coord_cartesian(xlim = c(0.7, 1)) +
labs(x = "Standardized Levins' B2", y = "Density", fill = NULL, color = NULL) +
theme_niche
p2 <- ggplot(Dplot, aes(x = D, fill = distribution, color = distribution)) +
geom_density(alpha = 0.30, linewidth = 1, na.rm = TRUE) +
geom_vline(data = annD, aes(xintercept = D), inherit.aes = FALSE, linetype = "dashed", linewidth = 0.8) +
geom_text(
data = annD, aes(x = -Inf, y = Inf, label = label),
inherit.aes = FALSE, hjust = -0.15, vjust = 1.3, size = 5
) +
facet_wrap(~mimic, ncol = 2, scales = "free_y") +
scale_fill_manual(values = c("Bootstrap" = "palegreen4", "Permutation null" = "#E69F00")) +
scale_color_manual(values = c("Bootstrap" = "palegreen4", "Permutation null" = "#E69F00")) +
  scale_x_continuous(breaks = seq(0.5, 1, 0.1), expand = expansion(mult = c(0.01, 0.01))) +
  coord_cartesian(xlim = c(0.7, 1)) +
  labs(x = "Schoener's D", y = "Density", fill = NULL, color = NULL) +
  theme_niche
ggsave(file.path(out_dir, "Levins_B2.pdf"), p1, width = 12, height = 9)
ggsave(file.path(out_dir, "Schoeners_D.pdf"), p2, width = 12, height = 9)