source("00_common.R")
library(webSDM);library(readxl);library(geodata);library(terra);library(igraph)
dir.create("06_JointSDM",showWarnings=FALSE)
set.seed(123);PROB_COV <- FALSE
excel_file <- "naba_filtered_five_species_aristolochia.xlsx"
df <- read_excel(excel_file)

required_cols <- c(
  "site_id", "lon", "lat", "Date", "naba_species", "NumSeen",
  "aristolochia_species_detected", "aristolochia_present",
  "aristolochia_richness", "aristolochia_records_n",
  "nearest_aristolochia_km"
)

missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
}

cat("Rows:", nrow(df), "\n")
cat("Unique sites:", length(unique(df$site_id)), "\n")
cat("Unique focal butterflies:", length(unique(df$naba_species)), "\n")
cat("Minimum NumSeen:", min(df$NumSeen, na.rm = TRUE), "\n")
cat("Maximum NumSeen:", max(df$NumSeen, na.rm = TRUE), "\n")

if (min(df$NumSeen, na.rm = TRUE) > 0) {
  message(
    "All supplied focal-butterfly rows are positive observations. ",
    "Zeros generated below are site-level non-records, not explicit survey absences."
  )
}
library(dplyr)
library(readr)
library(lubridate)

filtered_file <- "filtered_five_species.csv"
if (!file.exists(filtered_file)) {
  stop("Missing ", filtered_file,
       ". Run the phenology/mimicry master notebook first, or change filtered_file.")
}

required_sdm_keys <- c("State", "CountName", "Date", "naba_species", "NumSeen")
missing_sdm_keys <- setdiff(required_sdm_keys, names(df))
if (length(missing_sdm_keys)) {
  stop("SDM Excel sheet lacks required join columns: ",
       paste(missing_sdm_keys, collapse = ", "))
}

parse_survey_date <- function(x) {
  if (inherits(x, "Date")) return(as.Date(x))
  if (inherits(x, "POSIXt")) return(as.Date(x))
  as.Date(suppressWarnings(lubridate::parse_date_time(
    as.character(x), orders = c("ymd", "mdy", "dmy"), quiet = TRUE
  )))
}

focal_species <- c(
  "Battus philenor", "Papilio glaucus", "Papilio troilus",
  "Papilio polyxenes", "Limenitis arthemis astyanax"
)

filtered_naba <- readr::read_csv(filtered_file, show_col_types = FALSE)
required_filter_keys <- c("CircleID", "Date", "ScientificName")
missing_filter_keys <- setdiff(required_filter_keys, names(filtered_naba))
if (length(missing_filter_keys)) {
  stop("Filtered NABA CSV lacks: ", paste(missing_filter_keys, collapse = ", "))
}

eligible_keys <- filtered_naba %>%
  transmute(
    CircleID = trimws(as.character(CircleID)),
    Date = parse_survey_date(Date),
    naba_species = if_else(
      ScientificName == "Papilio polyxenes coloro",
      "Papilio polyxenes", as.character(ScientificName)
    )
  ) %>%
  filter(!is.na(Date), naba_species %in% focal_species) %>%
  distinct()

sdm_input <- df %>%
  mutate(
    State = trimws(as.character(State)),
    CountName = trimws(as.character(CountName)),
    CircleID = paste(State, CountName, sep = " :: "),
    Date = parse_survey_date(Date),
    naba_species = if_else(
      as.character(naba_species) == "Papilio polyxenes coloro",
      "Papilio polyxenes", as.character(naba_species)
    ),
    NumSeen = suppressWarnings(as.numeric(NumSeen))
  ) %>%
  filter(naba_species %in% focal_species,
         !is.na(Date), between(lubridate::year(Date), 1990L, 2023L),
         !is.na(NumSeen), NumSeen >= 0)

# Match the exact species–circle–date eligibility from the shared NABA pipeline.
# This does not re-apply party-hour thresholds to the Excel file, because the
# eligible-key table already incorporates the original effort filters.
df_sdm_filtered <- sdm_input %>%
  semi_join(eligible_keys, by = c("CircleID", "Date", "naba_species"))

unmatched_eligible <- eligible_keys %>%
  anti_join(sdm_input %>% distinct(CircleID, Date, naba_species),
            by = c("CircleID", "Date", "naba_species"))

# check duplicate keys before downstream site-level presence/absence creation.
duplicate_sdm_keys <- df_sdm_filtered %>%
  count(CircleID, Date, naba_species, name = "n_rows") %>%
  filter(n_rows > 1)

if (!nrow(df_sdm_filtered)) {
  stop("No SDM rows matched the phenology quality-filtered observations. ",
       "Check State, CountName, species names and Date formatting.")
}

sdm_summary <- df_sdm_filtered %>%
  group_by(naba_species) %>%
  summarise(
    n_rows = n(), n_circles = n_distinct(CircleID),
    n_sites = n_distinct(site_id),
    n_circle_dates = n_distinct(paste(CircleID, Date)),
    n_years = n_distinct(lubridate::year(Date)),
    .groups = "drop"
  )

cat("SDM input rows:", nrow(df), "\n")
cat("Focal rows before shared filtering:", nrow(sdm_input), "\n")
cat("Rows retained:", nrow(df_sdm_filtered), "\n")
cat("Circles retained:", n_distinct(df_sdm_filtered$CircleID), "\n")
cat("Sites retained:", n_distinct(df_sdm_filtered$site_id), "\n")
cat("Eligible NABA species–circle–dates missing from SDM sheet:",
    nrow(unmatched_eligible), "\n")
cat("Duplicated SDM species–circle–dates:", nrow(duplicate_sdm_keys), "\n")
print(sdm_summary)

if (nrow(unmatched_eligible)) {
  warning("Some eligible NABA records were not found in the SDM Excel sheet; see audit CSV.")
}

sdm_audit_dir <- "sdm_results"
dir.create(sdm_audit_dir, showWarnings = FALSE, recursive = TRUE)
readr::write_csv(sdm_summary, file.path(sdm_audit_dir, "species_filter_summary.csv"))
readr::write_csv(unmatched_eligible, file.path(sdm_audit_dir, "unmatched_eligible_keys.csv"))
readr::write_csv(duplicate_sdm_keys, file.path(sdm_audit_dir, "duplicate_sdm_keys.csv"))
readr::write_csv(df_sdm_filtered, file.path(sdm_audit_dir, "quality_filtered_sdm_rows.csv"))

# Keep original rows (and all host-plant columns), as the existing downstream
# site-table and presence/absence matrix code expects an object named `df`.
df <- df_sdm_filtered
site_ids <- sort(unique(df$site_id))

site_table <- data.frame(
  site_id = site_ids,
  lon = NA_real_,
  lat = NA_real_,
  n_surveys = NA_integer_,
  n_rows = NA_integer_
)

for (i in seq_along(site_ids)) {
  s <- site_ids[i]
  tmp <- df[df$site_id == s, , drop = FALSE]

  good_lon <- which(!is.na(tmp$lon))
  good_lat <- which(!is.na(tmp$lat))

  if (length(good_lon) == 0 || length(good_lat) == 0) {
    stop("Missing coordinates for site: ", s)
  }

  site_table$lon[i] <- tmp$lon[good_lon[1]]
  site_table$lat[i] <- tmp$lat[good_lat[1]]
  site_table$n_surveys[i] <- length(unique(tmp$Date[!is.na(tmp$Date)]))
  site_table$n_rows[i] <- nrow(tmp)
}

XY <- as.matrix(site_table[, c("lon", "lat")])
rownames(XY) <- site_table$site_id
colnames(XY) <- c("longitude", "latitude")

log_surveys <- log1p(site_table$n_surveys)
log_surveys_z <- as.numeric(scale(log_surveys))
names(log_surveys_z) <- site_table$site_id

summary(site_table$n_surveys)
host_names <- "Aristolochia_spp"

# identify logical, numeric, and common textual positive values.
host_positive <- function(x) {
  y <- tolower(trimws(as.character(x)))
  !is.na(y) & y %in% c("1", "true", "t", "yes", "y", "present")
}

host_record <- host_positive(df$aristolochia_present) |
  (!is.na(df$aristolochia_species_detected) &
     grepl("Aristolochia", as.character(df$aristolochia_species_detected),
           ignore.case = TRUE))

host_by_site <- tapply(host_record, as.character(df$site_id),
                       function(x) as.integer(any(x, na.rm = TRUE)))

Y_hosts <- matrix(
  0L,
  nrow = length(site_ids),
  ncol = 1L,
  dimnames = list(site_ids, host_names)
)
Y_hosts[, 1] <- as.integer(host_by_site[as.character(site_ids)])
Y_hosts[is.na(Y_hosts)] <- 0L

cat("Pooled Aristolochia prevalence among sites:\n")
print(round(colMeans(Y_hosts), 3))
cat("Sites with any recorded Aristolochia:", sum(Y_hosts[, 1]),
    "of", nrow(Y_hosts), "\n")

if (all(Y_hosts[, 1] == 0L) || all(Y_hosts[, 1] == 1L)) {
  stop("Pooled Aristolochia has no site-level variation; a host effect cannot be estimated.")
}
target_butterflies <- c(
  "Battus philenor",
  "Limenitis arthemis astyanax",
  "Papilio glaucus",
  "Papilio polyxenes",
  "Papilio troilus"
)

butterfly_names <- gsub(" ", "_", target_butterflies)

Y_butterflies <- matrix(
  0,
  nrow = length(site_ids),
  ncol = length(target_butterflies),
  dimnames = list(site_ids, butterfly_names)
)

for (i in seq_along(site_ids)) {
  s <- site_ids[i]

  recorded <- unique(
    df$naba_species[
      df$site_id == s &
        !is.na(df$NumSeen) &
        df$NumSeen > 0
    ]
  )

  for (j in seq_along(target_butterflies)) {
    Y_butterflies[i, j] <- as.integer(target_butterflies[j] %in% recorded)
  }
}

model_name <- "Battus_philenor"
mimic_names <- setdiff(colnames(Y_butterflies), model_name)

Y_model <- Y_butterflies[, model_name, drop = FALSE]
Y_mimics <- Y_butterflies[, mimic_names, drop = FALSE]

Y_all <- cbind(Y_hosts, Y_model, Y_mimics)

cat("Butterfly prevalence among sites:\n")
print(round(colMeans(Y_butterflies), 3))

cat("\nNumber of sites:", nrow(Y_all), "\n")
cat("Number of modeled taxa:", ncol(Y_all), "\n")
climate_dir <- "worldclim_data"
dir.create(climate_dir, showWarnings = FALSE, recursive = TRUE)

tmin_monthly <- geodata::worldclim_global(
  var = "tmin", res = 10, path = climate_dir
)
prec_monthly <- geodata::worldclim_global(
  var = "prec", res = 10, path = climate_dir
)

stopifnot(terra::nlyr(tmin_monthly) == 12L,
          terra::nlyr(prec_monthly) == 12L)

# Spatial climatologies: annual mean of monthly minima and annual precipitation sum.
tmin_annual <- terra::app(tmin_monthly, fun = mean, na.rm = TRUE)
prec_annual <- terra::app(prec_monthly, fun = sum, na.rm = TRUE)
env_raster <- c(tmin_annual, prec_annual)
names(env_raster) <- c("tmin", "prec")

site_coords <- vect(
  data.frame(
    longitude = XY[, "longitude"],
    latitude = XY[, "latitude"]
  ),
  geom = c("longitude", "latitude"),
  crs = "EPSG:4326"
)

X_clim_raw <- terra::extract(
  env_raster,
  site_coords
)[, c("tmin", "prec")]

X_clim_raw <- as.data.frame(X_clim_raw)
rownames(X_clim_raw) <- rownames(XY)

if (any(!complete.cases(X_clim_raw))) {
  stop("Missing WorldClim values were extracted for one or more sites.")
}

clim_cor <- cor(X_clim_raw)
print(round(clim_cor, 2))

high_cor <- which(
  abs(clim_cor) > 0.70 & upper.tri(clim_cor),
  arr.ind = TRUE
)

if (nrow(high_cor) > 0) {
  message("Climate pairs with |r| > 0.70:")
  for (i in seq_len(nrow(high_cor))) {
    message(
      rownames(clim_cor)[high_cor[i, 1]],
      " vs ",
      colnames(clim_cor)[high_cor[i, 2]],
      ": r = ",
      round(clim_cor[high_cor[i, 1], high_cor[i, 2]], 2)
    )
  }
}

X_clim <- as.data.frame(scale(X_clim_raw))
rownames(X_clim) <- rownames(X_clim_raw)

X_model <- cbind(
  X_clim,
  log_surveys_z = log_surveys_z[rownames(X_clim)]
)

# For ecological prediction maps, sampling effort is fixed at its standardized mean.
X_map <- X_model
X_map$log_surveys_z <- 0

stopifnot(identical(rownames(X_model), rownames(Y_all)))

env_formula <- "~ tmin + prec + log_surveys_z"
all_species <- colnames(Y_all)
S <- length(all_species)

make_graph <- function(adj) {
  graph_from_adjacency_matrix(
    adj,
    mode = "directed",
    weighted = NULL,
    diag = FALSE
  )
}

A_climate <- matrix(
  0,
  nrow = S,
  ncol = S,
  dimnames = list(all_species, all_species)
)
G_climate <- make_graph(A_climate)

A_host <- A_climate
A_host[model_name, host_names] <- 1
G_host <- make_graph(A_host)

A_full <- A_host
A_full[mimic_names, model_name] <- 1
G_full <- make_graph(A_full)

stopifnot(is_dag(G_climate))
stopifnot(is_dag(G_host))
stopifnot(is_dag(G_full))

cat("Full webSDM graph edges (consumer -> resource):\n")
print(as_edgelist(G_full))
# Effort-only baseline: same X data and graph, but climate terms excluded.
# Keeping all columns in X_model avoids formula/data mismatches during webSDM CV.
fit_effort <- trophicSDM(
  Y = Y_all,
  X = X_model,
  G = G_climate,
  env.formula = "~ log_surveys_z",
  mode = "prey",
  method = "glm",
  family = binomial(link = "logit"),
  penal = NULL
)

fit_climate <- trophicSDM(
  Y = Y_all,
  X = X_model,
  G = G_climate,
  env.formula = env_formula,
  mode = "prey",
  method = "glm",
  family = binomial(link = "logit"),
  penal = NULL
)

fit_host <- trophicSDM(
  Y = Y_all,
  X = X_model,
  G = G_host,
  env.formula = env_formula,
  mode = "prey",
  method = "glm",
  family = binomial(link = "logit"),
  penal = NULL
)

fit_full <- trophicSDM(
  Y = Y_all,
  X = X_model,
  G = G_full,
  env.formula = env_formula,
  mode = "prey",
  method = "glm",
  family = binomial(link = "logit"),
  penal = NULL
)

print(fit_full)
K <- 5
n_sites <- nrow(Y_all)

cv_partition <- sample(
  rep(seq_len(K), length.out = n_sites)
)

table(cv_partition)

cv_effort <- trophicSDM_CV(
  fit_effort,
  K = K,
  partition = cv_partition,
  prob.cov = PROB_COV,
  run.parallel = FALSE
)

cv_climate <- trophicSDM_CV(
  fit_climate,
  K = K,
  partition = cv_partition,
  prob.cov = PROB_COV,
  run.parallel = FALSE
)

cv_host <- trophicSDM_CV(
  fit_host,
  K = K,
  partition = cv_partition,
  prob.cov = PROB_COV,
  run.parallel = FALSE
)

cv_full <- trophicSDM_CV(
  fit_full,
  K = K,
  partition = cv_partition,
  prob.cov = PROB_COV,
  run.parallel = FALSE
)

pred_cv_effort <- cv_effort$meanPred[, colnames(Y_all), drop = FALSE]
pred_cv_climate <- cv_climate$meanPred[, colnames(Y_all), drop = FALSE]
pred_cv_host <- cv_host$meanPred[, colnames(Y_all), drop = FALSE]
pred_cv_full <- cv_full$meanPred[, colnames(Y_all), drop = FALSE]

eval_effort <- evaluateModelFit(
  fit_effort,
  Ynew = Y_all,
  Ypredicted = pred_cv_effort
)

eval_climate <- evaluateModelFit(
  fit_climate,
  Ynew = Y_all,
  Ypredicted = pred_cv_climate
)

eval_host <- evaluateModelFit(
  fit_host,
  Ynew = Y_all,
  Ypredicted = pred_cv_host
)

eval_full <- evaluateModelFit(
  fit_full,
  Ynew = Y_all,
  Ypredicted = pred_cv_full
)

cat("\nSampling-effort-only CV:\n")
print(eval_effort)
cat("\nClimate-only CV:\n")
print(eval_climate)

cat("\nHost-model CV:\n")
print(eval_host)

cat("\nFull interaction-model CV:\n")
print(eval_full)
metric_column <- function(tab, candidates) {
  hit <- candidates[candidates %in% colnames(tab)]
  if (length(hit) == 0) return(NULL)
  hit[1]
}

species_from_eval <- function(tab) {
  if ("species" %in% colnames(tab)) {
    return(as.character(tab$species))
  }
  rownames(tab)
}

extract_metrics <- function(tab, model_label) {
  auc_col <- metric_column(tab, c("auc", "AUC"))
  tss_col <- metric_column(tab, c("tss", "TSS"))

  if (is.null(auc_col) || is.null(tss_col)) {
    stop(
      "Could not identify AUC/TSS columns in evaluateModelFit output. Columns are: ",
      paste(colnames(tab), collapse = ", ")
    )
  }

  data.frame(
    species = species_from_eval(tab),
    model = model_label,
    AUC = as.numeric(tab[, auc_col]),
    TSS = as.numeric(tab[, tss_col]),
    stringsAsFactors = FALSE
  )
}

metric_table <- rbind(
  extract_metrics(eval_effort, "Sampling effort only"),
  extract_metrics(eval_climate, "Climate only"),
  extract_metrics(eval_host, "Host model"),
  extract_metrics(eval_full, "Full interaction")
)

print(metric_table)

# Paired, descriptive predictive improvement from adding climate (same CV folds).
climate_comparison <- metric_table %>%
  dplyr::mutate(species = gsub("_", " ", as.character(species))) %>%
  dplyr::filter(model %in% c("Sampling effort only", "Climate only")) %>%
  tidyr::pivot_wider(id_cols = species, names_from = model,
                     values_from = c(AUC, TSS), names_sep = "__") %>%
  dplyr::transmute(
    species,
    AUC_effort = .data[["AUC__Sampling effort only"]],
    AUC_climate = .data[["AUC__Climate only"]],
    TSS_effort = .data[["TSS__Sampling effort only"]],
    TSS_climate = .data[["TSS__Climate only"]],
    Delta_AUC = AUC_climate - AUC_effort,
    Delta_TSS = TSS_climate - TSS_effort
  )
print(climate_comparison)
readr::write_csv(climate_comparison,
                 "06_JointSDM/Table_Climate_Contribution.csv")

vi_groups <- list(
  Climate = c("tmin", "prec"),
  Sampling_effort = "log_surveys_z",
  Aristolochia_hosts = host_names,
  Battus_philenor = model_name
)

vi <- computeVariableImportance(
  fit_full,
  groups = vi_groups
)

print(vi)

# Convert species names to match vi column names
focal_species_vi <- gsub(" ", "_", focal_species)

# Extract focal species in the correct order
vi_focal <- vi[, focal_species_vi, drop = FALSE]

# Restore scientific names with spaces for plotting
colnames(vi_focal) <- focal_species

vi_abs <- abs(vi_focal)

vi_rel <- apply(
  vi_abs,
  2,
  function(x) {
    den <- sum(x, na.rm = TRUE)
    if (den == 0) return(rep(0, length(x)))
    x / den
  }
)

rownames(vi_rel) <- rownames(vi_focal)
colnames(vi_rel) <- colnames(vi_focal)
# ============================================================
# SAVE RESULTS AND CREATE FINAL THREE-PANEL FIGURE
# ============================================================
library(ggplot2)
library(dplyr)
library(tidyr)
if (!requireNamespace("cowplot", quietly = TRUE)) {
  stop("Please install cowplot: install.packages('cowplot')")
}

write_table(metric_table, "Table_S8_CrossValidatedAUC_TSS.csv", "06_JointSDM")
importance <- as.data.frame(as.table(vi_rel))
names(importance) <- c("Predictor", "Species", "Contribution")
write_table(importance, "Table_S9_VariableImportance.csv", "06_JointSDM")

species_keep <- c(
  "Battus philenor", "Papilio glaucus", "Papilio troilus",
  "Papilio polyxenes", "Limenitis arthemis astyanax"
)
italic_species <- function(x) parse(text = paste0("italic('", x, "')"))

importance <- importance %>%
  mutate(Species = gsub("_", " ", as.character(Species)),
         Species = factor(Species, levels = species_keep))

metric_long <- metric_table %>%
  mutate(species = gsub("_", " ", as.character(species))) %>%
  filter(species %in% species_keep) %>%
  pivot_longer(cols = c(AUC, TSS), names_to = "Metric", values_to = "Value") %>%
  mutate(
    species = factor(species, levels = species_keep),
    model = factor(model, levels = c(
      "Sampling effort only", "Climate only", "Host model", "Full interaction"
    ))
  )
stopifnot(nrow(metric_long) > 0)

predictor_colors <- c(
  Climate = "#CCBB44",
  Sampling_effort = "#4D4D4D",
  Aristolochia_hosts = "#228833",
  Battus_philenor = "#4477AA"
)
species_colors <- c(
  "Battus philenor" = "#377EB8",
  "Papilio glaucus" = "#E729C3",
  "Papilio troilus" = "#F4A300",
  "Papilio polyxenes" = "#D62728",
  "Limenitis arthemis astyanax" = "#4D9221"
)

figure_theme <- theme_bw(base_size = 18) +
  theme(
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
    panel.grid = element_blank(),
    axis.title = element_text(size = 20, colour = "black"),
    axis.text = element_text(size = 17, colour = "black"),
    axis.ticks = element_line(colour = "black", linewidth = 0.8),
    legend.title = element_text(size = 17, face = "bold"),
    legend.text = element_text(size = 15),
    plot.margin = margin(12, 12, 12, 12)
  )

# A: relative variable importance, with italicized predictor taxa.
p1 <- ggplot(importance, aes(x = Species, y = Contribution, fill = Predictor)) +
  geom_col(width = 0.72, colour = "white", linewidth = 0.4) +
  scale_fill_manual(
    values = predictor_colors,
    breaks = c("Climate", "Sampling_effort", "Aristolochia_hosts", "Battus_philenor"),
    labels = expression("Climate", "Sampling effort",
                        italic("Aristolochia") ~ "hosts", italic("Battus philenor"))
  ) +
  scale_x_discrete(labels = italic_species) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
                     expand = expansion(mult = c(0, 0))) +
  labs(x = NULL, y = "Relative absolute importance", fill = "Predictor") +
  figure_theme +
  theme(axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1, size = 18),
        legend.position = "right")

make_performance_plot <- function(metric_name, show_legend = FALSE) {
  plot_data <- filter(metric_long, Metric == metric_name)
  # TSS can be negative; don't truncate negative values.
  y_limits <- if (metric_name == "AUC") c(0, 1) else
    c(min(0, min(plot_data$Value, na.rm = TRUE)), 1)

  ggplot(plot_data, aes(x = model, y = Value, colour = species, group = species)) +
    geom_line(linewidth = 1.1) +
    geom_point(size = 4.2) +
    scale_colour_manual(values = species_colors, breaks = species_keep,
                        labels = italic_species) +
    scale_x_discrete(drop = FALSE, labels = c(
      "Sampling\neffort", "Climate\nonly", "Host\nmodel", "Full\ninteraction"
    )) +
    scale_y_continuous(limits = y_limits, breaks = pretty(y_limits, n = 5)) +
    labs(x = NULL, y = paste0("Cross-validated ", metric_name), colour = "Species") +
    figure_theme +
    theme(axis.text.x = element_text(size = 15, hjust = 0.5),
          legend.position = if (show_legend) "right" else "none",
          legend.text = element_text(size = 13),
          legend.key.size = grid::unit(0.5, "cm"))
}

p2_auc <- make_performance_plot("AUC", show_legend = FALSE)
p2_tss <- make_performance_plot("TSS", show_legend = TRUE)

bottom_row <- cowplot::plot_grid(
  p2_auc, p2_tss, labels = c("B", "C"),
  label_size = 23, label_fontface = "bold", ncol = 2,
  rel_widths = c(1, 1.4)
)
final_figure <- cowplot::plot_grid(
  p1, bottom_row, labels = c("A", ""),
  label_size = 23, label_fontface = "bold", ncol = 1,
  rel_heights = c(1.15, 1)
)
print(final_figure)

ggsave("06_JointSDM/Figure_JointSDM_ThreePanels.pdf", final_figure,
       device = grDevices::cairo_pdf, width = 17, height = 13, units = "in")
ggsave("06_JointSDM/Figure_JointSDM_ThreePanels.png", final_figure,
       width = 17, height = 13, units = "in", dpi = 400)

# Descriptive comparison plot: added predictive performance from climate.
climate_plot <- climate_comparison %>%
  pivot_longer(cols = c(Delta_AUC, Delta_TSS),
               names_to = "Metric", values_to = "Improvement") %>%
  mutate(Metric = recode(Metric, Delta_AUC = "AUC", Delta_TSS = "TSS"),
         species = factor(species, levels = rev(species_keep)))

p_climate <- ggplot(climate_plot, aes(x = Improvement, y = species)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey45") +
  geom_segment(aes(x = 0, xend = Improvement, yend = species),
               colour = "grey60", linewidth = 1) +
  geom_point(aes(colour = species), size = 4.5) +
  facet_wrap(~ Metric, scales = "free_x", nrow = 1) +
  scale_colour_manual(values = species_colors) +
  scale_y_discrete(labels = italic_species) +
  labs(x = "Change in CV score after adding climate", y = NULL) +
  figure_theme +
  theme(legend.position = "none", strip.text = element_text(size = 18))

ggsave("06_JointSDM/Figure_Climate_Contribution.pdf", p_climate,
       device = grDevices::cairo_pdf, width = 12, height = 6)