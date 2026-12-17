# ============================================================
# Add pooled Aristolochia occurrence information to the
# five-species NABA dataset for joint species distribution models.
#
# Input:  filtered_five_species.csv
# Output: naba_filtered_five_species_aristolochia.xlsx
#
# Requires lat/lon (or Lat/Lng) in the input CSV.
# Searches research-grade iNaturalist observations within 25 km
# of each unique NABA sampling location.
# ============================================================

# Install once if needed:
# install.packages(c("dplyr", "tidyr", "purrr", "readr", "httr2",
#                    "geosphere", "writexl", "tibble"))

library(dplyr)
library(tidyr)
library(purrr)
library(readr)
library(httr2)
library(geosphere)
library(writexl)
library(tibble)

# ----------------------------
# 1. Settings
# ----------------------------
input_file  <- "filtered_five_species.csv"
output_file <- "naba_filtered_five_species_aristolochia.xlsx"
search_radius_km <- 25
request_pause_seconds <- 0.5
page_size <- 200
max_pages_per_species_site <- 10  # Warn if the limit is reached.

target_butterflies <- c(
  "Battus philenor",
  "Limenitis arthemis astyanax",
  "Papilio glaucus",
  "Papilio polyxenes",
  "Papilio troilus"
)

aristolochia_species <- c(
  "Aristolochia californica",
  "Aristolochia watsonii",
  "Aristolochia erecta",
  "Aristolochia reticulata",
  "Aristolochia serpentaria",
  "Aristolochia tomentosa",
  "Aristolochia macrophylla"
)

# ----------------------------
# 2. Read the already-filtered NABA data
# ----------------------------
if (!file.exists(input_file)) {
  stop("Cannot find '", input_file, "' in the working directory: ", getwd())
}

naba <- readr::read_csv(input_file, show_col_types = FALSE)

# Accept both new filtered-data column names and older NABA names.
if (!"naba_species" %in% names(naba) && "ScientificName" %in% names(naba)) {
  naba <- rename(naba, naba_species = ScientificName)
}
if (!"lat" %in% names(naba) && "Lat" %in% names(naba)) {
  naba <- rename(naba, lat = Lat)
}
if (!"lon" %in% names(naba) && "Lng" %in% names(naba)) {
  naba <- rename(naba, lon = Lng)
}
if (!"lon" %in% names(naba) && "Long" %in% names(naba)) {
  naba <- rename(naba, lon = Long)
}

required <- c("naba_species", "lat", "lon")
missing_cols <- setdiff(required, names(naba))
if (length(missing_cols)) {
  stop("Input CSV is missing: ", paste(missing_cols, collapse = ", "),
       ". Re-export filtered_five_species.csv with lat and lon.")
}

# Preserve the existing phenology filters; do not redo temporal/geographic filters.
naba <- naba %>%
  mutate(
    lat = suppressWarnings(as.numeric(lat)),
    lon = suppressWarnings(as.numeric(lon))
  ) %>%
  filter(
    naba_species %in% target_butterflies,
    is.finite(lat), is.finite(lon),
    between(lat, -90, 90),
    between(lon, -180, 180)
  )

if (!nrow(naba)) stop("No valid butterfly observations with coordinates.")

# A site is identified by its unique coordinate pair; this avoids
# requiring CountName or CircleID to be present in every input file.
sites <- naba %>%
  distinct(lat, lon) %>%
  arrange(lat, lon) %>%
  mutate(site_id = row_number()) %>%
  select(site_id, lat, lon)

message("Retained ", nrow(naba), " butterfly records at ",
        nrow(sites), " unique coordinate sites.")

# ----------------------------
# 3. Download iNaturalist occurrences, with pagination
# ----------------------------
`%||%` <- function(x, y) if (is.null(x)) y else x

empty_matches <- function() {
  tibble(
    aristolochia_species = character(),
    inat_id = character(),
    observed_on = character(),
    latitude = double(),
    longitude = double(),
    quality_grade = character()
  )
}

get_inat_aristolochia <- function(lat, lon, radius_km, species_name) {
  collected <- list()
  for (page in seq_len(max_pages_per_species_site)) {
    response <- httr2::request("https://api.inaturalist.org/v1/observations") %>%
      httr2::req_url_query(
        taxon_name = species_name,
        lat = lat, lng = lon, radius = radius_km,
        quality_grade = "research",
        geo = "true",
        per_page = page_size,
        page = page
      ) %>%
      httr2::req_user_agent("NABA-Aristolochia-matching/2.0") %>%
      httr2::req_retry(max_tries = 3) %>%
      httr2::req_perform()

    dat <- httr2::resp_body_json(response, simplifyVector = FALSE)
    records <- dat$results
    if (length(records) == 0) break

    page_tbl <- purrr::map_dfr(records, function(rec) {
      coords <- rec$geojson$coordinates
      if (is.null(coords) || length(coords) < 2) return(empty_matches())
      tibble(
        aristolochia_species = as.character(rec$taxon$name %||% species_name),
        inat_id = as.character(rec$id),
        observed_on = as.character(rec$observed_on %||% NA_character_),
        latitude = suppressWarnings(as.numeric(coords[[2]])),
        longitude = suppressWarnings(as.numeric(coords[[1]])),
        quality_grade = as.character(rec$quality_grade %||% NA_character_)
      )
    })
    collected[[length(collected) + 1L]] <- page_tbl
    Sys.sleep(request_pause_seconds)

    if (length(records) < page_size) break
    if (page == max_pages_per_species_site) {
      warning("Reached max_pages_per_species_site for ", species_name,
              " at ", lat, ", ", lon, "; some records may be omitted.")
    }
  }
  if (!length(collected)) return(empty_matches())
  dplyr::bind_rows(collected)
}

# ----------------------------
# 4. Query each site and each Aristolochia species
# ----------------------------
all_matches <- list()
errors <- list()
k <- 0L
e <- 0L

for (i in seq_len(nrow(sites))) {
  message("Processing site ", i, "/", nrow(sites))
  for (sp in aristolochia_species) {
    result <- tryCatch(
      get_inat_aristolochia(
        lat = sites$lat[i],
        lon = sites$lon[i],
        radius_km = search_radius_km,
        species_name = sp
      ),
      error = function(err) {
        e <<- e + 1L
        errors[[e]] <<- tibble(
          site_id = sites$site_id[i],
          search_species = sp,
          error = conditionMessage(err)
        )
        empty_matches()
      }
    )
    if (nrow(result)) {
      k <- k + 1L
      all_matches[[k]] <- result %>%
        mutate(
          site_id = sites$site_id[i],
          site_lat = sites$lat[i],
          site_lon = sites$lon[i],
          search_species = sp,
          distance_km = geosphere::distHaversine(
            cbind(site_lon, site_lat),
            cbind(longitude, latitude)
          ) / 1000
        ) %>%
        filter(is.finite(distance_km), distance_km <= search_radius_km)
    }
  }
}

# One observation may be returned by more than one species query.
inat_matches <- if (length(all_matches)) {
  bind_rows(all_matches) %>%
    distinct(site_id, inat_id, .keep_all = TRUE)
} else {
  empty_matches() %>%
    mutate(site_id = integer(), site_lat = double(), site_lon = double(),
           search_species = character(), distance_km = double())
}

query_errors <- if (length(errors)) {
  bind_rows(errors)
} else {
  tibble(site_id = integer(), search_species = character(), error = character())
}

if (nrow(query_errors)) {
  warning(nrow(query_errors), " iNaturalist requests failed. ",
          "Check the query_errors sheet; non-detections at affected sites ",
          "may reflect missing data rather than true absence.")
}

# ----------------------------
# 5. Aggregate all host species into ONE binary predictor
# ----------------------------
host_summary <- if (nrow(inat_matches)) {
  inat_matches %>%
    group_by(site_id) %>%
    summarise(
      aristolochia_present = 1L,
      aristolochia_richness = n_distinct(aristolochia_species),
      aristolochia_records_n = n_distinct(inat_id),
      nearest_aristolochia_km = min(distance_km),
      aristolochia_species_detected =
        paste(sort(unique(aristolochia_species)), collapse = "; "),
      .groups = "drop"
    )
} else {
  tibble(
    site_id = integer(),
    aristolochia_present = integer(),
    aristolochia_richness = integer(),
    aristolochia_records_n = integer(),
    nearest_aristolochia_km = double(),
    aristolochia_species_detected = character()
  )
}

sites_with_hosts <- sites %>%
  left_join(host_summary, by = "site_id") %>%
  mutate(
    aristolochia_present = replace_na(aristolochia_present, 0L),
    aristolochia_richness = replace_na(aristolochia_richness, 0L),
    aristolochia_records_n = replace_na(aristolochia_records_n, 0L),
    aristolochia_species_detected =
      replace_na(aristolochia_species_detected, "")
  ) %>%
  # Alias for joint SDM scripts using the pooled-host name.
  mutate(Aristolochia_spp = aristolochia_present)

# ----------------------------
# 6. Join predictors to EVERY original filtered butterfly row
# ----------------------------
naba_out <- naba %>%
  left_join(
    sites_with_hosts %>%
      select(site_id, lat, lon, Aristolochia_spp,
             aristolochia_present, aristolochia_richness,
             aristolochia_records_n, nearest_aristolochia_km,
             aristolochia_species_detected),
    by = c("lat", "lon")
  )

stopifnot(nrow(naba_out) == nrow(naba))
stopifnot(!anyNA(naba_out$site_id))
stopifnot(!anyNA(naba_out$Aristolochia_spp))

# ----------------------------
# 7. Save Excel workbook for the joint SDM
# ----------------------------
writexl::write_xlsx(
  list(
    naba_with_host_predictors = naba_out,
    site_host_summary = sites_with_hosts,
    raw_inaturalist_matches = inat_matches,
    query_errors = query_errors
  ),
  path = output_file
)

message("Saved: ", normalizePath(output_file))
message("The pooled host predictor is 'Aristolochia_spp' (0/1).")
message("Original filtering and butterfly observation columns are preserved.")
