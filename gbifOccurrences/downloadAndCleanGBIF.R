# %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# %%% GBIF occurrence download + CoordinateCleaner QC pipeline %%%
# %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# This script downloads occurrences from GBIF (using rgbif) and then
# cleans those occurrences (using the CoordinateCleaner package). Every 
# stage prints a timestamped message (visible in run_logtxt), and the
# two slow steps (GBIF download prep and cleaning using Coordinate Cleaner) are
# checkpointed to disk as .rds files. If the script dies partway through and
# you re-run it, it will skip any stage whose checkpoint file already exists,
# rather than re-downloading or re-cleaning from scratch. Delete a checkpoint
# file (or set FORCE_RERUN <- TRUE below) to force that stage to redo. 
# Number of occurrences after each filtering steps is tracked in the 
# filtering_summary_by_species.csv output file.
#
# Steps:
#   1. Read a species list, match to GBIF backbone accepted taxon keys.
#   2. Enumerate synonyms per species (documentation only -- GBIF's taxonKey
#      filter already includes synonym-filed occurrences automatically).
#   3. Submit one occ_download() covering all species, restricted to:
#        - North America (US, Canada, Mexico, Caribbean)
#        - years 1975-2025
#        - hasCoordinate = TRUE, hasGeospatialIssue = FALSE
#   4. Run the CoordinateCleaner record-level pipeline (cc_val ... cc_dupl),
#      a coordinate-precision filter, and the two dataset-level tests
#      (cd_ddmm, cd_round). cc_outl, cd_ddmm, and cd_round are parallelized
#      (see PARALLEL PLAN below)
#   5. Filter spatial outliers (cc_outl) and records outside NatureServe's
#      native states/provinces (US and Canada only)
#   6. Spatially downsample species with excessive occurrences (max_occs)
#
# Requires a free GBIF account (https://www.gbif.org/user/profile) for
# occ_download(). Store credentials once in your .Renviron (recommended):
#
#   usethis::edit_r_environ()
#   # then add these three lines, save, and restart R:
#   GBIF_USER=your_username
#   GBIF_PWD=your_password
#   GBIF_EMAIL=your_email@example.com
# ==============================================================================
pacman::p_load(rgbif, taxize, CoordinateCleaner, dplyr, tidyr, countrycode,
               readr, purrr, tibble, future, furrr, rnaturalearth, geosphere,
               httr2, sf)

# %%% 1. Parameters ---------------------------------------------------------------
setwd('/home/akoontz/Documents/Indicators/NATTIC/Code/gbifOccurrences/')
species_file <- "speciesLists/SpeciesList_2026-11-17_33n.csv"   # one species name per row, no header
out_dir      <- "runResults/gbif_clean_output"
dir.create(out_dir, showWarnings = FALSE)
year_range <- c(1955, 2025)

# North America: US, Canada, Mexico + Caribbean (ISO 3166-1 alpha-2 codes)
countries <- c(
  "US", "CA", "MX",                                            # US, Canada, Mexico
  "AG", "BS", "BB", "CU", "DM", "DO", "GD", "HT", "JM", "KN",   # Caribbean nations
  "LC", "VC", "TT", "AI", "AW", "BQ", "VG", "KY", "CW", "GP",   # + territories
  "MQ", "MS", "PR", "SX", "TC", "VI"
)
# Max acceptable coordinate uncertainty, in km. For range-scale/species-level work,
# a much tighter value like 1-10 km is usually more appropriate.
coord_uncertainty_km <- 10

# ---- Parallel plan ----
# Specify number of workers (low number, to leave space on the server)
N_WORKERS <- min(18, future::availableCores() - 2)
plan(multicore, workers = N_WORKERS)   # fork-based parallelization; Linux only
FORCE_RERUN <- FALSE   # set TRUE to ignore existing checkpoints and redo everything

# ---- Logging helper ----
log_msg <- function(...) {
  message(format(Sys.time(), "[%Y-%m-%d %H:%M:%S] "), ...)
}
script_start <- Sys.time()
pdf(NULL)   # suppress default Rplots.pdf when running non-interactively
log_msg("=== Pipeline started (", N_WORKERS, " parallel workers) ===")
log_msg("Parameters:")
log_msg("  Year range: ", year_range[1], "-", year_range[2])
log_msg("  Coordinate uncertainty threshold: ", coord_uncertainty_km, " km")
log_msg("  Countries: ", paste(countries, collapse = ", "))

# %%% 2. Read species list -----------------------------------------------------
species_list <- read_csv(species_file, col_names = "species", show_col_types = FALSE) %>%
  pull(species) %>%
  trimws() %>%
  unique()
log_msg(length(species_list), " species read from ", species_file)

# %%% 3. Match names to GBIF backbone accepted taxon keys ----------------------
# GBIF's own `taxonKey` occurrence filter already includes synonym-filed records 
# automatically -- per GBIF's API documentation, "All included and synonym taxa 
# are included in the search" for a taxonKey query. So once a species is matched 
# to its accepted GBIF backbone usageKey, the occ_download() below should already 
# capture records filed under older/alternate names without any extra step. 
# Synonyms are still enumerated explicitly below (via GBIF's own backbone, 
# not an external service) purely to have a documented record of what was folded in.
log_msg("Matching ", length(species_list), " names to GBIF backbone...")
backbone <- name_backbone_checklist(species_list)

# If there are any unmatched names, write these to a CSV
unmatched <- backbone %>% filter(matchType %in% c("NONE", "HIGHERRANK"))
if (nrow(unmatched) > 0) {
  log_msg(nrow(unmatched), " names did not cleanly match the GBIF backbone; see unmatched_names.csv")
  write_csv(unmatched, file.path(out_dir, "unmatched_names.csv"))
}
accepted <- backbone %>% filter(matchType %in% c("EXACT", "FUZZY"))

# Detect input names that are synonyms in GBIF's backbone. For these, the
# download will return records labeled with the accepted species name, not the
# input name. We detect them via the 'synonym' column returned by
# name_backbone_checklist(), and look up the accepted species name via
# name_usage() so we can map input name -> GBIF accepted name.
synonym_rows <- accepted %>% filter(status == "SYNONYM")
name_lookup <- tibble(input_name = character(), gbif_name = character())
if (nrow(synonym_rows) > 0) {
  name_lookup <- map_dfr(seq_len(nrow(synonym_rows)), function(i) {
    row <- synonym_rows[i, ]
    accepted_info <- tryCatch({
      name_usage(key = row$usageKey)$data
    }, error = function(e) NULL)
    if (!is.null(accepted_info) && "species" %in% names(accepted_info)) {
      tibble(input_name = row$verbatim_name, gbif_name = accepted_info$species)
    } else {
      tibble(input_name = character(), gbif_name = character())
    }
  }) %>% filter(input_name != gbif_name) %>% distinct()
}
if (nrow(name_lookup) > 0) {
  log_msg(nrow(name_lookup), " input names are synonyms in GBIF's backbone:")
  for (i in seq_len(nrow(name_lookup))) {
    log_msg("  ", name_lookup$input_name[i], " -> ", name_lookup$gbif_name[i])
  }
}
log_msg(nrow(accepted), " of ", length(species_list),
        " species matched to a GBIF backbone accepted usage")

# %%% 4. Enumerate synonyms for documentation ------------------------------------
# Primary source: GBIF's own backbone. Optionally cross-checked against Kew's
# Plants of the World Online via taxize, which is wrapped in tryCatch
# since that external API is known to block programmatic access
get_gbif_synonyms <- function(key) {
  tryCatch({
    syn <- name_usage(key = key, data = "synonyms")$data
    if (is.null(syn) || nrow(syn) == 0) return(character(0))
    unique(syn$canonicalName[!is.na(syn$canonicalName)])
  }, error = function(e) character(0))
}
get_pow_synonyms_optional <- function(sp) {
  tryCatch({
    invisible(capture.output(
      syn_df <- suppressMessages(taxize::synonyms(sp, db = "pow"))[[1]],
      type = "output"
    ))
    if (is.null(syn_df) || !is.data.frame(syn_df) || nrow(syn_df) == 0) return(character(0))
    name_col <- intersect(c("name", "fullName", "scientificName"), names(syn_df))[1]
    if (is.na(name_col)) return(character(0))
    unique(as.character(syn_df[[name_col]]))
  }, error = function(e) character(0))
}
log_msg("Enumerating synonyms for ", nrow(accepted), " species (", N_WORKERS, " workers)...")
synonym_table <- accepted %>%
  select(species = verbatim_name, usageKey) %>%
  mutate(
    gbif_synonyms = future_map(usageKey, get_gbif_synonyms, .progress = FALSE),
    pow_synonyms  = future_map(species, get_pow_synonyms_optional, .progress = FALSE)
  )
synonym_report <- synonym_table %>%
  mutate(
    gbif_synonyms = map_chr(gbif_synonyms, ~ paste(.x, collapse = "; ")),
    pow_synonyms  = map_chr(pow_synonyms, ~ paste(.x, collapse = "; "))
  )
write_csv(synonym_report, file.path(out_dir, "synonym_mapping.csv"))
gbif_keys <- unique(accepted$usageKey)
log_msg(length(gbif_keys), " unique GBIF accepted taxon keys will be queried ",
        "(synonym occurrences are included automatically by GBIF's taxonKey filter)")

# %%% 5. Submit GBIF occurrence download ---------------------------------------
# occ_download() runs server-side on GBIF, so a single request handles all
# species at once. If a previous run already completed the download, skip
# straight to loading the saved raw data (Step 6).
raw_rds <- file.path(out_dir, "GBIF_occurrences_raw.rds")

if (file.exists(raw_rds) && !FORCE_RERUN) {
  log_msg("Found existing raw download at ", raw_rds, " -- loading from disk (skipping GBIF download)")
  dat_raw <- readRDS(raw_rds)
} else {
  download_key <- occ_download(
    pred_in("taxonKey", gbif_keys),
    pred_in("country", countries),
    pred_gte("year", year_range[1]),
    pred_lte("year", year_range[2]),
    pred("hasCoordinate", TRUE),
    pred("hasGeospatialIssue", FALSE),
    pred_not(pred_in("basisOfRecord", c("FOSSIL_SPECIMEN", "LIVING_SPECIMEN", "MATERIAL_SAMPLE"))),  # exclude fossils, ex situ (zoo/garden) specimens, and DNA samples
    format = "DWCA"
  )
  log_msg("Download submitted: ", download_key,
          " -- waiting for GBIF to prepare it (status printed every 60s)...")
  
  # status_ping controls how often occ_download_wait() polls and prints status,
  # so background progress is visible in run_log.txt
  occ_download_wait(download_key, status_ping = 60, quiet = FALSE)
  dl_path <- occ_download_get(download_key, path = out_dir, overwrite = TRUE)
  dat_raw <- occ_download_import(dl_path)
  log_msg(nrow(dat_raw), " raw occurrence records downloaded")
  saveRDS(dat_raw, raw_rds)
  # Save the citation, then remove the DWCA .zip (XML metadata not needed)
  writeLines(format(gbif_citation(dl_path)), file.path(out_dir, "gbif_citation.txt"))
  unlink(dl_path, recursive = TRUE)
}

# %%% 6. Prepare data for cleaning ----------------------------------------------
dat <- dat_raw %>%
  select(species, decimalLongitude, decimalLatitude, countryCode,
         individualCount, gbifID, family, taxonRank,
         coordinateUncertaintyInMeters, year, basisOfRecord,
         institutionCode, datasetKey,
         dataGeneralizations, informationWithheld) %>%
  filter(!is.na(decimalLongitude), !is.na(decimalLatitude))

# Helper: per-species occurrence count (used throughout for filtering summary)
count_by_species <- function(df) {
  df %>% group_by(species) %>% summarise(n = n(), .groups = "drop") %>%
    tibble::deframe()
}
step_counts <- list()

# %%% 6a. Remove MATERIAL_SAMPLE records (DNA samples) ----------------------------
# These are excluded server-side in the download predicate, but this post-download
# filter catches them if reusing a cached .rds from an earlier run.
n_matsamp <- sum(dat$basisOfRecord == "MATERIAL_SAMPLE", na.rm = TRUE)
if (n_matsamp > 0) {
  log_msg(n_matsamp, " MATERIAL_SAMPLE records removed (DNA samples)")
  dat <- dat %>% filter(basisOfRecord != "MATERIAL_SAMPLE")
}
step_counts[["after_material_sample"]] <- count_by_species(dat)

# %%% 6b. Filter records with obscured/generalized coordinates for geoprivacy ---
# Matches common phrases data providers use when coordinates have been
# randomized, generalized, or obscured for sensitive-species protection.
geoprivacy_pattern <- paste(
  "coordinate.*obscur", "coordinate.*generaliz", "coordinate.*randomiz",
  "coordinate.*round", "coordinate.*truncat", "coordinate.*alter",
  "location.*obscur", "location.*generaliz", "location.*randomiz",
  "location.*withheld", "geoprivacy", "sensitive.*species",
  sep = "|"
)
dat$geoprivacy_flag <- grepl(geoprivacy_pattern, dat$dataGeneralizations, ignore.case = TRUE) |
  grepl(geoprivacy_pattern, dat$informationWithheld, ignore.case = TRUE)

geoprivacy_tally <- dat %>%
  group_by(species) %>%
  summarise(
    total_records     = n(),
    geoprivacy_removed = sum(geoprivacy_flag),
    .groups = "drop"
  ) %>%
  filter(geoprivacy_removed > 0)

if (nrow(geoprivacy_tally) > 0) {
  log_msg(sum(dat$geoprivacy_flag), " records flagged for geoprivacy coordinate obscuring across ",
          nrow(geoprivacy_tally), " species")
  write_csv(geoprivacy_tally, file.path(out_dir, "geoprivacy_removed_by_species.csv"))
} else {
  log_msg("No records flagged for geoprivacy coordinate obscuring")
}
dat <- dat %>%
  filter(!geoprivacy_flag) %>%
  select(-dataGeneralizations, -informationWithheld, -geoprivacy_flag)

# ISO2 -> ISO3, required by cc_coun()
dat$countryCode <- countrycode(dat$countryCode, origin = "iso2c", destination = "iso3c")
dat <- as.data.frame(dat)
dat$row_id <- seq_len(nrow(dat))   # stable index, used to realign parallel chunk results
log_msg(nrow(dat), " records ready for cleaning")

# %%% 7. CoordinateCleaner record-level tests -----------------------------------
# cc_val/cc_equ/cc_cap/cc_cen/cc_coun/cc_sea/cc_zero/cc_dupl are single
# vectorized passes over the whole table (not per-species loops), so they run
# sequentially here. Each test is run individually so per-species counts can be
# recorded for the filtering summary. 
log_msg("Running record-level CoordinateCleaner tests...")
step_counts[["after_geoprivacy"]] <- count_by_species(dat)
# Filter occurrences with invalid latitude/longitude coordinates
clean <- cc_val(dat)
step_counts[["after_cc_val"]] <- count_by_species(clean)
# Filter occurrences with equal latitude and longitude coordinates, either exact or absolute
clean <- cc_equ(clean)
step_counts[["after_cc_equ"]] <- count_by_species(clean)
# Filter occurrences with within a certain radius around country capitals
clean <- cc_cap(clean)
step_counts[["after_cc_cap"]] <- count_by_species(clean)
# Filter occurrences within a radius around the geographic centroids of political countries and provinces.
clean <- cc_cen(clean)
step_counts[["after_cc_cen"]] <- count_by_species(clean)
# Filter occurrences with mismatches between geographic coordinates and additional country information 
# Use 1:10m country and land polygons so smaller islands and their occurrences are included.
# flagged by cc_coun.
countries_10m <- ne_download(scale = 10, type = "countries", category = "cultural", returnclass = "sf")
clean <- cc_coun(clean, iso3 = "countryCode", ref = countries_10m, ref_col = "ISO_A3_EH")
step_counts[["after_cc_coun"]] <- count_by_species(clean)
# Filter occurrences with coordinates outside the reference landmass
# Use 1:10m land polygons so smaller islands and their occurrences are included.
land_10m <- ne_download(scale = 10, type = "land", category = "physical", returnclass = "sf")
clean <- cc_sea(clean, ref = land_10m)
step_counts[["after_cc_sea"]] <- count_by_species(clean)
# Filter occurrences  with either zero longitude or latitude and a radius around the point at zero longitude and zero latitude
clean <- cc_zero(clean)
step_counts[["after_cc_zero"]] <- count_by_species(clean)
# Filter duplicated occurrences based on species name and coordinates, as well as user-defined additional columns.
clean <- cc_dupl(clean)
step_counts[["after_cc_dupl"]] <- count_by_species(clean)
# cc_inst: flag records near known biodiversity institutions (botanical gardens,
# herbaria, zoos, museums) to remove likely ex situ / cultivated observations. Buffer size
# is expanded from default.
clean <- cc_inst(clean, value = "clean", buffer = 1000, verbose = TRUE)
step_counts[["after_cc_inst"]] <- count_by_species(clean)
# cc_urb: flag urban occurrences (according to urbanSV, a Spatial Vector from rnaturealearth)
urbanSV <- ne_download(scale = 10, type = "urban_areas", category = "cultural", returnclass = "sf")
clean <- cc_urb(clean, value="clean", ref=urbanSV, verbose=TRUE)
step_counts[["after_cc_urb"]] <- count_by_species(clean)

log_msg(nrow(dat) - nrow(clean), " records removed by record-level tests; ", nrow(clean), " remaining")

# %%% 8a. Spatial outliers (cc_outl), per-species with adaptive tdi -----------------------
# cc_outl(method = "distance") flags a record when its minimum distance to the
# nearest conspecific exceeds `tdi` km. Rather than a single global tdi, we
# compute a per-species threshold from the distribution of nearest-neighbor
# distances: tdi = nn_mltpl * quantile(NN distances, nn_q). This avoids
# removing records from disjunct but legitimate populations (e.g. island endemics).
outl_rds <- file.path(out_dir, "cc_outl_flags.rds")

# Nearest-neighbor distances (km) among unique locations of one species.
# Exact duplicates are dropped, matching cc_outl which sets 0 distances to NA.
nn_dist <- function(d, lon = "decimalLongitude", lat = "decimalLatitude") {
  xy <- unique(d[, c(lon, lat)])
  if (nrow(xy) < 2) return(NA_real_)
  dm <- geosphere::distm(xy, fun = geosphere::distHaversine) / 1000
  diag(dm) <- NA
  apply(dm, 1, min, na.rm = TRUE)
}
# Parameters applied identically to every species. Increasing either nn_q
# or nn_mltpl makes the filter less stringent
nn_q     <- 0.9   # quantile of the species' NN distances
nn_mltpl <- 3.0      # multiplier on that quantile
min_occs <- 7      # species with fewer records skip outlier detection
# Coordinates are rounded to this many decimal places and collapsed to unique
# locations before outlier test, so near-duplicates don't count as nearest neighbor. 
# 2 decimals = ~1.1 km. Flags mapped back to every record at that rounded location.
round_dec <- 2

log_msg("cc_outl parameters: nn_q = ", nn_q, ", nn_mltpl = ", nn_mltpl, ", min_occs = ", min_occs,
        ", round_dec = ", round_dec)

if (file.exists(outl_rds) && !FORCE_RERUN) {
  log_msg("Found existing cc_outl() flags at ", outl_rds, " -- loading from disk")
  outl_flags <- readRDS(outl_rds)
} else {
  log_msg("Running cc_outl(method='distance') with adaptive tdi across ",
          length(unique(clean$species)), " species...")
  
  clean$outl_flag <- TRUE
  
  for (sp in unique(clean$species)) {
    idx <- which(clean$species == sp)
    d   <- clean[idx, ]
    # Round coordinates and keep one record per rounded location
    d$decimalLongitude <- round(d$decimalLongitude, round_dec)
    d$decimalLatitude  <- round(d$decimalLatitude, round_dec)
    loc_key <- paste(d$decimalLongitude, d$decimalLatitude)
    u   <- d[!duplicated(loc_key), ]
    nn  <- nn_dist(u)
    if (all(is.na(nn))) next
    
    tdi_sp <- nn_mltpl * unname(quantile(nn, nn_q, na.rm = TRUE))
    log_msg("  ", sp, ": tdi = ", round(tdi_sp, 1), " km (", nrow(u), " unique locations)")
    # Call cc_outl command on unique rounded locations, using set of custom tdi values
    u_flag <- cc_outl(u,
                      species  = "species",
                      method   = "distance",
                      tdi      = tdi_sp,
                      min_occs = min_occs,
                      value    = "flagged",
                      verbose  = FALSE)
    # Map location-level flags back to all records at that location
    clean$outl_flag[idx] <- u_flag[match(loc_key, loc_key[!duplicated(loc_key)])]
  }
  outl_flags <- tibble(row_id = clean$row_id, outl_flag = clean$outl_flag)
  clean$outl_flag <- NULL
  saveRDS(outl_flags, outl_rds)
}
clean <- clean %>%
  left_join(outl_flags, by = "row_id") %>%
  filter(outl_flag) %>%
  select(-outl_flag)
step_counts[["after_cc_outl"]] <- count_by_species(clean)
log_msg(nrow(clean), " records remaining after cc_outl()")

# %%% 8b. NatureServe state/province nativity filter -----------------------------
# Removes US and Canadian records falling in a state/province where NatureServe Explorer does 
# not list the species as native (native = TRUE). NatureServe has subnational data only for 
# the US and Canada, so records in Mexico/Caribbean, or not inside exactly one US state/Canadian 
# province polygon, are kept. Species with no clean NatureServe match, or no US/Canada 
# subnational data, are skipped (kept). Name matching is by GBIF accepted name: exact scientificName 
# first, then NatureServe synonyms (allScientificNames). All matches, and any that aren't
# exact, are written to natureserve_name_matches.csv. API results are checkpointed.
ns_rds <- file.path(out_dir, "natureserve_nativity.rds")
ns_api <- "https://explorer.natureserve.org/api/data"

# Search NatureServe species by name; returns a list of results (may be 0 or >1)
ns_search <- function(name, match_against) {
  body <- list(criteriaType  = "species",
               textCriteria  = list(list(paramType = "textSearch", searchToken = name,
                                         matchAgainst = match_against, operator = "equals")),
               pagingOptions = list(page = 0, recordsPerPage = 100))
  res <- request(ns_api) %>% req_url_path_append("speciesSearch") %>%
    req_body_json(body) %>% req_retry(max_tries = 3) %>%
    req_perform() %>% resp_body_json()
  res$results
}
# Match one GBIF species name to a single NatureServe Element Global UID
ns_match <- function(sp) {
  tryCatch({
    hits <- ns_search(sp, "scientificName"); type <- "exact"
    if (length(hits) == 0) { hits <- ns_search(sp, "allScientificNames"); type <- "synonym" }
    if (length(hits) == 0) type <- "none"
    if (length(hits) > 1)  type <- "ambiguous"
    tibble(species = sp, match_type = type,
           ns_name = if (length(hits)) paste(map_chr(hits, "scientificName"), collapse = "; ") else NA_character_,
           ns_uid  = if (length(hits)) paste(map_chr(hits, "uniqueId"), collapse = "; ") else NA_character_)
  }, error = function(e) {
    tibble(species = sp, match_type = paste("error:", conditionMessage(e)),
           ns_name = NA_character_, ns_uid = NA_character_)
  })
}
# US/Canada state/province nativity for one NatureServe taxon
ns_subnations <- function(sp, uid) {
  rec <- request(ns_api) %>% req_url_path_append("taxon", uid) %>%
    req_retry(max_tries = 3) %>% req_perform() %>% resp_body_json()
  nat <- keep(rec$elementNationals, function(n) n$nation$isoCode %in% c("US", "CA"))
  map_dfr(nat, function(n) map_dfr(n$elementSubnationals, function(s) tibble(
    species   = sp,
    nation    = n$nation$isoCode,
    subnation = s$subnation$subnationCode,
    native    = isTRUE(s$speciesSubnational$native),
    exotic    = isTRUE(s$speciesSubnational$exotic))))
}
# Read NatureServe matches and match to species list
if (file.exists(ns_rds) && !FORCE_RERUN) {
  log_msg("Found existing NatureServe nativity data at ", ns_rds, " -- loading from disk")
  saved <- readRDS(ns_rds)
  ns_matches <- saved$ns_matches
  ns_native  <- saved$ns_native
} else {
  log_msg("Matching ", length(unique(clean$species)), " species to NatureServe Explorer...")
  ns_matches <- map_dfr(unique(clean$species), ns_match)
  usable     <- ns_matches %>% filter(match_type %in% c("exact", "synonym"))
  ns_native  <- map2_dfr(usable$species, usable$ns_uid, function(sp, uid) {
    tryCatch(ns_subnations(sp, uid), error = function(e) {
      log_msg("  NatureServe taxon lookup failed for ", sp, ": ", conditionMessage(e)); NULL
    })
  })
  if (nrow(ns_native) == 0) {
    ns_native <- tibble(species = character(), nation = character(), subnation = character(),
                        native = logical(), exotic = logical())
  }
  # NatureServe codes Newfoundland and Labrador separately; ISO combines them as NL
  ns_native$subnation[ns_native$subnation %in% c("NF", "LB")] <- "NL"
  saveRDS(list(ns_matches = ns_matches, ns_native = ns_native), ns_rds)
}
write_csv(ns_matches, file.path(out_dir, "natureserve_name_matches.csv"))
for (i in which(ns_matches$match_type != "exact")) {
  log_msg("  NatureServe match not exact -- ", ns_matches$species[i], ": ",
          ns_matches$match_type[i], " (", ns_matches$ns_name[i], ")")
}
assessed_spp <- unique(ns_native$species)
for (sp in setdiff(ns_matches$species[ns_matches$match_type %in% c("exact", "synonym")], assessed_spp)) {
  log_msg("  ", sp, ": no US/Canada subnational data in NatureServe -- skipped")
}

# Assign each record to a US state or Canadian province (ISO 3166-2 suffix)
admin1 <- ne_download(scale = 10, type = "states", category = "cultural", returnclass = "sf") %>%
  filter(iso_a2 %in% c("US", "CA")) %>%
  transmute(nation = iso_a2, subnation = sub("^[A-Z]{2}-", "", iso_3166_2)) %>%
  st_make_valid()
pts <- st_as_sf(clean[, c("decimalLongitude", "decimalLatitude")],
                coords = c("decimalLongitude", "decimalLatitude"), crs = st_crs(admin1))
s2_old <- sf_use_s2(FALSE)   # planar point-in-polygon; avoids s2 invalid-geometry errors
hits <- suppressMessages(st_intersects(pts, admin1))
sf_use_s2(s2_old)
one <- lengths(hits) == 1    # points in no polygon (or >1) can't be assessed; kept
rec_nation <- rec_sub <- rep(NA_character_, nrow(clean))
rec_nation[one] <- admin1$nation[unlist(hits[one])]
rec_sub[one]    <- admin1$subnation[unlist(hits[one])]

# Keep records unless assessable and not in a NatureServe native state/province
native_key <- with(ns_native[ns_native$native, ], paste(species, nation, subnation))
assess  <- one & clean$species %in% assessed_spp
ns_keep <- !assess | paste(clean$species, rec_nation, rec_sub) %in% native_key

ns_removed <- tibble(species = clean$species, nation = rec_nation, subnation = rec_sub)[!ns_keep, ] %>%
  count(species, nation, subnation, name = "n_removed")
write_csv(ns_removed, file.path(out_dir, "natureserve_removed_by_species_state.csv"))
clean <- clean[ns_keep, ]
step_counts[["after_natureserve"]] <- count_by_species(clean)
log_msg(sum(!ns_keep), " records removed by NatureServe nativity filter; ", nrow(clean), " remaining")

# %%% 9. Coordinate precision filter --------------------------------------------
# Records with no reported uncertainty are kept (NA), per the CoordinateCleaner
# tutorial's convention; recommended to inspect these separately.
clean <- clean %>%
  filter(is.na(coordinateUncertaintyInMeters) |
           (coordinateUncertaintyInMeters / 1000) <= coord_uncertainty_km)
step_counts[["after_precision"]] <- count_by_species(clean)
log_msg(nrow(clean), " records remaining after precision filter (<= ",
        coord_uncertainty_km, " km)")

# %%% 10. Dataset-level tests, parallelized by dataset -----------------------------
# cd_ddmm() and cd_round() group by datasetKey, so chunks are built by
# splitting whole datasets across workers.
dataset_rds <- file.path(out_dir, "dataset_level_flags.rds")
if (file.exists(dataset_rds) && !FORCE_RERUN) {
  log_msg("Found existing dataset-level flags at ", dataset_rds, " -- loading from disk")
  saved <- readRDS(dataset_rds)
  ddmm_report  <- saved$ddmm_report
  round_report <- saved$round_report
  ddmm_flags   <- saved$ddmm_flags
  round_flags  <- saved$round_flags
} else {
  log_msg("Running cd_ddmm() and cd_round() across ", length(unique(clean$datasetKey)),
          " datasets (", N_WORKERS, " workers)...")
  dataset_ids <- unique(clean$datasetKey)
  dataset_chunks <- split(dataset_ids,
                          cut(seq_along(dataset_ids), N_WORKERS, labels = FALSE))
  
  chunk_results <- future_map(dataset_chunks, function(ds_chunk) {
    sub <- clean[clean$datasetKey %in% ds_chunk, ]
    
    # tryCatch: cd_ddmm() can fail on datasets with very few records (binom.test
    # receives invalid n < x). Treat such chunks as passing (all TRUE).
    ddmm_ds <- tryCatch({
      res <- cd_ddmm(sub, lon = "decimalLongitude", lat = "decimalLatitude",
                     ds = "datasetKey", diagnostic = TRUE, diff = 1, value = "dataset")
      tibble::rownames_to_column(res, var = "datasetKey")
    }, error = function(e) {
      message("  cd_ddmm() failed for a chunk (", length(ds_chunk), " datasets): ", conditionMessage(e))
      NULL
    })
    ddmm_fl <- tryCatch({
      cd_ddmm(sub, lon = "decimalLongitude", lat = "decimalLatitude",
              ds = "datasetKey", diff = 1, value = "flagged")
    }, error = function(e) rep(TRUE, nrow(sub)))
    
    round_ds <- tryCatch({
      res <- cd_round(sub, lon = "decimalLongitude", lat = "decimalLatitude",
                      ds = "datasetKey", T1 = 7, value = "dataset", graphs = FALSE)
      tibble::rownames_to_column(res, var = "datasetKey")
    }, error = function(e) {
      message("  cd_round() failed for a chunk (", length(ds_chunk), " datasets): ", conditionMessage(e))
      NULL
    })
    round_fl <- tryCatch({
      cd_round(sub, lon = "decimalLongitude", lat = "decimalLatitude",
               ds = "datasetKey", T1 = 7, value = "flagged", graphs = FALSE)
    }, error = function(e) rep(TRUE, nrow(sub)))
    
    list(
      ddmm_report  = ddmm_ds,
      round_report = round_ds,
      flags        = tibble(row_id = sub$row_id, ddmm_flag = ddmm_fl, round_flag = round_fl)
    )
  }, .progress = FALSE)
  
  ddmm_report  <- bind_rows(map(chunk_results, "ddmm_report"))
  round_report <- bind_rows(map(chunk_results, "round_report"))
  flags_all    <- bind_rows(map(chunk_results, "flags")) %>% arrange(row_id)
  ddmm_flags   <- flags_all$ddmm_flag
  round_flags  <- flags_all$round_flag
  
  # Map datasetKey -> species name(s) and dataset title so the CSVs are easier to interpret
  ds_species_map <- clean %>%
    distinct(datasetKey, species) %>%
    group_by(datasetKey) %>%
    summarise(species_names = paste(species, collapse = "; "), .groups = "drop")
  
  # Look up human-readable dataset titles from GBIF
  log_msg("Looking up dataset titles from GBIF for ", length(unique(clean$datasetKey)), " datasets...")
  ds_titles <- tibble(datasetKey = unique(clean$datasetKey)) %>%
    mutate(dataset_title = map_chr(datasetKey, function(k) {
      tryCatch({
        info <- rgbif::datasets(uuid = k)
        info$data$title %||% k
      }, error = function(e) k)
    }))
  
  ds_info <- ds_species_map %>% left_join(ds_titles, by = "datasetKey")
  
  if (!is.null(ddmm_report) && nrow(ddmm_report) > 0 && "datasetKey" %in% names(ddmm_report)) {
    ddmm_report <- ddmm_report %>%
      left_join(ds_info, by = "datasetKey") %>%
      relocate(dataset_title, species_names, .before = 1)
  }
  if (!is.null(round_report) && nrow(round_report) > 0 && "datasetKey" %in% names(round_report)) {
    round_report <- round_report %>%
      left_join(ds_info, by = "datasetKey") %>%
      select(-dataset) %>%
      relocate(dataset_title, species_names, .before = 1)
  }
  write_csv(ddmm_report, file.path(out_dir, "ddmm_conversion_flags_by_dataset.csv"))
  write_csv(round_report, file.path(out_dir, "rasterized_sampling_flags_by_dataset.csv"))
  
  saveRDS(list(ddmm_report = ddmm_report, round_report = round_report,
               ddmm_flags = ddmm_flags, round_flags = round_flags),
          dataset_rds)
}

# Remove records belonging to datasets flagged by either test.
# NOTE: these are dataset-level tests, so review ddmm_conversion_flags_by_dataset.csv
# and rasterized_sampling_flags_by_dataset.csv before treating this as final -
# a flagged dataset may still contain a mix of good and bad records.
clean_after_ddmm <- clean[ddmm_flags, ]
step_counts[["after_cd_ddmm"]] <- count_by_species(clean_after_ddmm)

clean_final <- clean_after_ddmm[round_flags[ddmm_flags], ]
step_counts[["after_cd_round"]] <- count_by_species(clean_final)

log_msg(nrow(clean) - nrow(clean_final),
        " records removed for belonging to a flagged dataset (ddmm/rasterized tests)")
log_msg(nrow(clean_final), " records remaining after dataset-level tests")

# %%% 11. Maximum occurrence filter (spatial downsampling) -------------------------
# Species with more than max_occs occurrences are downsampled using an equal-area
# grid (EPSG:6933) of thin_cell_km2 cells. One random occurrence per occupied cell
# is always kept. If that leaves fewer than max_occs, randomly chosen extra
# occurrences from shared cells are added back until exactly max_occs remain; if it
# leaves more than max_occs, the one-per-cell set is randomly cut to max_occs.
max_occs      <- 10000   # species with more occurrences than this are downsampled
thin_cell_km2 <- 0.5     # area (km^2) of grid cells used for downsampling
thin_seed     <- 42      # random seed, so downsampling is reproducible

log_msg("Maximum occurrence filter parameters: max_occs = ", max_occs,
        ", thin_cell_km2 = ", thin_cell_km2, ", thin_seed = ", thin_seed)

set.seed(thin_seed)
cell_m    <- sqrt(thin_cell_km2) * 1000   # grid cell side length, in meters
sp_n      <- table(clean_final$species)
big_spp   <- names(sp_n)[sp_n > max_occs]
thin_keep <- rep(TRUE, nrow(clean_final))
log_msg(length(big_spp), " species exceed ", max_occs, " occurrences and will be downsampled")

for (sp in big_spp) {
  idx <- sample(which(clean_final$species == sp))   # random order of this species' records
  xy  <- st_coordinates(st_transform(
    st_as_sf(clean_final[idx, c("decimalLongitude", "decimalLatitude")],
             coords = c("decimalLongitude", "decimalLatitude"), crs = 4326), 6933))
  cell    <- paste(floor(xy[, 1] / cell_m), floor(xy[, 2] / cell_m))
  first   <- !duplicated(cell)                      # one random record per occupied cell
  n_extra <- max(0, max_occs - sum(first))          # top-up needed to reach max_occs
  keep    <- first | (!first & cumsum(!first) <= n_extra)
  thin_keep[idx] <- keep & cumsum(keep) <= max_occs   # random cut if cells > max_occs
  log_msg("  ", sp, ": ", length(idx), " -> ", sum(thin_keep[idx]),
          " occurrences (", sum(first), " occupied cells)")
}
clean_final <- clean_final[thin_keep, ]
step_counts[["after_max_occs"]] <- count_by_species(clean_final)
log_msg(sum(!thin_keep), " records removed by maximum occurrence filter; ",
        nrow(clean_final), " final cleaned records")

# %%% 12a. Write per-species filtering summary ------------------------------------
# Build a CSV where each row is a species and each column shows the occurrence
# count after each pipeline step, so it's clear where records are being lost.
all_species <- unique(dat_raw$species)
raw_counts <- dat_raw %>% group_by(species) %>% summarise(n = n(), .groups = "drop") %>%
  tibble::deframe()

filtering_summary <- tibble(species = all_species)
filtering_summary$raw_download <- raw_counts[filtering_summary$species]
for (step_name in names(step_counts)) {
  filtering_summary[[step_name]] <- step_counts[[step_name]][filtering_summary$species]
}

# Replace NAs with 0 (species lost at that step have no rows remaining)
filtering_summary <- filtering_summary %>%
  mutate(across(-species, ~ replace_na(.x, 0L)))

write_csv(filtering_summary, file.path(out_dir, "filtering_summary_by_species.csv"))
log_msg("Filtering summary written to filtering_summary_by_species.csv (",
        nrow(filtering_summary), " species)")

# %%% 12b. Save outputs -----------------------------------------------------------
# Rename column names, into a format more useful for GFS
clean_final <- clean_final %>%
  select(-row_id) %>%
  rename(decimallongitude = decimalLongitude, decimallatitude = decimalLatitude)
species_dir <- file.path(out_dir, "species_csvs")
dir.create(species_dir, showWarnings = FALSE)

for (sp in unique(clean_final$species)) {
  sp_data <- clean_final[clean_final$species == sp, ]
  
  # If GBIF's accepted name differs from the input name, prepend the input name
  input_match <- name_lookup$input_name[name_lookup$gbif_name == sp]
  if (length(input_match) == 1 && input_match != sp) {
    file_prefix <- paste0(gsub(" ", "_", input_match), "_", gsub(" ", "_", sp))
  } else {
    file_prefix <- gsub(" ", "_", sp)
  }
  sp_file <- file.path(species_dir, paste0(file_prefix, "_", nrow(sp_data), "n_",
                                           format(Sys.Date(), "%Y-%m-%d"), ".csv"))
  write_csv(sp_data, sp_file)
}
elapsed <- round(difftime(Sys.time(), script_start, units = "mins"), 1)
log_msg("=== Done in ", elapsed, " minutes. Cleaned data written to: ",
        species_dir, " (one CSV per species) ===")

# Reconcile: which input species have no records in the final output, and why?
# Exclude synonym species that DO have output under their accepted name
synonym_inputs <- name_lookup$input_name[name_lookup$gbif_name %in% unique(clean_final$species)]
missing_spp <- setdiff(species_list, c(unique(clean_final$species), synonym_inputs))
if (length(missing_spp) > 0) {
  log_msg(length(missing_spp), " species from the input list have no final output:")
  missing_info <- tibble(species = missing_spp) %>%
    mutate(
      in_gbif_download  = species %in% unique(dat_raw$species),
      after_cc_records   = species %in% unique(dat$species),
      after_cc_pipeline = species %in% unique(clean$species),
      after_precision   = species %in% unique(clean_final$species)
    )
  for (i in seq_len(nrow(missing_info))) {
    row <- missing_info[i, ]
    if (!row$in_gbif_download) {
      reason <- "no records returned by GBIF download (may be a synonym; check synonym_mapping.csv)"
    } else if (!row$after_cc_records) {
      reason <- "all records lacked coordinates"
    } else if (!row$after_cc_pipeline) {
      reason <- "all records removed by CoordinateCleaner tests (cc_val/cc_equ/.../cc_outl)"
    } else {
      reason <- "all records removed by precision or dataset-level filters"
    }
    log_msg("  - ", row$species, ": ", reason)
  }
  write_csv(missing_info, file.path(out_dir, "species_missing_from_output.csv"))
} else {
  log_msg("All ", length(species_list), " input species have records in the final output")
}
