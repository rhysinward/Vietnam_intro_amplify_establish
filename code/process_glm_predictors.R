## ============================================================
## process_glm_predictors.R
## 
## Process climate, environmental, and demographic data for
## BEAST GLM phylogeographic analysis. Extracts raster values
## per location, constructs origin/destination matrices,
## computes pairwise predictors, performs VIF-based collinearity
## assessment, and standardises predictors.
##
## When --metadata is provided, the location set is determined
## from the metadata (genotype-specific), sample sizes are
## computed, and all matrices are subset accordingly.
##
## Usage (Snakemake):
##   Rscript process_glm_predictors.R \
##     --shapefile {input.shapefile} \
##     --metadata {input.metadata} \
##     --location_column location \
##     --temperature_rds {input.temp_rds} \
##     --precipitation_rds {input.precip_rds} \
##     --population_raster {input.pop_raster} \
##     --aridity_raster {input.aridity_raster} \
##     --evi_raster {input.evi_raster} \
##     --hfp_raster {input.hfp_raster} \
##     --output_dir {output.dir} \
##     --vif_threshold 10
## ============================================================

## ----------------------------------------------------------
## 1. Load packages
## ----------------------------------------------------------
required_packages <- c(
  "optparse", "dplyr", "tidyr", "sf", "raster",
  "exactextractr", "elevatr", "ggplot2", "car"
)

options(repos = c(CRAN = "http://cran.us.r-project.org"))

suppressMessages(
  for (package in required_packages) {
    if (!require(package, character.only = TRUE)) {
      install.packages(package, repos = "http://cran.us.r-project.org")
    }
    library(package, character.only = TRUE)
  }
)

## ----------------------------------------------------------
## 2. Parse command-line arguments
## ----------------------------------------------------------
opt_parser <- OptionParser(
  option_list = list(
    make_option(c("-s", "--shapefile"), type = "character",
                help = "GeoJSON or shapefile with location polygons (must have 'location' column)"),
    make_option(c("-m", "--metadata"), type = "character", default = NULL,
                help = "Genotype-specific metadata CSV with Country and State columns. Used to determine location set and compute sample sizes."),
    make_option(c("--state_level_countries"), type = "character", default = "Vietnam,Viet_Nam,China",
                help = "Comma-separated countries to use State-level resolution [default: Vietnam,Viet_Nam,China]"),
    make_option(c("-t", "--temperature_nc"), type = "character", default = NULL,
                help = "NetCDF file with temperature data (ERA5 format)"),
    make_option(c("-p", "--precipitation_nc"), type = "character", default = NULL,
                help = "NetCDF file with precipitation data (ERA5 format)"),
    make_option(c("--temperature_rds"), type = "character", default = NULL,
                help = "Pre-extracted temperature RDS file (skip NetCDF extraction)"),
    make_option(c("--precipitation_rds"), type = "character", default = NULL,
                help = "Pre-extracted precipitation RDS file (skip NetCDF extraction)"),
    make_option(c("--population_raster"), type = "character", default = NULL,
                help = "Population raster (e.g., WorldPop)"),
    make_option(c("--aridity_raster"), type = "character", default = NULL,
                help = "Aridity index raster"),
    make_option(c("--ndvi_raster"), type = "character", default = NULL,
                help = "NDVI raster (MODIS)"),
    make_option(c("--evi_raster"), type = "character", default = NULL,
                help = "EVI raster (MODIS)"),
    make_option(c("--hfp_raster"), type = "character", default = NULL,
                help = "Human Footprint raster"),
    make_option(c("-o", "--output_dir"), type = "character", default = "glm_predictors",
                help = "Output directory for predictor matrices [default: glm_predictors]"),
    make_option(c("--vif_threshold"), type = "double", default = 10,
                help = "VIF threshold for collinearity filtering [default: 10]"),
    make_option(c("--log_transform_distance"), action = "store_true", default = TRUE,
                help = "Log-transform great circle distance [default: TRUE]"),
    make_option(c("--log_transform_population"), action = "store_true", default = TRUE,
                help = "Log-transform population variables [default: TRUE]")
  )
)

opt <- parse_args(opt_parser)

if (is.null(opt$shapefile)) {
  cat("ERROR: --shapefile is required. Exiting.\n")
  quit(status = 1)
}

dir.create(opt$output_dir, showWarnings = FALSE, recursive = TRUE)

## ----------------------------------------------------------
## 3. Helper functions
## ----------------------------------------------------------

#' Build origin/destination matrices from a location-level vector
build_origin_destination_matrices <- function(values, locations, value_col = NULL) {
  
  n <- length(locations)
  origin_mat <- matrix(nrow = n, ncol = n)
  dest_mat <- matrix(nrow = n, ncol = n)
  rownames(origin_mat) <- colnames(origin_mat) <- locations
  rownames(dest_mat) <- colnames(dest_mat) <- locations
  
  if (is.data.frame(values)) {
    vals <- setNames(values[[value_col]], values$location)
  } else {
    vals <- values
  }
  
  for (i in seq_along(locations)) {
    for (j in seq_along(locations)) {
      origin_mat[i, j] <- vals[locations[i]]
      dest_mat[i, j] <- vals[locations[j]]
    }
  }
  
  return(list(origin = origin_mat, destination = dest_mat))
}

#' Save a matrix to CSV
save_matrix <- function(mat, filename, output_dir) {
  filepath <- file.path(output_dir, filename)
  write.csv(mat, filepath, row.names = TRUE)
  cat("  Saved:", filepath, "\n")
}

#' Save location-level summary to CSV
save_summary <- function(df, filename, output_dir) {
  filepath <- file.path(output_dir, filename)
  write.csv(df, filepath, row.names = FALSE)
  cat("  Saved:", filepath, "\n")
}

#' Extract raster values per polygon and return as data.frame
extract_raster_values <- function(raster_obj, polygons_sf, fun = "mean", scale_factor = 1) {
  if (st_crs(polygons_sf) != crs(raster_obj)) {
    polygons_sf <- st_transform(polygons_sf, crs = crs(raster_obj))
  }
  values <- exact_extract(raster_obj, polygons_sf, fun)
  result <- data.frame(
    location = polygons_sf$location,
    value = values * scale_factor,
    stringsAsFactors = FALSE
  )
  return(result)
}

#' Standardise a matrix (z-score excluding diagonal)
standardise_matrix <- function(mat) {
  vals <- as.vector(mat)
  diag_mask <- row(mat) == col(mat)
  non_diag_vals <- vals[!diag_mask]
  m <- mean(non_diag_vals, na.rm = TRUE)
  s <- sd(non_diag_vals, na.rm = TRUE)
  if (s == 0 || is.na(s)) {
    warning("Standard deviation is 0 or NA; returning centred matrix")
    return(mat - m)
  }
  return((mat - m) / s)
}

## ----------------------------------------------------------
## 4. Load shapefile and determine location set
## ----------------------------------------------------------
cat("=== Loading shapefile ===\n")
adm1 <- st_read(opt$shapefile, quiet = TRUE)

if (!"location" %in% names(adm1)) {
  stop("Shapefile must have a 'location' column")
}

adm1_sf <- st_as_sf(adm1)
all_shapefile_locations <- sort(unique(adm1_sf$location))

## ----------------------------------------------------------
## 5. Load metadata, determine genotype-specific locations,
##    and compute sample sizes
## ----------------------------------------------------------
if (!is.null(opt$metadata)) {
  cat("=== Loading genotype-specific metadata ===\n")
  
  metadata <- read.csv(opt$metadata)
  
  # Validate required columns
  required_cols <- c("Country", "State")
  missing_cols <- setdiff(required_cols, names(metadata))
  if (length(missing_cols) > 0) {
    stop(sprintf("Required columns missing from metadata: %s\nAvailable: %s",
                 paste(missing_cols, collapse = ", "),
                 paste(names(metadata), collapse = ", ")))
  }
  
  # Parse state-level countries (matching xml_parser_dta.py logic)
  state_level_countries <- trimws(unlist(strsplit(opt$state_level_countries, ",")))
  # Also add normalized versions (replace underscores with spaces)
  state_level_normalized <- unique(c(state_level_countries, gsub("_", " ", state_level_countries)))
  cat("  State-level countries:", paste(state_level_countries, collapse = ", "), "\n")
  
  # Derive location: State for Vietnam/China, Country for everything else
  metadata$location <- sapply(seq_len(nrow(metadata)), function(i) {
    country <- trimws(metadata$Country[i])
    state <- trimws(metadata$State[i])
    country_normalized <- gsub("_", " ", country)
    
    if (country_normalized %in% state_level_normalized) {
      # Use state if available, otherwise fall back to country
      if (!is.na(state) && state != "" && state != "NA") {
        loc <- state
      } else {
        loc <- country
      }
    } else {
      loc <- country
    }
    
    # Replace spaces with underscores for BEAST compatibility
    gsub(" ", "_", loc)
  })
  
  # Compute sample sizes per location
  sample_counts <- metadata %>%
    group_by(location) %>%
    summarise(sample_size = n(), .groups = "drop")
  
  # Determine genotype-specific location set
  metadata_locations <- sort(unique(sample_counts$location))
  
  # Validate: all metadata locations must be in the shapefile
  missing_from_shapefile <- setdiff(metadata_locations, all_shapefile_locations)
  if (length(missing_from_shapefile) > 0) {
    cat("  WARNING: Locations in metadata but not in shapefile:",
        paste(missing_from_shapefile, collapse = ", "), "\n")
    cat("  These will be excluded from the analysis.\n")
    metadata_locations <- intersect(metadata_locations, all_shapefile_locations)
    sample_counts <- sample_counts %>% filter(location %in% metadata_locations)
  }
  
  # Use metadata locations as the final location set
  locations <- metadata_locations
  
  # Subset shapefile to genotype-specific locations
  adm1_sf <- adm1_sf[adm1_sf$location %in% locations, ]
  
  cat("  Metadata rows:", nrow(metadata), "\n")
  cat("  Genotype-specific locations (", length(locations), "):",
      paste(locations, collapse = ", "), "\n")
  cat("  Sample sizes:\n")
  for (i in seq_len(nrow(sample_counts))) {
    cat(sprintf("    %-30s n = %d\n", sample_counts$location[i], sample_counts$sample_size[i]))
  }
  cat("\n")
  
} else {
  locations <- all_shapefile_locations
  sample_counts <- NULL
  cat("  No metadata provided. Using all shapefile locations.\n")
  cat("  Sample size matrices will NOT be generated.\n\n")
}

n_locations <- length(locations)
cat("  Final location set:", n_locations, "locations\n\n")

## ----------------------------------------------------------
## 6. Process sample size (if metadata provided)
## ----------------------------------------------------------
if (!is.null(sample_counts)) {
  cat("=== Building sample size matrices ===\n")
  
  # Log-transform sample size
  sample_counts$log_sample_size <- log(sample_counts$sample_size)
  
  ss_mats <- build_origin_destination_matrices(sample_counts, locations, "log_sample_size")
  save_matrix(ss_mats$origin, "origin_sample_size_matrix.csv", opt$output_dir)
  save_matrix(ss_mats$destination, "destination_sample_size_matrix.csv", opt$output_dir)
  
  # Also save raw for reference
  ss_mats_raw <- build_origin_destination_matrices(sample_counts, locations, "sample_size")
  save_matrix(ss_mats_raw$origin, "origin_sample_size_raw_matrix.csv", opt$output_dir)
  save_matrix(ss_mats_raw$destination, "destination_sample_size_raw_matrix.csv", opt$output_dir)
  
  save_summary(sample_counts, "summary_sample_size.csv", opt$output_dir)
  
  cat("  Sample size processing complete.\n\n")
}

## ----------------------------------------------------------
## 7. Process temperature
## ----------------------------------------------------------
cat("=== Processing temperature ===\n")

if (!is.null(opt$temperature_rds)) {
  temp <- readRDS(opt$temperature_rds)
  temp_df <- as.data.frame(temp)
  temp_df <- temp_df %>% filter(location %in% locations)
  
  temp_df1 <- temp_df %>%
    tidyr::gather(key = "datetime", value = "temp", -location) %>%
    mutate(
      datetime_numeric = as.numeric(gsub("X", "", datetime)),
      date = as.POSIXct(datetime_numeric, origin = "1970-01-01", tz = "UTC"),
      date_only = as.Date(date),
      year = as.integer(format(date_only, "%Y"))
    )
  
} else if (!is.null(opt$temperature_nc)) {
  temp_stack <- raster::stack(opt$temperature_nc)
  adm1_temp <- st_transform(adm1_sf, crs = crs(temp_stack))
  temp_extracted <- raster::extract(temp_stack, adm1_temp, method = "simple",
                                    fun = mean, sp = TRUE, na.rm = TRUE)
  temp_df <- as.data.frame(temp_extracted)
  
  temp_df1 <- temp_df %>%
    tidyr::gather(key = "datetime", value = "temp", -location) %>%
    mutate(
      datetime_numeric = as.numeric(gsub("X", "", datetime)),
      date = as.POSIXct(datetime_numeric, origin = "1970-01-01", tz = "UTC"),
      date_only = as.Date(date),
      year = as.integer(format(date_only, "%Y"))
    )
} else {
  cat("  No temperature data provided, skipping.\n\n")
  temp_df1 <- NULL
}

if (!is.null(temp_df1)) {
  df_mean_temp <- temp_df1 %>%
    group_by(location) %>%
    summarise(mean_temp = mean(temp, na.rm = TRUE) - 273.15, .groups = "drop")
  
  df_minmax_temp <- temp_df1 %>%
    group_by(location, year) %>%
    summarise(
      yearly_max_temp = max(temp, na.rm = TRUE),
      yearly_min_temp = min(temp, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    group_by(location) %>%
    summarise(
      avg_yearly_max_temp = mean(yearly_max_temp, na.rm = TRUE) - 273.15,
      avg_yearly_min_temp = mean(yearly_min_temp, na.rm = TRUE) - 273.15,
      .groups = "drop"
    )
  
  mean_temp_mats <- build_origin_destination_matrices(df_mean_temp, locations, "mean_temp")
  save_matrix(mean_temp_mats$origin, "origin_mean_temp_matrix.csv", opt$output_dir)
  save_matrix(mean_temp_mats$destination, "destination_mean_temp_matrix.csv", opt$output_dir)
  
  max_temp_mats <- build_origin_destination_matrices(df_minmax_temp, locations, "avg_yearly_max_temp")
  save_matrix(max_temp_mats$origin, "origin_max_temp_matrix.csv", opt$output_dir)
  save_matrix(max_temp_mats$destination, "destination_max_temp_matrix.csv", opt$output_dir)
  
  min_temp_mats <- build_origin_destination_matrices(df_minmax_temp, locations, "avg_yearly_min_temp")
  save_matrix(min_temp_mats$origin, "origin_min_temp_matrix.csv", opt$output_dir)
  save_matrix(min_temp_mats$destination, "destination_min_temp_matrix.csv", opt$output_dir)
  
  save_summary(df_mean_temp, "summary_mean_temp.csv", opt$output_dir)
  save_summary(df_minmax_temp, "summary_minmax_temp.csv", opt$output_dir)
  
  cat("  Temperature processing complete.\n\n")
}

## ----------------------------------------------------------
## 8. Process precipitation
## ----------------------------------------------------------
cat("=== Processing precipitation ===\n")

if (!is.null(opt$precipitation_rds)) {
  precip <- readRDS(opt$precipitation_rds)
  precip_df <- as.data.frame(precip)
  precip_df <- precip_df %>% filter(location %in% locations)
  
  precip_df1 <- precip_df %>%
    tidyr::gather(key = "datetime", value = "precip", -location) %>%
    mutate(
      datetime_numeric = as.numeric(gsub("X", "", datetime)),
      date = as.Date(as.POSIXct(datetime_numeric, origin = "1970-01-01", tz = "UTC")),
      date_only = as.Date(date),
      year = as.integer(format(date_only, "%Y"))
    )
  
} else if (!is.null(opt$precipitation_nc)) {
  precip_stack <- raster::stack(opt$precipitation_nc)
  adm1_precip <- st_transform(adm1_sf, crs = crs(precip_stack))
  precip_extracted <- raster::extract(precip_stack, adm1_precip, method = "simple",
                                      fun = mean, sp = TRUE, na.rm = TRUE)
  precip_df <- as.data.frame(precip_extracted)
  
  precip_df1 <- precip_df %>%
    tidyr::gather(key = "datetime", value = "precip", -location) %>%
    mutate(
      datetime_numeric = as.numeric(gsub("X", "", datetime)),
      date = as.Date(as.POSIXct(datetime_numeric, origin = "1970-01-01", tz = "UTC")),
      date_only = as.Date(date),
      year = as.integer(format(date_only, "%Y"))
    )
} else {
  cat("  No precipitation data provided, skipping.\n\n")
  precip_df1 <- NULL
}

if (!is.null(precip_df1)) {
  df_mean_precip <- precip_df1 %>%
    group_by(location) %>%
    summarise(mean_precip = mean(precip, na.rm = TRUE), .groups = "drop")
  
  df_minmax_precip <- precip_df1 %>%
    group_by(location, year) %>%
    summarise(
      yearly_max_precip = max(precip, na.rm = TRUE),
      yearly_min_precip = min(precip, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    group_by(location) %>%
    summarise(
      avg_yearly_max_precip = mean(yearly_max_precip, na.rm = TRUE),
      avg_yearly_min_precip = mean(yearly_min_precip, na.rm = TRUE),
      .groups = "drop"
    )
  
  mean_precip_mats <- build_origin_destination_matrices(df_mean_precip, locations, "mean_precip")
  save_matrix(mean_precip_mats$origin, "origin_mean_precip_matrix.csv", opt$output_dir)
  save_matrix(mean_precip_mats$destination, "destination_mean_precip_matrix.csv", opt$output_dir)
  
  max_precip_mats <- build_origin_destination_matrices(df_minmax_precip, locations, "avg_yearly_max_precip")
  save_matrix(max_precip_mats$origin, "origin_max_precip_matrix.csv", opt$output_dir)
  save_matrix(max_precip_mats$destination, "destination_max_precip_matrix.csv", opt$output_dir)
  
  min_precip_mats <- build_origin_destination_matrices(df_minmax_precip, locations, "avg_yearly_min_precip")
  save_matrix(min_precip_mats$origin, "origin_min_precip_matrix.csv", opt$output_dir)
  save_matrix(min_precip_mats$destination, "destination_min_precip_matrix.csv", opt$output_dir)
  
  save_summary(df_mean_precip, "summary_mean_precip.csv", opt$output_dir)
  save_summary(df_minmax_precip, "summary_minmax_precip.csv", opt$output_dir)
  
  cat("  Precipitation processing complete.\n\n")
}

## ----------------------------------------------------------
## 9. Process population and population density
## ----------------------------------------------------------
cat("=== Processing population ===\n")

if (!is.null(opt$population_raster)) {
  pop_raster <- raster(opt$population_raster)
  adm1_pop <- st_transform(adm1_sf, crs = crs(pop_raster))
  
  pop_values <- exact_extract(pop_raster, adm1_pop, "sum")
  
  df_population <- data.frame(
    location = adm1_pop$location,
    population = pop_values,
    stringsAsFactors = FALSE
  )
  
  adm1_projected <- st_transform(adm1_pop, crs = 32648)
  area_sqkm <- as.numeric(st_area(adm1_projected) / 1e6)
  df_population$pop_density <- df_population$population / area_sqkm
  
  if (opt$log_transform_population) {
    df_population$log_population <- log(df_population$population)
    df_population$log_pop_density <- log(df_population$pop_density)
    cat("  Applied log-transform to population and density.\n")
  }
  
  pop_col <- ifelse(opt$log_transform_population, "log_population", "population")
  dens_col <- ifelse(opt$log_transform_population, "log_pop_density", "pop_density")
  
  pop_mats <- build_origin_destination_matrices(df_population, locations, pop_col)
  save_matrix(pop_mats$origin, "origin_population_matrix.csv", opt$output_dir)
  save_matrix(pop_mats$destination, "destination_population_matrix.csv", opt$output_dir)
  
  dens_mats <- build_origin_destination_matrices(df_population, locations, dens_col)
  save_matrix(dens_mats$origin, "origin_pop_density_matrix.csv", opt$output_dir)
  save_matrix(dens_mats$destination, "destination_pop_density_matrix.csv", opt$output_dir)
  
  save_summary(df_population, "summary_population.csv", opt$output_dir)
  
  cat("  Population processing complete.\n\n")
} else {
  cat("  No population raster provided, skipping.\n\n")
}

## ----------------------------------------------------------
## 10. Process aridity
## ----------------------------------------------------------
cat("=== Processing aridity ===\n")

if (!is.null(opt$aridity_raster)) {
  aridity_result <- extract_raster_values(
    raster(opt$aridity_raster), adm1_sf,
    fun = "mean", scale_factor = 0.0001
  )
  names(aridity_result)[2] <- "aridity"
  
  aridity_mats <- build_origin_destination_matrices(aridity_result, locations, "aridity")
  save_matrix(aridity_mats$origin, "origin_aridity_matrix.csv", opt$output_dir)
  save_matrix(aridity_mats$destination, "destination_aridity_matrix.csv", opt$output_dir)
  save_summary(aridity_result, "summary_aridity.csv", opt$output_dir)
  
  cat("  Aridity processing complete.\n\n")
} else {
  cat("  No aridity raster provided, skipping.\n\n")
}

## ----------------------------------------------------------
## 11. Process NDVI, EVI, HFP
## ----------------------------------------------------------
raster_predictors <- list(
  ndvi = opt$ndvi_raster,
  evi = opt$evi_raster,
  hfp = opt$hfp_raster
)

for (pred_name in names(raster_predictors)) {
  raster_path <- raster_predictors[[pred_name]]
  
  if (!is.null(raster_path)) {
    cat(sprintf("=== Processing %s ===\n", toupper(pred_name)))
    
    result <- extract_raster_values(raster(raster_path), adm1_sf)
    names(result)[2] <- pred_name
    
    mats <- build_origin_destination_matrices(result, locations, pred_name)
    save_matrix(mats$origin, sprintf("origin_%s_matrix.csv", pred_name), opt$output_dir)
    save_matrix(mats$destination, sprintf("destination_%s_matrix.csv", pred_name), opt$output_dir)
    save_summary(result, sprintf("summary_%s.csv", pred_name), opt$output_dir)
    
    cat(sprintf("  %s processing complete.\n\n", toupper(pred_name)))
  }
}

## ----------------------------------------------------------
## 12. Process elevation and proportion below 1700m
## ----------------------------------------------------------
cat("=== Processing elevation ===\n")

tryCatch({
  elevation_data <- get_elev_raster(locations = adm1_sf, z = 6, clip = "locations")
  adm1_elev <- st_transform(adm1_sf, crs = crs(elevation_data))
  
  mean_elev <- raster::extract(elevation_data, adm1_elev, method = "simple",
                               fun = mean, na.rm = TRUE, df = TRUE)
  df_elevation <- data.frame(
    location = adm1_elev$location,
    mean_elevation = mean_elev[, 2],
    stringsAsFactors = FALSE
  )
  
  elev_list <- raster::extract(elevation_data, adm1_elev, method = "simple")
  proportions <- sapply(elev_list, function(x) {
    x <- x[!is.na(x)]
    if (length(x) == 0) return(NA)
    sum(x < 1700) / length(x)
  })
  df_elevation$proportion_below_1700 <- proportions
  
  elev_mats <- build_origin_destination_matrices(df_elevation, locations, "mean_elevation")
  save_matrix(elev_mats$origin, "origin_elevation_matrix.csv", opt$output_dir)
  save_matrix(elev_mats$destination, "destination_elevation_matrix.csv", opt$output_dir)
  
  prop_mats <- build_origin_destination_matrices(df_elevation, locations, "proportion_below_1700")
  save_matrix(prop_mats$origin, "origin_proportion_below_1700_matrix.csv", opt$output_dir)
  save_matrix(prop_mats$destination, "destination_proportion_below_1700_matrix.csv", opt$output_dir)
  
  save_summary(df_elevation, "summary_elevation.csv", opt$output_dir)
  
  cat("  Elevation processing complete.\n\n")
  
}, error = function(e) {
  cat("  WARNING: Elevation extraction failed:", conditionMessage(e), "\n")
  cat("  Skipping elevation.\n\n")
})

## ----------------------------------------------------------
## 13. Pairwise predictors: distance and border adjacency
## ----------------------------------------------------------
cat("=== Computing pairwise predictors ===\n")

# Great circle distance (centroid to centroid)
adm1_centroids <- st_centroid(adm1_sf)
adm1_centroids <- adm1_centroids[match(locations, adm1_centroids$location), ]

distance_matrix <- as.numeric(as.matrix(st_distance(adm1_centroids))) / 1000  # km
distance_matrix <- matrix(distance_matrix, nrow = length(locations), ncol = length(locations))
rownames(distance_matrix) <- locations
colnames(distance_matrix) <- locations

save_matrix(distance_matrix, "distance_matrix_km.csv", opt$output_dir)

if (opt$log_transform_distance) {
  log_distance_matrix <- distance_matrix
  log_distance_matrix[log_distance_matrix > 0] <- log(log_distance_matrix[log_distance_matrix > 0])
  save_matrix(log_distance_matrix, "log_distance_matrix.csv", opt$output_dir)
  cat("  Saved log-transformed distance matrix.\n")
}

# Border adjacency
# Border adjacency
adm1_ordered <- adm1_sf[match(locations, adm1_sf$location), ]

# Check for missing matches
if (any(is.na(adm1_ordered$location))) {
  stop("Some locations could not be matched back to shapefile before adjacency step.")
}

# Repair invalid geometries if needed
valid_flags <- sf::st_is_valid(adm1_ordered)
if (any(!valid_flags, na.rm = TRUE)) {
  bad_locs <- adm1_ordered$location[which(!valid_flags)]
  cat("  Repairing invalid geometries for:", paste(bad_locs, collapse = ", "), "\n")
  adm1_ordered <- sf::st_make_valid(adm1_ordered)
}

# s2 can be fussy for some polygons; use GEOS for adjacency
old_s2 <- sf::sf_use_s2(FALSE)
on.exit(sf::sf_use_s2(old_s2), add = TRUE)

adjacency_matrix <- sf::st_intersects(adm1_ordered, sparse = FALSE)
adjacency_matrix <- ifelse(adjacency_matrix, 1, 0)
diag(adjacency_matrix) <- 0
rownames(adjacency_matrix) <- locations
colnames(adjacency_matrix) <- locations

save_matrix(adjacency_matrix, "border_adjacency_matrix.csv", opt$output_dir)
# Save centroid coordinates (useful for XML parser)
centroids_coords <- data.frame(
  location = locations,
  longitude = st_coordinates(adm1_centroids)[, 1],
  latitude = st_coordinates(adm1_centroids)[, 2],
  stringsAsFactors = FALSE
)
save_summary(centroids_coords, "centroids.csv", opt$output_dir)

cat("  Pairwise predictors complete.\n\n")

## ----------------------------------------------------------
## 14. VIF-based collinearity assessment
## ----------------------------------------------------------
cat("=== VIF collinearity assessment ===\n")

vif_data <- data.frame(location = locations)

merge_if_exists <- function(vif_df, summary_df, cols) {
  if (!is.null(summary_df) && all(cols %in% names(summary_df))) {
    vif_df <- merge(vif_df, summary_df[, c("location", cols), drop = FALSE],
                    by = "location", all.x = TRUE)
  }
  return(vif_df)
}

if (exists("df_mean_temp")) vif_data <- merge_if_exists(vif_data, df_mean_temp, "mean_temp")
if (exists("df_minmax_temp")) vif_data <- merge_if_exists(vif_data, df_minmax_temp, c("avg_yearly_max_temp", "avg_yearly_min_temp"))
if (exists("df_mean_precip")) vif_data <- merge_if_exists(vif_data, df_mean_precip, "mean_precip")
if (exists("df_minmax_precip")) vif_data <- merge_if_exists(vif_data, df_minmax_precip, c("avg_yearly_max_precip", "avg_yearly_min_precip"))

if (exists("df_population")) {
  pop_merge_cols <- if (opt$log_transform_population) c("log_population", "log_pop_density") else c("population", "pop_density")
  vif_data <- merge_if_exists(vif_data, df_population, pop_merge_cols)
}

if (!is.null(sample_counts)) {
  vif_data <- merge_if_exists(vif_data, sample_counts, "log_sample_size")
}

if (exists("aridity_result")) vif_data <- merge_if_exists(vif_data, aridity_result, "aridity")

for (pred_name in c("ndvi", "evi", "hfp")) {
  summary_file <- file.path(opt$output_dir, sprintf("summary_%s.csv", pred_name))
  if (file.exists(summary_file)) {
    pred_df <- read.csv(summary_file)
    vif_data <- merge_if_exists(vif_data, pred_df, pred_name)
  }
}

if (exists("df_elevation")) {
  vif_data <- merge_if_exists(vif_data, df_elevation, c("mean_elevation", "proportion_below_1700"))
}

vif_numeric <- vif_data %>% dplyr::select(-location)
vif_numeric <- vif_numeric[, colSums(is.na(vif_numeric)) == 0, drop = FALSE]

if (ncol(vif_numeric) >= 2) {
  cat("\n  Location-level predictors for VIF analysis:\n")
  cat("  ", paste(names(vif_numeric), collapse = ", "), "\n\n")
  
  remaining <- names(vif_numeric)
  dropped <- character()
  
  while (length(remaining) >= 2) {
    # Fit linear model with dummy response
    tmp_df <- vif_numeric[, remaining, drop = FALSE]
    tmp_df$dummy_response <- rnorm(nrow(tmp_df))
    
    formula_str <- paste("dummy_response ~", paste(remaining, collapse = " + "))
    fit <- lm(as.formula(formula_str), data = tmp_df)
    
    # Check for aliased (perfectly collinear) coefficients and drop them
    aliased_flags <- alias(fit)$Complete
    if (!is.null(aliased_flags) && nrow(aliased_flags) > 0) {
      aliased_names <- rownames(aliased_flags)
      cat(sprintf("  Dropping aliased predictors: %s\n", paste(aliased_names, collapse = ", ")))
      dropped <- c(dropped, aliased_names)
      remaining <- remaining[!remaining %in% aliased_names]
      next  # Re-fit without aliased predictors
    }
    
    current_vif <- car::vif(fit)
    
    # Handle NA or Inf VIF values (near-singular design matrix)
    na_vifs <- names(current_vif)[is.na(current_vif) | is.infinite(current_vif)]
    if (length(na_vifs) > 0) {
      cat(sprintf("  Dropping predictors with NA/Inf VIF: %s\n", paste(na_vifs, collapse = ", ")))
      dropped <- c(dropped, na_vifs)
      remaining <- remaining[!remaining %in% na_vifs]
      next
    }
    
    max_vif <- max(current_vif)
    max_pred <- names(which.max(current_vif))
    
    if (max_vif > opt$vif_threshold) {
      cat(sprintf("  Dropping '%s' (VIF = %.2f)\n", max_pred, max_vif))
      dropped <- c(dropped, max_pred)
      remaining <- remaining[remaining != max_pred]
    } else {
      break
    }
  }
  
  if (length(remaining) >= 2) {
    tmp_df <- vif_numeric[, remaining, drop = FALSE]
    tmp_df$dummy_response <- rnorm(nrow(tmp_df))
    formula_str <- paste("dummy_response ~", paste(remaining, collapse = " + "))
    fit <- lm(as.formula(formula_str), data = tmp_df)
    
    # Handle aliased in final fit
    aliased_flags <- alias(fit)$Complete
    if (!is.null(aliased_flags) && nrow(aliased_flags) > 0) {
      aliased_names <- rownames(aliased_flags)
      dropped <- c(dropped, aliased_names)
      remaining <- remaining[!remaining %in% aliased_names]
      fit <- lm(as.formula(paste("dummy_response ~", paste(remaining, collapse = " + "))),
                data = tmp_df)
    }
    
    final_vif <- car::vif(fit)
    
    # Handle NA/Inf in final VIF
    na_vifs <- names(final_vif)[is.na(final_vif) | is.infinite(final_vif)]
    if (length(na_vifs) > 0) {
      cat(sprintf("  Dropping predictors with NA/Inf VIF: %s\n", paste(na_vifs, collapse = ", ")))
      dropped <- c(dropped, na_vifs)
      remaining <- remaining[!remaining %in% na_vifs]
      # Recompute final VIF with clean set
      if (length(remaining) >= 2) {
        fit <- lm(as.formula(paste("dummy_response ~", paste(remaining, collapse = " + "))),
                  data = tmp_df)
        final_vif <- car::vif(fit)
      }
    }
    
    cat("\n  Final predictor set (VIF <", opt$vif_threshold, "):\n")
    for (pred in names(final_vif)) {
      cat(sprintf("    %-30s VIF = %.2f\n", pred, final_vif[pred]))
    }
  } else if (length(remaining) == 1) {
    cat("\n  Only 1 predictor remaining:", remaining, "\n")
  }
  
  if (length(dropped) > 0) {
    cat("\n  Dropped due to collinearity:", paste(dropped, collapse = ", "), "\n")
  }
  
  vif_report <- data.frame(
    predictor = c(remaining, dropped),
    status = c(rep("retained", length(remaining)), rep("dropped", length(dropped))),
    stringsAsFactors = FALSE
  )
  save_summary(vif_report, "vif_report.csv", opt$output_dir)
  
} else {
  cat("  Fewer than 2 predictors available, skipping VIF.\n")
}

## ----------------------------------------------------------
## 15. Generate standardised matrices
## ----------------------------------------------------------
cat("\n=== Standardising predictor matrices ===\n")

std_dir <- file.path(opt$output_dir, "standardised")
dir.create(std_dir, showWarnings = FALSE, recursive = TRUE)

matrix_files <- list.files(opt$output_dir, pattern = "matrix\\.csv$", full.names = TRUE)

for (mf in matrix_files) {
  mat <- as.matrix(read.csv(mf, row.names = 1))
  
  if (any(is.na(mat) | is.nan(mat))) {
    cat(sprintf("  WARNING: %s contains NA/NaN values. Skipping.\n", basename(mf)))
    next
  }
  
  std_mat <- standardise_matrix(mat)
  out_name <- gsub("\\.csv$", "_standardised.csv", basename(mf))
  write.csv(std_mat, file.path(std_dir, out_name), row.names = TRUE)
}

cat("  Standardised matrices saved to:", std_dir, "\n\n")

## ----------------------------------------------------------
## 16. Save location manifest for downstream XML parser
## ----------------------------------------------------------
cat("=== Saving location manifest ===\n")

all_matrices <- list.files(opt$output_dir, pattern = "matrix\\.csv$")
std_matrices <- list.files(std_dir, pattern = "matrix.*\\.csv$")

manifest <- list(
  locations = locations,
  n_locations = n_locations,
  raw_matrices = all_matrices,
  standardised_matrices = std_matrices
)

saveRDS(manifest, file.path(opt$output_dir, "predictor_manifest.rds"))
writeLines(locations, file.path(opt$output_dir, "locations.txt"))
cat("  Saved predictor_manifest.rds and locations.txt\n\n")

## ----------------------------------------------------------
## 17. Summary
## ----------------------------------------------------------
cat("=== Processing complete ===\n")
cat("  Output directory:", opt$output_dir, "\n")
cat("  Locations:", n_locations, "\n")
cat("  Matrix dimensions:", n_locations, "x", n_locations, "\n")
if (!is.null(sample_counts)) {
  cat("  Sample sizes included: YES\n")
}

all_outputs <- list.files(opt$output_dir, recursive = TRUE)
cat("  Total files generated:", length(all_outputs), "\n")
cat("\nDone.\n")