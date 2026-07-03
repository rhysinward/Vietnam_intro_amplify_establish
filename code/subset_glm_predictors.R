## ============================================================
## subset_glm_predictors.R
##
## Subset globally-computed GLM predictor matrices to the
## locations present in a genotype-specific metadata file.
## Also computes genotype-specific sample size matrices.
##
## This ensures all genotypes use the SAME predictor set
## (determined by global VIF), just trimmed to relevant
## locations.
##
## Usage:
##   Rscript subset_glm_predictors.R \
##     --global_dir results/beast/global_glm_predictors \
##     --metadata results/timetrees_non_nextstrain/timetree_2I/iteration_2/filtered_infoTbl_pruned.csv \
##     --output_dir results/beast/2I/glm_predictors \
##     --state_level_countries "Vietnam,Viet_Nam,China"
## ============================================================

suppressMessages({
  library(optparse)
  library(dplyr)
})

## ----------------------------------------------------------
## 1. Parse arguments
## ----------------------------------------------------------
opt_parser <- OptionParser(
  option_list = list(
    make_option(c("-g", "--global_dir"), type = "character",
                help = "Directory with global GLM predictor matrices"),
    make_option(c("-m", "--metadata"), type = "character",
                help = "Genotype-specific metadata CSV"),
    make_option(c("-o", "--output_dir"), type = "character",
                help = "Output directory for subset matrices"),
    make_option(c("--state_level_countries"), type = "character",
                default = "Vietnam,Viet_Nam,China",
                help = "Comma-separated countries to use State-level resolution")
  )
)

opt <- parse_args(opt_parser)

if (is.null(opt$global_dir) || is.null(opt$metadata) || is.null(opt$output_dir)) {
  stop("All of --global_dir, --metadata, and --output_dir are required.")
}

dir.create(opt$output_dir, showWarnings = FALSE, recursive = TRUE)
std_dir <- file.path(opt$output_dir, "standardised")
dir.create(std_dir, showWarnings = FALSE, recursive = TRUE)

## ----------------------------------------------------------
## 2. Derive genotype-specific locations from metadata
## ----------------------------------------------------------
cat("=== Loading metadata and deriving locations ===\n")

metadata <- read.csv(opt$metadata)

state_level_countries <- trimws(unlist(strsplit(opt$state_level_countries, ",")))
state_level_normalized <- unique(c(state_level_countries, gsub("_", " ", state_level_countries)))

metadata$location <- sapply(seq_len(nrow(metadata)), function(i) {
  country <- trimws(metadata$Country[i])
  state   <- trimws(metadata$State[i])
  country_normalized <- gsub("_", " ", country)
  
  if (country_normalized %in% state_level_normalized) {
    if (!is.na(state) && state != "" && state != "NA") {
      loc <- state
    } else {
      loc <- country
    }
  } else {
    loc <- country
  }
  
  gsub(" ", "_", loc)
})

sample_counts <- metadata %>%
  group_by(location) %>%
  summarise(sample_size = n(), .groups = "drop")

## ----------------------------------------------------------
## 3. Load global locations and validate
## ----------------------------------------------------------
global_locations <- readLines(file.path(opt$global_dir, "locations.txt"))
genotype_locations <- sort(unique(sample_counts$location))

missing <- setdiff(genotype_locations, global_locations)
if (length(missing) > 0) {
  cat("  WARNING: Locations in metadata but not in global set:",
      paste(missing, collapse = ", "), "\n")
  cat("  These will be excluded.\n")
  genotype_locations <- intersect(genotype_locations, global_locations)
  sample_counts <- sample_counts %>% filter(location %in% genotype_locations)
}

cat("  Global locations:", length(global_locations), "\n")
cat("  Genotype locations:", length(genotype_locations), "\n")
cat("  Locations:", paste(genotype_locations, collapse = ", "), "\n\n")

## ----------------------------------------------------------
## 4. Helper: standardise matrix (z-score excl. diagonal)
## ----------------------------------------------------------
standardise_matrix <- function(mat) {
  diag_mask <- row(mat) == col(mat)
  non_diag <- as.vector(mat)[!as.vector(diag_mask)]
  m <- mean(non_diag, na.rm = TRUE)
  s <- sd(non_diag, na.rm = TRUE)
  if (s == 0 || is.na(s)) {
    warning("SD is 0 or NA; returning centred matrix")
    return(mat - m)
  }
  (mat - m) / s
}

## ----------------------------------------------------------
## 5. Subset all raw matrices
## ----------------------------------------------------------
cat("=== Subsetting raw matrices ===\n")

raw_files <- list.files(opt$global_dir, pattern = "matrix\\.csv$", full.names = TRUE)

for (f in raw_files) {
  mat <- as.matrix(read.csv(f, row.names = 1))
  
  # Check that genotype locations exist in this matrix
  available <- intersect(genotype_locations, rownames(mat))
  if (length(available) < length(genotype_locations)) {
    dropped <- setdiff(genotype_locations, available)
    cat(sprintf("  WARNING: %s missing locations: %s\n",
                basename(f), paste(dropped, collapse = ", ")))
  }
  if (length(available) < 2) {
    cat(sprintf("  SKIPPING %s (fewer than 2 matching locations)\n", basename(f)))
    next
  }
  
  sub_mat <- mat[available, available, drop = FALSE]
  outpath <- file.path(opt$output_dir, basename(f))
  write.csv(sub_mat, outpath, row.names = TRUE)
  cat(sprintf("  %s : %dx%d -> %dx%d\n",
              basename(f), nrow(mat), ncol(mat), nrow(sub_mat), ncol(sub_mat)))
}

## ----------------------------------------------------------
## 6. Re-standardise subset matrices
## ----------------------------------------------------------
cat("\n=== Standardising subset matrices ===\n")

subset_raw_files <- list.files(opt$output_dir, pattern = "matrix\\.csv$", full.names = TRUE)

for (f in subset_raw_files) {
  mat <- as.matrix(read.csv(f, row.names = 1))
  
  if (any(is.na(mat) | is.nan(mat))) {
    cat(sprintf("  WARNING: %s contains NA/NaN. Skipping.\n", basename(f)))
    next
  }
  
  std_mat <- standardise_matrix(mat)
  out_name <- gsub("\\.csv$", "_standardised.csv", basename(f))
  write.csv(std_mat, file.path(std_dir, out_name), row.names = TRUE)
}

cat("  Standardised matrices saved to:", std_dir, "\n\n")

## ----------------------------------------------------------
## 7. Build sample size matrices (genotype-specific)
## ----------------------------------------------------------
cat("=== Building sample size matrices ===\n")

sample_counts$log_sample_size <- log(sample_counts$sample_size)
locs <- genotype_locations
n <- length(locs)

build_od <- function(vals_named) {
  origin <- matrix(nrow = n, ncol = n, dimnames = list(locs, locs))
  dest   <- matrix(nrow = n, ncol = n, dimnames = list(locs, locs))
  for (i in seq_along(locs)) {
    for (j in seq_along(locs)) {
      origin[i, j] <- vals_named[locs[i]]
      dest[i, j]   <- vals_named[locs[j]]
    }
  }
  list(origin = origin, destination = dest)
}

ss_vals <- setNames(sample_counts$log_sample_size, sample_counts$location)
ss_mats <- build_od(ss_vals)
write.csv(ss_mats$origin, file.path(opt$output_dir, "origin_sample_size_matrix.csv"), row.names = TRUE)
write.csv(ss_mats$destination, file.path(opt$output_dir, "destination_sample_size_matrix.csv"), row.names = TRUE)

# Raw (unlogged) for reference
ss_raw <- setNames(sample_counts$sample_size, sample_counts$location)
ss_mats_raw <- build_od(ss_raw)
write.csv(ss_mats_raw$origin, file.path(opt$output_dir, "origin_sample_size_raw_matrix.csv"), row.names = TRUE)
write.csv(ss_mats_raw$destination, file.path(opt$output_dir, "destination_sample_size_raw_matrix.csv"), row.names = TRUE)

# Standardise sample size matrices
for (nm in c("origin_sample_size_matrix.csv", "destination_sample_size_matrix.csv")) {
  mat <- as.matrix(read.csv(file.path(opt$output_dir, nm), row.names = 1))
  std_mat <- standardise_matrix(mat)
  out_name <- gsub("\\.csv$", "_standardised.csv", nm)
  write.csv(std_mat, file.path(std_dir, out_name), row.names = TRUE)
}

write.csv(sample_counts, file.path(opt$output_dir, "summary_sample_size.csv"), row.names = FALSE)
cat("  Sample size matrices saved.\n\n")

## ----------------------------------------------------------
## 8. Copy VIF report and summaries from global
## ----------------------------------------------------------
cat("=== Copying global VIF report and summaries ===\n")

for (fname in c("vif_report.csv", "centroids.csv")) {
  src <- file.path(opt$global_dir, fname)
  if (file.exists(src)) {
    # For centroids, subset to genotype locations
    if (fname == "centroids.csv") {
      df <- read.csv(src)
      df <- df[df$location %in% genotype_locations, ]
      write.csv(df, file.path(opt$output_dir, fname), row.names = FALSE)
    } else {
      file.copy(src, file.path(opt$output_dir, fname), overwrite = TRUE)
    }
    cat("  Copied/subset:", fname, "\n")
  }
}

# Copy summary files (subset to genotype locations where applicable)
summary_files <- list.files(opt$global_dir, pattern = "^summary_.*\\.csv$", full.names = TRUE)
for (sf in summary_files) {
  df <- read.csv(sf)
  if ("location" %in% names(df)) {
    df <- df[df$location %in% genotype_locations, ]
  }
  write.csv(df, file.path(opt$output_dir, basename(sf)), row.names = FALSE)
  cat("  Subset summary:", basename(sf), "\n")
}

## ----------------------------------------------------------
## 9. Save manifest and locations
## ----------------------------------------------------------
cat("\n=== Saving manifest ===\n")

all_matrices <- list.files(opt$output_dir, pattern = "matrix\\.csv$")
std_matrices <- list.files(std_dir, pattern = "matrix.*\\.csv$")

manifest <- list(
  locations = genotype_locations,
  n_locations = length(genotype_locations),
  raw_matrices = all_matrices,
  standardised_matrices = std_matrices,
  global_vif_source = opt$global_dir
)

saveRDS(manifest, file.path(opt$output_dir, "predictor_manifest.rds"))
writeLines(genotype_locations, file.path(opt$output_dir, "locations.txt"))

cat("  Saved predictor_manifest.rds and locations.txt\n")
cat("  Genotype locations:", length(genotype_locations), "\n")
cat("  Total output files:", length(list.files(opt$output_dir, recursive = TRUE)), "\n")
cat("\nDone.\n")