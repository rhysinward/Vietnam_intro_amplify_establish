# List of required packages
required_packages <- c("optparse", "dplyr", "stringr")

# Create user library if it doesn't exist
user_lib <- Sys.getenv("R_LIBS_USER")
if (!dir.exists(user_lib)) {
  dir.create(user_lib, recursive = TRUE)
}
.libPaths(c(user_lib, .libPaths()))

library(Biostrings)
options(repos = c(CRAN = "http://cran.us.r-project.org"))

# Function to check and install packages
suppressMessages(
  for (package in required_packages) {
    if (!require(package, character.only = TRUE, quietly = TRUE)) {
      install.packages(package, lib = user_lib, repos = "http://cran.us.r-project.org")
      library(package, character.only = TRUE)
    }
  }
)

# Define and parse command-line options
opt_parser <- OptionParser(
  option_list = list(
    make_option(c("-m", "--metadata"), type = "character",
                help = "Input CSV file containing cleaned metadata."),
    make_option(c("-f", "--fasta"), type = "character",
                help = "Input FASTA file."),
    make_option(c("-o", "--outfile"), type = "character", default = "subsampled",
                help = "Base name for output files.")
  )
)

opt <- parse_args(opt_parser)

########################################################################
## main
########################################################################

# Check if required arguments are provided
if (is.null(opt$metadata) | is.null(opt$fasta)) {
  cat("Both --metadata and --fasta arguments must be provided. Exiting now...\n")
  quit(status = 1)
}

# Read in input cleaned metadata file
metadata.df <- read.csv(opt$metadata, stringsAsFactors = FALSE)

# Handle empty metadata file
if (nrow(metadata.df) == 0) {
  cat("INFO: Metadata file is empty (0 rows).\n")
  cat("This can happen when filter_genotypes_by_abundance removes all sequences.\n")
  cat("Exiting successfully with no outputs created.\n")
  quit(status = 0)
}

# Check for required columns (case-insensitive)
genotype_col <- grep("^genotype$", colnames(metadata.df), ignore.case = TRUE, value = TRUE)
if (length(genotype_col) == 0) {
  cat("ERROR: No 'Genotype' column found in metadata.\n")
  quit(status = 1)
}
if (genotype_col != "Genotype") {
  colnames(metadata.df)[colnames(metadata.df) == genotype_col] <- "Genotype"
}

seqname_col <- grep("^sequence[_]?name$", colnames(metadata.df), ignore.case = TRUE, value = TRUE)
if (length(seqname_col) == 0) {
  cat("ERROR: No 'Sequence_name' column found in metadata.\n")
  quit(status = 1)
}
if (seqname_col != "Sequence_name") {
  colnames(metadata.df)[colnames(metadata.df) == seqname_col] <- "Sequence_name"
}

# Read in input FASTA file
fasta_sequences <- readDNAStringSet(opt$fasta)
fasta_ids <- names(fasta_sequences)

# Handle empty FASTA file
if (length(fasta_ids) == 0) {
  cat("INFO: FASTA file is empty (0 sequences).\n")
  cat("This can happen when filter_genotypes_by_abundance removes all sequences.\n")
  cat("Exiting successfully with no outputs created.\n")
  quit(status = 0)
}

# Ensure that sequence IDs in metadata match those in FASTA
metadata.df <- metadata.df %>% filter(Sequence_name %in% fasta_ids)

if (nrow(metadata.df) == 0) {
  cat("WARNING: No sequences in metadata match sequences in FASTA after filtering.\n")
  cat("This suggests either:\n")
  cat("  1. All sequences were filtered out (expected behavior)\n")
  cat("  2. A mismatch in sequence naming (potential error)\n")
  cat("Exiting successfully with no outputs created.\n")
  quit(status = 0)
}

# Get unique genotypes
genotypes <- unique(metadata.df$Genotype)
genotypes_no_na <- genotypes[!is.na(genotypes) & genotypes != ""]

if (length(genotypes_no_na) == 0) {
  cat("INFO: No valid genotypes found in metadata.\n")
  cat("This can happen when all sequences lack genotype classification.\n")
  cat("Exiting successfully with no outputs created.\n")
  quit(status = 0)
}

cat("Processing", length(genotypes_no_na), "genotype(s):", paste(genotypes_no_na, collapse = ", "), "\n")

# Iterate over each genotype and write genotype-specific files
for (genotype in genotypes_no_na) {
  
  # Subset metadata for the current genotype
  metadata_gen <- metadata.df %>% filter(Genotype == genotype)
  
  if (nrow(metadata_gen) == 0) {
    next
  }
  
  # Get sequence IDs for the current genotype
  seq_ids_gen <- metadata_gen$Sequence_name
  seq_ids_present <- seq_ids_gen[seq_ids_gen %in% fasta_ids]
  
  if (length(seq_ids_present) == 0) {
    cat("Warning: No matching sequences in FASTA for genotype:", genotype, "\n")
    next
  }
  
  # Subset FASTA sequences
  fasta_gen <- fasta_sequences[seq_ids_present]
  
  # Define output paths
  fasta_output_path <- paste0(opt$outfile, genotype, ".fasta")
  metadata_tsv_output_path <- paste0(opt$outfile, genotype, "_infoTbl.tsv")
  metadata_csv_output_path <- paste0(opt$outfile, genotype, "_infoTbl.csv")
  
  # Write genotype-specific FASTA file
  tryCatch({
    writeXStringSet(fasta_gen, filepath = fasta_output_path)
  }, error = function(e) {
    cat("ERROR writing FASTA for genotype", genotype, ":", conditionMessage(e), "\n")
    quit(status = 1)
  })
  
  # Update metadata to only include sequences that were written
  metadata_gen <- metadata_gen %>% filter(Sequence_name %in% seq_ids_present)
  
  # Write genotype-specific metadata files
  tryCatch({
    write.table(metadata_gen,
                file = metadata_tsv_output_path,
                sep = "\t",
                col.names = TRUE,
                row.names = FALSE,
                quote = FALSE)
    
    write.csv(metadata_gen,
              file = metadata_csv_output_path,
              row.names = FALSE)
    
    cat("Completed genotype", genotype, ":", nrow(metadata_gen), "sequences\n")
  }, error = function(e) {
    cat("ERROR writing metadata for genotype", genotype, ":", conditionMessage(e), "\n")
    quit(status = 1)
  })
}

cat("All genotypes processed successfully!\n")
quit(status = 0)