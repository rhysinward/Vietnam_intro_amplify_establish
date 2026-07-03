## load packages
required_packages <- c("optparse", "dplyr","lubridate","tidyr",
                       "readr","ape","seqinr","countrycode",
                       "ggplot2","purrr","zoo","rlang","wrswoR")
suppressMessages(
  for (package in required_packages) {
    if (!require(package, character.only = TRUE)) {
      install.packages(package, repos = "http://cran.us.r-project.org")
    }
    library(package, character.only = TRUE)
  }
)

# Define and parse command-line options
opt_parser <- OptionParser(
  option_list = list(
    make_option(c("-m", "--metadata"), type="character", help="Input tsv file containing metadata from GenBank, with sequence identifiers matching those in the input fasta file."),
    make_option(c("-f", "--fasta"), type="character", help="Input fasta file, with sequence identifiers matching those in the metadata file."),
    make_option(c("-o", "--output_dir_fasta"), type="character", default="subsampled", help="Output directory for subsampled sequences and metadata"),
    make_option(c("-a", "--output_dir_csv"), type="character", default="subsampled", help="Output directory for subsampled sequences and metadata")
  )
)

opt = parse_args(opt_parser)

##########################################################
## read in input metadata file
##########################################################
if (!is.null(opt$metadata)) {
  metadata.df <- read.csv(opt$metadata)
} else {
  cat("Input metadata file required. Exiting now...\n")
  quit(status = 1)
}

## read in input fasta file
if (!is.null(opt$fasta)) {
  seqs <- read.fasta(opt$fasta)
} else {
  cat("Input fasta file required. Exiting now...\n")
  quit(status = 1)
}

##########################################################
## Clean sequence names (replace special characters)
##########################################################
# Function to clean names
clean_name <- function(name) {
  name <- gsub("(", "_", name, fixed = TRUE)
  name <- gsub(")", "_", name, fixed = TRUE)
  name <- gsub(",", "_", name, fixed = TRUE)
  name <- gsub("*", "_", name, fixed = TRUE)
  name <- gsub("'", "_", name, fixed = TRUE)
  name <- gsub("&", "_", name, fixed = TRUE)  # ← ADD THIS for J&K
  name <- gsub(":", "_", name, fixed = TRUE)  # ← Good to add this too
  name <- gsub(";", "_", name, fixed = TRUE)  # ← And this
  name <- gsub(" ", "_", name, fixed = TRUE)  # ← And spaces
  name <- gsub("_+", "_", name)               # Collapse multiple underscores
  name <- gsub("^_+|_+$", "", name)           # Remove leading/trailing underscores
  return(name)
}

# Apply to sequences
names(seqs) <- sapply(names(seqs), clean_name)

# Apply to metadata
metadata.df$Sequence_name <- sapply(metadata.df$Sequence_name, clean_name)

##########################################################
## Rename columns for TreeTime compatibility
##########################################################
metadata.df <- metadata.df %>% rename(date = Decimal_Date)
metadata.df <- metadata.df %>% rename(name = Sequence_name)
metadata.df$Country <- gsub("Viet_Nam", "Vietnam", metadata.df$Country)

##########################################################
## Remove problematic sequences
##########################################################
# NOTE: run-specific blocklist of sequences to drop. GISAID (EPI_ISL) entries
# were removed before publication; add your own IDs (full
# name|country|...|date strings) as needed.
sequences_to_remove <- c(
  "OP909734.1|Singapore|NA|NA|Dengue_2|2020-01-15|2020.03835616438"
)

# Remove from sequences
seqs <- seqs[!names(seqs) %in% sequences_to_remove]

# *** FIX: Also remove from metadata! ***
metadata.df <- metadata.df %>%
  filter(!name %in% sequences_to_remove)

##########################################################
## Final consistency check
##########################################################
# Get sequence names from FASTA
seq_names_in_fasta <- names(seqs)

# Filter metadata to only include sequences present in FASTA
metadata.df <- metadata.df %>%
  filter(name %in% seq_names_in_fasta)

# Check if any sequences in FASTA are missing from metadata (shouldn't happen but good to check)
missing_in_metadata <- setdiff(seq_names_in_fasta, metadata.df$name)
if (length(missing_in_metadata) > 0) {
  cat("WARNING:", length(missing_in_metadata), "sequences in FASTA but not in metadata. Removing from FASTA.\n")
  seqs <- seqs[names(seqs) %in% metadata.df$name]
}

cat("Final counts:\n")
cat("  Sequences in FASTA:", length(seqs), "\n")
cat("  Rows in metadata:", nrow(metadata.df), "\n")

##########################################################
## Write outputs
##########################################################
Serotype <- unique(metadata.df$Serotype)

write.fasta(sequences = seqs, 
            names = names(seqs),
            file.out = paste0(opt$output_dir_fasta))

write.csv(metadata.df,
          file = paste0(opt$output_dir_csv),
          row.names = FALSE, 
          quote = FALSE)

cat("Reformatting completed successfully!\n")