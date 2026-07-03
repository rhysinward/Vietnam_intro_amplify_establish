## load packages
required_packages <- c(
  "dplyr", "tidyverse", "tidyr", "dplyr",
  "seqinr", "ape", "optparse", "readr"
)

# Function to check and install packages
# and load necessary utility functions
source("code/_headers.R")

opt_parser <- OptionParser(
  option_list = list(
    make_option(c("-c", "--csv"), type = "character", help = "Input strain `infoTbl` csv file."),
    make_option(c("-f", "--fasta"), type = "character", help = "Input de-duped fasta file."),
    make_option(c("-o", "--outfile"), type = "character", help = "Base name for output files.")
  )
)

opt <- parse_args(opt_parser)

##########################################################
## main
##########################################################
# Load FASTA
if (!is.null(opt$fasta)) {
  fasta <- read.fasta(opt$fasta)
} else {
  stop("Input FASTA file is missing. Exiting now...")
}

seq_names <- as.data.frame(as.matrix(attributes(fasta)$names), stringsAsFactors = FALSE)

# Load Metadata
if (!is.null(opt$csv)) {
  metadata <- read.csv(opt$csv)
} else {
  stop("Input metadata file is missing. Exiting now...")
}

metadata$name_hyphy <- gsub("\\|", "_", metadata$name)

metadata$name_hyphy <- gsub("\\.", "_", metadata$name_hyphy)

metadata$name_hyphy <- gsub("-", "_", metadata$name_hyphy)

# Clean Metadata
metadata_cleaned <- filter(metadata, name_hyphy %in% seq_names$V1)

# Write Cleaned Metadata
write.csv(metadata_cleaned,
          file = paste0(opt$outfile),
          row.names = FALSE, quote=FALSE)
