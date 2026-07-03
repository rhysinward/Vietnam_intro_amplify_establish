#!/usr/bin/env Rscript

# Load necessary packages
required_packages <- c("ape", "optparse")
suppressMessages(
  for (package in required_packages) {
    if (!require(package, character.only = TRUE)) {
      install.packages(package, repos = "http://cran.us.r-project.org")
      library(package, character.only = TRUE)
    }
  }
)

# Define and parse command-line options using optparse
library(optparse)

option_list <- list(
  make_option(c("-i", "--input"), type = "character", default = NULL,
              help = "Path to the input Nexus tree file [required].",
              metavar = "character"),
  make_option(c("-o", "--output"), type = "character", default = "timetree_cleaned.nexus",
              help = "Path for the output cleaned Nexus tree file [default = %default].",
              metavar = "character")
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

# Validate input argument
if (is.null(opt$input)) {
  print_help(opt_parser)
  stop("Error: The --input argument is required.\n", call. = FALSE)
}

# Read the tree from the input Nexus file
tree <- read.nexus(opt$input)
tree <- as.phylo(tree)
# Write the cleaned tree to the output Nexus file
cat("Writing cleaned tree to:", opt$output, "\n")
write.nexus(tree, file = opt$output)

# Optional: Print a success message
cat("Cleaned tree successfully written to", opt$output, "\n")
