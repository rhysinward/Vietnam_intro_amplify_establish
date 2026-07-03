## load packages
required_packages <- c("optparse", "dplyr","lubridate","tidyr",
                       "readr","ape","seqinr","countrycode",
                       "ggplot2","purrr","zoo","rlang","wrswoR")

# Function to load required packages
load_packages <- function(packages) {
  for (pkg in packages) {
    if (!suppressPackageStartupMessages(require(pkg, character.only = TRUE))) {
      stop(paste0(
        "The required package '", pkg, "' is not installed. ",
        "Please install it using install.packages('", pkg, "') and try again."
      ), call. = FALSE)
    }
  }
}

load_packages(required_packages)

# Define and parse command-line options
opt_parser <- OptionParser(
  option_list = list(
    make_option(c("-m", "--metadata"), type="character", help="Input metadata file."),
    make_option(c("-f", "--fasta"), type="character", help="Input FASTA file."),
    make_option(c("-c", "--location_local"), type="character", help="CSV for location granularity."),
    make_option(c("-x", "--location_background"), type="character", help="CSV for background locations."),
    make_option(c("-t", "--time_interval"), type="character", default='Year', help="Sampling interval (Year, Month, Week)."),
    make_option(c("-n", "--number_sequences_local"), type="character", help="Number of sequences from local."),
    make_option(c("-e", "--number_sequences_background"), type="numeric", help="Number of sequences from background."),
    make_option(c("-w", "--sampling_method"), type="character", default='Even', help="Sampling method: Even or Proportional."),
    make_option(c("-p", "--outfile_plots"), type="character", default="subsampled", help="Base name for output plots."),
    make_option(c("-i", "--outfile_fasta_csv"), type="character", default="subsampled", help="Base name for output FASTA and CSV files.")
  )
)

opt = parse_args(opt_parser)

##########################################################
## main
##########################################################

# SET SEED FOR CONSISTENT SAMPLING REPRODUCTION
set.seed(123)

##########################################################
# Step 1: read in data
##########################################################
if (!is.null(opt$metadata)) {
  metadata.df <- read.csv(opt$metadata)
} else {
  cat("Input metadata file required. Exiting now...\n")
  quit(status = 1)
}

if (!is.null(opt$fasta)) {
  seqs <- read.fasta(opt$fasta)
} else {
  cat("Input fasta file required. Exiting now...\n")
  quit(status = 1)
}

if (!is.null(opt$location_background)) {
  proportional_variable <- read.csv(opt$location_background)
}

##########################################################
# Step 2: processing of metadata
##########################################################

# Extract identifiers from FASTA file
seq_name <- as.data.frame(as.matrix(attributes(seqs)$names))

# Filter metadata to only include rows with identifiers that match the FASTA file
length_before <- nrow(metadata.df)
metadata.df <- metadata.df[metadata.df$Sequence_name %in% seq_name$V1, ]
metadata.df <- as.data.frame(metadata.df)

if (nrow(metadata.df) < length_before) {
  cat("Removed", length_before - nrow(metadata.df), "sequences not in FASTA\n")
}

# STANDARDIZE COUNTRY NAMES - do this FIRST before any processing
metadata.df$Country <- gsub("_", " ", metadata.df$Country)
metadata.df$Country <- gsub("Viet Nam", "Vietnam", metadata.df$Country)
metadata.df$Country <- gsub("South Korea", "Korea (Republic of)", metadata.df$Country)
metadata.df$Country <- gsub("Republic of the Congo", "Congo (Republic of)", metadata.df$Country)
metadata.df$Country <- ifelse(metadata.df$Country == "Micronesia", "Micronesia (Federated States of)", metadata.df$Country)
metadata.df$Country <- ifelse(metadata.df$Country == "Borneo", "Indonesia", metadata.df$Country)

# Remove invalid locations
remove_countries <- c("Pacific Ocean")
metadata.df <- metadata.df %>%
  filter(!Country %in% remove_countries)

# Add date columns
metadata.df <- metadata.df %>%
  mutate(Date = as.Date(Date, format = "%Y-%m-%d")) %>%
  mutate(Year = year(Date)) %>%
  mutate(Month = floor_date(Date, "month")) %>%
  mutate(Week = floor_date(Date, "week"))

# Add continent
metadata.df$Continent <- countrycode(metadata.df$Country, origin = "country.name", destination = "continent")
metadata.df$Continent <- ifelse(metadata.df$Country == "Saint Martin", "Americas", metadata.df$Continent)

# Read location of interest CSV
if (!is.null(opt$location_local)) {
  location_of_interest <- read.csv(opt$location_local, strip.white = TRUE)
} else {
  cat("Input location file required. Exiting now...\n")
  quit(status = 1)
}

# Get the column name and values of interest
column_of_interest <- colnames(location_of_interest)[1]
values_of_interest <- location_of_interest[, 1]

# STANDARDIZE values_of_interest to match cleaned metadata
values_of_interest <- gsub("_", " ", values_of_interest)
values_of_interest <- gsub("Viet Nam", "Vietnam", values_of_interest)

cat("\nLocation specification:\n")
cat("  Column:", column_of_interest, "\n")
cat("  Values:", paste(values_of_interest, collapse = ", "), "\n")

# Add time interval
time_interval <- opt$time_interval

# Add serotype/genotype
Serotype <- unique(metadata.df$Genotype)

# Filter metadata for locations of interest
metadata_countries_of_interest <- metadata.df %>%
  filter(!!sym(column_of_interest) %in% values_of_interest)

cat("  Found:", nrow(metadata_countries_of_interest), "sequences from location(s) of interest\n")

if (nrow(metadata_countries_of_interest) == 0) {
  cat("\nERROR: No sequences found for specified location(s).\n")
  cat("Available values in column '", column_of_interest, "':\n")
  print(unique(metadata.df[[column_of_interest]]))
  quit(status = 1)
}

##############################################################################
# Step 3: Select sample from Location of Interest
##############################################################################

# Add sampling weights
metadata_countries_of_interest <- metadata_countries_of_interest %>%
  group_by(!!sym(time_interval)) %>%
  mutate(weights = 1/n())

# Plot histogram
metadata_countries_of_interest_plot <- metadata_countries_of_interest %>%
  group_by(!!sym(time_interval)) %>%
  summarise(count = n(), .groups = 'drop')

plot_1 <- ggplot(metadata_countries_of_interest_plot, aes(x = !!sym(time_interval), y = count)) +
  geom_bar(stat = "identity") +
  labs(x = time_interval, y = "Number of Sequences", 
       title = paste0('Sequences per ', time_interval, ' in ', paste0(values_of_interest, collapse = "; "))) +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5))

ggsave(filename = paste0(opt$outfile_plots, "01_local_before_sampling_", Serotype, ".pdf"), 
       plot = plot_1, width = 7, height = 7)

# Determine number of local sequences to sample
if (!is.null(opt$number_sequences_local)) {
  if (opt$number_sequences_local == "all") {
    number_sequences_local <- nrow(metadata_countries_of_interest)
  } else {
    number_sequences_local <- as.numeric(opt$number_sequences_local)
  }
} else {
  number_sequences_local <- nrow(metadata_countries_of_interest)
}

number_sequences_local <- min(number_sequences_local, nrow(metadata_countries_of_interest))

cat("  Sampling:", number_sequences_local, "local sequences\n")

# Conduct weighted sampling
df_sample <- sample_int_crank(n = nrow(metadata_countries_of_interest), 
                              size = number_sequences_local,
                              prob = metadata_countries_of_interest$weights)

df_sample_location_of_interest <- metadata_countries_of_interest[df_sample,]

# Plot sampled data
df_sample_location_of_interest_plot <- df_sample_location_of_interest %>%
  group_by(!!sym(time_interval)) %>%
  summarise(count = n(), .groups = 'drop')

plot_2 <- ggplot(df_sample_location_of_interest_plot, aes(x = !!sym(time_interval), y = count)) +
  geom_bar(stat = "identity") +
  labs(x = time_interval, y = "Number of Sequences", 
       title = paste0('Sampled sequences per ', time_interval, ' in ', paste0(values_of_interest, collapse = "; "))) +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5))

ggsave(filename = paste0(opt$outfile_plots, "02_local_after_sampling_", Serotype, ".pdf"), 
       plot = plot_2, width = 7, height = 7)

##############################################################################
# Step 4: Select sample from background
##############################################################################

if (opt$sampling_method == 'Even') {
  
  # Filter background sequences
  if (exists("proportional_variable")) {
    background_metadata_even <- metadata.df %>%
      filter(!(!!sym(column_of_interest) %in% values_of_interest)) %>%
      filter(!!sym(column_of_interest) %in% unique(proportional_variable$Location))
  } else {
    background_metadata_even <- metadata.df %>%
      filter(!(!!sym(column_of_interest) %in% values_of_interest))
  }
  
  cat("  Background sequences available:", nrow(background_metadata_even), "\n")
  
  # Check if there are any background sequences
  if (nrow(background_metadata_even) == 0) {
    cat("  WARNING: No background sequences available. Using only local sequences.\n")
    final_sample <- df_sample_location_of_interest
    
  } else {
    
    # Add sampling weights
    background_metadata_even <- background_metadata_even %>%
      group_by(!!sym(time_interval), !!sym(column_of_interest)) %>%
      mutate(weights = 1/n())
    
    # Plot background before sampling
    background_metadata_plot_even <- background_metadata_even %>%
      group_by(!!sym(time_interval), !!sym(column_of_interest)) %>%
      summarise(count = n(), .groups = 'drop')
    
    plot_3 <- ggplot(background_metadata_plot_even, aes(x = !!sym(time_interval), y = count, 
                                                        fill = !!sym(column_of_interest))) +
      geom_bar(stat = "identity", position = "stack") +
      labs(x = time_interval, y = "Number of Sequences", 
           title = "Background sequences before sampling") +
      theme_bw() +
      theme(plot.title = element_text(hjust = 0.5),
            legend.text = element_text(size = 5),
            legend.key.size = unit(0.2, "cm"),
            legend.spacing.y = unit(0.1, "cm"),
            legend.margin = margin(2, 2, 2, 2)) +
      guides(fill = guide_legend(ncol = 3, byrow = FALSE))
    
    ggsave(filename = paste0(opt$outfile_plots, "03_background_before_sampling_", Serotype, ".pdf"), 
           plot = plot_3, width = 7, height = 7)
    
    # Calculate number of background sequences to sample
    if (!is.null(opt$number_sequences_background)) {
      number_sequences_background <- opt$number_sequences_background
      
      if (number_sequences_background > 0 && number_sequences_background < 1) {
        # Percentage
        number_sequences_background_calculated <- floor(number_sequences_background * nrow(background_metadata_even))
      } else if (number_sequences_background >= 1) {
        # Fixed number
        number_sequences_background_calculated <- floor(number_sequences_background)
      } else {
        stop("Error: 'number_sequences_background' must be a positive number.")
      }
    } else {
      # Default: 10%
      number_sequences_background_calculated <- floor(0.1 * nrow(background_metadata_even))
    }
    
    # Ensure at least 1 but not more than available
    number_sequences_background_calculated <- max(1, number_sequences_background_calculated)
    number_sequences_background_calculated <- min(number_sequences_background_calculated, 
                                                  nrow(background_metadata_even))
    
    cat("  Sampling:", number_sequences_background_calculated, "background sequences\n")
    
    # Perform sampling
    df_sample_bg <- sample_int_crank(
      n = nrow(background_metadata_even),
      size = number_sequences_background_calculated,
      prob = background_metadata_even$weights
    )
    
    background_sample_even <- background_metadata_even[df_sample_bg, ]
    
    # Plot background after sampling
    background_sample_plot_even <- background_sample_even %>%
      group_by(!!sym(time_interval), !!sym(column_of_interest)) %>%
      summarise(count = n(), .groups = 'drop')
    
    plot_4 <- ggplot(background_sample_plot_even, aes(x = !!sym(time_interval), y = count,
                                                      fill = !!sym(column_of_interest))) +
      geom_bar(stat = "identity", position = "stack") +
      labs(x = time_interval, y = "Number of Sequences", 
           title = "Background sequences after sampling") +
      theme_bw() +
      theme(plot.title = element_text(hjust = 0.5),
            legend.text = element_text(size = 5),
            legend.key.size = unit(0.2, "cm"),
            legend.spacing.y = unit(0.1, "cm"),
            legend.margin = margin(2, 2, 2, 2)) +
      guides(fill = guide_legend(ncol = 3, byrow = FALSE))
    
    ggsave(filename = paste0(opt$outfile_plots, "04_background_after_sampling_", Serotype, ".pdf"), 
           plot = plot_4, width = 7, height = 7)
    
    # Merge local and background
    final_sample <- rbind(df_sample_location_of_interest, background_sample_even)
  }
  
} else {
  # Proportional sampling
  stop("Proportional sampling method not fully implemented yet")
}

cat("\nFinal sample contains:", nrow(final_sample), "sequences\n")

##############################################################################
# Step 5: Save the final sample
##############################################################################

seq_name <- as.data.frame(as.matrix(attributes(seqs)$names))

keep <- seq_name %>%
  filter(V1 %in% final_sample$Sequence_name)

taxa_split <- data.frame(do.call('rbind', strsplit(as.character(keep$V1), '|', fixed = TRUE)))
taxa_split$name <- keep$V1
species.to.keep <- taxa_split$name

vec.names <- unlist(lapply(strsplit(names(seqs), ";"), function(x) x[length(x)]))
vec.tokeep <- which(vec.names %in% species.to.keep)

# Write output files
write.fasta(sequences = seqs[vec.tokeep], 
            names = names(seqs)[vec.tokeep],
            file.out = paste0(opt$outfile_fasta_csv, '.fasta'))

write.csv(final_sample,
          file = paste0(opt$outfile_fasta_csv, "_infoTbl.csv"),
          row.names = FALSE, quote = FALSE)

cat("Subsampling completed successfully!\n")
cat("Output files:\n")
cat("  FASTA:", paste0(opt$outfile_fasta_csv, '.fasta'), "\n")
cat("  Metadata:", paste0(opt$outfile_fasta_csv, "_infoTbl.csv"), "\n")