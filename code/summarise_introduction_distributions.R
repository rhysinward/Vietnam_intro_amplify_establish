library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(lubridate)
library(scales)
library(viridis)
library(purrr)

# ============================================================================
# CONFIG
# ============================================================================

BASE_DIR <- "~/vietnam_updated_analysis/results"
FERTREE_DIR <- file.path(BASE_DIR, "fertree")
GENOTYPES <- c("1I", "2II", "2V", "4I")
VIETNAM_LOCS <- c("Southern_Vietnam", "Northern_Vietnam", "Central_Vietnam")

OUT_DIR <- file.path(FERTREE_DIR, "posterior_summary")
dir.create(file.path(OUT_DIR, "plots"), showWarnings = FALSE, recursive = TRUE)

decimal_to_date <- function(x) {
  year <- floor(x)
  frac <- x - year
  as.Date(paste0(year, "-01-01")) + round(frac * 365.25)
}

# ============================================================================
# 1. READ ALL GENOTYPES
# ============================================================================

cat("Reading posterior fertree outputs\n")

all_intros <- list()

for (geno in GENOTYPES) {
  f <- file.path(FERTREE_DIR, paste0("posterior_introductions_", geno, ".tsv"))
  
  if (!file.exists(f)) {
    cat("  WARNING: missing", geno, "\n")
    next
  }
  
  df <- read_tsv(f, show_col_types = FALSE)
  df$genotype <- geno
  all_intros[[geno]] <- df
  
  cat("  ", geno, ":", nrow(df), "transitions,",
      n_distinct(df$posterior_sample), "posterior samples\n")
}

intros_all <- bind_rows(all_intros)

# Check location names
cat("\nUnique 'to' locations:\n")
print(sort(unique(intros_all$to)))

# ============================================================================
# 2. FILTER TO VIETNAM INTRODUCTIONS
# ============================================================================

# Introductions INTO Vietnam regions (from outside that region)
intros <- intros_all %>%
  filter(to %in% VIETNAM_LOCS)

cat("\nFiltered to Vietnam introductions:", nrow(intros), "events\n")
cat("  Per location:\n")
print(intros %>% count(to))

# Add date columns
intros <- intros %>%
  mutate(
    intro_date = decimal_to_date(tmrca),
    intro_year = floor(tmrca),
    intro_month = month(intro_date)
  )

# ============================================================================
# 3. PER-SAMPLE SUMMARY
# ============================================================================

cat("\nComputing per-sample summaries\n")

# Need to account for samples with ZERO introductions to a location
sample_grid <- expand_grid(
  genotype = unique(intros$genotype),
  posterior_sample = unique(intros$posterior_sample),
  to = VIETNAM_LOCS
)

per_sample <- intros %>%
  group_by(genotype, posterior_sample, to) %>%
  summarise(
    n_introductions = n(),
    median_tmrca = median(tmrca, na.rm = TRUE),
    mean_lineage_size = mean(lineage_size, na.rm = TRUE),
    median_lineage_size = median(lineage_size, na.rm = TRUE),
    max_lineage_size = max(lineage_size, na.rm = TRUE),
    n_large = sum(lineage_size >= 5, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  right_join(sample_grid, by = c("genotype", "posterior_sample", "to")) %>%
  mutate(
    n_introductions = replace_na(n_introductions, 0),
    n_large = replace_na(n_large, 0)
  )

# Posterior CIs
posterior_summary <- per_sample %>%
  group_by(genotype, to) %>%
  summarise(
    n_samples = n(),
    n_intros_median = median(n_introductions),
    n_intros_lo = quantile(n_introductions, 0.025),
    n_intros_hi = quantile(n_introductions, 0.975),
    mean_size_median = median(mean_lineage_size, na.rm = TRUE),
    mean_size_lo = quantile(mean_lineage_size, 0.025, na.rm = TRUE),
    mean_size_hi = quantile(mean_lineage_size, 0.975, na.rm = TRUE),
    .groups = "drop"
  )

cat("\nPosterior summary:\n")
posterior_summary %>%
  mutate(across(where(is.numeric), ~round(., 1))) %>%
  print(n = 50)

# ============================================================================
# 4. SAVE
# ============================================================================

write_csv(intros, file.path(OUT_DIR, "introduction_events_posterior.csv"))
write_csv(per_sample, file.path(OUT_DIR, "per_sample_counts.csv"))
write_csv(posterior_summary, file.path(OUT_DIR, "posterior_summary_stats.csv"))

cat("\nSaved CSVs to:", OUT_DIR, "\n")

# ============================================================================
# 5. PLOTS
# ============================================================================

# ---- Bubble plot: timing × lineage size ----

p_bubble <- ggplot(intros, aes(x = intro_date, y = lineage_size)) +
  geom_point(aes(colour = to), alpha = 0.03, size = 0.6) +
  stat_summary_bin(
    aes(colour = to),
    fun = median, geom = "point", size = 2, binwidth = 90
  ) +
  scale_y_log10(labels = comma) +
  scale_colour_viridis_d(option = "D", end = 0.85) +
  facet_grid(to ~ genotype, scales = "free_y") +
  labs(
    x = "Introduction date (TMRCA)",
    y = "Lineage size (log scale)",
    title = "Introduction timing and lineage size — posterior distribution",
    colour = "Location"
  ) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "none", strip.text = element_text(face = "bold"))

ggsave(file.path(OUT_DIR, "plots", "bubble_timing_size.png"),
       p_bubble, width = 12, height = 8, dpi = 300)

# ---- Introduction count distributions ----

p_counts <- ggplot(per_sample, aes(x = n_introductions, fill = to)) +
  geom_histogram(binwidth = 1, colour = "white", linewidth = 0.2) +
  geom_vline(
    data = posterior_summary,
    aes(xintercept = n_intros_median),
    linetype = "dashed", colour = "red"
  ) +
  scale_fill_viridis_d(option = "D", end = 0.85) +
  facet_grid(to ~ genotype, scales = "free") +
  labs(
    x = "Number of introductions",
    y = "Posterior frequency",
    title = "Posterior distribution of introduction counts",
    subtitle = "Red dashed = posterior median"
  ) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "none")

ggsave(file.path(OUT_DIR, "plots", "introduction_counts.png"),
       p_counts, width = 10, height = 8, dpi = 300)

# ---- Seasonality ----

season_data <- intros %>%
  count(genotype, posterior_sample, to, intro_month) %>%
  complete(genotype, posterior_sample, to, intro_month = 1:12, fill = list(n = 0)) %>%
  group_by(genotype, to, intro_month) %>%
  summarise(
    median_n = median(n),
    lo = quantile(n, 0.025),
    hi = quantile(n, 0.975),
    .groups = "drop"
  )

p_season <- ggplot(season_data, aes(x = intro_month, y = median_n,
                                    colour = to, fill = to)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.5) +
  scale_x_continuous(breaks = 1:12, labels = month.abb) +
  scale_colour_viridis_d(option = "D", end = 0.85) +
  scale_fill_viridis_d(option = "D", end = 0.85) +
  facet_grid(to ~ genotype, scales = "free_y") +
  labs(
    x = "Month", y = "Introductions (median ± 95% CI)",
    title = "Seasonal distribution of introductions"
  ) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "none")

ggsave(file.path(OUT_DIR, "plots", "introduction_seasonality.png"),
       p_season, width = 10, height = 8, dpi = 300)

# ---- Source locations ----

source_summary <- intros %>%
  count(genotype, to, from) %>%
  group_by(genotype, to) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup() %>%
  arrange(genotype, to, desc(n))

p_sources <- source_summary %>%
  group_by(genotype, to) %>%
  slice_max(n, n = 8) %>%
  ungroup() %>%
  ggplot(aes(x = reorder(from, n), y = n, fill = to)) +
  geom_col() +
  coord_flip() +
  scale_fill_viridis_d(option = "D", end = 0.85) +
  facet_grid(to ~ genotype, scales = "free") +
  labs(x = "Source location", y = "Total introduction events (across posterior)",
       title = "Top source locations for introductions") +
  theme_minimal(base_size = 10) +
  theme(legend.position = "none")

ggsave(file.path(OUT_DIR, "plots", "source_locations.png"),
       p_sources, width = 12, height = 8, dpi = 300)

cat("\nDone! Plots saved to:", file.path(OUT_DIR, "plots"), "\n")