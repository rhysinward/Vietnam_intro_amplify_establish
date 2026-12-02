#!/usr/bin/env Rscript
## TASK 2a — R_env imputation diagnostic, broken down by genotype x region.
## Replicates the simulator's exact horizon enumeration (get_renv_trajectory in
## multilayer_renewal_simple.R, lines ~199-222): for each introduction, walk
## SIM_HORIZON_WEEKS forward with 52-week wrap; a week is "imputed" when its
## (region, year, week) key is absent from regional_weekly_renv.csv (the
## simulator then substitutes the regional mean).  No simulation is run —
## imputation depends only on (region, intro_year, intro_week) and the horizon.

suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr) })

BASE  <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal/model_input"
OUT   <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal/results_renewal_simple_v3_geomean/tables"
SIM_HORIZON_WEEKS <- 156
region_order <- c("Northern_Vietnam", "Central_Vietnam", "Southern_Vietnam")

## --- load exactly as the model does -----------------------------------------
raw <- bind_rows(
  read_tsv(file.path(BASE, "posterior_introductions_2II.tsv"), show_col_types = FALSE) %>%
    mutate(genotype = "2II"),
  read_tsv(file.path(BASE, "posterior_introductions_2V.tsv"), show_col_types = FALSE) %>%
    mutate(genotype = "2V"))
regional_weekly <- read_csv(file.path(BASE, "regional_weekly_renv.csv"),
                            show_col_types = FALSE)
present <- with(distinct(regional_weekly, region, year, week),
                paste(region, year, week, sep = "_"))
present_set <- new.env(hash = TRUE, parent = emptyenv())
for (kk in present) assign(kk, TRUE, envir = present_set)

model_df <- raw %>%
  rename(region = target_location) %>%
  mutate(intro_year = as.integer(floor(tmrca)),
         intro_doy  = (tmrca - intro_year) * 365.25,
         intro_week = as.integer(pmin(pmax(floor(intro_doy / 7) + 1, 1), 52))) %>%
  filter(intro_year >= min(regional_weekly$year), region %in% region_order)

## --- miss count over the horizon, per UNIQUE (region, year, week) key --------
miss_for_key <- function(region, iy, iw) {
  miss <- 0L
  for (t in seq_len(SIM_HORIZON_WEEKS)) {
    cw <- iw + t - 1L; cy <- iy
    if (cw > 52L) { cy <- cy + (cw - 1L) %/% 52L; cw <- ((cw - 1L) %% 52L) + 1L }
    if (!exists(paste(region, cy, cw, sep = "_"), envir = present_set, inherits = FALSE))
      miss <- miss + 1L
  }
  miss
}
keys <- model_df %>% distinct(region, intro_year, intro_week)
keys$n_miss <- vapply(seq_len(nrow(keys)),
                      function(i) miss_for_key(keys$region[i], keys$intro_year[i],
                                               keys$intro_week[i]), integer(1))

df <- model_df %>%
  left_join(keys, by = c("region", "intro_year", "intro_week")) %>%
  mutate(any_imp = n_miss > 0L)

## --- aggregate by genotype x region -----------------------------------------
fmt_reg <- function(x) factor(x, levels = region_order)
by_gr <- df %>%
  group_by(genotype, region) %>%
  summarise(n_intros            = n(),
            horizon_weeks       = SIM_HORIZON_WEEKS,
            total_intro_weeks   = n() * SIM_HORIZON_WEEKS,
            imputed_weeks       = sum(n_miss),
            pct_weeks_imputed   = round(100 * sum(n_miss) /
                                          (n() * SIM_HORIZON_WEEKS), 3),
            n_intros_any_imp    = sum(any_imp),
            pct_intros_any_imp  = round(100 * mean(any_imp), 2),
            median_miss_wks     = median(n_miss),
            max_miss_wks        = max(n_miss),
            .groups = "drop") %>%
  arrange(genotype, fmt_reg(region))

overall <- df %>%
  summarise(genotype = "ALL", region = "ALL", n_intros = n(),
            horizon_weeks = SIM_HORIZON_WEEKS,
            total_intro_weeks = n() * SIM_HORIZON_WEEKS,
            imputed_weeks = sum(n_miss),
            pct_weeks_imputed = round(100 * sum(n_miss) / (n() * SIM_HORIZON_WEEKS), 3),
            n_intros_any_imp = sum(any_imp),
            pct_intros_any_imp = round(100 * mean(any_imp), 2),
            median_miss_wks = median(n_miss), max_miss_wks = max(n_miss))

out <- bind_rows(by_gr, overall)
write_csv(out, file.path(OUT, "renv_imputation_by_genotype_region.csv"))

cat("=== TASK 2a — R_env imputation by genotype x region",
    "(intro-weighted, 156-wk horizon) ===\n")
print(as.data.frame(out), row.names = FALSE)
cat(sprintf("\nWrote %s\n", file.path(OUT, "renv_imputation_by_genotype_region.csv")))
cat(sprintf("Last week in regional series: max year=%d\n", max(regional_weekly$year)))
