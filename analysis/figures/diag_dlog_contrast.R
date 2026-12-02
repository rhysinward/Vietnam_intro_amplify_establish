## Diagnostic: trace the Δlog₁₀(descendant taxa) contrast and its CI.
##
## Reported in the manuscript / Figure 3c:
##   Northern  +1.06 (+0.54, +1.06)
##   Central   +0.10 (+0.00, +0.85)
##   Southern  +0.54 (+0.30, +0.54)
## Every point estimate sits exactly on a CI bound — flag for indexing bug.

suppressPackageStartupMessages({
  library(dplyr); library(tidyr)
})

setwd("/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_plots")
F2DIR <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/figure_2_data"
region_order <- c("Northern Vietnam", "Central Vietnam", "Southern Vietnam")
region_map_lookup <- c(Southern_Vietnam = "Southern Vietnam",
                       Central_Vietnam  = "Central Vietnam",
                       Northern_Vietnam = "Northern Vietnam")

load_introductions <- function(path, label) {
  read.delim(path, stringsAsFactors = FALSE) %>%
    filter(!is.na(tmrca), tmrca > 1900,
           !is.na(first_seen), first_seen > 1900,
           !is.na(last_seen),  last_seen  > 1900,
           last_seen >= first_seen,
           ntaxa >= 1,
           target_location %in% names(region_map_lookup)) %>%
    transmute(posterior_sample,
              Genotype = label,
              Region   = factor(region_map_lookup[target_location],
                                levels = region_order),
              tmrca,
              persistence_yr = pmax(last_seen - tmrca, 0),
              persistence_wk = pmax(last_seen - first_seen, 0) * 52,
              ntaxa, source, target_location)
}
intro <- bind_rows(
  load_introductions(file.path(F2DIR, "posterior_introductions_2II.tsv"),
                     "DENV-2II"),
  load_introductions(file.path(F2DIR, "posterior_introductions_2V.tsv"),
                     "DENV-2V"))

intro_med <- intro %>%
  mutate(tmrca_year = floor(tmrca)) %>%
  group_by(Genotype, Region, source, target_location, tmrca_year) %>%
  summarise(persistence_yr = median(persistence_yr),
            persistence_wk = median(persistence_wk),
            ntaxa          = median(ntaxa),
            .groups = "drop")

cat("\n=== Per-region n (after collapse) ===\n")
print(intro_med %>% count(Region, Genotype) %>%
      pivot_wider(names_from = Genotype, values_from = n))

cat("\n=== Median ntaxa per (Region, Genotype) ===\n")
print(intro_med %>% group_by(Region, Genotype) %>%
      summarise(median_ntaxa = median(ntaxa), .groups = "drop") %>%
      pivot_wider(names_from = Genotype, values_from = median_ntaxa))

## ---- BUGGY method (as currently in make_figure3.R) ----------------------
buggy_contrast <- function(d, B = 2000, seed = 11) {
  set.seed(seed)
  log_med <- function(x) log(median(x))
  obs <- log_med(d$ntaxa[d$Genotype == "DENV-2II"]) -
         log_med(d$ntaxa[d$Genotype == "DENV-2V"])
  boot <- replicate(B, {
    # ---- BUG: resamples *all* rows together; no stratification by genotype.
    # With small n, many resamples lose 2II or 2V entirely, returning NA;
    # the surviving samples are dominated by the original integer medians
    # so quantile(0.975) coincides with the observed value.
    s <- d[sample.int(nrow(d), replace = TRUE), ]
    a <- s$ntaxa[s$Genotype == "DENV-2II"]
    b <- s$ntaxa[s$Genotype == "DENV-2V"]
    if (length(a) < 1 || length(b) < 1) return(NA_real_)
    log_med(a) - log_med(b)
  })
  tibble(d_logmed = obs,
         lo  = quantile(boot, 0.025, na.rm = TRUE),
         hi  = quantile(boot, 0.975, na.rm = TRUE),
         n_na = sum(is.na(boot)),
         n_boot = sum(!is.na(boot)))
}

## ---- FIXED method: stratified bootstrap within genotype -----------------
fixed_contrast <- function(d, B = 5000, seed = 11) {
  set.seed(seed)
  log_med <- function(x) log(median(x))
  a0 <- d$ntaxa[d$Genotype == "DENV-2II"]
  b0 <- d$ntaxa[d$Genotype == "DENV-2V"]
  obs <- log_med(a0) - log_med(b0)
  boot <- replicate(B, {
    a <- sample(a0, length(a0), replace = TRUE)
    b <- sample(b0, length(b0), replace = TRUE)
    log_med(a) - log_med(b)
  })
  tibble(d_logmed = obs,
         lo = quantile(boot, 0.025, na.rm = TRUE),
         hi = quantile(boot, 0.975, na.rm = TRUE),
         n_distinct_boot = length(unique(boot)))
}

cat("\n=== Per-region contrast — current (BUGGY) method ===\n")
buggy_out <- intro_med %>%
  group_by(Region) %>%
  group_modify(~buggy_contrast(.x)) %>%
  ungroup() %>%
  mutate(across(c(d_logmed, lo, hi), ~ round(. / log(10), 2)))
print(buggy_out)

cat("\n=== Per-region contrast — fixed (stratified) method ===\n")
fixed_out <- intro_med %>%
  group_by(Region) %>%
  group_modify(~fixed_contrast(.x)) %>%
  ungroup() %>%
  mutate(across(c(d_logmed, lo, hi), ~ round(. / log(10), 2)))
print(fixed_out)

cat("\nNote: values printed in log10 units (manuscript convention).\n",
    "Δlog10 = (log10 median 2II ntaxa) − (log10 median 2V ntaxa).\n", sep = "")
