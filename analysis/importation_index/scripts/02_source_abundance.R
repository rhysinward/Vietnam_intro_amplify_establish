## =============================================================================
## 02_source_abundance.R — Steps 2 & 3.
## Lineage frequency p_igt (observed / rolling-3mo / beta-binomial / quarterly),
## regional per-capita incidence C_it/N_i, GI-kernel infectious prevalence, and
## lineage-specific source abundance A_igt = (C_it/N_i) * p_igt.
## Writes derived_data/{lineage_frequency_region_month, regional_incidence_month,
##                      source_abundance_region_lineage_month}.csv
## =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(zoo); library(stringr)
})
source("/Users/rhysinward/Documents/Chapter_1_Vietnam/analysis_ch1_importation_index/config/config.R")

months_seq <- format(seq(as.Date(paste0(PARAM$index_month_min, "-01")),
                         as.Date(paste0(PARAM$index_month_max, "-01")), by = "month"), "%Y-%m")
grid <- expand_grid(region = PARAM$regions, month = months_seq)

## ---- lineage frequency (from unique DENV-2 taxa written by the audit) --------
tax <- read_csv(file.path(DIR$derived, "denv2_taxa_region_month.csv"), show_col_types = FALSE)
counts <- tax %>% count(region, month, genotype) %>%
  pivot_wider(names_from = genotype, values_from = n, values_fill = 0) %>%
  rename(n2II = `2II`, n2V = `2V`)
lf <- grid %>% left_join(counts, by = c("region", "month")) %>%
  mutate(n2II = coalesce(n2II, 0L), n2V = coalesce(n2V, 0L), n_total = n2II + n2V) %>%
  arrange(region, month) %>% group_by(region) %>%
  mutate(
    ## (1) observed monthly frequency where >= min genomes
    freq_obs = ifelse(n_total >= PARAM$min_genomes_primary, n2II / n_total, NA_real_),
    ## (2) rolling 3-month counts -> frequency
    roll_2II = rollapplyr(n2II, PARAM$rolling_window_months, sum, partial = TRUE),
    roll_tot = rollapplyr(n_total, PARAM$rolling_window_months, sum, partial = TRUE),
    freq_roll3 = ifelse(roll_tot > 0, roll_2II / roll_tot, NA_real_),
    ## (3) beta-binomial (Jeffreys) smoothing on rolling counts -> mean + 95% CrI
    bb_a = roll_2II + PARAM$beta_prior["a"], bb_b = (roll_tot - roll_2II) + PARAM$beta_prior["b"],
    freq_bb = bb_a / (bb_a + bb_b),
    freq_bb_lo = qbeta(0.025, bb_a, bb_b), freq_bb_hi = qbeta(0.975, bb_a, bb_b)) %>%
  ungroup()
## (4) quarterly frequency (sensitivity)
lfq <- tax %>% mutate(q = paste0(substr(month,1,4), "-Q", (as.integer(substr(month,6,7))-1)%/%3 + 1)) %>%
  count(region, q, genotype) %>% pivot_wider(names_from = genotype, values_from = n, values_fill = 0) %>%
  mutate(freq_quarterly = `2II` / pmax(`2II` + `2V`, 1)) %>% select(region, q, freq_quarterly)
lf <- lf %>% mutate(q = paste0(substr(month,1,4), "-Q", (as.integer(substr(month,6,7))-1)%/%3 + 1)) %>%
  left_join(lfq, by = c("region","q"))
## region-level fallback frequency (whole window) where a region-month is empty
reg_overall <- tax %>% count(region, genotype) %>% pivot_wider(names_from=genotype, values_from=n, values_fill=0) %>%
  transmute(region, freq_region_overall = `2II` / pmax(`2II` + `2V`, 1))
lf <- lf %>% left_join(reg_overall, by = "region") %>%
  ## PRIMARY frequency: beta-binomial rolling estimate; fall back to region overall if no nearby genomes
  mutate(freq_primary = ifelse(roll_tot > 0, freq_bb, freq_region_overall),
         freq_2II = freq_primary, freq_2V = 1 - freq_primary)
write_csv(lf %>% select(region, month, n2II, n2V, n_total, freq_obs, freq_roll3,
                        freq_bb, freq_bb_lo, freq_bb_hi, freq_quarterly,
                        freq_region_overall, freq_primary),
          file.path(DIR$derived, "lineage_frequency_region_month.csv"))

## ---- regional per-capita incidence (sentinel provinces -> region) -----------
inc <- read_csv(IN$incidence, show_col_types = FALSE, progress = FALSE) %>%
  mutate(region = PARAM$incidence_prov_region[province]) %>% filter(!is.na(region)) %>%
  mutate(month = sprintf("%04d-%02d", year, month))
reg_inc <- inc %>% group_by(region, month) %>%
  summarise(cases = sum(cases, na.rm = TRUE), population = sum(population, na.rm = TRUE),
            .groups = "drop") %>%
  mutate(incidence_pc = cases / population)      # per-capita all-serotype incidence C_it/N_i

## GI infectiousness kernel (gamma mean 16d sd 5d) discretised to MONTH lags 0,1
sh <- (PARAM$gi_mean_days / PARAM$gi_sd_days)^2; rt <- sh / PARAM$gi_mean_days
v <- diff(pgamma(c(0, 30, 60, 90), shape = sh, rate = rt)); v <- v / sum(v)   # lag 0,1,2 months
reg_inc <- reg_inc %>% arrange(region, month) %>% group_by(region) %>%
  mutate(inc_kernel = v[1]*incidence_pc +
                      v[2]*lag(incidence_pc, 1, default = 0) +
                      v[3]*lag(incidence_pc, 2, default = 0)) %>% ungroup()
write_csv(reg_inc, file.path(DIR$derived, "regional_incidence_month.csv"))
message(sprintf("GI monthly kernel weights (lag 0,1,2): %.3f, %.3f, %.3f", v[1], v[2], v[3]))

## ---- lineage-specific source abundance A_igt = (C_it/N_i) * p_igt -----------
ab <- lf %>% select(region, month, n_total, freq_2II, freq_2V, freq_bb_lo, freq_bb_hi) %>%
  left_join(reg_inc %>% select(region, month, incidence_pc, inc_kernel), by = c("region","month")) %>%
  pivot_longer(c(freq_2II, freq_2V), names_to = "lineage", values_to = "lineage_frequency") %>%
  mutate(lineage = sub("freq_", "", lineage),
         ## frequency uncertainty bounds for the 2II line (2V is complementary)
         lf_lo = ifelse(lineage == "2II", freq_bb_lo, 1 - freq_bb_hi),
         lf_hi = ifelse(lineage == "2II", freq_bb_hi, 1 - freq_bb_lo),
         source_abundance      = incidence_pc * lineage_frequency,   # A_igt (simple)
         source_prevalence_gi  = inc_kernel  * lineage_frequency,    # V_igt (kernel)
         source_abundance_lo   = incidence_pc * lf_lo,
         source_abundance_hi   = incidence_pc * lf_hi) %>%
  select(region, month, lineage, lineage_frequency, lineage_frequency_n = n_total,
         lf_lo, lf_hi, incidence_pc, inc_kernel, source_abundance, source_prevalence_gi,
         source_abundance_lo, source_abundance_hi)
write_csv(ab, file.path(DIR$derived, "source_abundance_region_lineage_month.csv"))

cat("\n== Step 2/3 source abundance ==\n")
cat("Cumulative source abundance (sum over index window) by region x lineage:\n")
print(ab %>% group_by(region, lineage) %>%
        summarise(cum_abundance = sum(source_abundance, na.rm = TRUE), .groups = "drop") %>%
        mutate(region = PARAM$region_short[region]) %>%
        pivot_wider(names_from = lineage, values_from = cum_abundance) %>% as.data.frame(),
      digits = 3)
cat("\nMonths with >=", PARAM$min_genomes_primary, "genomes (observed freq available):",
    sum(lf$n_total >= PARAM$min_genomes_primary), "of", nrow(lf), "region-months\n")
