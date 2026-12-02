## TASK 1 analysis only — loads the cached per-replicate simulation
## (sim_v3geo_perrep.rds, written by task1_model_implied_observed.R) and
## builds the model-implied OBSERVED Δlog10 distribution.

suppressPackageStartupMessages({
  library(dplyr); library(tidyr)
})

ROOT <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal"
cache <- readRDS(file.path(ROOT, "sim_v3geo_perrep.rds"))
model_df <- cache$model_df
sim_C    <- cache$sim_C
RHO_HAT  <- cache$rho
PHI_HAT  <- cache$phi
N_SIM_PER_INTRO <- ncol(sim_C)

cat(sprintf("Cached %d intros × %d sim reps\n",
            nrow(sim_C), N_SIM_PER_INTRO))
cat(sprintf("ρ=%.5f  φ=%.4f\n", RHO_HAT, PHI_HAT))

region_pretty <- c(Northern_Vietnam = "Northern Vietnam",
                   Central_Vietnam  = "Central Vietnam",
                   Southern_Vietnam = "Southern Vietnam")

## ----- TASK 1: model-implied OBSERVED Δlog10 -----------------------------
N_DRAWS <- 200
set.seed(2027)

deltas <- vector("list", N_DRAWS)
for (k in seq_len(N_DRAWS)) {
  rep_i <- sample.int(N_SIM_PER_INTRO, nrow(sim_C), replace = TRUE)
  C_k   <- sim_C[cbind(seq_len(nrow(sim_C)), rep_i)]
  mu_k  <- pmax(RHO_HAT * C_k, 0)
  ntaxa_k <- rnbinom(length(mu_k), size = PHI_HAT, mu = mu_k)
  df_k <- tibble(
    genotype = model_df$genotype,
    region   = model_df$region,
    source   = model_df$source,
    tmrca    = model_df$intro_time,
    ntaxa    = ntaxa_k) %>%
    filter(ntaxa >= 1) %>%
    mutate(tmrca_year = floor(tmrca)) %>%
    group_by(genotype, region, source, tmrca_year) %>%
    summarise(ntaxa = median(ntaxa), .groups = "drop")
  contrasts_k <- df_k %>%
    group_by(region) %>%
    summarise(d = mean(log10(ntaxa[genotype == "2II"])) -
                  mean(log10(ntaxa[genotype == "2V"])),
              n_2II = sum(genotype == "2II"),
              n_2V  = sum(genotype == "2V"),
              .groups = "drop")
  deltas[[k]] <- contrasts_k %>% mutate(draw = k)
}

deltas_df <- bind_rows(deltas) %>%
  mutate(Region = factor(region_pretty[region], levels = region_pretty))

implied <- deltas_df %>%
  group_by(Region) %>%
  summarise(d_log10_med = round(median(d, na.rm = TRUE), 3),
            lo_95 = round(quantile(d, 0.025, na.rm = TRUE), 3),
            hi_95 = round(quantile(d, 0.975, na.rm = TRUE), 3),
            lo_50 = round(quantile(d, 0.25,  na.rm = TRUE), 3),
            hi_50 = round(quantile(d, 0.75,  na.rm = TRUE), 3),
            mean_n_2II = round(mean(n_2II, na.rm = TRUE)),
            mean_n_2V  = round(mean(n_2V,  na.rm = TRUE)),
            n_draws_valid = sum(!is.na(d)),
            .groups = "drop")

empirical <- tibble(
  Region = factor(c("Northern Vietnam","Central Vietnam","Southern Vietnam"),
                  levels = region_pretty),
  emp_d  = c(0.765, 0.271, 0.039),
  emp_lo = c(0.544, 0.042, -0.088),
  emp_hi = c(0.968, 0.465,  0.162))

cmp <- merge(empirical, implied, by = "Region") %>%
  mutate(emp_in_95 = emp_d >= lo_95 & emp_d <= hi_95)

cat("\n=== TASK 1 RESULT — Model-implied OBSERVED Δlog10 vs empirical ===\n")
print(cmp)

cat("\n=== LATENT (mean log10 C, from v3-geomean tables) ===\n")
ref_amp <- read.csv(file.path(ROOT,
                              "results_renewal_simple_v3_geomean", "tables",
                              "amplification_by_region_genotype.csv"))
latent <- ref_amp %>%
  select(genotype, region, mean_log10_C) %>%
  pivot_wider(names_from = genotype, values_from = mean_log10_C) %>%
  transmute(Region = factor(region_pretty[region], levels = region_pretty),
            latent_contrast = round(`2II` - `2V`, 3))
print(latent)

cat("\n=== Compression ladder per region ===\n")
print(merge(latent, implied[, c("Region","d_log10_med")], by = "Region") %>%
      merge(empirical[, c("Region","emp_d")], by = "Region") %>%
      transmute(Region,
                latent_contrast,
                model_implied_observed = d_log10_med,
                empirical_observed     = emp_d,
                compression_latent_to_implied = latent_contrast - d_log10_med,
                residual_implied_minus_emp    = d_log10_med - emp_d) %>%
      mutate(across(where(is.numeric), ~round(., 3))))

cat("\n=== SOUTHERN VIETNAM ===\n")
s <- cmp[cmp$Region == "Southern Vietnam", ]
sl <- latent$latent_contrast[latent$Region == "Southern Vietnam"]
cat(sprintf("  LATENT contrast (mean log10 C, 2II-2V): %+.3f\n", sl))
cat(sprintf("  MODEL-IMPLIED OBSERVED Δlog10:         %+.3f [%+.3f, %+.3f]\n",
            s$d_log10_med, s$lo_95, s$hi_95))
cat(sprintf("  EMPIRICAL Δlog10:                       %+.3f [%+.3f, %+.3f]\n",
            s$emp_d, s$emp_lo, s$emp_hi))
cat(sprintf("  empirical falls inside model-implied 95%% CI: %s\n", s$emp_in_95))

cat("\n=== NORTHERN ===\n")
n <- cmp[cmp$Region == "Northern Vietnam", ]
nl <- latent$latent_contrast[latent$Region == "Northern Vietnam"]
cat(sprintf("  LATENT:                 %+.3f\n", nl))
cat(sprintf("  MODEL-IMPLIED OBSERVED: %+.3f [%+.3f, %+.3f]\n",
            n$d_log10_med, n$lo_95, n$hi_95))
cat(sprintf("  EMPIRICAL:              %+.3f [%+.3f, %+.3f]\n",
            n$emp_d, n$emp_lo, n$emp_hi))
cat(sprintf("  in 95%% CI: %s\n", n$emp_in_95))

cat("\n=== CENTRAL ===\n")
c1 <- cmp[cmp$Region == "Central Vietnam", ]
cl <- latent$latent_contrast[latent$Region == "Central Vietnam"]
cat(sprintf("  LATENT:                 %+.3f\n", cl))
cat(sprintf("  MODEL-IMPLIED OBSERVED: %+.3f [%+.3f, %+.3f]\n",
            c1$d_log10_med, c1$lo_95, c1$hi_95))
cat(sprintf("  EMPIRICAL:              %+.3f [%+.3f, %+.3f]\n",
            c1$emp_d, c1$emp_lo, c1$emp_hi))
cat(sprintf("  in 95%% CI: %s\n", c1$emp_in_95))
