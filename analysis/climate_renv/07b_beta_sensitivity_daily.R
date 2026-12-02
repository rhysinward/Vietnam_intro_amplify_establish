#!/usr/bin/env Rscript
# Step 7. How the genotype coefficient depends on assumptions it cannot be
# separated from. beta_geno is re-fitted to the observed establishment contrast
# with everything else held fixed, for
#   (a) the initial susceptible fraction for DENV-2V (DENV-2II starts at 1)
#   (b) the baseline scaling alpha and dispersion k.

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr) })

root <- path.expand("~/Chapter_1_Vietnam/data_for_renweal")
pipe <- path.expand("~/Chapter_1_Vietnam/renv_pipeline")
source(file.path(root, "v4_immsens", "renewal_engine_v4.R"))
source(file.path(root, "v4_immsens", "calibration_v4.R"))

cp  <- read.csv(file.path(root, "../refit_daily/data_for_renweal/results_renewal_simple_v4_final", "tables", "calibrated_parameters.csv"))
par <- function(n) as.numeric(cp$value[cp$parameter == n])

cfg <- make_engine_config(out_dir = file.path(pipe, "results"),
                          renv_file = file.path(pipe, "model_input_daily", "regional_weekly_renv_population_weighted.csv"))
inp <- load_engine_inputs(cfg)

# same calibration trees and target as the primary run
set.seed(cfg$calib_seed)
trees <- sort(unique(inp$model_df$posterior_sample))
calib <- inp$model_df %>% filter(posterior_sample %in% sort(sample(trees, cfg$n_calib_trees)))
target <- make_calib_target(calib, paste0("proxy_", cfg$proxy_primary))$estab_lor

fit_beta <- function(alpha, k, s0_2V) {
  cfg$phi_immunity <- 1 - s0_2V
  cfg <- attach_renv(cfg, inp); tc <- build_traj_cache(calib, cfg)
  gap <- function(b) {
    sim <- simulate_batch_v4(calib, list(alpha = alpha, beta_geno = b, k = k), cfg, n_sim = cfg$n_sim_calib,
                             seeds = 2024 + seq_len(nrow(calib)), traj_cache = tc$traj_cache, keys = tc$keys)
    p <- sim %>% group_by(posterior_sample, genotype) %>% summarise(p = mean(p_estab), .groups = "drop") %>%
      pivot_wider(names_from = genotype, values_from = p)
    mean(lor_clip(p$`2II`) - lor_clip(p$`2V`)) - target
  }
  lo <- gap(-2); hi <- gap(5)
  beta <- if (sign(lo) != sign(hi)) uniroot(gap, c(-2, 5), f.lower = lo, f.upper = hi, tol = 5e-3)$root else NA
  cat(sprintf("alpha %.2f  k %.2f  S0(2V) %.1f  ->  beta %.3f\n", alpha, k, s0_2V, beta))
  tibble(alpha = alpha, k = k, s0_2V = s0_2V, beta_geno = beta, exp_beta_geno = exp(beta), target_lor = target)
}

runs <- bind_rows(
  tibble(set = "susceptibility", alpha = par("alpha"), k = par("k"), s0_2V = c(1, 0.8, 0.6, 0.4)),
  expand.grid(set = "alpha_k", alpha = c(0.75, 1, 1.25, 1.5), k = c(0.5, 1, 2, 5), s0_2V = 1))
res <- bind_cols(set = runs$set, bind_rows(Map(fit_beta, runs$alpha, runs$k, runs$s0_2V)))
write_csv(res, file.path(pipe, "results", "beta_sensitivity_daily.csv"))
