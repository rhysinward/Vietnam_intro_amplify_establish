#!/usr/bin/env Rscript
# Step 7c. Shared serotype immunity for Figure 5E. DENV-2II and DENV-2V are one
# serotype, so 2II arrived into a pool already depleted by 2V: S0(2II) = 1 - phi,
# S0(2V) = 1. alpha and k stay at primary values and beta_geno is re-fitted to
# the observed establishment contrast exactly as in 07b (same trees, target,
# seeds and bracket). The engine only depletes 2V, so s0 is set locally here.

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr) })

root <- path.expand("~/Chapter_1_Vietnam/data_for_renweal")
pipe <- path.expand("~/Chapter_1_Vietnam/renv_pipeline")
source(file.path(root, "v4_immsens", "renewal_engine_v4.R"))
source(file.path(root, "v4_immsens", "calibration_v4.R"))

cp  <- read.csv(file.path(root, "../refit_daily/data_for_renweal/results_renewal_simple_v4_final", "tables", "calibrated_parameters.csv"))
par <- function(n) as.numeric(cp$value[cp$parameter == n])

cfg <- make_engine_config(out_dir = file.path(pipe, "results"),
                          renv_file = file.path(pipe, "model_input_daily", "regional_weekly_renv_population_weighted.csv"))
inp <- load_engine_inputs(cfg); cfg <- attach_renv(cfg, inp)

set.seed(cfg$calib_seed)
trees <- sort(unique(inp$model_df$posterior_sample))
calib <- inp$model_df %>% filter(posterior_sample %in% sort(sample(trees, cfg$n_calib_trees)))
target <- make_calib_target(calib, paste0("proxy_", cfg$proxy_primary))$estab_lor
tc <- build_traj_cache(calib, cfg)
seeds <- 2024 + seq_len(nrow(calib))

p_estab <- function(beta, phi) {
  mult <- par("alpha") * exp(beta * calib$is_2II)
  s0 <- ifelse(calib$is_2II == 1, 1 - phi, 1)
  unlist(parallel::mclapply(seq_len(nrow(calib)), function(i) {
    r <- simulate_intro_vec(mult[i], par("k"), tc$traj_cache[[tc$keys[i]]], cfg$gi_kernel, cfg$n_sim_calib,
                            cfg$N_eff, cfg$s_floor, seeds[i], s0 = s0[i])
    summarise_intro(r$cumulative, r$persistence, cfg)$p_estab
  }, mc.cores = cfg$cores))
}

fit_beta <- function(phi) {
  gap <- function(b) {
    p <- calib %>% mutate(p = p_estab(b, phi)) %>% group_by(posterior_sample, genotype) %>%
      summarise(p = mean(p), .groups = "drop") %>% pivot_wider(names_from = genotype, values_from = p)
    mean(lor_clip(p$`2II`) - lor_clip(p$`2V`)) - target
  }
  lo <- gap(-2); hi <- gap(5)
  beta <- if (sign(lo) != sign(hi)) uniroot(gap, c(-2, 5), f.lower = lo, f.upper = hi, tol = 5e-3)$root else NA
  cat(sprintf("S0(2II) %.1f  ->  beta %.3f  exp %.2f\n", 1 - phi, beta, exp(beta)))
  tibble(phi = phi, s0_2II = 1 - phi, s0_2V = 1, alpha = par("alpha"), k = par("k"),
         beta_geno = beta, exp_beta_geno = exp(beta), target_lor = target)
}

res <- bind_rows(lapply(c(0, 0.1, 0.2, 0.3), fit_beta))
write_csv(res, file.path(pipe, "results", "fig5_shared_immunity_daily.csv"))
