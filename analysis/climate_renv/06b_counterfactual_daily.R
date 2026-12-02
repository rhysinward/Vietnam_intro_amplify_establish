#!/usr/bin/env Rscript
# Step 6. Counterfactual with no genotype effect (beta_geno = 0), jointly varying the
# climate lag (-1..3 months) and the initial susceptible fraction for DENV-2V
# (1, 0.8, 0.6, 0.4; DENV-2II starts at 1). Nothing is recalibrated: alpha and k
# stay at their primary values. The question is how much of the observed
# establishment contrast climate timing and susceptibility produce on their own.

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr) })

root <- path.expand(Sys.getenv("RENEWAL_ROOT", "~/Chapter_1_Vietnam/data_for_renweal"))
source(file.path(root, "v4_immsens", "renewal_engine_v4.R"))
source(file.path(root, "v4_immsens", "calibration_v4.R"))
pipe <- path.expand("~/Chapter_1_Vietnam/renv_pipeline")
out <- file.path(pipe, "results"); dir.create(out, showWarnings = FALSE)

cp <- read.csv(file.path(root, "../refit_daily/data_for_renweal/results_renewal_simple_v4_final", "tables", "calibrated_parameters.csv"))
par <- function(n) as.numeric(cp$value[cp$parameter == n])

runs <- expand.grid(lag = c("T4_P6", "T4_P4", "T2_P6", "T6_P8", "T0_P6"), s0_2V = c(1, 0.8, 0.6, 0.4), beta_geno = 0) %>%
  bind_rows(data.frame(lag = "T4_P6", s0_2V = 1, beta_geno = par("beta_geno")))   # primary fit, for reference

one_run <- function(lag, s0_2V, beta_geno) {
  cfg <- make_engine_config(
    out_dir = out, phi_immunity = 1 - s0_2V,
    renv_file = file.path(pipe, "model_input_daily",
                          sprintf("renv_pair_%s.csv", lag)))
  inp <- load_engine_inputs(cfg); cfg <- attach_renv(cfg, inp)
  sim <- simulate_batch_v4(inp$model_df, list(alpha = par("alpha"), beta_geno = beta_geno, k = par("k")), cfg)

  # establishment log-odds contrast within each tree, as in the calibration target
  lor <- sim %>% group_by(posterior_sample, genotype) %>% summarise(p = mean(p_estab), .groups = "drop") %>%
    pivot_wider(names_from = genotype, values_from = p) %>%
    mutate(lor = lor_clip(`2II`) - lor_clip(`2V`))
  by_region <- sim %>% group_by(genotype, region) %>% summarise(p = mean(p_estab), .groups = "drop") %>%
    mutate(nm = paste0("estab_", genotype, "_", sub("_Vietnam", "", region))) %>%
    select(nm, p) %>% pivot_wider(names_from = nm, values_from = p)
  obs <- make_calib_target(inp$model_df, paste0("proxy_", cfg$proxy_primary))$estab_lor

  cat(sprintf("lags %s  S0(2V) %.1f  beta %.2f  ->  LOR %.3f (observed %.3f)\n",
              lag, s0_2V, beta_geno, mean(lor$lor), obs))
  bind_cols(tibble(lag_pair = lag, s0_2V = s0_2V, beta_geno = beta_geno,
                   estab_2II = mean(lor$`2II`), estab_2V = mean(lor$`2V`),
                   lor_sim = mean(lor$lor), lor_q025 = quantile(lor$lor, 0.025), lor_q975 = quantile(lor$lor, 0.975),
                   lor_observed = obs, share_of_observed = mean(lor$lor) / obs,
                   trees_reaching_observed = mean(lor$lor >= obs)), by_region)
}

res <- bind_rows(Map(one_run, runs$lag, runs$s0_2V, runs$beta_geno))
write_csv(res, file.path(out, "counterfactual_no_genotype_effect_daily.csv"))
