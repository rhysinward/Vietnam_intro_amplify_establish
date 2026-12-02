#!/usr/bin/env Rscript
# Step 6c. Region-specific counterfactual for Figure 5D. With beta_geno = 0 and
# alpha, k at their primary values (nothing recalibrated), each region's
# introductions are simulated with DENV-2V starting at S0 = 1 - phi, phi being
# that region's seroprevalence ceiling (central and generous); DENV-2II starts
# at 1. phi = 0 is included as the no-immunity baseline. Per tree, the region's
# establishment log-odds contrast (2II - 2V) is compared with the observed one
# from the sampled proxy, per tree and pooled across trees.

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr) })

root <- path.expand("~/Chapter_1_Vietnam/data_for_renweal")
pipe <- path.expand("~/Chapter_1_Vietnam/renv_pipeline")
source(file.path(root, "v4_immsens", "renewal_engine_v4.R"))
source(file.path(root, "v4_immsens", "calibration_v4.R"))

cp  <- read.csv(file.path(root, "../refit_daily/data_for_renweal/results_renewal_simple_v4_final", "tables", "calibrated_parameters.csv"))
par <- function(n) as.numeric(cp$value[cp$parameter == n])
ceil <- read.csv(file.path(pipe, "model_input_daily", "plausible_phi_ceiling.csv"))

cfg <- make_engine_config(out_dir = file.path(pipe, "results"),
                          renv_file = file.path(pipe, "model_input_daily", "regional_weekly_renv_population_weighted.csv"))
inp <- load_engine_inputs(cfg); cfg <- attach_renv(cfg, inp)
df <- inp$model_df
proxy <- paste0("proxy_", cfg$proxy_primary)

tree_lor <- function(d, p) d %>% group_by(posterior_sample, genotype) %>% summarise(p = mean({{ p }}), .groups = "drop") %>%
  pivot_wider(names_from = genotype, values_from = p) %>% transmute(posterior_sample, lor = lor_clip(`2II`) - lor_clip(`2V`))

# Pooled contrast: introductions pooled across trees within the region, so cells
# with one or two DENV-2II introductions per tree are not clipped tree by tree.
# 95% interval from resampling trees (the same draws for simulated and observed).
tree_sums <- function(d, p) d %>% group_by(posterior_sample, genotype) %>% summarise(s = sum({{ p }}), n = n(), .groups = "drop") %>%
  pivot_wider(names_from = genotype, values_from = c(s, n), values_fill = 0)
pooled_lor <- function(t) lor_clip(sum(t$s_2II) / sum(t$n_2II)) - lor_clip(sum(t$s_2V) / sum(t$n_2V))
N_BOOT <- 1000

runs <- ceil %>% select(region, phi_ceiling, phi_ceiling_generous) %>%
  pivot_longer(-region, names_to = "scenario", values_to = "phi") %>%
  bind_rows(tibble(region = ceil$region, scenario = "none", phi = 0))

one_run <- function(reg, scenario, phi) {
  rows <- which(df$region == reg)
  cfg$phi_immunity <- phi
  sim <- simulate_batch_v4(df[rows, ], list(alpha = par("alpha"), beta_geno = 0, k = par("k")), cfg,
                           seeds = cfg$base_seed + rows)     # same seeds as a full-data run
  obs <- tree_lor(df[rows, ], .data[[proxy]])
  n_per_tree <- df[rows, ] %>% count(posterior_sample, genotype) %>% group_by(genotype) %>% summarise(n = median(n)) %>% { setNames(.$n, .$genotype) }
  both <- inner_join(tree_lor(sim, p_estab), obs, by = "posterior_sample", suffix = c("_sim", "_obs")) %>%
    filter(is.finite(lor_sim), is.finite(lor_obs))
  r <- tibble(region = sub("_Vietnam", "", reg), scenario = scenario, phi = phi, s0_2V = 1 - phi,
              sim_median = median(both$lor_sim), sim_q025 = quantile(both$lor_sim, 0.025), sim_q975 = quantile(both$lor_sim, 0.975),
              obs_median = median(both$lor_obs), obs_q025 = quantile(both$lor_obs, 0.025), obs_q975 = quantile(both$lor_obs, 0.975),
              share_of_observed = median(both$lor_sim) / median(both$lor_obs),
              trees_reaching_observed = mean(both$lor_sim >= both$lor_obs),
              n_trees = nrow(both), n_per_tree_2II = n_per_tree[["2II"]], n_per_tree_2V = n_per_tree[["2V"]])

  ts <- inner_join(tree_sums(sim, p_estab), tree_sums(df[rows, ], .data[[proxy]]), by = "posterior_sample", suffix = c("", "_o"))
  to <- ts %>% transmute(s_2II = s_2II_o, n_2II = n_2II_o, s_2V = s_2V_o, n_2V = n_2V_o)
  set.seed(1)
  boot <- replicate(N_BOOT, { i <- sample(nrow(ts), replace = TRUE); c(pooled_lor(ts[i, ]), pooled_lor(to[i, ])) })
  r <- r %>% mutate(pooled_sim = pooled_lor(ts), pooled_sim_q025 = quantile(boot[1, ], 0.025), pooled_sim_q975 = quantile(boot[1, ], 0.975),
                    pooled_obs = pooled_lor(to), pooled_obs_q025 = quantile(boot[2, ], 0.025), pooled_obs_q975 = quantile(boot[2, ], 0.975),
                    pooled_share = pooled_sim / pooled_obs,
                    pooled_share_q025 = quantile(boot[1, ] / boot[2, ], 0.025), pooled_share_q975 = quantile(boot[1, ] / boot[2, ], 0.975))
  cat(sprintf("%-8s %-21s S0(2V) %.3f  pooled sim %.3f [%.3f, %.3f]  obs %.3f [%.3f, %.3f]  share %.2f [%.2f, %.2f]\n",
              r$region, scenario, r$s0_2V, r$pooled_sim, r$pooled_sim_q025, r$pooled_sim_q975, r$pooled_obs, r$pooled_obs_q025,
              r$pooled_obs_q975, r$pooled_share, r$pooled_share_q025, r$pooled_share_q975))
  r
}

res <- bind_rows(Map(one_run, runs$region, runs$scenario, runs$phi)) %>% arrange(region, phi)
write_csv(res, file.path(pipe, "results", "fig5_region_counterfactual_daily.csv"))
