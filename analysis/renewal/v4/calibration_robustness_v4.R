#!/usr/bin/env Rscript
# ==============================================================================
# DENV-2 Vietnam renewal — v4 CALIBRATION ROBUSTNESS (audit Task 4; R3 corrected)
#
# The PRIMARY calibration is ESTABLISHMENT-ONLY (primary_weights = c(1,0)) and is
# passed EXPLICITLY to every subset / regularisation / fixed-k / fixed-alpha fit.
# Amplification-weighted fits are retained ONLY as a labelled dual-target
# sensitivity in a SEPARATE table (not mixed into the establishment-only profiles).
#
# Outputs:
#   calibration_subset_results.csv          — >=10 subsets (est-only), w/ mode + fit
#   calibration_subset_restart_diagnostics.csv — multistart attempts for any subset
#                                                 that did not formally converge
#   simulation_convergence.csv              — estimand vs N_sim in {50,100,200,500}
#   parameter_profile.csv                   — ESTABLISHMENT-ONLY reg / k / alpha
#   dual_target_sensitivity.csv             — amplification-weighted fits (sensitivity)
#   calibration_settings.(yaml|json)
#   calibration_robustness_diagnostics.pdf
#
# Usage: Rscript calibration_robustness_v4.R [period]
# Env:   V4_DIRBASE (dir prefix, default results_renewal_simple_v4_)
#        V4_NSUBSETS(10) V4_NCALIB(100) V4_NCALIBTREES(50) V4_NSIM(200) V4_TAG
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(ggplot2)
  library(patchwork); library(yaml); library(jsonlite)
})
V4 <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal/v4"
source(file.path(V4, "renewal_engine_v4.R")); source(file.path(V4, "calibration_v4.R"))

args <- commandArgs(trailingOnly = TRUE)
period <- if (length(args) >= 1) args[1] else "final"
year_min <- c(final = NA, y2017 = 2017, y2019 = 2019)[[period]]; if (is.na(year_min)) year_min <- NULL
RROOT <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal"
DIRBASE <- Sys.getenv("V4_DIRBASE", "results_renewal_simple_v4_")
tag   <- Sys.getenv("V4_TAG", "")
out_dir <- file.path(RROOT, paste0(DIRBASE, period, tag))
dir.create(file.path(out_dir, "tables"),  recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)
geti <- function(v, d) { x <- Sys.getenv(v); if (nzchar(x)) as.integer(x) else d }
NSUBSETS <- geti("V4_NSUBSETS", 10L); NCALIB <- geti("V4_NCALIB", 100L)
NCALIBTREES <- geti("V4_NCALIBTREES", 50L); NSIM <- geti("V4_NSIM", 200L)

cfg <- make_engine_config(out_dir = out_dir, year_min = year_min,
                          n_sim_calib = NCALIB, n_calib_trees = NCALIBTREES)
PROXY <- paste0("proxy_", cfg$proxy_primary)
inp <- load_engine_inputs(cfg); cfg <- attach_renv(cfg, inp)
model_df <- inp$model_df
trees_all <- sort(unique(model_df$posterior_sample))
cat(sprintf("Calibration robustness [%s]: %d subsets, %d calib trees, N_calib=%d, cores=%d | ESTABLISHMENT-ONLY\n",
            period, NSUBSETS, NCALIBTREES, NCALIB, cfg$cores))
cat(sprintf("  primary_weights = c(w_estab=%g, w_amp=%g)\n", primary_weights[1], primary_weights[2]))

# tree-balanced, probability-weighted realized contrasts (matches the estimand)
pooled_contrast <- function(df_sub, params) {
  sim <- simulate_batch_v4(df_sub, params, cfg, n_sim = NSIM, cores = cfg$cores)
  ov <- sim %>% group_by(posterior_sample, genotype) %>%
    summarise(p = mean(p_estab),
              A = if (sum(n_estab) > 0) sum(sum_log10_cond) / sum(n_estab) else NA_real_,
              .groups = "drop") %>%
    pivot_wider(names_from = genotype, values_from = c(p, A))
  estr <- sim %>% group_by(genotype, region) %>% summarise(p = mean(p_estab), .groups="drop") %>%
    pivot_wider(names_from=genotype, values_from=p) %>% mutate(d = `2II` - `2V`)
  list(estab_lor = mean(lor_clip(ov$p_2II) - lor_clip(ov$p_2V), na.rm = TRUE),
       amp_contrast = mean(ov$A_2II - ov$A_2V, na.rm = TRUE),
       estab_by_region = setNames(estr$d, estr$region))
}

## ---- (1) >=10 independent tree subsets (ESTABLISHMENT-ONLY) ------------------
subset_seeds <- 100L + seq_len(NSUBSETS)
res <- list(); restart_diag <- list()
for (s in seq_len(NSUBSETS)) {
  set.seed(subset_seeds[s])
  tr <- sort(sample(trees_all, min(NCALIBTREES, length(trees_all))))
  df_sub <- model_df %>% filter(posterior_sample %in% tr)
  tgt <- make_calib_target(df_sub, PROXY)
  cal <- calibrate_once_v4(df_sub, cfg, tgt, n_sim = NCALIB, sim_seed = 2024,
                           weights = primary_weights)       # EXPLICIT establishment-only
  starting_point <- "grid_best"
  # audit R3: resolve any non-converged subset with a multistart + restart
  if (!isTRUE(cal$converged)) {
    cat(sprintf("  subset %d non-converged -> multistart restart...\n", s))
    ms <- calibrate_multistart_v4(df_sub, cfg, tgt, weights = primary_weights,
                                  n_sim = NCALIB, sim_seed = 2024)
    restart_diag[[length(restart_diag)+1]] <- ms$attempts %>%
      mutate(subset = s, seed = subset_seeds[s], .before = 1)
    b <- ms$best
    cal$alpha <- b$alpha; cal$beta_geno <- b$beta_geno; cal$k <- b$k
    cal$loss <- b$objective; cal$converged <- (b$convergence == 0)
    cal$obs_estab_lor <- b$obs_estab_lor; cal$fit_estab_lor <- b$fit_estab_lor
    cal$resid_estab_lor <- b$resid_estab_lor
    starting_point <- if (ms$any_converged) paste0("multistart_best(", b$start, ")")
                      else paste0("multistart_lowest_obj(", b$start, ") NON-CONVERGED")
  }
  pc <- pooled_contrast(df_sub, list(alpha=cal$alpha, beta_geno=cal$beta_geno, k=cal$k))
  res[[s]] <- tibble(
    subset = s, seed = subset_seeds[s], starting_point = starting_point,
    calibration_mode = "establishment_only_primary",
    convergence = as.integer(!cal$converged), converged = cal$converged,
    objective = cal$loss, n_intro = nrow(df_sub),
    alpha = cal$alpha, beta_geno = cal$beta_geno, exp_beta_geno = exp(cal$beta_geno), k = cal$k,
    fitted_establishment_target = cal$obs_estab_lor,
    fitted_establishment_contrast = cal$fit_estab_lor, target_residual = cal$resid_estab_lor,
    realized_estab_lor = pc$estab_lor, realized_amp_contrast = pc$amp_contrast,
    estab_d_North = pc$estab_by_region["Northern_Vietnam"],
    estab_d_Central = pc$estab_by_region["Central_Vietnam"],
    estab_d_South = pc$estab_by_region["Southern_Vietnam"])
  write_csv(bind_rows(res), file.path(out_dir, "tables", "calibration_subset_results.csv"))
  cat(sprintf("  subset %d/%d: beta=%.3f (%.2fx) k=%.3f conv=%s\n",
              s, NSUBSETS, cal$beta_geno, exp(cal$beta_geno), cal$k, cal$converged))
}
subset_res <- bind_rows(res)
if (length(restart_diag)) {
  write_csv(bind_rows(restart_diag),
            file.path(out_dir, "tables", "calibration_subset_restart_diagnostics.csv"))
} else {  # no subset needed a restart; write an empty-but-headed file for provenance
  write_csv(tibble(note = "all subsets converged on the primary fit; no restart needed"),
            file.path(out_dir, "tables", "calibration_subset_restart_diagnostics.csv"))
}
cat(sprintf("\nbeta_geno across %d subsets: median=%.3f [%.3f, %.3f]; converged %d/%d\n",
            NSUBSETS, median(subset_res$beta_geno),
            quantile(subset_res$beta_geno,0.025), quantile(subset_res$beta_geno,0.975),
            sum(subset_res$converged), NSUBSETS))

## ---- (2) simulation convergence (estimand vs N_sim) -------------------------
med_params <- list(alpha = median(subset_res$alpha),
                   beta_geno = median(subset_res$beta_geno), k = median(subset_res$k))
set.seed(42); prim_trees <- sort(sample(trees_all, min(NCALIBTREES, length(trees_all))))
df_prim <- model_df %>% filter(posterior_sample %in% prim_trees)
conv <- list()
for (ns in c(50L, 100L, 200L, 500L)) for (sd in 1:3) {
  sim <- simulate_batch_v4(df_prim, med_params, cfg, n_sim = ns,
                           seeds = sd*10000L + seq_len(nrow(df_prim)), cores = cfg$cores)
  est <- sim %>% group_by(genotype) %>% summarise(p = mean(p_estab), .groups="drop")
  ov <- sim %>% group_by(posterior_sample, genotype) %>%
    summarise(p = mean(p_estab),
              A = if (sum(n_estab) > 0) sum(sum_log10_cond) / sum(n_estab) else NA_real_,
              .groups = "drop") %>%
    pivot_wider(names_from = genotype, values_from = c(p, A))
  conv[[length(conv)+1]] <- tibble(n_sim = ns, rep_seed = sd,
    p_estab_2II = est$p[est$genotype=="2II"], p_estab_2V = est$p[est$genotype=="2V"],
    estab_lor = mean(lor_clip(ov$p_2II) - lor_clip(ov$p_2V), na.rm = TRUE),
    amp_contrast = mean(ov$A_2II - ov$A_2V, na.rm = TRUE))
}
conv_df <- bind_rows(conv)
write_csv(conv_df, file.path(out_dir, "tables", "simulation_convergence.csv"))

## ---- (3) ESTABLISHMENT-ONLY parameter profiles (reg / k / alpha) -------------
tgt_prim <- make_calib_target(df_prim, PROXY)
prof <- list()
add_prof <- function(mode, type, setting, cal) {
  prof[[length(prof)+1]] <<- tibble(calibration_mode = mode, profile_type = type, setting = setting,
    alpha = cal$alpha, beta_geno = cal$beta_geno, exp_beta_geno = exp(cal$beta_geno),
    k = cal$k, objective = cal$loss, converged = cal$converged,
    fitted_establishment_target = cal$obs_estab_lor, target_residual = cal$resid_estab_lor)
  write_csv(bind_rows(prof), file.path(out_dir, "tables", "parameter_profile.csv"))
}
for (rs in c(0.5, 1, 2, 4)) {   # regularisation, establishment-only
  cal <- calibrate_once_v4(df_prim, cfg, tgt_prim, weights = primary_weights, reg_scale = rs, n_sim = NCALIB)
  add_prof("establishment_only_regularisation", "reg_scale", as.character(rs), cal)
  cat(sprintf("  reg_scale %.1f: beta=%.3f\n", rs, cal$beta_geno))
}
for (kf in c(0.1, 0.3, 0.7, 1.0)) {   # fixed k, establishment-only
  cal <- calibrate_once_v4(df_prim, cfg, tgt_prim, weights = primary_weights, fix_k = kf, n_sim = NCALIB)
  add_prof("establishment_only_fixed_k", "k_fixed", as.character(kf), cal)
  cat(sprintf("  k=%.1f: beta=%.3f\n", kf, cal$beta_geno))
}
for (af in c(0.5, 1.0, 1.5, 2.0)) {   # fixed alpha, establishment-only
  cal <- calibrate_once_v4(df_prim, cfg, tgt_prim, weights = primary_weights, fix_alpha = af, n_sim = NCALIB)
  add_prof("establishment_only_fixed_alpha", "alpha_fixed", as.character(af), cal)
  cat(sprintf("  alpha=%.1f: beta=%.3f\n", af, cal$beta_geno))
}
prof_df <- bind_rows(prof)

## ---- (3b) DUAL-TARGET SENSITIVITY (amplification-weighted; SEPARATE table) ---
dts <- list()
for (w in list(c(4,2), c(2,2), c(4,4), c(1,1), c(2,4))) {
  cal <- calibrate_once_v4(df_prim, cfg, tgt_prim, weights = c(w_estab=w[1], w_amp=w[2]), n_sim = NCALIB)
  dts[[length(dts)+1]] <- tibble(calibration_mode = "dual_target_sensitivity",
    weights = sprintf("estab=%d,amp=%d", w[1], w[2]),
    alpha = cal$alpha, beta_geno = cal$beta_geno, exp_beta_geno = exp(cal$beta_geno),
    k = cal$k, objective = cal$loss, converged = cal$converged,
    obs_estab_lor = cal$obs_estab_lor, fit_estab_lor = cal$fit_estab_lor,
    obs_amp_contrast = cal$obs_amp_contrast, fit_amp_contrast = cal$fit_amp_contrast)
  cat(sprintf("  [dual-target] w=%d/%d: beta=%.3f\n", w[1], w[2], cal$beta_geno))
}
write_csv(bind_rows(dts), file.path(out_dir, "tables", "dual_target_sensitivity.csv"))

## ---- (4) settings dump ------------------------------------------------------
settings <- list(
  period = period, engine_version = cfg$engine_version, calibration_mode = "establishment_only",
  primary_weights = as.list(primary_weights),
  grid = calib_grid_spec()$grid, bounds = calib_grid_spec()$bounds,
  dual_target_sensitivity_weights = as.list(calib_grid_spec()$dual_target_sensitivity_weights),
  regularisation = calib_grid_spec()$reg,
  n_calib_trees = NCALIBTREES, n_sim_calib = NCALIB, n_sim_production = NSIM,
  n_subsets = NSUBSETS, subset_seeds = subset_seeds, primary_calib_seed = 42L,
  sim_seed = 2024L, base_seed = cfg$base_seed, primary_proxy = cfg$proxy_primary,
  proxy_definition = cfg$proxy_defs[[cfg$proxy_primary]],
  latent_establishment = list(min_weeks = cfg$estab_min_weeks, min_cumul = cfg$estab_min_cumul),
  N_eff = cfg$N_eff, s_floor = cfg$s_floor, sim_horizon_weeks = cfg$sim_horizon_weeks,
  gi = list(mean_days = cfg$gi_mean_days, sd_days = cfg$gi_sd_days, max_weeks = cfg$gi_max_weeks),
  estimand = cfg$estimand_label, beta_allows_zero_and_negative = TRUE)
write_yaml(settings, file.path(out_dir, "tables", "calibration_settings.yaml"))
write_json(settings, file.path(out_dir, "tables", "calibration_settings.json"),
           auto_unbox = TRUE, pretty = TRUE)

## ---- (5) diagnostics plot ---------------------------------------------------
p1 <- ggplot(subset_res, aes(x = "", y = beta_geno)) +
  geom_jitter(width = 0.08, height = 0, size = 2, colour = "#377eb8") +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
  geom_hline(yintercept = median(subset_res$beta_geno), colour = "red") +
  labs(title = "beta_geno across subsets (est-only)", x = NULL, y = expression(beta[geno])) +
  theme_minimal(base_size = 11)
p2 <- conv_df %>% ggplot(aes(factor(n_sim), estab_lor)) + geom_boxplot(fill = "#a6bddb") +
  labs(title = "Convergence: estab LOR vs N_sim", x = "N_sim", y = "estab LOR (2II-2V)") +
  theme_minimal(base_size = 11)
p3 <- prof_df %>% ggplot(aes(profile_type, beta_geno, colour = profile_type)) +
  geom_jitter(width = 0.1, size = 2) +
  geom_hline(yintercept = median(subset_res$beta_geno), linetype = 2) +
  labs(title = "beta_geno under est-only profiles", x = NULL, y = expression(beta[geno])) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "none")
p4 <- subset_res %>% select(estab_d_North, estab_d_Central, estab_d_South) %>%
  pivot_longer(everything()) %>% ggplot(aes(name, value)) + geom_boxplot(fill = "#4dac26") +
  labs(title = "Regional establishment contrast across subsets", x = NULL, y = "delta P(estab)") +
  theme_minimal(base_size = 11) + theme(axis.text.x = element_text(angle = 20, hjust = 1))
ggsave(file.path(out_dir, "figures", "calibration_robustness_diagnostics.pdf"),
       (p1 | p2) / (p3 | p4), width = 12, height = 9)

cat("\nDONE calibration robustness (establishment-only).\n")
