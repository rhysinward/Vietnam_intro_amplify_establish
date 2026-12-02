#!/usr/bin/env Rscript
# Regenerate calibration_settings.(yaml|json) with the corrected estimand label
# (audit R4) without re-running the calibrations. Mirrors the settings block in
# calibration_robustness_v4.R exactly.
suppressPackageStartupMessages({ library(yaml); library(jsonlite) })
V4 <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal/v4"
source(file.path(V4, "renewal_engine_v4.R")); source(file.path(V4, "calibration_v4.R"))
args <- commandArgs(trailingOnly = TRUE); period <- if (length(args) >= 1) args[1] else "final"
year_min <- c(final = NA, y2017 = 2017, y2019 = 2019)[[period]]; if (is.na(year_min)) year_min <- NULL
RROOT <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal"
DIRBASE <- Sys.getenv("V4_DIRBASE", "results_renewal_simple_v4_")
out_dir <- file.path(RROOT, paste0(DIRBASE, period))
cfg <- make_engine_config(out_dir = out_dir, year_min = year_min)
settings <- list(
  period = period, engine_version = cfg$engine_version, calibration_mode = "establishment_only",
  primary_weights = as.list(primary_weights),
  grid = calib_grid_spec()$grid, bounds = calib_grid_spec()$bounds,
  dual_target_sensitivity_weights = as.list(calib_grid_spec()$dual_target_sensitivity_weights),
  regularisation = calib_grid_spec()$reg,
  n_calib_trees = 50L, n_sim_calib = 100L, n_sim_production = 200L,
  n_subsets = 10L, subset_seeds = 100L + 1:10, primary_calib_seed = 42L,
  sim_seed = 2024L, base_seed = cfg$base_seed, primary_proxy = cfg$proxy_primary,
  proxy_definition = cfg$proxy_defs[[cfg$proxy_primary]],
  latent_establishment = list(min_weeks = cfg$estab_min_weeks, min_cumul = cfg$estab_min_cumul),
  N_eff = cfg$N_eff, s_floor = cfg$s_floor, sim_horizon_weeks = cfg$sim_horizon_weeks,
  gi = list(mean_days = cfg$gi_mean_days, sd_days = cfg$gi_sd_days, max_weeks = cfg$gi_max_weeks),
  estimand = cfg$estimand_label, beta_allows_zero_and_negative = TRUE)
dir.create(file.path(out_dir, "tables"), recursive = TRUE, showWarnings = FALSE)
write_yaml(settings, file.path(out_dir, "tables", "calibration_settings.yaml"))
write_json(settings, file.path(out_dir, "tables", "calibration_settings.json"), auto_unbox = TRUE, pretty = TRUE)
cat("regenerated calibration_settings for", period, "with corrected estimand label\n")
