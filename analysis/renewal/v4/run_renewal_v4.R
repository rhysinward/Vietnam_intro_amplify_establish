#!/usr/bin/env Rscript
# ==============================================================================
# DENV-2 Vietnam renewal — v4 MAIN DRIVER (one temporal period).
#
# Usage:
#   Rscript run_renewal_v4.R [period]
#     period in {final (full), y2017, y2019}   (default: final)
#
# Env overrides (for fast smoke tests):
#   V4_NSIM        production replicates per intro     (default 200)
#   V4_NCALIB      replicates during calibration       (default 100)
#   V4_NCALIBTREES trees in the calibration subset     (default 50)
#   V4_MAXTREES    cap total trees used (subsample)    (default 0 = all)
#   V4_TAG         suffix appended to out_dir          (default "")
#
# Writes all Task 1-3 + per-period Task 8 core tables into
#   results_renewal_simple_v4_<period>/tables (+ sim_full.rds for downstream).
# Existing v3 results are never touched.
# ==============================================================================

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr) })
V4 <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal/v4"
source(file.path(V4, "renewal_engine_v4.R"))
source(file.path(V4, "calibration_v4.R"))

args <- commandArgs(trailingOnly = TRUE)
period <- if (length(args) >= 1) args[1] else "final"
stopifnot(period %in% c("final", "y2017", "y2019"))
year_min <- c(final = NA, y2017 = 2017, y2019 = 2019)[[period]]
if (is.na(year_min)) year_min <- NULL

RROOT   <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal"
tag     <- Sys.getenv("V4_TAG", "")
out_dir <- file.path(RROOT, paste0("results_renewal_simple_v4_", period, tag))
dir.create(file.path(out_dir, "tables"),  recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)

geti <- function(v, d) { x <- Sys.getenv(v); if (nzchar(x)) as.integer(x) else d }
NSIM        <- geti("V4_NSIM", 200L)
NCALIB      <- geti("V4_NCALIB", 100L)
NCALIBTREES <- geti("V4_NCALIBTREES", 50L)
MAXTREES    <- geti("V4_MAXTREES", 0L)

# V4_RENV overrides the R_env input file (for the area-weighted sensitivity run);
# default is the population-weighted primary file.
RENV_FILE <- Sys.getenv("V4_RENV", "regional_weekly_renv_population_weighted.csv")
cfg <- make_engine_config(out_dir = out_dir, year_min = year_min, renv_file = RENV_FILE,
                          n_sim_per_intro = NSIM, n_sim_calib = NCALIB,
                          n_calib_trees = NCALIBTREES)
PROXY <- paste0("proxy_", cfg$proxy_primary)

cat(strrep("=", 78), "\n")
cat(sprintf("  DENV-2 Vietnam renewal v4 — period=%s  year_min=%s\n",
            period, ifelse(is.null(year_min), "all", year_min)))
cat(sprintf("  N_sim=%d  N_calib=%d  calib_trees=%d  cores=%d  primary proxy=%s\n",
            NSIM, NCALIB, NCALIBTREES, cfg$cores, cfg$proxy_primary))
cat(strrep("=", 78), "\n")

## ---- data --------------------------------------------------------------------
inp <- load_engine_inputs(cfg)
model_df <- inp$model_df
if (MAXTREES > 0) {
  keep <- head(sort(unique(model_df$posterior_sample)), MAXTREES)
  model_df <- model_df %>% filter(posterior_sample %in% keep)
}
cfg <- attach_renv(cfg, inp)
cat(sprintf("Loaded %d introductions across %d trees (year_min=%d)\n",
            nrow(model_df), n_distinct(model_df$posterior_sample), inp$year_min))

intro_counts <- model_df %>%
  group_by(genotype, region) %>%
  summarise(n_intro = n(),
            n_proxy_estab_primary = sum(.data[[PROXY]]),
            .groups = "drop")
write_csv(intro_counts, file.path(out_dir, "tables", "intro_counts_by_region_genotype.csv"))

## ---- calibration (primary subset) -------------------------------------------
set.seed(cfg$calib_seed)
trees_all <- sort(unique(model_df$posterior_sample))
calib_trees <- sort(sample(trees_all, min(cfg$n_calib_trees, length(trees_all))))
df_calib <- model_df %>% filter(posterior_sample %in% calib_trees)
target <- make_calib_target(df_calib, PROXY)
cat(sprintf("\nCalibration: %d intros from %d trees; proxy=%s\n",
            nrow(df_calib), length(calib_trees), cfg$proxy_primary))
cat("  Observed (proxy) establishment rate + amp target:\n")
print(target$obs_estab); print(target$obs_amp)

# PRIMARY calibration is ESTABLISHMENT-ONLY (audit R2): one parameter (beta_geno)
# cannot match both the establishment and amplification contrasts, so beta is
# identified by the establishment contrast and the amplification contrast is
# reported as VALIDATION (model-implied vs observed) in calibration_target_vs_fit.
# The joint-weight fit is retained among the calibration-robustness profiles.
t0 <- Sys.time()
cal <- calibrate_once_v4(df_calib, cfg, target, n_sim = NCALIB,
                         weights = c(w_estab = 1, w_amp = 0), verbose = TRUE)
cat(sprintf("  calibrated in %.0fs: alpha=%.3f beta_geno=%.3f (exp=%.2fx) k=%.3f conv=%s\n",
            as.numeric(difftime(Sys.time(), t0, units = "secs")),
            cal$alpha, cal$beta_geno, exp(cal$beta_geno), cal$k, cal$converged))
params <- list(alpha = cal$alpha, beta_geno = cal$beta_geno, k = cal$k)

write_csv(tibble(
  parameter = c("alpha","beta_geno","beta_geno_ratio","k","N_eff","s_floor",
                "loss_total","loss_estab","loss_amp","reg","converged",
                "calibration_mode","n_sim_calib","n_calib_trees","primary_proxy",
                "estab_min_weeks","estab_min_cumul"),
  value = c(cal$alpha, cal$beta_geno, exp(cal$beta_geno), cal$k, cfg$N_eff,
            cfg$s_floor, cal$loss, cal$loss_estab, cal$loss_amp, cal$reg,
            as.integer(cal$converged), "establishment_only", NCALIB, length(calib_trees),
            cfg$proxy_primary, cfg$estab_min_weeks, cfg$estab_min_cumul)),
  file.path(out_dir, "tables", "calibrated_parameters.csv"))

# target-vs-fit (audit R2): show observed target, fitted value, residual for BOTH
# establishment and amplification so the reader can see how well each is matched.
tvf <- tibble(
  quantity = c("establishment_LOR_2II_2V", "amplification_log10_contrast_2II_2V"),
  role = c("CALIBRATED", "VALIDATION (not fitted)"),
  observed_target = c(cal$obs_estab_lor, cal$obs_amp_contrast),
  model_implied = c(cal$fit_estab_lor, cal$fit_amp_contrast),
  residual = c(cal$resid_estab_lor, cal$resid_amp_contrast),
  abs_residual = abs(c(cal$resid_estab_lor, cal$resid_amp_contrast)))
write_csv(tvf, file.path(out_dir, "tables", "calibration_target_vs_fit.csv"))
cat("  target-vs-fit (tree-balanced; establishment CALIBRATED, amplification VALIDATION):\n")
print(tvf %>% mutate(across(where(is.numeric), ~round(.x, 3))))

## ---- full simulation ---------------------------------------------------------
cat(sprintf("\nFull simulation: %d intros x %d reps ...\n", nrow(model_df), NSIM))
t0 <- Sys.time()
sim_full <- simulate_batch_v4(model_df, params, cfg, n_sim = NSIM, cores = cfg$cores)
cat(sprintf("  done in %.1f min\n",
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
saveRDS(list(sim_full = sim_full, params = params, cfg_meta = list(
  period = period, year_min = inp$year_min, n_sim = NSIM,
  proxy_primary = cfg$proxy_primary, estab_min_weeks = cfg$estab_min_weeks,
  estab_min_cumul = cfg$estab_min_cumul, N_eff = cfg$N_eff, s_floor = cfg$s_floor,
  calib_trees = calib_trees)),
  file.path(out_dir, "sim_full.rds"))

## ---- Task 1/2: establishment + CONDITIONAL amplification (the estimand) ------
tree_cell <- estimand_by_tree_cell(sim_full)

establishment_by <- tree_cell %>%
  group_by(genotype, region) %>%
  summarise(mean_p = mean(p_estab),
            q025 = quantile(p_estab, 0.025), q975 = quantile(p_estab, 0.975),
            .groups = "drop")
write_csv(establishment_by,
          file.path(out_dir, "tables", "establishment_latent_by_region_genotype.csv"))

amplification_cond <- tree_cell %>%
  filter(!is.na(A_amp_log10)) %>%
  group_by(genotype, region) %>%
  summarise(mean_log10_C = mean(A_amp_log10),
            q025 = quantile(A_amp_log10, 0.025),
            q975 = quantile(A_amp_log10, 0.975),
            geomean_C = 10^mean(A_amp_log10),
            n_trees = n(), .groups = "drop")
write_csv(amplification_cond,
          file.path(out_dir, "tables", "amplification_conditional_by_region_genotype.csv"))

# UNCONDITIONAL cumulative — DIAGNOSTIC ONLY (not "amplification after establishment")
amp_uncond_diag <- sim_full %>%
  group_by(posterior_sample, genotype, region) %>%
  summarise(mean_C_uncond = mean(amp_uncond_mean), .groups = "drop") %>%
  group_by(genotype, region) %>%
  summarise(mean_cumulative_all_reps = mean(mean_C_uncond),
            q025 = quantile(mean_C_uncond, 0.025),
            q975 = quantile(mean_C_uncond, 0.975), .groups = "drop")
write_csv(amp_uncond_diag,
          file.path(out_dir, "tables", "amplification_unconditional_DIAGNOSTIC.csv"))

## per-tree 2II-2V contrast summary (median + 2.5/97.5%), by region.
## The clean OVERALL number is a genotype-level per-tree contrast (regions pooled
## WITHIN each tree), which avoids conflating region variation with tree variation
## (a region-pooled quantile is destabilised by the near-zero 2V Northern cell).
contrast_df <- contrast_across_trees(tree_cell)
overall_tree <- sim_full %>%
  group_by(posterior_sample, genotype) %>%
  summarise(p_estab = mean(p_estab),
            A = ifelse(sum(n_estab) > 0, sum(sum_log10_cond) / sum(n_estab), NA_real_),
            .groups = "drop") %>%   # probability-weighted pooled amplification
  pivot_wider(names_from = genotype, values_from = c(p_estab, A)) %>%
  filter(is.finite(A_2II), is.finite(A_2V)) %>%
  mutate(estab_lor_2II_2V = lor_clip(p_estab_2II) - lor_clip(p_estab_2V),
         amp_log10_2II_2V = A_2II - A_2V)
overall_summary <- tibble(region = "OVERALL_genotype",
  estab_lor_median = median(overall_tree$estab_lor_2II_2V),
  estab_lor_q025 = quantile(overall_tree$estab_lor_2II_2V, 0.025),
  estab_lor_q975 = quantile(overall_tree$estab_lor_2II_2V, 0.975),
  amp_log10_median = median(overall_tree$amp_log10_2II_2V),
  amp_log10_q025 = quantile(overall_tree$amp_log10_2II_2V, 0.025),
  amp_log10_q975 = quantile(overall_tree$amp_log10_2II_2V, 0.975),
  n_trees = nrow(overall_tree))
tree_contrast_summary <- bind_rows(
  summarise_contrast(contrast_df, by_region = TRUE), overall_summary)
write_csv(tree_contrast_summary,
          file.path(out_dir, "tables", "estimand_tree_contrast_summary.csv"))
cat("\nPer-tree 2II-2V contrast (median [95%]):\n")
print(tree_contrast_summary %>% mutate(across(where(is.numeric), ~round(.x, 3))))

## simulated latent vs observed proxy establishment contrast (headline, Task 8)
sim_estab_g <- sim_full %>% group_by(genotype) %>% summarise(p_sim = mean(p_estab), .groups="drop")
obs_full <- observed_pooled_contrast(model_df, PROXY)
obs_estab_g <- obs_full %>% group_by(genotype) %>%
  summarise(p_obs = weighted.mean(p_estab_obs, n_intro), .groups = "drop")
headline <- sim_estab_g %>% left_join(obs_estab_g, by = "genotype")
write_csv(headline,
          file.path(out_dir, "tables", "observed_vs_simulated_establishment.csv"))

## ---- Task 3: OBSERVED proxy establishment sensitivity ladder ----------------
proxy_sens <- lapply(names(cfg$proxy_defs), function(nm) {
  pc <- paste0("proxy_", nm)
  d <- cfg$proxy_defs[[nm]]
  by_g <- model_df %>% group_by(genotype) %>%
    summarise(p = mean(.data[[pc]]), n_estab = sum(.data[[pc]]), n = n(), .groups = "drop")
  by_gr <- model_df %>% group_by(genotype, region) %>%
    summarise(n_estab = sum(.data[[pc]]), n = n(), .groups = "drop")
  p2II <- by_g$p[by_g$genotype == "2II"]; p2V <- by_g$p[by_g$genotype == "2V"]
  tibble(definition = nm, min_taxa = d$min_taxa, min_span_weeks = d$min_span_weeks,
         p_estab_2II = p2II, p_estab_2V = p2V,
         lor_2II_2V = lor_clip(p2II) - lor_clip(p2V),
         n_estab_2II = by_g$n_estab[by_g$genotype=="2II"],
         n_estab_2V  = by_g$n_estab[by_g$genotype=="2V"],
         min_cell_n_estab = min(by_gr$n_estab),
         primary = (nm == cfg$proxy_primary))
}) %>% bind_rows()
write_csv(proxy_sens,
          file.path(out_dir, "tables", "sensitivity_observed_proxy_establishment.csv"))
cat("\nObserved proxy establishment sensitivity ladder:\n")
print(proxy_sens %>% mutate(across(where(is.numeric), ~round(.x, 3))))
low_cells <- proxy_sens %>% filter(primary, min_cell_n_estab < 10)
if (nrow(low_cells) > 0)
  cat(sprintf("  WARNING: primary proxy leaves a genotype-region cell with only %d established intros.\n",
              low_cells$min_cell_n_estab))

## ---- Task 3: SIMULATED latent establishment-definition sensitivity ----------
## (persistence x cumulative grid) on a representative subset with replicates.
set.seed(cfg$calib_seed + 7)
sens_trees <- sort(sample(trees_all, min(100L, length(trees_all))))
df_sens <- model_df %>% filter(posterior_sample %in% sens_trees)
sim_rep <- simulate_batch_v4(df_sens, params, cfg, n_sim = NSIM,
                             cores = cfg$cores, keep_replicates = TRUE)
cum_mat <- attr(sim_rep, "cum_mat"); persist_mat <- attr(sim_rep, "persist_mat")
grid_def <- expand.grid(min_weeks = c(3, 6, 9, 12), min_cumul = c(2, 5, 10, 20))
latent_sens <- lapply(seq_len(nrow(grid_def)), function(s) {
  mw <- grid_def$min_weeks[s]; mc <- grid_def$min_cumul[s]
  est <- (persist_mat >= mw) & (cum_mat >= mc)
  p_intro <- rowMeans(est)
  tibble(genotype = sim_rep$genotype, p = p_intro) %>%
    group_by(genotype) %>% summarise(p_estab = mean(p), .groups = "drop") %>%
    mutate(min_weeks = mw, min_cumul = mc)
}) %>% bind_rows() %>%
  pivot_wider(names_from = genotype, values_from = p_estab) %>%
  mutate(lor_2II_2V = lor_clip(`2II`) - lor_clip(`2V`),
         primary = (min_weeks == cfg$estab_min_weeks & min_cumul == cfg$estab_min_cumul))
write_csv(latent_sens,
          file.path(out_dir, "tables", "sensitivity_latent_establishment_definition.csv"))
cat("\nSimulated latent establishment-definition sensitivity (2II | 2V | LOR):\n")
print(latent_sens %>% mutate(across(where(is.numeric), ~round(.x, 3))))

## ---- run summary -------------------------------------------------------------
sink(file.path(out_dir, "tables", "run_summary.txt"))
cat("DENV-2 Vietnam renewal v4 — period:", period, "\n")
cat("year_min:", inp$year_min, "| intros:", nrow(model_df),
    "| trees:", n_distinct(model_df$posterior_sample), "\n")
cat(sprintf("Calibrated: alpha=%.3f beta_geno=%.3f (exp=%.2fx) k=%.3f converged=%s\n",
            cal$alpha, cal$beta_geno, exp(cal$beta_geno), cal$k, cal$converged))
cat("Primary proxy:", cfg$proxy_primary, "(", cfg$proxy_defs[[cfg$proxy_primary]]$min_taxa,
    "taxa,", cfg$proxy_defs[[cfg$proxy_primary]]$min_span_weeks, "wk span )\n")
cat("Latent establishment: persistence >=", cfg$estab_min_weeks,
    "wk & cumulative >=", cfg$estab_min_cumul, "\n")
cat("Estimand:", cfg$estimand_label, "\n")
cat("\nPer-tree contrast summary:\n"); print(as.data.frame(tree_contrast_summary))
sink()

cat(sprintf("\nDONE (%s). Outputs in %s\n", period, out_dir))
