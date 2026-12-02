#!/usr/bin/env Rscript
# ==============================================================================
# DENV-2 Vietnam renewal — v4 NUISANCE-PARAMETER SENSITIVITY (audit R3 §3)
#
# The primary (establishment-only) calibration estimates alpha, beta_geno and k
# from ONE establishment-contrast target, so the precise fitted beta is
# regularisation/nuisance dependent. Here we FIX alpha x k over a plausible grid
# and fit ONLY beta_geno to the tree-balanced establishment target (from several
# dispersed starts), then push each fitted set through the model to test whether
# the qualitative conclusions are stable:
#   (1) DENV-2II establishes more often than DENV-2V;
#   (2) environmental timing does not generate the advantage;
#   (3) observed timing constrains DENV-2II in northern Vietnam on average.
# The goal is NOT to pick a new best alpha/k.
#
# Usage: Rscript nuisance_parameter_sensitivity_v4.R [period]
# Env:   V4_DIRBASE  V4_NCALIB(100)  V4_NCALIBTREES(50)
#        NUIS_TREES(150) NUIS_CF_TREES(80) NUIS_CF_REASSIGN(40) NUIS_CF_NSIM(60)
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(ggplot2); library(patchwork)
})
V4 <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal/v4"
source(file.path(V4, "renewal_engine_v4.R")); source(file.path(V4, "calibration_v4.R"))

args <- commandArgs(trailingOnly = TRUE)
period <- if (length(args) >= 1) args[1] else "final"
year_min <- c(final = NA, y2017 = 2017, y2019 = 2019)[[period]]; if (is.na(year_min)) year_min <- NULL
RROOT <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal"
DIRBASE <- Sys.getenv("V4_DIRBASE", "results_renewal_simple_v4_")
out_dir <- file.path(RROOT, paste0(DIRBASE, period))
dir.create(file.path(out_dir, "tables"),  recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)
geti <- function(v, d) { x <- Sys.getenv(v); if (nzchar(x)) as.integer(x) else d }
NCALIB <- geti("V4_NCALIB", 100L); NCALIBTREES <- geti("V4_NCALIBTREES", 50L)
NUIS_TREES <- geti("NUIS_TREES", 150L); CF_TREES <- geti("NUIS_CF_TREES", 80L)
CF_REASSIGN <- geti("NUIS_CF_REASSIGN", 40L); CF_NSIM <- geti("NUIS_CF_NSIM", 60L)

ALPHA_GRID <- c(0.75, 1.00, 1.25, 1.50)
K_GRID     <- c(0.50, 1.00, 2.00, 5.00)

cfg <- make_engine_config(out_dir = out_dir, year_min = year_min, n_sim_calib = NCALIB,
                          n_calib_trees = NCALIBTREES)
PROXY <- paste0("proxy_", cfg$proxy_primary)
inp <- load_engine_inputs(cfg); cfg <- attach_renv(cfg, inp)
model_df <- inp$model_df
trees_all <- sort(unique(model_df$posterior_sample))
cat(sprintf("Nuisance alpha x k sensitivity [%s]: %d x %d grid, cores=%d\n",
            period, length(ALPHA_GRID), length(K_GRID), cfg$cores))

## calibration subset: use the EXACT primary calibration-tree IDs saved by the
## main run (audit R4) so the nuisance target is byte-identical to the primary
## calibration target (removes the resampling / tree-count discrepancy).
primary_rds <- file.path(out_dir, "sim_full.rds")
if (file.exists(primary_rds)) {
  calib_trees <- readRDS(primary_rds)$cfg_meta$calib_trees
  cat(sprintf("  loaded %d primary calib_tree IDs from sim_full.rds\n", length(calib_trees)))
} else {
  set.seed(42); calib_trees <- sort(sample(trees_all, min(NCALIBTREES, length(trees_all))))
  cat("  WARNING: sim_full.rds not found; resampled calib trees from seed 42\n")
}
df_calib <- model_df %>% filter(posterior_sample %in% calib_trees)
tgt <- make_calib_target(df_calib, PROXY)
tc <- build_traj_cache(df_calib, cfg)
cat(sprintf("  establishment target LOR = %.5f (n intros = %d)\n", tgt$estab_lor, nrow(df_calib)))

## evaluation subsets: establishment/amp (NUIS_TREES) + timing (CF_TREES)
set.seed(7); eval_trees <- sort(sample(trees_all, min(NUIS_TREES, length(trees_all))))
df_eval <- model_df %>% filter(posterior_sample %in% eval_trees)
set.seed(2024); cf_trees <- sort(sample(trees_all, min(CF_TREES, length(trees_all))))
df_cf <- model_df %>% filter(posterior_sample %in% cf_trees)

## ---- fit beta at fixed (alpha,k): PURE establishment-target root-finding -----
## (audit R4) No regularisation (reg_scale=0), so this is a genuine "fit beta to
## the establishment target" analysis; solved by uniroot on
## fitted_LOR(beta) - target over a WIDE interval, with an explicit
## target_reachable flag when the target cannot be bracketed. Single-core to
## avoid the parallel-worker fault seen in the archived rerun.
BETA_LO <- -5; BETA_HI <- 6
fit_beta_fixed <- function(af, kf) {
  # Direct tree-balanced establishment LOR at (af, b, kf) — bypasses
  # calib_objective's calibration bounds (|beta|<=3, k<=1.5) so beta can be
  # explored on the wide interval and fixed k up to 5 is honoured (audit R4).
  lor_at <- function(b) {
    sim <- simulate_batch_v4(df_calib, list(alpha = af, beta_geno = b, k = kf), cfg,
                             n_sim = NCALIB, seeds = 2024 + seq_len(nrow(df_calib)),
                             traj_cache = tc$traj_cache, keys = tc$keys, cores = 1L)
    ov <- sim %>% group_by(posterior_sample, genotype) %>%
      summarise(p = mean(p_estab), .groups = "drop") %>%
      pivot_wider(names_from = genotype, values_from = p)
    mean(lor_clip(ov$`2II`) - lor_clip(ov$`2V`), na.rm = TRUE)
  }
  target <- tgt$estab_lor
  g <- function(b) lor_at(b) - target
  g_lo <- g(BETA_LO); g_hi <- g(BETA_HI)
  reachable <- is.finite(g_lo) && is.finite(g_hi) && sign(g_lo) != sign(g_hi)
  if (reachable) {
    r <- uniroot(g, lower = BETA_LO, upper = BETA_HI, tol = 1e-4)
    beta_hat <- r$root; conv <- 0L
  } else {                       # target not bracketed: report the closer bound
    beta_hat <- if (abs(g_hi) < abs(g_lo)) BETA_HI else BETA_LO; conv <- 1L
  }
  fit_lor <- lor_at(beta_hat); resid <- fit_lor - target
  list(beta = beta_hat, fit = fit_lor, resid = resid, target = target,
       target_reachable = reachable, well_fitted = abs(resid) < 0.02,
       convergence = conv, obs = target)
}

## ---- compact timing contribution (season + full) by region ------------------
timing_contrib <- function(params) {
  d2II <- df_cf %>% filter(genotype == "2II") %>% mutate(base_idx = row_number())
  d2V  <- df_cf %>% filter(genotype == "2V")
  pool_tr  <- split(d2V[, c("intro_year","intro_week")], paste(d2V$posterior_sample, d2V$region, sep="_"))
  pool_reg <- split(d2V[, c("intro_year","intro_week")], d2V$region)
  donor <- lapply(seq_len(nrow(d2II)), function(i) {
    k <- paste(d2II$posterior_sample[i], d2II$region[i], sep = "_")
    if (!is.null(pool_tr[[k]])) pool_tr[[k]] else pool_reg[[d2II$region[i]]] })
  dn <- vapply(donor, nrow, integer(1))
  reps <- lapply(seq_len(CF_REASSIGN), function(r) {
    set.seed(90000L + r)
    pick <- vapply(seq_len(nrow(d2II)), function(i) sample.int(dn[i], 1L), integer(1))
    cy <- vapply(seq_len(nrow(d2II)), function(i) donor[[i]]$intro_year[pick[i]], numeric(1))
    cw <- vapply(seq_len(nrow(d2II)), function(i) donor[[i]]$intro_week[pick[i]], numeric(1))
    allsc <- bind_rows(d2II %>% mutate(scenario = "factual"),
                       d2II %>% mutate(intro_week = as.integer(cw), scenario = "season"),
                       d2II %>% mutate(intro_year = as.integer(cy), intro_week = as.integer(cw), scenario = "full"))
    seeds <- rep((d2II$base_idx %% 1000000L) + r * 1000000L + 13L, 3)
    sim <- simulate_batch_v4(allsc, params, cfg, n_sim = CF_NSIM, seeds = seeds, cores = cfg$cores)
    sim$scenario <- allsc$scenario
    sim %>% group_by(scenario, region) %>% summarise(p = mean(p_estab), .groups = "drop") %>%
      mutate(reassign = r)   # keep reassignment id so pivot_wider yields scalars
  })
  bind_rows(reps) %>%
    pivot_wider(id_cols = c(region, reassign), names_from = scenario, values_from = p) %>%
    group_by(region) %>%
    summarise(season_pp = mean(factual - season, na.rm = TRUE),
              full_pp = mean(factual - full, na.rm = TRUE), .groups = "drop")
}

## ---- sweep the grid ---------------------------------------------------------
rows <- list()
grid <- expand.grid(alpha = ALPHA_GRID, k = K_GRID)
for (i in seq_len(nrow(grid))) {
  af <- grid$alpha[i]; kf <- grid$k[i]
  fb <- fit_beta_fixed(af, kf)
  params <- list(alpha = af, beta_geno = fb$beta, k = kf)
  # establishment + model-implied amplification on the evaluation subset
  sim <- simulate_batch_v4(df_eval, params, cfg, n_sim = 100L, cores = cfg$cores)
  est_reg <- sim %>% group_by(genotype, region) %>% summarise(p = mean(p_estab), .groups = "drop")
  ew <- est_reg %>% pivot_wider(names_from = genotype, values_from = p)
  ov <- sim %>% group_by(posterior_sample, genotype) %>%
    summarise(p = mean(p_estab),
              A = if (sum(n_estab) > 0) sum(sum_log10_cond)/sum(n_estab) else NA_real_, .groups="drop") %>%
    pivot_wider(names_from = genotype, values_from = c(p, A))
  overall_lor <- mean(lor_clip(ov$p_2II) - lor_clip(ov$p_2V), na.rm = TRUE)
  amp_contrast <- mean(ov$A_2II - ov$A_2V, na.rm = TRUE)
  tc_reg <- timing_contrib(params)
  gv <- function(df, rg, col) { v <- df[[col]][df$region == rg]; if (length(v)) v else NA_real_ }
  rows[[i]] <- tibble(
    alpha = af, k = kf, beta_geno = fb$beta, exp_beta_geno = exp(fb$beta),
    convergence = fb$convergence, target_reachable = fb$target_reachable,
    well_fitted = fb$well_fitted,
    establishment_target = fb$target, fitted_establishment_contrast = fb$fit,
    target_residual = fb$resid,
    estab_2II_North = gv(ew,"Northern_Vietnam","2II"), estab_2V_North = gv(ew,"Northern_Vietnam","2V"),
    estab_2II_Central = gv(ew,"Central_Vietnam","2II"), estab_2V_Central = gv(ew,"Central_Vietnam","2V"),
    estab_2II_South = gv(ew,"Southern_Vietnam","2II"), estab_2V_South = gv(ew,"Southern_Vietnam","2V"),
    estab_diff_North = gv(ew,"Northern_Vietnam","2II") - gv(ew,"Northern_Vietnam","2V"),
    estab_diff_Central = gv(ew,"Central_Vietnam","2II") - gv(ew,"Central_Vietnam","2V"),
    estab_diff_South = gv(ew,"Southern_Vietnam","2II") - gv(ew,"Southern_Vietnam","2V"),
    overall_estab_lor = overall_lor, model_implied_amp_contrast = amp_contrast,
    timing_season_pp_North = gv(tc_reg,"Northern_Vietnam","season_pp"),
    timing_full_pp_North = gv(tc_reg,"Northern_Vietnam","full_pp"),
    timing_season_pp_Central = gv(tc_reg,"Central_Vietnam","season_pp"),
    timing_season_pp_South = gv(tc_reg,"Southern_Vietnam","season_pp"))
  cat(sprintf("  alpha=%.2f k=%.2f -> beta=%.3f (reachable=%s resid=%.3f wellfit=%s) LOR=%.2f seasonN=%.3f\n",
              af, kf, fb$beta, fb$target_reachable, fb$resid, fb$well_fitted,
              overall_lor, rows[[i]]$timing_season_pp_North))
  write_csv(bind_rows(rows), file.path(out_dir, "tables", "nuisance_parameter_sensitivity.csv"))
}
nz <- bind_rows(rows)

## ---- conclusion-stability flags ---------------------------------------------
# only grid cells that ACTUALLY reproduce the establishment target contribute to
# the conclusion assessment; unreachable/poorly-fitted cells are flagged separately.
wf <- nz[nz$well_fitted, ]
concl1 <- all(wf$overall_estab_lor > 0)
concl3_all <- mean(wf$timing_season_pp_North < 0)
flags <- c(
  sprintf("Well-fitted cells (|residual|<0.02): %d/%d; target_reachable: %d/%d",
          nrow(wf), nrow(nz), sum(nz$target_reachable), nrow(nz)),
  sprintf("target residual range across grid: %.3f to %.3f", min(nz$target_residual), max(nz$target_residual)),
  sprintf("CONCLUSION 1 (2II > 2V establishment) holds across all well-fitted cells: %s (LOR range %.2f to %.2f)",
          concl1, min(wf$overall_estab_lor), max(wf$overall_estab_lor)),
  sprintf("CONCLUSION 3 (north timing constrains 2II on average, season pp < 0): negative in %.0f%% of well-fitted cells",
          100*concl3_all),
  sprintf("beta_geno range across well-fitted cells: %.3f to %.3f (exp %.2f to %.2f)",
          min(wf$beta_geno), max(wf$beta_geno), exp(min(wf$beta_geno)), exp(max(wf$beta_geno))),
  sprintf("model-implied amplification contrast range (validation only): %.2f to %.2f",
          min(nz$model_implied_amp_contrast), max(nz$model_implied_amp_contrast)))
writeLines(flags, file.path(out_dir, "tables", "nuisance_conclusion_stability.txt"))
cat("\n", paste(flags, collapse = "\n"), "\n")

## ---- figure -----------------------------------------------------------------
pa <- ggplot(nz, aes(factor(alpha), factor(k), fill = beta_geno)) + geom_tile() +
  geom_text(aes(label = sprintf("%.2f", beta_geno)), size = 3) +
  scale_fill_viridis_c() + labs(title = "a  fitted beta_geno", x = "alpha", y = "k", fill = "beta")
pb <- ggplot(nz, aes(factor(alpha), factor(k), fill = overall_estab_lor)) + geom_tile() +
  geom_text(aes(label = sprintf("%.2f", overall_estab_lor)), size = 3) +
  scale_fill_gradient2(midpoint = 0, low = "#b2182b", high = "#2166ac") +
  labs(title = "b  overall establishment LOR (2II-2V)", x = "alpha", y = "k", fill = "LOR")
pc <- ggplot(nz, aes(factor(alpha), factor(k), fill = timing_season_pp_North)) + geom_tile() +
  geom_text(aes(label = sprintf("%.2f", timing_season_pp_North)), size = 3) +
  scale_fill_gradient2(midpoint = 0, low = "#2166ac", high = "#b2182b") +
  labs(title = "c  north season-timing contribution (pp)", x = "alpha", y = "k", fill = "pp")
pd <- ggplot(nz, aes(factor(alpha), factor(k), fill = model_implied_amp_contrast)) + geom_tile() +
  geom_text(aes(label = sprintf("%.2f", model_implied_amp_contrast)), size = 3) +
  scale_fill_viridis_c(option = "magma") +
  labs(title = "d  model-implied amp contrast (validation)", x = "alpha", y = "k", fill = "log10")
ggsave(file.path(out_dir, "figures", "nuisance_parameter_sensitivity.pdf"),
       (pa | pb) / (pc | pd), width = 12, height = 9)
cat("\nDONE nuisance sensitivity.\n")
