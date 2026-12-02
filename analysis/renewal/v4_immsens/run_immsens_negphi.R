#!/usr/bin/env Rscript
# ==============================================================================
# Task 1R negative-phi arm.
#
# Rationale: DENV-2II and DENV-2V are two genotypes of ONE serotype, so homotypic
# (serotype-level) immunity is largely SHARED. 2V circulated through the 2010s and
# depleted that shared pool; 2II arrived in 2019 into a MORE-depleted pool (net of
# births/waning). Shared homotypic immunity therefore predicts the NEWCOMER faces
# the depleted pool -- the opposite sign to the phi>0 sweep.
#
# Implementation note: the engine hard-codes s0_vec <- ifelse(is_2II, 1, 1-phi),
# which for phi<0 would give 2V an S0 > 1 (invalid). Here we instead apply the
# depletion to 2II: S0(2II) = 1-|phi|, S0(2V) = 1, by passing a positive phi to a
# LOCAL override of the s0 assignment.
#
# Writes ONLY to results_immsens_negphi/.
# ==============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(ggplot2)
})
V4I  <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal/v4_immsens"
RROOT<- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal"
source(file.path(V4I, "renewal_engine_v4.R")); source(file.path(V4I, "calibration_v4.R"))
out_dir <- file.path(RROOT, "results_immsens_negphi")
dir.create(file.path(out_dir, "tables"),  recursive = TRUE, showWarnings = FALSE)

cp <- read.csv(file.path(RROOT, "results_renewal_v4_1_final/tables/calibrated_parameters.csv"))
getp <- function(n) as.numeric(cp$value[cp$parameter == n])
ALPHA <- getp("alpha"); KFIX <- getp("k"); BETA_PRIMARY <- getp("beta_geno")

# negative phi = 2II faces the more-depleted pool (magnitudes applied to 2II)
NEG_GRID <- c(0, 0.1, 0.2, 0.3)
NCALIB <- 100L; B_BOOT <- 20L
.nc <- parallel::detectCores()
if (!is.finite(.nc)) .nc <- 4L                # detectCores() returns NA in some sandboxes
CORES  <- max(1L, min(6L, .nc - 1L))

cfg <- make_engine_config(out_dir = out_dir, n_sim_calib = NCALIB)
inp <- load_engine_inputs(cfg); cfg <- attach_renv(cfg, inp)
model_df <- inp$model_df; PROXY <- paste0("proxy_", cfg$proxy_primary)
calib_trees <- readRDS(file.path(RROOT, "results_renewal_v4_1_final/sim_full.rds"))$cfg_meta$calib_trees
tgt <- make_calib_target(model_df %>% filter(posterior_sample %in% calib_trees), PROXY)
cat(sprintf("alpha=%.4f k=%.4f fixed; target LOR=%.4f\n", ALPHA, KFIX, tgt$estab_lor))

# --- local simulate wrapper applying depletion to 2II instead of 2V -----------
simulate_batch_neg <- function(df, params, cfg, n_sim, seeds, traj_cache, keys, cores, phi_2II) {
  cfg2 <- cfg; cfg2$phi_immunity <- 0          # disable engine's 2V-side depletion
  mult_vec <- params$alpha * exp(params$beta_geno * df$is_2II)
  s0_vec <- ifelse(df$is_2II == 1, 1 - phi_2II, 1.0)   # <-- newcomer depleted
  worker <- function(i) {
    r <- simulate_intro_vec(mult_vec[i], params$k, traj_cache[[keys[i]]],
                            cfg2$gi_kernel, n_sim, cfg2$N_eff, cfg2$s_floor, seeds[i],
                            s0 = s0_vec[i])
    summarise_intro(r$cumulative, r$persistence, cfg2)
  }
  out <- if (cores > 1L) parallel::mclapply(seq_len(nrow(df)), worker, mc.cores = cores)
         else lapply(seq_len(nrow(df)), worker)
  bind_cols(df %>% select(posterior_sample, genotype, region), bind_rows(out))
}

BETA_LO <- -4; BETA_HI <- 4
fit_beta_neg <- function(trees, phi_2II) {
  df <- model_df %>% filter(posterior_sample %in% trees)
  tc <- build_traj_cache(df, cfg)
  lor_at <- function(b) {
    sim <- simulate_batch_neg(df, list(alpha = ALPHA, beta_geno = b, k = KFIX), cfg,
                              n_sim = NCALIB, seeds = 2024 + seq_len(nrow(df)),
                              traj_cache = tc$traj_cache, keys = tc$keys,
                              cores = CORES, phi_2II = phi_2II)
    ov <- sim %>% group_by(posterior_sample, genotype) %>%
      summarise(p = mean(p_estab), .groups = "drop") %>%
      pivot_wider(names_from = genotype, values_from = p)
    mean(lor_clip(ov$`2II`) - lor_clip(ov$`2V`), na.rm = TRUE)
  }
  g <- function(b) lor_at(b) - tgt$estab_lor
  g_lo <- g(BETA_LO); g_hi <- g(BETA_HI)
  if (is.finite(g_lo) && is.finite(g_hi) && sign(g_lo) != sign(g_hi))
    uniroot(g, c(BETA_LO, BETA_HI), tol = 1e-2)$root
  else if (abs(g_hi) < abs(g_lo)) BETA_HI else BETA_LO
}

set.seed(42); rows <- list()
for (j in seq_along(NEG_GRID)) {
  ph <- NEG_GRID[j]
  betas <- sapply(seq_len(B_BOOT), function(b) {
    st <- sort(sample(calib_trees, length(calib_trees), replace = TRUE))
    v <- fit_beta_neg(st, ph); cat("."); v
  })
  cat("\n")
  rows[[j]] <- tibble(
    phi_signed = -ph, phi_applied_to = "2II",
    beta_geno = median(betas), beta_lo = quantile(betas, .025), beta_hi = quantile(betas, .975),
    exp_beta_geno = exp(median(betas)),
    exp_beta_lo = exp(quantile(betas, .025)), exp_beta_hi = exp(quantile(betas, .975)))
  cat(sprintf("phi=-%.1f  beta=%.3f  exp=%.2f\n", ph, rows[[j]]$beta_geno, rows[[j]]$exp_beta_geno))
}
res <- bind_rows(rows)
stopifnot(all(res$beta_lo <= res$beta_geno), all(res$beta_geno <= res$beta_hi))
write_csv(res, file.path(out_dir, "tables", "beta_vs_negative_phi.csv"))
cat("\nDONE\n"); print(as.data.frame(res))
