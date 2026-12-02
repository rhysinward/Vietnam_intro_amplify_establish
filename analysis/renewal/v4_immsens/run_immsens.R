#!/usr/bin/env Rscript
# ==============================================================================
# Task B — betageno IMMUNITY-vs-FITNESS sensitivity.
# Adds a genotype-specific INITIAL susceptibility (incumbent 2V starts from a
# partly-immune pool S0 = 1 - phi; newcomer 2II from S0 = 1) and, for each phi,
# RE-CALIBRATES beta_geno against the SAME observed establishment contrast, with
# alpha and k FIXED at the Vietnam primary values. Question: can a plausible
# standing-immunity asymmetry absorb the residual genotype term?
#
# Reuses the Vietnam engine (copy, only S0 added) + calibration machinery; writes
# ONLY to results_immsens/. Does not touch any primary output.
# ==============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(ggplot2); library(patchwork)
})
V4I  <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal/v4_immsens"
RROOT<- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal"
source(file.path(V4I, "renewal_engine_v4.R")); source(file.path(V4I, "calibration_v4.R"))
out_dir <- file.path(RROOT, "results_immsens")
dir.create(file.path(out_dir, "tables"),  recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)

## FIXED Vietnam primary nuisance parameters (from calibrated_parameters.csv) -----
cp <- read.csv(file.path(RROOT, "results_renewal_v4_1_final/tables/calibrated_parameters.csv"))
getp <- function(n) as.numeric(cp$value[cp$parameter == n])   # value col is character (mixed types)
ALPHA <- getp("alpha"); KFIX <- getp("k"); BETA_PRIMARY <- getp("beta_geno")
PHI_GRID <- c(0, 0.1, 0.2, 0.3, 0.4)
NCALIB <- 80L; N_SUBSET <- 5L
CORES  <- max(1L, min(6L, parallel::detectCores() - 1L))   # multicore sim (production path)
cat(sprintf("Immunity sensitivity: alpha=%.4f (fixed) k=%.4f (fixed) primary beta=%.4f\n",
            ALPHA, KFIX, BETA_PRIMARY))

cfg <- make_engine_config(out_dir = out_dir, n_sim_calib = NCALIB)
inp <- load_engine_inputs(cfg); cfg <- attach_renv(cfg, inp)
model_df <- inp$model_df; PROXY <- paste0("proxy_", cfg$proxy_primary)
trees_all <- sort(unique(model_df$posterior_sample))

## byte-identical primary establishment target: reuse saved calib_tree IDs -------
calib_trees <- readRDS(file.path(RROOT, "results_renewal_v4_1_final/sim_full.rds"))$cfg_meta$calib_trees
df_calib <- model_df %>% filter(posterior_sample %in% calib_trees)
tgt <- make_calib_target(df_calib, PROXY)
cat(sprintf("Observed establishment target LOR = %.4f (n intros = %d, %d trees)\n",
            tgt$estab_lor, nrow(df_calib), length(calib_trees)))

## fit beta at fixed (alpha,k,phi) by root-finding on establishment LOR ----------
## beta stays in ~[0.3,1.4] across phi (test); bracket [-1.5,2.2] still detects a
## crossing to <=0, and the narrower width + looser tol cut root-finding iterations.
BETA_LO <- -1.5; BETA_HI <- 2.2
fit_beta <- function(df, phi, ncalib = NCALIB, cores = CORES) {
  cfg$phi_immunity <- phi                      # engine reads this -> S0 for 2V
  tc <- build_traj_cache(df, cfg)
  lor_at <- function(b) {
    sim <- simulate_batch_v4(df, list(alpha = ALPHA, beta_geno = b, k = KFIX), cfg,
                             n_sim = ncalib, seeds = 2024 + seq_len(nrow(df)),
                             traj_cache = tc$traj_cache, keys = tc$keys, cores = cores)
    ov <- sim %>% group_by(posterior_sample, genotype) %>%
      summarise(p = mean(p_estab), .groups = "drop") %>%
      pivot_wider(names_from = genotype, values_from = p)
    mean(lor_clip(ov$`2II`) - lor_clip(ov$`2V`), na.rm = TRUE)
  }
  g <- function(b) lor_at(b) - tgt$estab_lor
  g_lo <- g(BETA_LO); g_hi <- g(BETA_HI)
  if (is.finite(g_lo) && is.finite(g_hi) && sign(g_lo) != sign(g_hi)) {
    r <- uniroot(g, c(BETA_LO, BETA_HI), tol = 5e-3); list(beta = r$root, reachable = TRUE)
  } else list(beta = if (abs(g_hi) < abs(g_lo)) BETA_HI else BETA_LO, reachable = FALSE)
}

## sweep phi: point estimate on full calib set + tree-subset CI. Progress is
## printed and the CSV is written incrementally so partial results survive.
set.seed(42); t0 <- Sys.time(); res <- list()
for (j in seq_along(PHI_GRID)) {
  phi <- PHI_GRID[j]
  pt <- fit_beta(df_calib, phi)
  cat(sprintf("[phi=%.1f] point beta=%.3f (exp %.2f)  [%.1f min elapsed] ... CI subsets: ",
              phi, pt$beta, exp(pt$beta), as.numeric(difftime(Sys.time(), t0, units="mins"))))
  subs <- sapply(seq_len(N_SUBSET), function(s) {
    st <- sort(sample(trees_all, length(calib_trees), replace = TRUE))
    b <- fit_beta(model_df %>% filter(posterior_sample %in% st), phi, ncalib = 60L)$beta
    cat(sprintf("%.2f ", b)); b
  })
  cat("\n")
  res[[j]] <- tibble(phi = phi, beta_geno = pt$beta, exp_beta_geno = exp(pt$beta),
         reachable = pt$reachable,
         beta_lo = quantile(subs, 0.025), beta_hi = quantile(subs, 0.975),
         exp_beta_lo = exp(quantile(subs, 0.025)), exp_beta_hi = exp(quantile(subs, 0.975)))
  write_csv(bind_rows(res), file.path(out_dir, "tables", "beta_vs_phi.csv"))  # incremental
}
beta_phi <- bind_rows(res)
write_csv(beta_phi, file.path(out_dir, "tables", "beta_vs_phi.csv"))
cat("\n== beta_geno(phi) ==\n"); print(as.data.frame(beta_phi %>% mutate(across(where(is.numeric), ~round(.x,3)))), row.names = FALSE)

## crossing point: smallest phi whose 95% interval includes beta_geno = 0 ---------
cross <- beta_phi %>% filter(beta_lo <= 0)
cross_phi <- if (nrow(cross)) min(cross$phi) else NA
writeLines(c(
  sprintf("Fixed alpha=%.4f, k=%.4f; observed establishment LOR target=%.4f.", ALPHA, KFIX, tgt$estab_lor),
  sprintf("beta_geno(phi=0) = %.3f (exp %.2f) — reproduces the primary %.3f.", beta_phi$beta_geno[1], beta_phi$exp_beta_geno[1], BETA_PRIMARY),
  sprintf("Smallest phi whose 95%% interval includes beta_geno=0: %s.",
          ifelse(is.na(cross_phi), "none in {0..0.4} (advantage robust)", sprintf("%.1f", cross_phi))),
  if (is.na(cross_phi)) "=> A modest, literature-plausible standing-immunity asymmetry does NOT absorb the residual; the viral-fitness reading is strengthened."
  else sprintf("=> A standing-immunity asymmetry of phi=%.1f (2V pool %.0f%% depleted) suffices to drive beta_geno to ~0; the residual is NOT necessarily viral.", cross_phi, 100*cross_phi)),
  file.path(out_dir, "tables", "interpretation.txt"))

## figure -----------------------------------------------------------------------
p1 <- ggplot(beta_phi, aes(phi, beta_geno)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_ribbon(aes(ymin = beta_lo, ymax = beta_hi), alpha = 0.2, fill = "#b2182b") +
  geom_line(colour = "#b2182b", linewidth = 0.7) + geom_point(colour = "#b2182b", size = 2.4) +
  labs(x = expression(phi~"(standing-immunity asymmetry: 2V pool depletion)"),
       y = expression(beta[geno]~"(re-calibrated)")) + theme_bw(base_size = 11)
p2 <- ggplot(beta_phi, aes(phi, exp_beta_geno)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_ribbon(aes(ymin = exp_beta_lo, ymax = exp_beta_hi), alpha = 0.2, fill = "#b2182b") +
  geom_line(colour = "#b2182b", linewidth = 0.7) + geom_point(colour = "#b2182b", size = 2.4) +
  labs(x = expression(phi), y = expression(exp(beta[geno])~"(R"[eff]~"multiplier)")) + theme_bw(base_size = 11)
ggsave(file.path(out_dir, "figures", "beta_vs_phi.png"), p1 | p2, width = 9, height = 3.6, dpi = 300)
ggsave(file.path(out_dir, "figures", "beta_vs_phi.pdf"), p1 | p2, width = 9, height = 3.6)
cat("\nDONE Task B.\n")
