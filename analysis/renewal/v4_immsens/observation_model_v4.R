#!/usr/bin/env Rscript
# ==============================================================================
# DENV-2 Vietnam renewal — v4 OBSERVATION MODEL + SAMPLING TIPPING (audit Task 9)
#
# An introduction enters the phylogenetic dataset only when >= 1 descendant
# genome is sampled, so the number of sampled taxa is modelled as a
# ZERO-TRUNCATED negative binomial of the latent cumulative infections C:
#
#   n_taxa | (n_taxa >= 1)  ~  ZTNB(mu = rho_g * C,  size = phi)
#   P(N = n | N >= 1) = dnbinom(n; phi, mu) / (1 - dnbinom(0; phi, mu)),  n >= 1
#
# rho_g is a genotype-specific sampling fraction (2II, 2V); phi a shared
# dispersion.  Parameters are fitted by MAXIMUM LIKELIHOOD per posterior tree
# (on a tree subsample), so the across-tree spread propagates phylogenetic
# uncertainty; C = simulated UNCONDITIONAL mean cumulative infections per intro.
#
# Sampling tipping analysis: holding rho_2II at its fitted value, by what factor
# r must 2V be up-sampled (rho_2V := r * rho_2II) before the observed
# >=2-taxa establishment signal for 2V matches 2II's?  The fitted (rho, phi)
# uncertainty is propagated by computing r* within every fitted tree.
#
# NOTE: the >=2-taxa criterion is the taxon-count component of the primary
# proxy (>=2 taxa & >=3-wk span); the observation model does not model span, so
# the tipping addresses the sampling-intensity (taxon-count) channel only.
#
# Usage: Rscript observation_model_v4.R [period]   (default final)
# Env:   V4_OBS_TREES (default 300)  V4_TAG (dir suffix, must match run)
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(ggplot2); library(patchwork)
})
V4 <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal/v4"

args   <- commandArgs(trailingOnly = TRUE)
period <- if (length(args) >= 1) args[1] else "final"
RROOT  <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal"
tag    <- Sys.getenv("V4_TAG", "")
out_dir <- file.path(RROOT, paste0("results_renewal_simple_v4_", period, tag))
stopifnot(dir.exists(out_dir))
geti <- function(v, d) { x <- Sys.getenv(v); if (nzchar(x)) as.integer(x) else d }
OBS_TREES <- geti("V4_OBS_TREES", 300L)
PHI_LB <- 0.005   # widened NB dispersion lower bound (audit R2); report if pinned

# sample from the ZERO-TRUNCATED NB (audit R2): the ordinary rnbinom can return
# 0 despite the fit being conditioned on N>=1; redraw zeros (capped iterations).
rztnb <- function(size, mu) {
  x <- rnbinom(length(mu), size = size, mu = mu)
  for (it in seq_len(200)) { z <- which(x == 0); if (!length(z)) break
    x[z] <- rnbinom(length(z), size = size[z], mu = mu[z]) }
  x[x == 0] <- 1L; x
}

S <- readRDS(file.path(out_dir, "sim_full.rds"))
sim <- S$sim_full
cat(sprintf("Observation model [%s]: %d intro-rows, %d trees\n",
            period, nrow(sim), dplyr::n_distinct(sim$posterior_sample)))

# C_i = simulated unconditional mean cumulative infections (>=1 by construction)
sim <- sim %>% mutate(C = pmax(amp_uncond_mean, 1e-6),
                      ntaxa = as.integer(round(ntaxa_obs)))

## ---- zero-truncated NB negative log-likelihood for one tree -----------------
# GENOTYPE-SPECIFIC dispersion (phi_2II, phi_2V): a single shared phi is dragged
# to extreme overdispersion by 2V's mostly-single-taxon heavy tail, which forces
# 2II's rho far too small and makes the model badly underpredict 2II's >=2-taxa
# rate. Genotype-specific phi lets each genotype fit its own dispersion.
ztnb_nll <- function(par, ntaxa, C, is2II) {
  rho <- ifelse(is2II == 1L, exp(par[1]), exp(par[2]))
  phi <- ifelse(is2II == 1L, exp(par[3]), exp(par[4]))
  mu <- rho * C
  p0 <- dnbinom(0, size = phi, mu = mu)
  ll <- dnbinom(ntaxa, size = phi, mu = mu, log = TRUE) - log1p(-p0)
  if (!all(is.finite(ll))) return(1e10)
  -sum(ll)
}

fit_tree <- function(d) {
  d <- d %>% filter(ntaxa >= 1)                 # zero-truncation: observed set
  n2II <- sum(d$is_2II == 1L); n2V <- sum(d$is_2II == 0L)
  if (n2II < 5 || n2V < 5) return(NULL)
  r0 <- function(sel) max(1e-5, min(0.5, sum(d$ntaxa[sel]) / sum(d$C[sel])))
  init <- c(log(r0(d$is_2II == 1L)), log(r0(d$is_2II == 0L)), log(1), log(1))
  # widened phi lower bound (audit R2) so the optimiser is not artificially pinned;
  # PHI_LB is recorded so we can report how often phi_2V still sits at the bound.
  lo <- c(log(1e-6), log(1e-6), log(PHI_LB), log(PHI_LB))
  hi <- c(log(1), log(1), log(100), log(100))
  opt <- tryCatch(optim(init, ztnb_nll, ntaxa = d$ntaxa, C = d$C, is2II = d$is_2II,
                        method = "L-BFGS-B", lower = lo, upper = hi,
                        control = list(maxit = 500)),
                  error = function(e) NULL)
  if (is.null(opt) || !is.finite(opt$value)) return(NULL)
  rho2II <- exp(opt$par[1]); rho2V <- exp(opt$par[2])
  phi2II <- exp(opt$par[3]); phi2V <- exp(opt$par[4])

  # CONDITIONAL P(N>=2 | N>=1) (audit R2): the fit is zero-truncated (N>=1), so
  # the establishment-proxy probability used in the tipping must also condition
  # on N>=1:  [1 - P0 - P1] / [1 - P0].
  pge2 <- function(C, rho, phi) {
    mu <- rho * C; p0 <- dnbinom(0, size = phi, mu = mu); p1 <- dnbinom(1, size = phi, mu = mu)
    (1 - p0 - p1) / (1 - p0)
  }
  C2II <- d$C[d$is_2II == 1L]; C2V <- d$C[d$is_2II == 0L]
  nt2II <- d$ntaxa[d$is_2II == 1L]; nt2V <- d$ntaxa[d$is_2II == 0L]

  # goodness of fit: model vs observed mean n_taxa (given >=1), per genotype
  emean <- function(C, rho, phi, nt) {
    mu <- rho * C; p0 <- dnbinom(0, size = phi, mu = mu)
    c(model = mean(mu / (1 - p0)), obs = mean(nt))
  }
  g2II <- emean(C2II, rho2II, phi2II, nt2II); g2V <- emean(C2V, rho2V, phi2V, nt2V)
  gof_2II <- g2II["model"] / g2II["obs"]; gof_2V <- g2V["model"] / g2V["obs"]

  # tipping: hold rho_2II/phi_2II; up-sample 2V (rho_2V := r*rho_2II, phi stays
  # phi_2V) until 2V's mean P(>=2 taxa) matches 2II's.
  p2II <- mean(pge2(C2II, rho2II, phi2II))
  # reachability from opposite-signed endpoint evaluations (audit R2): only a
  # genuine sign change over [lo,hi] yields a finite root; otherwise r* is NA.
  froot <- function(r) mean(pge2(C2V, r * rho2II, phi2V)) - p2II
  f_lo <- froot(1e-4); f_hi <- froot(1e7)
  bracketed <- is.finite(f_lo) && is.finite(f_hi) && sign(f_lo) != sign(f_hi)
  r_star <- if (bracketed)
    tryCatch(uniroot(froot, interval = c(1e-4, 1e7))$root, error = function(e) NA_real_)
  else NA_real_
  reachable <- is.finite(r_star)               # count ONLY successful finite roots
  phi2V_at_bound <- phi2V <= PHI_LB * 1.1
  data.frame(rho2II = rho2II, rho2V = rho2V, phi2II = phi2II, phi2V = phi2V,
             rho_ratio_2V_2II = rho2V / rho2II,
             p2II = p2II, reachable = reachable, r_star = r_star,
             phi2V_at_bound = phi2V_at_bound,
             gof_2II = unname(gof_2II), gof_2V = unname(gof_2V),
             nll = opt$value, n2II = n2II, n2V = n2V)
}

set.seed(2024)
trees <- sort(unique(sim$posterior_sample))
use_trees <- sort(sample(trees, min(OBS_TREES, length(trees))))
fits <- lapply(use_trees, function(tr) fit_tree(sim %>% filter(posterior_sample == tr)))
fits <- bind_rows(fits[!vapply(fits, is.null, logical(1))])
cat(sprintf("  fitted %d / %d trees\n", nrow(fits), length(use_trees)))

## ---- fit summary -------------------------------------------------------------
qsum <- function(x) c(median = median(x, na.rm = TRUE),
                      lo = quantile(x, 0.025, na.rm = TRUE),
                      hi = quantile(x, 0.975, na.rm = TRUE))
col <- function(x) c(qsum(x)[1], qsum(x)[2], qsum(x)[3])
fit_out <- tibble(
  parameter = c("rho_2II","rho_2V","phi_2II","phi_2V","rho_ratio_2V_2II",
                "p2II_ge2","r_star","gof_2II_model_over_obs","gof_2V_model_over_obs"),
  median = c(col(fits$rho2II)[1], col(fits$rho2V)[1], col(fits$phi2II)[1], col(fits$phi2V)[1],
             col(fits$rho_ratio_2V_2II)[1], col(fits$p2II)[1], col(fits$r_star)[1],
             col(fits$gof_2II)[1], col(fits$gof_2V)[1]),
  q025 = c(col(fits$rho2II)[2], col(fits$rho2V)[2], col(fits$phi2II)[2], col(fits$phi2V)[2],
           col(fits$rho_ratio_2V_2II)[2], col(fits$p2II)[2], col(fits$r_star)[2],
           col(fits$gof_2II)[2], col(fits$gof_2V)[2]),
  q975 = c(col(fits$rho2II)[3], col(fits$rho2V)[3], col(fits$phi2II)[3], col(fits$phi2V)[3],
           col(fits$rho_ratio_2V_2II)[3], col(fits$p2II)[3], col(fits$r_star)[3],
           col(fits$gof_2II)[3], col(fits$gof_2V)[3]),
  n_trees = nrow(fits))
write_csv(fit_out, file.path(out_dir, "tables", "observation_model_fit.csv"))
cat("\nObservation-model fit (ZTNB, genotype-specific phi, MLE per tree, median [95%]):\n")
print(fit_out %>% mutate(across(where(is.numeric), ~signif(.x, 4))))

## ---- tipping replicates + summary -------------------------------------------
tip_reps <- fits %>%
  transmute(tree_fit = row_number(), rho2II, rho2V, phi2II, phi2V,
            actual_rho_ratio_2V_2II = rho_ratio_2V_2II,
            r_star, reachable, p2II_ge2 = p2II, gof_2II, gof_2V)
write_csv(tip_reps, file.path(out_dir, "tables", "tipping_point_replicates.csv"))

frac_reach <- mean(fits$reachable, na.rm = TRUE)
tip_summary <- tibble(
  quantity = c("r_star_2V_upsample", "actual_rho_ratio_2V_2II", "fold_headroom"),
  median = c(median(fits$r_star, na.rm = TRUE),
             median(fits$rho_ratio_2V_2II, na.rm = TRUE),
             median(fits$r_star / fits$rho_ratio_2V_2II, na.rm = TRUE)),
  q025 = c(quantile(fits$r_star, 0.025, na.rm = TRUE),
           quantile(fits$rho_ratio_2V_2II, 0.025, na.rm = TRUE),
           quantile(fits$r_star / fits$rho_ratio_2V_2II, 0.025, na.rm = TRUE)),
  q975 = c(quantile(fits$r_star, 0.975, na.rm = TRUE),
           quantile(fits$rho_ratio_2V_2II, 0.975, na.rm = TRUE),
           quantile(fits$r_star / fits$rho_ratio_2V_2II, 0.975, na.rm = TRUE)),
  frac_reachable = frac_reach)
write_csv(tip_summary, file.path(out_dir, "tables", "tipping_point_summary.csv"))
cat(sprintf("\nSampling tipping (2V up-sampling factor r* to erase >=2-taxa contrast):\n"))
print(tip_summary %>% mutate(across(where(is.numeric), ~signif(.x, 4))))
cat(sprintf("  fraction of trees where contrast is reachable by up-sampling 2V: %.2f\n", frac_reach))

# robustness flag: r* stable AND the observation model must actually reproduce
# the observed n_taxa (goodness-of-fit ratio near 1). A GOF far from 1 means the
# ZTNB is misspecified and the tipping threshold must be treated as exploratory.
rstar_cv <- sd(fits$r_star, na.rm = TRUE) / mean(fits$r_star, na.rm = TRUE)
gof2II_med <- median(fits$gof_2II, na.rm = TRUE); gof2V_med <- median(fits$gof_2V, na.rm = TRUE)
gof_ok <- gof2II_med > 0.6 && gof2II_med < 1.6 && gof2V_med > 0.6 && gof2V_med < 1.6
frac_phi2V_bound <- mean(fits$phi2V_at_bound, na.rm = TRUE)
n_finite_root <- sum(is.finite(fits$r_star))
exploratory <- frac_reach < 0.9 || !is.finite(rstar_cv) || rstar_cv > 1 || !gof_ok ||
               frac_phi2V_bound > 0.5
writeLines(c(
  sprintf("period: %s", period),
  sprintf("n_trees_fitted: %d", nrow(fits)),
  sprintf("n_trees_with_finite_root: %d / %d", n_finite_root, nrow(fits)),
  sprintf("r_star median (finite roots only): %.3g", median(fits$r_star, na.rm = TRUE)),
  sprintf("r_star CV across trees: %.2f", rstar_cv),
  sprintf("fraction reachable (finite opposite-signed root): %.2f", frac_reach),
  sprintf("fraction of trees with phi_2V pinned at lower bound: %.2f", frac_phi2V_bound),
  sprintf("goodness-of-fit (model/obs mean n_taxa): 2II=%.2f  2V=%.2f (target ~1)",
          gof2II_med, gof2V_med),
  sprintf("VERDICT: %s", if (exploratory)
    paste0("EXPLORATORY — ",
           if (!gof_ok) "observation model does not reproduce observed n_taxa; " else "",
           if (frac_phi2V_bound > 0.5) "2V dispersion not internally identified (phi_2V at bound); " else "",
           if (frac_reach < 0.9) "many trees have no finite root; " else "",
           "do NOT present r* as a precise inferential threshold")
    else "r* reasonably identified and observation model reproduces observed n_taxa")),
  file.path(out_dir, "tables", "tipping_point_VERDICT.txt"))

## ---- diagnostics PDF ---------------------------------------------------------
# posterior-predictive check on one representative tree
rep_tree <- use_trees[which.min(abs(use_trees - median(use_trees)))]
dref <- sim %>% filter(posterior_sample == rep_tree, ntaxa >= 1)
fr <- fit_tree(sim %>% filter(posterior_sample == rep_tree))
pp <- NULL
if (!is.null(fr)) {
  set.seed(1)
  rho <- ifelse(dref$is_2II == 1L, fr$rho2II, fr$rho2V)
  phi_v <- ifelse(dref$is_2II == 1L, fr$phi2II, fr$phi2V)
  mu <- rho * dref$C
  sim_nt <- rztnb(size = phi_v, mu = mu)      # zero-truncated draws (audit R2)
  pp <- tibble(observed = dref$ntaxa, predicted = sim_nt, genotype = dref$genotype)
}
p1 <- if (!is.null(pp)) ggplot(pp, aes(predicted + 0.5, observed + 0.5, colour = genotype)) +
  geom_abline(slope = 1, linetype = 2, colour = "grey50") +
  geom_point(alpha = 0.4) + scale_x_log10() + scale_y_log10() +
  labs(title = sprintf("ZTNB posterior-predictive check (tree %d)", rep_tree),
       x = "predicted n_taxa (one draw)", y = "observed n_taxa") +
  theme_minimal(base_size = 11) else ggplot() + theme_void()
p2 <- ggplot(fits, aes(r_star)) +
  geom_histogram(bins = 40, fill = "#377eb8", colour = "white") +
  geom_vline(aes(xintercept = median(rho_ratio_2V_2II, na.rm = TRUE)),
             linetype = 2, colour = "red") +
  scale_x_log10() +
  labs(title = "Tipping r* across trees (red = actual 2V:2II sampling ratio)",
       x = "r* (2V up-sampling factor, log scale)", y = "trees") +
  theme_minimal(base_size = 11)
p3 <- fits %>% select(rho2II, rho2V, phi2II, phi2V) %>%
  pivot_longer(everything()) %>%
  ggplot(aes(value)) + geom_histogram(bins = 40, fill = "#4dac26", colour = "white") +
  facet_wrap(~ name, scales = "free") + scale_x_log10() +
  labs(title = "Fitted ZTNB parameter distributions across trees", x = NULL, y = "trees") +
  theme_minimal(base_size = 11)
ggsave(file.path(out_dir, "figures", "observation_model_diagnostics.pdf"),
       (p1 | p2) / p3, width = 11, height = 8)

cat("\nDONE observation model + tipping.\n")
