#!/usr/bin/env Rscript
# ==============================================================================
# DENV-2 Vietnam: Renewal Framework — SIMPLIFIED VERSION
#
# Matches the 5-layer structure:
#   1. Introductions      (phylogeographic, given)
#   2. Latent renewal     (stochastic per intro)
#   3. Establishment      (persistence >= 6 weeks, i.e. ~2.6 generations
#                          at a 16 d GI; was loosely called "3 GIs")
#   4. Amplification      (cumulative infections)
#   5. Observation        (n_taxa ~ NegBin(rho * C, phi))
#
# Core equation:
#   R_eff = alpha * R_env * exp(beta_geno * is_2II) * S
#   I_t   ~ NegBin(mu = R_eff * lambda_t, size = k),  lambda_t = sum I_{t-s} w(s)
#
# Deliberately omitted (vs. multilayer_renewal.R):
#   - S_pop population-immunity term
#   - gamma_year temporal trend
#   - loss_level / loss_surv_geno / loss_surv_trend surveillance losses
#   - Laplace-smoothed genotype fractions, WPRO / district surveillance joins
#   - L-BFGS-B stage (noisy objective -> grid + Nelder-Mead only)
#   - F_MIX machinery, regional N_eff grid
#   - Sensitivity side-paths
#
# Calibration target: the GENOTYPE CONTRAST (2II vs 2V) from phylogeny alone.
# alpha is weakly identified (absorbed by scale-free ratio losses); interpret
# beta_geno as the scientific quantity, and treat absolute C_i / rho as
# nuisance quantities.
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(scales)
})

# ##############################################################################
# PART 0: CONFIGURATION
# ##############################################################################

base_dir <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal/model_input"
out_dir  <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal/results_renewal_simple_v3_geomean"
for (d in c("tables", "figures")) {
  dir.create(file.path(out_dir, d), recursive = TRUE, showWarnings = FALSE)
}

TARGET_GENOTYPES   <- c("2V", "2II")
REFERENCE_GENOTYPE <- "2V"

# Dengue generation interval (gamma, weekly-discretised).
# Parameterised by mean / SD; for a gamma, shape = (mean/SD)^2 and
# rate = mean/SD^2.  Target is mean 16 d, SD 5 d (dengue human-to-human
# serial/generation interval, Siraj et al. 2017; Chan & Johansson 2012).
# NB previously this was mean 14 d (shape 7, rate 0.5) by mistake — fixed.
GI_MEAN_DAYS <- 16
GI_SD_DAYS   <- 5
GI_SHAPE     <- (GI_MEAN_DAYS / GI_SD_DAYS)^2     # 10.24
GI_RATE      <- GI_MEAN_DAYS / GI_SD_DAYS^2       # 0.64
GI_MAX_WEEKS <- 6
gi_weeks     <- seq_len(GI_MAX_WEEKS)
gi_kernel    <- pgamma(gi_weeks * 7, GI_SHAPE, GI_RATE) -
                pgamma((gi_weeks - 1) * 7, GI_SHAPE, GI_RATE)
# Coverage check: the truncated kernel must capture (almost) all GI mass
# before normalisation, otherwise GI_MAX_WEEKS is too small.
gi_coverage  <- pgamma(GI_MAX_WEEKS * 7, GI_SHAPE, GI_RATE)
if (gi_coverage < 0.99)
  stop(sprintf("GI kernel covers only %.1f%% of mass within %d weeks; raise GI_MAX_WEEKS",
               100 * gi_coverage, GI_MAX_WEEKS))
gi_kernel    <- gi_kernel / sum(gi_kernel)
# Sanity assertion: the discretised kernel's implied mean/SD (in days,
# using week-bin midpoints) should be close to the gamma target.
gi_mid_days  <- (gi_weeks - 0.5) * 7
gi_mean_chk  <- sum(gi_kernel * gi_mid_days)
gi_sd_chk    <- sqrt(sum(gi_kernel * (gi_mid_days - gi_mean_chk)^2))
cat(sprintf(paste0("GI kernel: target mean=%.1f d, SD=%.1f d | discretised ",
                   "mean=%.1f d, SD=%.1f d | %d-week coverage=%.4f\n"),
            GI_MEAN_DAYS, GI_SD_DAYS, gi_mean_chk, gi_sd_chk,
            GI_MAX_WEEKS, gi_coverage))
if (abs(gi_mean_chk - GI_MEAN_DAYS) > 2)
  warning(sprintf("Discretised GI mean (%.1f d) differs from target (%.1f d) by >2 d",
                  gi_mean_chk, GI_MEAN_DAYS))

# Simulation
SIM_HORIZON_WEEKS <- 156    # 3 years
N_SIM_PER_INTRO   <- 50     # stochastic replicates
N_SIM_CALIB       <- 20     # replicates during calibration

# Susceptible depletion — one scalar, not a calibrated knob.
# N_eff is the effective local-mixing pool per introduction; values in the
# low thousands match Salje et al. 2017 for dengue in SE Asia.
N_EFF   <- 5000
S_FLOOR <- 0.05

# Establishment.  ESTAB_MIN_WEEKS is a *wall-clock* threshold (6 weeks),
# kept fixed as the primary definition for comparability with earlier runs.
# At the corrected 16 d GI this is ~2.6 generations (42 d / 16 d), not the
# "~3 generations" implied by the old 14 d GI — flagged for the manuscript.
ESTAB_MIN_WEEKS <- 6
ESTAB_MIN_CUMUL <- 5

# Calibration
N_CALIB_TREES <- 50

# Plot styling
colours_region <- c("Northern_Vietnam" = "#2166ac",
                    "Central_Vietnam"  = "#4dac26",
                    "Southern_Vietnam" = "#d6604d")
colours_geno   <- c("2V" = "#e41a1c", "2II" = "#377eb8")
labels_geno    <- c("2V" = "DENV-2V", "2II" = "DENV-2II")
region_order   <- names(colours_region)

theme_pub <- function(base_size = 11) {
  theme_minimal(base_size = base_size) +
    theme(panel.grid.minor = element_blank(),
          axis.line = element_line(colour = "black"),
          plot.title = element_text(face = "bold"))
}

cat(strrep("=", 78), "\n")
cat("  DENV-2 Vietnam: Renewal Framework (SIMPLE)\n")
cat(strrep("=", 78), "\n")


# ##############################################################################
# PART 1: INTRODUCTIONS + R_env
# ##############################################################################

cat("\nPART 1: Data\n")

raw_2II <- read_tsv(file.path(base_dir, "posterior_introductions_2II.tsv"),
                    show_col_types = FALSE) %>% mutate(genotype = "2II")
raw_2V  <- read_tsv(file.path(base_dir, "posterior_introductions_2V.tsv"),
                    show_col_types = FALSE) %>% mutate(genotype = "2V")
raw_all <- bind_rows(raw_2II, raw_2V)

regional_weekly <- read_csv(file.path(base_dir, "regional_weekly_renv.csv"),
                            show_col_types = FALSE)

# R_env lookup hash
renv_lookup <- regional_weekly %>%
  distinct(region, year, week, week_renv)
renv_hash <- setNames(renv_lookup$week_renv,
                      paste(renv_lookup$region, renv_lookup$year,
                            renv_lookup$week, sep = "_"))

# Regional-mean R_env — used as an explicit fallback for missing weekly lookups
# (e.g. when the simulation horizon runs past the end of the weekly series)
renv_regional_mean <- regional_weekly %>%
  group_by(region) %>%
  summarise(m = mean(week_renv, na.rm = TRUE), .groups = "drop") %>%
  { setNames(.$m, .$region) }

# Build per-introduction frame
model_df <- raw_all %>%
  rename(region = target_location) %>%
  mutate(
    intro_time = tmrca,
    intro_year = as.integer(floor(intro_time)),
    intro_doy  = (intro_time - intro_year) * 365.25,
    intro_week = as.integer(pmin(pmax(floor(intro_doy / 7) + 1, 1), 52)),
    is_2II     = as.integer(genotype == "2II"),
    lineage_uid = paste(genotype, posterior_sample, tree, lineage, sep = "_")
  ) %>%
  filter(intro_year >= min(regional_weekly$year),
         region %in% region_order)

# Defensive: confirm posterior_sample alone uniquely identifies a tree.
# (In this dataset `tree` is always 0, but check before trusting it.)
n_uniq_ps   <- n_distinct(model_df$posterior_sample)
n_uniq_pair <- n_distinct(paste(model_df$posterior_sample, model_df$tree))
if (n_uniq_ps != n_uniq_pair) {
  stop(sprintf("posterior_sample does not uniquely identify a tree (%d vs %d). ",
               n_uniq_ps, n_uniq_pair),
       "Build tree_id <- paste(posterior_sample, tree) and group by that.")
}

cat(sprintf("  %d introductions across %d trees\n",
            nrow(model_df), n_uniq_ps))
for (g in TARGET_GENOTYPES) {
  d <- model_df %>% filter(genotype == g)
  cat(sprintf("    %-4s: %d intros, median ntaxa=%d\n",
              g, nrow(d), median(d$ntaxa)))
}


# ##############################################################################
# PART 2: LATENT RENEWAL SIMULATOR
# ##############################################################################

cat("\nPART 2: Simulator\n")

# Module-level counter for missing R_env lookups (reported at end of run)
RENV_MISS_COUNT <- 0L
RENV_HIT_COUNT  <- 0L

#' R_env trajectory for one (region, intro_year, intro_week) over `horizon`.
#' Missing keys are imputed as the regional mean (not 0.5), and counted.
get_renv_trajectory <- function(intro_year, intro_week, region,
                                renv_hash, horizon) {
  r_env <- numeric(horizon)
  fallback <- renv_regional_mean[region]
  if (is.na(fallback)) fallback <- mean(renv_hash, na.rm = TRUE)
  miss <- 0L
  for (t in seq_len(horizon)) {
    cw <- intro_week + t - 1L
    cy <- intro_year
    if (cw > 52L) {
      cy <- cy + (cw - 1L) %/% 52L
      cw <- ((cw - 1L) %% 52L) + 1L
    }
    val <- renv_hash[paste(region, cy, cw, sep = "_")]
    if (is.na(val)) {
      r_env[t] <- fallback
      miss <- miss + 1L
    } else {
      r_env[t] <- val
    }
  }
  RENV_MISS_COUNT <<- RENV_MISS_COUNT + miss
  RENV_HIT_COUNT  <<- RENV_HIT_COUNT  + (horizon - miss)
  r_env
}

#' One introduction, n_sim replicates.
#' Returns cumulative, persistence, established per replicate.
simulate_renewal <- function(alpha, beta_geno, k, is_2II,
                             renv_trajectory, gi_kernel,
                             n_sim = N_SIM_PER_INTRO,
                             N_eff = N_EFF) {
  horizon <- length(renv_trajectory)
  K       <- length(gi_kernel)
  mult    <- alpha * exp(beta_geno * is_2II)

  cumulative  <- integer(n_sim)
  persistence <- integer(n_sim)

  for (sim in seq_len(n_sim)) {
    I <- integer(horizon); I[1] <- 1L
    S <- 1.0
    cum <- 1L; last_active <- 1L; dead_since <- 0L

    for (t in 2:horizon) {
      if (dead_since >= K) break
      S <- max(S - I[t - 1] / N_eff, S_FLOOR)
      r_eff_t <- mult * renv_trajectory[t] * S
      s_max <- min(K, t - 1L)
      lambda_t <- sum(I[(t - s_max):(t - 1L)] * rev(gi_kernel[seq_len(s_max)]))
      mu_t <- r_eff_t * lambda_t

      if (mu_t > 1e-10) {
        nc <- rnbinom(1L, size = k, mu = mu_t)
        nc <- min(nc, as.integer(S * N_eff))
        I[t] <- nc
        if (nc > 0L) { cum <- cum + nc; last_active <- t; dead_since <- 0L }
        else         { dead_since <- dead_since + 1L }
      } else {
        dead_since <- dead_since + 1L
      }
    }
    cumulative[sim]  <- cum
    persistence[sim] <- last_active
  }

  established <- as.integer(persistence >= ESTAB_MIN_WEEKS &
                            cumulative  >= ESTAB_MIN_CUMUL)
  list(cumulative = cumulative, persistence = persistence,
       established = established)
}

#' Simulate a batch of introductions. One row per intro.
simulate_batch <- function(intro_df, alpha, beta_geno, k,
                           renv_hash, gi_kernel,
                           horizon = SIM_HORIZON_WEEKS,
                           n_sim = N_SIM_PER_INTRO,
                           N_eff = N_EFF,
                           progress = FALSE) {
  n <- nrow(intro_df)

  # Cache R_env trajectories by unique (region, year, week)
  keys <- paste(intro_df$region, intro_df$intro_year,
                intro_df$intro_week, sep = "|")
  uniq <- unique(keys)
  traj_cache <- lapply(uniq, function(k_) {
    p <- strsplit(k_, "\\|")[[1]]
    get_renv_trajectory(as.integer(p[2]), as.integer(p[3]), p[1],
                        renv_hash, horizon)
  })
  names(traj_cache) <- uniq

  p_estab <- numeric(n); mean_C <- numeric(n)
  med_C   <- numeric(n); mean_persist <- numeric(n)

  if (progress) pb <- txtProgressBar(max = n, style = 3)
  for (i in seq_len(n)) {
    sim <- simulate_renewal(
      alpha, beta_geno, k, intro_df$is_2II[i],
      traj_cache[[keys[i]]], gi_kernel, n_sim = n_sim, N_eff = N_eff
    )
    p_estab[i]      <- mean(sim$established)
    mean_C[i]       <- mean(sim$cumulative)
    med_C[i]        <- median(sim$cumulative)
    mean_persist[i] <- mean(sim$persistence)
    if (progress) setTxtProgressBar(pb, i)
  }
  if (progress) close(pb)

  tibble(
    lineage_uid     = intro_df$lineage_uid,
    posterior_sample = intro_df$posterior_sample,
    genotype        = intro_df$genotype,
    region          = intro_df$region,
    intro_year      = intro_df$intro_year,
    intro_week      = intro_df$intro_week,
    is_2II          = intro_df$is_2II,
    ntaxa_obs       = intro_df$ntaxa,
    p_estab         = p_estab,
    mean_cumulative = mean_C,
    median_cumulative = med_C,
    mean_persistence = mean_persist
  )
}


# ##############################################################################
# PART 3: CALIBRATION (phylogeny-only, ratio losses)
# ##############################################################################

cat("\nPART 3: Calibration\n")

# Calibration subsample
set.seed(42)
trees_all <- sort(unique(model_df$posterior_sample))
calib_trees <- sort(sample(trees_all, min(N_CALIB_TREES, length(trees_all))))
df_calib <- model_df %>% filter(posterior_sample %in% calib_trees)
cat(sprintf("  Calibration: %d intros from %d trees\n",
            nrow(df_calib), length(calib_trees)))

# Observed targets — both ratio-based
obs_estab <- df_calib %>%
  group_by(genotype) %>%
  summarise(p_estab_obs = mean(ntaxa >= 2), n = n(), .groups = "drop")
# 2026-05-28: switched amplification target to mean(log10 ntaxa) to match
# the Fig 3c geometric-mean estimator (the old median produced a degenerate
# bootstrap; see data_for_plots/diag_dlog_contrast.R).  median_ntaxa kept
# for reporting compatibility.
obs_amp <- df_calib %>%
  filter(ntaxa >= 2) %>%
  group_by(genotype) %>%
  summarise(mean_log10_ntaxa = mean(log10(ntaxa)),
            median_ntaxa     = median(ntaxa),
            .groups = "drop")

cat("  Observed (ntaxa>=2 proxy):\n")
for (i in seq_len(nrow(obs_estab))) {
  g <- obs_estab$genotype[i]
  cat(sprintf("    %-4s: p_estab=%.2f, mean(log10 ntaxa)=%.3f (median %d)\n",
              g, obs_estab$p_estab_obs[i],
              obs_amp$mean_log10_ntaxa[obs_amp$genotype == g],
              obs_amp$median_ntaxa[obs_amp$genotype == g]))
}

#' Calibration objective
#' params = c(log_alpha, beta_geno, log_k)
#' Common random numbers: fixed sim_seed inside so optim sees a deterministic
#' surface. Returns 4*loss_estab + 2*loss_amp + weak L2 reg.
calibration_objective <- function(params, df_sub, renv_hash, gi_kernel,
                                  obs_estab, obs_amp,
                                  return_components = FALSE,
                                  sim_seed = 2024,
                                  N_eff_use = N_EFF) {
  log_alpha <- params[1]; beta_geno <- params[2]; k <- exp(params[3])
  if (!all(is.finite(params)) || k <= 0 || k > 1.5 ||
      abs(log_alpha) > log(4) || abs(beta_geno) > 3) {
    return(if (return_components) list(total_loss = Inf) else Inf)
  }

  set.seed(sim_seed)
  sim <- tryCatch(
    simulate_batch(df_sub, exp(log_alpha), beta_geno, k,
                   renv_hash, gi_kernel, n_sim = N_SIM_CALIB,
                   N_eff = N_eff_use),
    error = function(e) NULL
  )
  if (is.null(sim) || nrow(sim) == 0)
    return(if (return_components) list(total_loss = Inf) else Inf)

  # Establishment: log-odds ratio (2II vs 2V)
  se <- sim %>% group_by(genotype) %>%
    summarise(p = mean(p_estab, na.rm = TRUE), .groups = "drop")
  p_sim <- setNames(se$p, se$genotype)
  p_obs <- setNames(obs_estab$p_estab_obs, obs_estab$genotype)
  # Clip BOTH sides of p to (eps, 1-eps) before the logit (p=0 would give -Inf)
  lor <- function(p, eps = 0.01) {
    p <- pmin(pmax(p, eps), 1 - eps)
    log(p / (1 - p))
  }
  loss_estab <- (lor(p_sim["2II"]) - lor(p_sim["2V"]) -
                 (lor(p_obs["2II"]) - lor(p_obs["2V"])))^2

  # 2026-05-28: amplification objective is now a log10 geometric-mean
  # contrast — mean(log10 X)_2II minus mean(log10 X)_2V — on both
  # observed and model-implied sides (matches Fig 3c).
  sa <- sim %>%
    filter(p_estab > 0.1, is.finite(mean_cumulative), mean_cumulative > 0) %>%
    group_by(genotype) %>%
    summarise(mean_log10_C = mean(log10(mean_cumulative), na.rm = TRUE),
              .groups = "drop")
  loss_amp <- if (nrow(sa) == 2 && all(is.finite(sa$mean_log10_C))) {
    sim_contrast <- sa$mean_log10_C[sa$genotype == "2II"] -
                    sa$mean_log10_C[sa$genotype == "2V"]
    obs_contrast <- obs_amp$mean_log10_ntaxa[obs_amp$genotype == "2II"] -
                    obs_amp$mean_log10_ntaxa[obs_amp$genotype == "2V"]
    (sim_contrast - obs_contrast)^2
  } else 1

  # Weak L2 reg (alpha ~ 1, beta ~ 0, k ~ 1)
  reg <- 0.05 * log_alpha^2 + 0.01 * beta_geno^2 + 0.02 * params[3]^2
  total <- 4 * loss_estab + 2 * loss_amp + reg

  if (!is.finite(total)) total <- Inf
  if (return_components)
    list(total_loss = total, loss_estab = loss_estab,
         loss_amp = loss_amp, reg = reg,
         alpha = exp(log_alpha), beta_geno = beta_geno, k = k)
  else
    total
}

# Reusable one-shot calibration (grid -> Nelder-Mead) parameterised on N_eff
calibrate_once <- function(df_sub, N_eff_use = N_EFF, verbose = TRUE) {
  grid <- expand.grid(
    log_alpha = log(c(0.5, 1.0, 1.5, 2.0)),
    beta_geno = c(-0.3, 0.0, 0.3, 0.6, 1.0, 1.4),
    log_k     = log(c(0.1, 0.3, 0.7, 1.0))
  )
  if (verbose) cat("  Grid search...\n")
  t0 <- Sys.time()
  grid_losses <- vapply(seq_len(nrow(grid)), function(g) {
    calibration_objective(
      c(grid$log_alpha[g], grid$beta_geno[g], grid$log_k[g]),
      df_sub, renv_hash, gi_kernel, obs_estab, obs_amp,
      N_eff_use = N_eff_use)
  }, numeric(1))
  best_g <- which.min(grid_losses)
  init_par <- c(grid$log_alpha[best_g], grid$beta_geno[best_g],
                grid$log_k[best_g])
  if (verbose) cat(sprintf("    %d points in %.0fs\n",
                           nrow(grid),
                           as.numeric(difftime(Sys.time(), t0, units = "secs"))))

  if (verbose) cat("  Nelder-Mead...\n")
  t0 <- Sys.time()
  opt <- tryCatch(
    optim(par = init_par, fn = calibration_objective,
          df_sub = df_sub, renv_hash = renv_hash, gi_kernel = gi_kernel,
          obs_estab = obs_estab, obs_amp = obs_amp,
          N_eff_use = N_eff_use,
          method = "Nelder-Mead",
          control = list(maxit = 500, reltol = 1e-4)),
    error = function(e) list(par = init_par, value = grid_losses[best_g],
                             convergence = 99L)
  )
  if (verbose) cat(sprintf("    done in %.0fs (conv=%d, loss=%.4f)\n",
                           as.numeric(difftime(Sys.time(), t0, units = "secs")),
                           opt$convergence, opt$value))
  list(alpha     = exp(opt$par[1]),
       beta_geno = opt$par[2],
       k         = exp(opt$par[3]),
       loss      = opt$value,
       converged = opt$convergence == 0 && is.finite(opt$value),
       N_eff     = N_eff_use)
}

cal <- calibrate_once(df_calib, N_eff_use = N_EFF)
ALPHA_CAL     <- cal$alpha
BETA_GENO_CAL <- cal$beta_geno
K_CAL         <- cal$k
CONVERGED     <- cal$converged
opt_result    <- list(par = c(log(cal$alpha), cal$beta_geno, log(cal$k)),
                      value = cal$loss,
                      convergence = as.integer(!cal$converged))

cat("\n  CALIBRATED:\n")
cat(sprintf("    alpha     = %.3f\n", ALPHA_CAL))
cat(sprintf("    beta_geno = %.3f  (ratio 2II/2V = %.2fx)\n",
            BETA_GENO_CAL, exp(BETA_GENO_CAL)))
cat(sprintf("    k         = %.3f\n", K_CAL))
cat(sprintf("    converged = %s\n", ifelse(CONVERGED, "yes", "NO")))

components <- calibration_objective(opt_result$par, df_calib, renv_hash,
                                    gi_kernel, obs_estab, obs_amp,
                                    return_components = TRUE)

write_csv(tibble(
  parameter = c("alpha", "beta_geno", "k", "N_eff", "S_floor",
                "beta_geno_ratio", "loss_estab", "loss_amp", "loss_reg",
                "total_loss", "converged"),
  value = c(ALPHA_CAL, BETA_GENO_CAL, K_CAL, N_EFF, S_FLOOR,
            exp(BETA_GENO_CAL), components$loss_estab, components$loss_amp,
            components$reg, components$total_loss, as.integer(CONVERGED))
), file.path(out_dir, "tables", "calibrated_parameters.csv"))


# ##############################################################################
# PART 4: FULL SIMULATION
# ##############################################################################

cat("\nPART 4: Full simulation\n")
set.seed(2024)
t0 <- Sys.time()
sim_full <- simulate_batch(model_df, ALPHA_CAL, BETA_GENO_CAL, K_CAL,
                           renv_hash, gi_kernel,
                           n_sim = N_SIM_PER_INTRO, progress = TRUE)
cat(sprintf("  Done in %.0fs (%d rows)\n",
            as.numeric(difftime(Sys.time(), t0, units = "secs")),
            nrow(sim_full)))


# ##############################################################################
# PART 5: OBSERVATION MODEL (post-hoc)
# ##############################################################################
# ntaxa ~ NegBin(mu = rho * C, phi).
# rho is weakly identified — report it, don't overinterpret it.

cat("\nPART 5: Observation model\n")
rho_by_tree <- sim_full %>%
  group_by(posterior_sample) %>%
  summarise(total_ntaxa = sum(ntaxa_obs),
            total_C     = sum(mean_cumulative), .groups = "drop") %>%
  filter(total_C > 0) %>%
  mutate(rho_tree = total_ntaxa / total_C)
RHO_HAT <- median(rho_by_tree$rho_tree)

estab_obs <- sim_full %>% filter(ntaxa_obs >= 2)
if (nrow(estab_obs) > 10) {
  m <- mean(estab_obs$ntaxa_obs); v <- var(estab_obs$ntaxa_obs)
  PHI_HAT <- max(0.1, min(m^2 / max(v - m, 0.01), 100))
} else PHI_HAT <- 1.0

cat(sprintf("  rho = %.4g, phi = %.3f\n", RHO_HAT, PHI_HAT))
sim_full <- sim_full %>%
  mutate(predicted_ntaxa = RHO_HAT * mean_cumulative)

write_csv(tibble(parameter = c("rho", "phi"), value = c(RHO_HAT, PHI_HAT)),
          file.path(out_dir, "tables", "observation_model_params.csv"))


# ##############################################################################
# PART 5b: GENOTYPE-SPECIFIC SAMPLING FRACTION + ESTABLISHMENT TIPPING POINT
# ##############################################################################
# (TASK 5) The primary calibration assumes a single shared sampling fraction
# rho.  Here we (a) estimate genotype-specific rho_2II / rho_2V post-hoc, and
# (b) ask how much MORE intensely 2V would have to be sampled, relative to 2II,
# before the OBSERVED establishment contrast (the calibration target,
# P(ntaxa >= 2)) is erased.  Neither step changes the primary calibration.

cat("\nPART 5b: Genotype-specific rho + establishment tipping point\n")

## (a) genotype-specific rho (per-tree total ntaxa / total C, median over trees)
rho_by_tree_geno <- sim_full %>%
  group_by(posterior_sample, genotype) %>%
  summarise(total_ntaxa = sum(ntaxa_obs),
            total_C      = sum(mean_cumulative), .groups = "drop") %>%
  filter(total_C > 0) %>%
  mutate(rho_tree = total_ntaxa / total_C)
rho_geno <- rho_by_tree_geno %>%
  group_by(genotype) %>%
  summarise(rho_median = median(rho_tree),
            rho_q025   = quantile(rho_tree, 0.025),
            rho_q975   = quantile(rho_tree, 0.975),
            n_trees    = n(), .groups = "drop")
write_csv(rho_geno, file.path(out_dir, "tables", "genotype_sampling_rho.csv"))
rho_2II_hat <- rho_geno$rho_median[rho_geno$genotype == "2II"]
rho_2V_hat  <- rho_geno$rho_median[rho_geno$genotype == "2V"]
actual_rho_ratio <- rho_2V_hat / rho_2II_hat        # observed 2V:2II sampling ratio
cat(sprintf(paste0("  rho_2II=%.4g, rho_2V=%.4g (pooled rho=%.4g);",
                   " actual 2V:2II ratio=%.3f\n"),
            rho_2II_hat, rho_2V_hat, RHO_HAT, actual_rho_ratio))

## (b) tipping point.  Per-lineage observed-establishment proxy under a genotype
##     sampling fraction rho_g:  P(ntaxa>=2) = 1 - pnbinom(1, phi, mu=rho_g*C).
##     Hold rho_2II = RHO_HAT; scale rho_2V = r * RHO_HAT; find r* that drives the
##     establishment log-odds contrast (2II - 2V) to zero.  Because P(ntaxa>=2)
##     -> 1{C>0} as r -> Inf, 2V has a hard establishment ceiling; if that ceiling
##     is below 2II's baseline establishment the contrast can NEVER be erased by
##     up-sampling 2V alone (reported as reachable = FALSE).
estab_obs_prob <- function(C, rho) 1 - pnbinom(1, size = PHI_HAT, mu = rho * C)
lor_safe <- function(p, eps = 1e-4) { p <- pmin(pmax(p, eps), 1 - eps); log(p / (1 - p)) }

tipping_for <- function(sf) {
  C2II <- sf$mean_cumulative[sf$genotype == "2II"]
  C2V  <- sf$mean_cumulative[sf$genotype == "2V"]
  if (!length(C2II) || !length(C2V))
    return(data.frame(p_obs_2II = NA_real_, p_obs_2V = NA_real_,
                      baseline_lor = NA_real_, ceiling_2V = NA_real_,
                      r_star = NA_real_, reachable = NA))
  p2II   <- mean(estab_obs_prob(C2II, RHO_HAT))               # fixed (rho_2II = RHO_HAT)
  p2V0   <- mean(estab_obs_prob(C2V,  RHO_HAT))               # baseline 2V
  ceil2V <- mean(C2V > 0)                                     # r -> Inf limit
  reachable <- ceil2V > p2II
  r_star <- if (reachable)
    tryCatch(uniroot(function(r) mean(estab_obs_prob(C2V, r * RHO_HAT)) - p2II,
                     interval = c(1e-6, 1e6))$root, error = function(e) NA_real_)
  else NA_real_
  data.frame(p_obs_2II = p2II, p_obs_2V = p2V0,
             baseline_lor = lor_safe(p2II) - lor_safe(p2V0),
             ceiling_2V = ceil2V, r_star = r_star, reachable = reachable)
}

tipping <- bind_rows(c(
  list(cbind(scope = "ALL", tipping_for(sim_full))),
  lapply(region_order, function(rg)
    cbind(scope = rg, tipping_for(sim_full %>% filter(region == rg)))))) %>%
  mutate(actual_rho_ratio = actual_rho_ratio)
write_csv(tipping, file.path(out_dir, "tables", "sampling_tipping_point.csv"))
cat("  Tipping point (2V:2II sampling ratio r* to erase observed estab contrast):\n")
print(tipping %>% mutate(across(where(is.numeric), ~round(.x, 3))))


# ##############################################################################
# PART 6: ESTABLISHMENT x AMPLIFICATION DECOMPOSITION
# ##############################################################################

cat("\nPART 6: Decomposition\n")

# Pool across trees (one row per posterior tree × genotype × region)
per_tree <- sim_full %>%
  group_by(posterior_sample, genotype, region) %>%
  summarise(p_estab = mean(p_estab),
            mean_C  = mean(mean_cumulative, na.rm = TRUE),
            .groups = "drop")

establishment_by <- per_tree %>%
  group_by(genotype, region) %>%
  summarise(mean_p = mean(p_estab),
            q025 = quantile(p_estab, 0.025),
            q975 = quantile(p_estab, 0.975),
            .groups = "drop")
# 2026-05-28: primary summary is now the per-tree mean of log10 cumulative
# infections.  median_C kept for backward compatibility.
amplification_by <- per_tree %>%
  filter(mean_C > 0) %>%
  group_by(genotype, region) %>%
  summarise(mean_log10_C      = mean(log10(mean_C)),
            mean_log10_C_q025 = quantile(log10(mean_C), 0.025),
            mean_log10_C_q975 = quantile(log10(mean_C), 0.975),
            median_C = median(mean_C),
            q025 = quantile(mean_C, 0.025),
            q975 = quantile(mean_C, 0.975),
            .groups = "drop")

write_csv(establishment_by,
          file.path(out_dir, "tables", "establishment_by_region_genotype.csv"))
write_csv(amplification_by,
          file.path(out_dir, "tables", "amplification_by_region_genotype.csv"))

cat("  Establishment by genotype x region:\n")
print(establishment_by %>% mutate(across(where(is.numeric), ~round(.x, 3))))


# ##############################################################################
# PART 6b: HORIZON-COVERAGE SENSITIVITY (TASK 2b)
# ##############################################################################
# The R_env weekly series ends in 2025; introductions late enough that their
# 156-week horizon runs past the series end have part of their trajectory
# imputed by the regional mean (right-truncation).  Re-estimate the headline
# establishment & amplification contrasts on coverage-restricted subsets, with
# the calibrated parameters held fixed (sim_full is already simulated), so this
# isolates the effect of horizon truncation.  Two definitions:
#   * "meaningful": horizon END week <= last observed week in that region
#                   (drops only the right-truncated recent tail)  -> primary 2b
#   * "strict"    : zero imputed weeks anywhere in the 156-wk horizon
#                   (also drops benign ISO-53-week interior gaps)  -> reported
cat("\nPART 6b: Horizon-coverage sensitivity\n")

## series end (year, week) per region + present-key set for strict miss counting
series_end <- regional_weekly %>%
  group_by(region) %>%
  summarise(end_year = max(year),
            end_week = max(week[year == max(year)]), .groups = "drop")
present_set6b <- new.env(hash = TRUE, parent = emptyenv())
for (kk in with(distinct(regional_weekly, region, year, week),
                paste(region, year, week, sep = "_")))
  assign(kk, TRUE, envir = present_set6b)

## per UNIQUE (region, intro_year, intro_week): meaningful flag + strict miss count
horizon_keys <- sim_full %>% distinct(region, intro_year, intro_week)
hz_meaningful <- logical(nrow(horizon_keys))
hz_strict_ok  <- logical(nrow(horizon_keys))
for (i in seq_len(nrow(horizon_keys))) {
  rg <- horizon_keys$region[i]; iy <- horizon_keys$intro_year[i]
  iw <- horizon_keys$intro_week[i]
  ## horizon end (52-week wrap, exactly as the simulator does)
  cw <- iw + SIM_HORIZON_WEEKS - 1L; cy <- iy
  if (cw > 52L) { cy <- cy + (cw - 1L) %/% 52L; cw <- ((cw - 1L) %% 52L) + 1L }
  se <- series_end[series_end$region == rg, ]
  hz_meaningful[i] <- nrow(se) == 1L &&
    (cy < se$end_year || (cy == se$end_year && cw <= se$end_week))
  ## strict: walk the full horizon, count missing weekly keys
  miss <- 0L
  for (t in seq_len(SIM_HORIZON_WEEKS)) {
    ww <- iw + t - 1L; yy <- iy
    if (ww > 52L) { yy <- yy + (ww - 1L) %/% 52L; ww <- ((ww - 1L) %% 52L) + 1L }
    if (!exists(paste(rg, yy, ww, sep = "_"), envir = present_set6b, inherits = FALSE))
      miss <- miss + 1L
  }
  hz_strict_ok[i] <- miss == 0L
}
horizon_keys$meaningful <- hz_meaningful
horizon_keys$strict_ok  <- hz_strict_ok

sim_cov <- sim_full %>%
  left_join(horizon_keys, by = c("region", "intro_year", "intro_week"))
cat(sprintf(paste0("  intros: %d total | %d meaningful-coverage (%.1f%%) |",
                   " %d strict (%.1f%%)\n"),
            nrow(sim_cov), sum(sim_cov$meaningful), 100 * mean(sim_cov$meaningful),
            sum(sim_cov$strict_ok), 100 * mean(sim_cov$strict_ok)))

## per-tree-then-mean aggregation (matches Part 6 establishment_by / patched amp)
agg_cov <- function(sf, label) {
  if (nrow(sf) == 0) return(NULL)
  pt <- sf %>% group_by(posterior_sample, genotype, region) %>%
    summarise(p_estab = mean(p_estab),
              mean_C  = mean(mean_cumulative, na.rm = TRUE), .groups = "drop")
  est <- pt %>% group_by(genotype, region) %>%
    summarise(mean_p = mean(p_estab), .groups = "drop")
  amp <- pt %>% filter(mean_C > 0) %>% group_by(genotype, region) %>%
    summarise(mean_log10_C = mean(log10(mean_C)), .groups = "drop")
  nin <- sf %>% group_by(genotype, region) %>%
    summarise(n_intros = n(), .groups = "drop")
  est %>% full_join(amp, by = c("genotype", "region")) %>%
    full_join(nin, by = c("genotype", "region")) %>%
    mutate(definition = label)
}
sensitivity_cov <- bind_rows(
  agg_cov(sim_cov,                     "full"),
  agg_cov(filter(sim_cov, meaningful), "meaningful"),
  agg_cov(filter(sim_cov, strict_ok),  "strict")
) %>% arrange(definition, genotype, factor(region, levels = region_order))
write_csv(sensitivity_cov,
          file.path(out_dir, "tables", "sensitivity_horizon_coverage.csv"))

## headline contrasts (2II - 2V) per definition x region
cov_contrast <- sensitivity_cov %>%
  select(definition, genotype, region, mean_p, mean_log10_C) %>%
  pivot_wider(names_from = genotype, values_from = c(mean_p, mean_log10_C)) %>%
  mutate(estab_contrast     = mean_p_2II - mean_p_2V,
         amp_log10_contrast = mean_log10_C_2II - mean_log10_C_2V)
cat("  Establishment & amplification contrasts (2II - 2V) by coverage definition:\n")
print(cov_contrast %>%
        select(definition, region, estab_contrast, amp_log10_contrast) %>%
        mutate(across(where(is.numeric), ~round(.x, 3))))


# ##############################################################################
# PART 7: FIGURES
# ##############################################################################

cat("\nPART 7: Figures\n")

# 7A: establishment × amplification (2D map)
p1 <- per_tree %>%
  ggplot(aes(p_estab, mean_C, colour = genotype)) +
  geom_point(alpha = 0.3, size = 1) +
  facet_wrap(~ region, labeller = as_labeller(
    c(Northern_Vietnam = "North", Central_Vietnam = "Central",
      Southern_Vietnam = "South"))) +
  scale_y_log10(labels = label_comma()) +
  scale_colour_manual(values = colours_geno, labels = labels_geno) +
  labs(x = "P(establishment)", y = "Mean cumulative infections (log)",
       colour = NULL,
       title = "Establishment vs amplification",
       subtitle = sprintf("alpha=%.2f, beta_geno=%.2f (2II/2V = %.2fx), k=%.2f",
                          ALPHA_CAL, BETA_GENO_CAL,
                          exp(BETA_GENO_CAL), K_CAL)) +
  theme_pub()

ggsave(file.path(out_dir, "figures", "fig_establishment_vs_amplification.png"),
       p1, width = 10, height = 4, dpi = 200)

# 7B: observed vs simulated ntaxa (observation-model check)
p2 <- sim_full %>%
  ggplot(aes(predicted_ntaxa + 0.5, ntaxa_obs + 0.5, colour = genotype)) +
  geom_abline(slope = 1, linetype = 2, colour = "grey40") +
  geom_point(alpha = 0.2, size = 0.8) +
  scale_x_log10() + scale_y_log10() +
  scale_colour_manual(values = colours_geno, labels = labels_geno) +
  labs(x = "Predicted ntaxa (rho * C)", y = "Observed ntaxa",
       colour = NULL, title = "Observation model check") +
  theme_pub()

ggsave(file.path(out_dir, "figures", "fig_obs_vs_predicted_ntaxa.png"),
       p2, width = 6, height = 5, dpi = 200)

# 7C: establishment contrast
p3 <- establishment_by %>%
  mutate(region = factor(region, levels = region_order)) %>%
  ggplot(aes(region, mean_p, fill = genotype)) +
  geom_col(position = position_dodge(0.7), width = 0.6) +
  geom_errorbar(aes(ymin = q025, ymax = q975),
                position = position_dodge(0.7), width = 0.2) +
  scale_fill_manual(values = colours_geno, labels = labels_geno) +
  labs(x = NULL, y = "P(establishment)", fill = NULL,
       title = "Establishment by region and genotype") +
  theme_pub()

ggsave(file.path(out_dir, "figures", "fig_establishment_contrast.png"),
       p3, width = 7, height = 4, dpi = 200)


# ##############################################################################
# PART 8: SENSITIVITY — N_eff
# ##############################################################################
# Re-calibrate at N_eff in {2k, 5k, 10k}. If beta_geno is robust, the contrast
# is a genotype effect, not a depletion artefact.

cat("\nPART 8: Sensitivity — N_eff\n")
neff_grid <- c(2000, 5000, 10000)
neff_results <- lapply(neff_grid, function(ne) {
  cat(sprintf("  N_eff = %d\n", ne))
  c_ne <- calibrate_once(df_calib, N_eff_use = ne, verbose = FALSE)
  tibble(N_eff = ne, alpha = c_ne$alpha, beta_geno = c_ne$beta_geno,
         k = c_ne$k, loss = c_ne$loss, converged = c_ne$converged)
}) %>% bind_rows()

write_csv(neff_results,
          file.path(out_dir, "tables", "sensitivity_neff.csv"))
cat("  beta_geno across N_eff:\n")
print(neff_results %>% mutate(across(where(is.numeric), ~round(.x, 3))))


# ##############################################################################
# PART 9: SENSITIVITY — establishment definition
# ##############################################################################
# Re-derive P(establishment) under alternative (min_weeks, min_cumul) combos,
# using the SAME simulations as Part 4. Requires per-replicate cumulative
# and persistence, so we re-run the calibration subset with raw retention.

cat("\nPART 9: Sensitivity — establishment definition\n")

#' Like simulate_batch but keeps per-replicate cumul/persist vectors.
simulate_batch_raw <- function(intro_df, alpha, beta_geno, k,
                               renv_hash, gi_kernel,
                               horizon = SIM_HORIZON_WEEKS,
                               n_sim = N_SIM_PER_INTRO,
                               N_eff = N_EFF) {
  n <- nrow(intro_df)
  keys <- paste(intro_df$region, intro_df$intro_year,
                intro_df$intro_week, sep = "|")
  uniq <- unique(keys)
  traj_cache <- lapply(uniq, function(k_) {
    p <- strsplit(k_, "\\|")[[1]]
    get_renv_trajectory(as.integer(p[2]), as.integer(p[3]), p[1],
                        renv_hash, horizon)
  })
  names(traj_cache) <- uniq

  cumul_mat   <- matrix(0L, nrow = n, ncol = n_sim)
  persist_mat <- matrix(0L, nrow = n, ncol = n_sim)
  for (i in seq_len(n)) {
    sim <- simulate_renewal(alpha, beta_geno, k, intro_df$is_2II[i],
                            traj_cache[[keys[i]]], gi_kernel,
                            n_sim = n_sim, N_eff = N_eff)
    cumul_mat[i, ]   <- sim$cumulative
    persist_mat[i, ] <- sim$persistence
  }
  list(cumul = cumul_mat, persist = persist_mat,
       genotype = intro_df$genotype, region = intro_df$region)
}

set.seed(2024)
raw_calib <- simulate_batch_raw(df_calib, ALPHA_CAL, BETA_GENO_CAL, K_CAL,
                                renv_hash, gi_kernel, n_sim = N_SIM_PER_INTRO)

estab_defs <- expand.grid(min_weeks = c(3, 6, 9, 12),
                          min_cumul = c(2, 5, 10, 20))
estab_sens <- lapply(seq_len(nrow(estab_defs)), function(s) {
  mw <- estab_defs$min_weeks[s]; mc <- estab_defs$min_cumul[s]
  est_mat <- (raw_calib$persist >= mw) & (raw_calib$cumul >= mc)
  p_intro <- rowMeans(est_mat)
  tibble(genotype = raw_calib$genotype, p = p_intro,
         min_weeks = mw, min_cumul = mc) %>%
    group_by(genotype, min_weeks, min_cumul) %>%
    summarise(p_estab = mean(p), .groups = "drop")
}) %>% bind_rows()

estab_sens_wide <- estab_sens %>%
  pivot_wider(names_from = genotype, values_from = p_estab) %>%
  mutate(lor_2II_2V = log(`2II` / pmax(1 - `2II`, 0.01)) -
                       log(`2V`  / pmax(1 - `2V`,  0.01)),
         ratio_2II_2V = `2II` / pmax(`2V`, 1e-3))
write_csv(estab_sens_wide,
          file.path(out_dir, "tables", "sensitivity_establishment_definitions.csv"))
cat("  P(estab) under alternative thresholds (2II | 2V | LOR):\n")
print(estab_sens_wide %>% mutate(across(where(is.numeric), ~round(.x, 3))))


# ##############################################################################
# PART 10: POSTERIOR-TREE VARIABILITY ON THE GENOTYPE CONTRAST
# ##############################################################################
# β_geno is a single calibrated scalar. The phylogenetic uncertainty shows up
# instead as variation in the REALISED genotype contrast across posterior trees.

cat("\nPART 10: Posterior-tree variability on the 2II/2V contrast\n")

per_tree_geno <- sim_full %>%
  group_by(posterior_sample, genotype) %>%
  summarise(p_estab      = mean(p_estab),
            med_C        = median(mean_cumulative),
            mean_log10_C = mean(log10(pmax(mean_cumulative, 1)),
                                na.rm = TRUE),
            .groups = "drop")

# 2026-05-28: amp_log10_contrast = mean(log10 C)_2II − mean(log10 C)_2V
tree_contrast <- per_tree_geno %>%
  pivot_wider(names_from = genotype,
              values_from = c(p_estab, med_C, mean_log10_C)) %>%
  filter(!is.na(p_estab_2II), !is.na(p_estab_2V),
         is.finite(mean_log10_C_2II), is.finite(mean_log10_C_2V)) %>%
  mutate(
    estab_lor          = log(p_estab_2II / pmax(1 - p_estab_2II, 0.01)) -
                         log(p_estab_2V  / pmax(1 - p_estab_2V,  0.01)),
    amp_log10_contrast = mean_log10_C_2II - mean_log10_C_2V,
    amp_log_ratio      = log(pmax(med_C_2II, 1) / pmax(med_C_2V, 1))
  )

tree_summary <- tibble(
  metric = c("estab_lor", "amp_log10_contrast", "amp_log_ratio"),
  median = c(median(tree_contrast$estab_lor),
             median(tree_contrast$amp_log10_contrast),
             median(tree_contrast$amp_log_ratio)),
  q025   = c(quantile(tree_contrast$estab_lor, 0.025),
             quantile(tree_contrast$amp_log10_contrast, 0.025),
             quantile(tree_contrast$amp_log_ratio, 0.025)),
  q975   = c(quantile(tree_contrast$estab_lor, 0.975),
             quantile(tree_contrast$amp_log10_contrast, 0.975),
             quantile(tree_contrast$amp_log_ratio, 0.975)),
  n_trees = nrow(tree_contrast)
)
write_csv(tree_summary,
          file.path(out_dir, "tables", "tree_contrast_summary.csv"))
cat("  Per-tree 2II/2V contrasts (median [95% interval]):\n")
cat(sprintf("    Establishment LOR : %.2f  [%.2f, %.2f]\n",
            tree_summary$median[1], tree_summary$q025[1], tree_summary$q975[1]))
cat(sprintf("    Amplification log10 contrast : %.3f  [%.3f, %.3f]\n",
            tree_summary$median[2], tree_summary$q025[2], tree_summary$q975[2]))
cat(sprintf("    [legacy] log ratio of medians : %.2f  [%.2f, %.2f]\n",
            tree_summary$median[3], tree_summary$q025[3], tree_summary$q975[3]))


# ##############################################################################
# PART 11: TIMING CHECK — is 2II's Northern advantage a timing artefact?
# ##############################################################################
# Hypothesis: 2II introductions into the North happened at more favourable
# weeks / years than 2V, so part of the apparent genotype advantage is really
# compositional. We check two things:
#   (A) Descriptive — when do 2II vs 2V intros land? What R_env do they meet?
#   (B) Counterfactual — re-sample 2II intro_weeks (and years) from the 2V
#       empirical distribution within each region, re-simulate, and see
#       whether P(estab) drops to 2V levels.
# If counterfactual 2II still dominates 2V → contrast is genotype, not timing.
# If it collapses → timing is a big confounder.

cat("\nPART 11: Timing check — does intro timing explain the Northern gap?\n")

# --- (A) Descriptive: R_env at intro-week, by genotype x region ---
renv_at_intro_vec <- function(region, intro_year, intro_week) {
  # 2026-06-07 (Task 2c): harmonise the missing-value convention with the
  # simulator (get_renv_trajectory) — impute the regional mean, not 0.5,
  # with the global mean as a final backstop.
  vals <- as.numeric(renv_hash[paste(region, intro_year, intro_week, sep = "_")])
  miss <- is.na(vals)
  if (any(miss)) {
    fb <- renv_regional_mean[region[miss]]
    fb[is.na(fb)] <- mean(renv_hash, na.rm = TRUE)
    vals[miss] <- fb
  }
  vals
}
timing_desc <- model_df %>%
  mutate(renv_start = renv_at_intro_vec(region, intro_year, intro_week)) %>%
  group_by(genotype, region) %>%
  summarise(n = n(),
            mean_intro_year = mean(intro_year),
            mean_intro_week = mean(intro_week),
            mean_renv_start = mean(renv_start),
            median_renv_start = median(renv_start),
            .groups = "drop")
write_csv(timing_desc,
          file.path(out_dir, "tables", "timing_descriptive.csv"))
cat("  Mean R_env at intro-week by genotype x region:\n")
print(timing_desc %>% mutate(across(where(is.numeric), ~round(.x, 3))))

# --- (B) Counterfactual: swap 2II intro timing for 2V's timing, per region ---
# For each region, draw intro_week AND intro_year for 2II from the empirical
# distribution of 2V in that region (with replacement). Re-simulate 2II only.
set.seed(11)
swap_pool <- model_df %>% filter(genotype == "2V") %>%
  select(region, intro_year, intro_week)

cf_2II <- model_df %>% filter(genotype == "2II")
cf_2II_swapped <- cf_2II %>% group_by(region) %>%
  group_modify(function(d, key) {
    pool <- swap_pool %>% filter(region == key$region)
    if (nrow(pool) == 0) return(d)
    idx <- sample.int(nrow(pool), nrow(d), replace = TRUE)
    d$intro_year <- pool$intro_year[idx]
    d$intro_week <- pool$intro_week[idx]
    d
  }) %>% ungroup()

cat("  Re-simulating 2II with 2V-timing (counterfactual)...\n")
set.seed(2024)
cf_sim <- simulate_batch(cf_2II_swapped, ALPHA_CAL, BETA_GENO_CAL, K_CAL,
                         renv_hash, gi_kernel,
                         n_sim = N_SIM_PER_INTRO, progress = TRUE)

factual_2II <- sim_full %>% filter(genotype == "2II") %>%
  mutate(scenario = "2II (actual timing)")
factual_2V  <- sim_full %>% filter(genotype == "2V") %>%
  mutate(scenario = "2V")
cf_2II_lab <- cf_sim %>% mutate(scenario = "2II (2V-timing CF)")

# 2026-06-07 (Task 4): aggregate per-tree first, then average across trees,
# matching establishment_by (Part 6).  This makes the Panel D diamond
# (total Delta-p) reconcile exactly with Panel B.  Previously this pooled all
# introductions (an intro-weighted mean), which could differ slightly from the
# per-tree mean reported in Panel B.
timing_cf_pertree <- bind_rows(factual_2II, factual_2V, cf_2II_lab) %>%
  group_by(scenario, posterior_sample, region) %>%
  summarise(p_estab = mean(p_estab),
            mean_C  = mean(mean_cumulative, na.rm = TRUE),
            .groups = "drop")
timing_cf <- timing_cf_pertree %>%
  group_by(scenario, region) %>%
  summarise(mean_p_estab  = mean(p_estab),
            q025          = quantile(p_estab, 0.025),
            q975          = quantile(p_estab, 0.975),
            median_mean_C = median(mean_C),
            n = n(), .groups = "drop")
write_csv(timing_cf,
          file.path(out_dir, "tables", "timing_counterfactual.csv"))
cat("  Counterfactual vs actual:\n")
print(timing_cf %>% mutate(across(where(is.numeric), ~round(.x, 3))))


# ##############################################################################
# PART 11b: GENOTYPE-SWAP COUNTERFACTUAL
# ##############################################################################
# Keep each introduction's (region, intro_year, intro_week, tree) fixed and
# re-simulate it BOTH as 2II and as 2V. Because genotype enters the model only
# through beta_geno, this is by construction a visualisation of how a scalar
# log-multiplier exp(beta) translates into region-specific P(estab) and
# amplification gaps — the gap grows where R_env is low (North) because P_estab
# is more sensitive to R_eff there, and saturates where R_env is high (South).
# It is NOT an independent test of beta; the timing counterfactual (Part 11) is
# the compositional-confounding check. This is the nonlinear-translation check.

cat("\nPART 11b: Genotype-swap counterfactual (same opportunity, both genotypes)\n")

intro_context <- model_df %>%
  select(lineage_uid, posterior_sample, region, intro_year, intro_week,
         genotype_orig = genotype, ntaxa)

as_2V <- intro_context %>%
  mutate(genotype = "2V",  is_2II = 0L,
         lineage_uid = paste0(lineage_uid, "::cf2V"))
as_2II <- intro_context %>%
  mutate(genotype = "2II", is_2II = 1L,
         lineage_uid = paste0(lineage_uid, "::cf2II"))
cf_df <- bind_rows(as_2V, as_2II)

cat(sprintf("  Simulating %d rows (%d intros x 2 genotypes)...\n",
            nrow(cf_df), nrow(intro_context)))
set.seed(2024)
cf_geno <- simulate_batch(cf_df, ALPHA_CAL, BETA_GENO_CAL, K_CAL,
                          renv_hash, gi_kernel,
                          n_sim = N_SIM_PER_INTRO, progress = TRUE)

geno_swap <- cf_geno %>%
  group_by(genotype, region) %>%
  summarise(mean_p_estab = mean(p_estab),
            median_mean_C = median(mean_cumulative),
            n = n(), .groups = "drop")
write_csv(geno_swap,
          file.path(out_dir, "tables", "genotype_swap_counterfactual.csv"))

# For each region, report the matched 2II–2V gap under identical opportunity
geno_swap_wide <- geno_swap %>%
  pivot_wider(id_cols = region,
              names_from = genotype,
              values_from = c(mean_p_estab, median_mean_C)) %>%
  mutate(estab_gap = mean_p_estab_2II - mean_p_estab_2V,
         C_ratio   = median_mean_C_2II / median_mean_C_2V)
cat("  Gap under matched ecological opportunity:\n")
print(geno_swap_wide %>% mutate(across(where(is.numeric), ~round(.x, 3))))


# ##############################################################################
# PART 12: EXTRA FIGURES (sensitivities + timing)
# ##############################################################################

# 12A: N_eff sensitivity — beta_geno should be flat
p_neff <- neff_results %>%
  ggplot(aes(factor(N_eff), beta_geno)) +
  geom_col(fill = "#377eb8", width = 0.5) +
  geom_hline(yintercept = BETA_GENO_CAL, linetype = 2, colour = "grey30") +
  labs(x = "N_eff", y = expression(beta[geno]),
       title = "N_eff sensitivity",
       subtitle = "dashed line = primary fit") +
  theme_pub()
ggsave(file.path(out_dir, "figures", "fig_sensitivity_neff.png"),
       p_neff, width = 5, height = 4, dpi = 200)

# 12B: Establishment-definition sensitivity — 2II/2V log-odds ratio heatmap
p_estab_def <- estab_sens_wide %>%
  ggplot(aes(factor(min_weeks), factor(min_cumul), fill = lor_2II_2V)) +
  geom_tile() +
  geom_text(aes(label = sprintf("%.2f", lor_2II_2V)), size = 3.2) +
  scale_fill_gradient2(low = "white", high = "#2166ac", midpoint = 0) +
  labs(x = "min weeks persistence", y = "min cumulative cases",
       fill = "2II/2V LOR",
       title = "Establishment-definition sensitivity",
       subtitle = "positive = 2II advantage; values should all lean same way") +
  theme_pub()
ggsave(file.path(out_dir, "figures", "fig_sensitivity_establishment_def.png"),
       p_estab_def, width = 6, height = 4.5, dpi = 200)

# 12C: Tree-level genotype contrast distribution
p_tree <- tree_contrast %>%
  select(estab_lor, amp_log_ratio) %>%
  pivot_longer(everything(), names_to = "metric", values_to = "value") %>%
  mutate(metric = dplyr::recode(metric,
                         estab_lor = "Establishment LOR",
                         amp_log_ratio = "Amplification log-ratio")) %>%
  ggplot(aes(value)) +
  geom_histogram(bins = 40, fill = "#4dac26", colour = "white") +
  geom_vline(xintercept = 0, linetype = 2) +
  facet_wrap(~ metric, scales = "free") +
  labs(x = "2II / 2V contrast", y = "posterior trees",
       title = "Per-tree 2II/2V contrast") +
  theme_pub()
ggsave(file.path(out_dir, "figures", "fig_tree_contrast.png"),
       p_tree, width = 9, height = 4, dpi = 200)

# 12D: Timing counterfactual
timing_plot_df <- timing_cf %>%
  mutate(region = factor(region, levels = region_order),
         scenario = factor(scenario,
                           levels = c("2V", "2II (2V-timing CF)",
                                      "2II (actual timing)")))
p_timing <- timing_plot_df %>%
  ggplot(aes(region, mean_p_estab, fill = scenario)) +
  geom_col(position = position_dodge(0.7), width = 0.6) +
  scale_fill_manual(values = c("2V" = "#e41a1c",
                               "2II (2V-timing CF)" = "#a6bddb",
                               "2II (actual timing)" = "#377eb8")) +
  labs(x = NULL, y = "P(establishment)", fill = NULL,
       title = "Does 2II's advantage come from timing?",
       subtitle = "if CF (light blue) collapses toward 2V, timing matters") +
  theme_pub()
ggsave(file.path(out_dir, "figures", "fig_timing_counterfactual.png"),
       p_timing, width = 8, height = 4, dpi = 200)

# 12E: Genotype-swap — same opportunity, both genotypes
p_geno_swap <- geno_swap %>%
  mutate(region = factor(region, levels = region_order)) %>%
  ggplot(aes(region, mean_p_estab, fill = genotype)) +
  geom_col(position = position_dodge(0.7), width = 0.6) +
  scale_fill_manual(values = colours_geno, labels = labels_geno) +
  labs(x = NULL, y = "P(establishment)", fill = NULL,
       title = "Genotype-swap counterfactual",
       subtitle = "every intro simulated as BOTH genotypes with identical context") +
  theme_pub()
ggsave(file.path(out_dir, "figures", "fig_genotype_swap.png"),
       p_geno_swap, width = 7, height = 4, dpi = 200)


# --- End-of-run diagnostics: R_env lookup hit rate ---
if (RENV_MISS_COUNT + RENV_HIT_COUNT > 0) {
  miss_pct <- 100 * RENV_MISS_COUNT /
              (RENV_MISS_COUNT + RENV_HIT_COUNT)
  cat(sprintf("\nR_env lookup: %d hits / %d misses (%.2f%% imputed to regional mean)\n",
              RENV_HIT_COUNT, RENV_MISS_COUNT, miss_pct))
  if (miss_pct > 5) {
    cat("  WARNING: >5% of R_env lookups imputed. Consider extending ",
        "regional_weekly_renv.csv past the last simulated year.\n", sep = "")
  }
}

cat("\nDone. Outputs written to:\n  ", out_dir, "\n", sep = "")
