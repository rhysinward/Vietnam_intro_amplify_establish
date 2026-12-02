## TASK 1 — Push the v3-geomean latent model output through the observation
## process (ρ·C → NegBin) and compute the model-IMPLIED OBSERVED Δlog10
## contrast.  Compare per region to the canonical empirical contrast_C
## values produced by make_figure3.R.
##
## Strategy:
##   * Source the simulator functions inline (definitions only, no top-level
##     execution).
##   * Load the v3-geomean calibrated α, β_geno, k, ρ, φ.
##   * Run simulate_renewal per introduction keeping per-replicate cumulative
##     infections (not just the mean — the v3 run discarded the per-rep
##     vector).
##   * For each (intro, sim_rep): n_taxa_rep ~ NegBin(mu = ρ·C_rep, size = φ).
##   * Apply the identical intro_med collapse used in make_figure3.R panel C:
##     group_by(Genotype, Region, source, target_location, tmrca_year),
##     summarise(ntaxa = median(ntaxa)).  No establishment filter beyond
##     ntaxa >= 1 (which is implicit since NegBin can return 0; that's how
##     Fig 3c handles it — load_introductions filters real data to ntaxa >= 1,
##     so we restrict simulated data the same way).
##   * Contrast: mean(log10(ntaxa))_2II − mean(log10(ntaxa))_2V per region.
##   * Repeat the whole pipeline K times to get a posterior interval that
##     propagates BOTH the renewal-process stochasticity and the
##     observation-model stochasticity.

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr)
})

## ----- paths and inputs --------------------------------------------------
ROOT     <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal"
MODEL_IN <- file.path(ROOT, "model_input")
V3GM     <- file.path(ROOT, "results_renewal_simple_v3_geomean", "tables")
F2DIR    <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/figure_2_data"

cal_par  <- read.csv(file.path(V3GM, "calibrated_parameters.csv"))
obs_par  <- read.csv(file.path(V3GM, "observation_model_params.csv"))
get      <- function(d, p) d$value[d$parameter == p]
ALPHA    <- get(cal_par, "alpha")
BETA     <- get(cal_par, "beta_geno")
KAY      <- get(cal_par, "k")
N_EFF    <- as.integer(get(cal_par, "N_eff"))
S_FLOOR  <- get(cal_par, "S_floor")
RHO_HAT  <- get(obs_par, "rho")
PHI_HAT  <- get(obs_par, "phi")
cat(sprintf("Calibrated: α=%.3f  β_geno=%.3f  k=%.3f  N_eff=%d  S_floor=%.3f\n",
            ALPHA, BETA, KAY, N_EFF, S_FLOOR))
cat(sprintf("Observation model: ρ=%.5f  φ=%.4f\n", RHO_HAT, PHI_HAT))

## ----- simulator (verbatim functional behaviour from
##                multilayer_renewal_simple_v3_geomean.R)  --------------------

GI_SHAPE     <- 7.0;   GI_RATE      <- 0.5;   GI_MAX_WEEKS <- 6
SIM_HORIZON_WEEKS <- 156
N_SIM_PER_INTRO   <- 30   # was 50; halved so the run fits in one Bash timeout
ESTAB_MIN_WEEKS   <- 6
ESTAB_MIN_CUMUL   <- 5

gi_weeks  <- seq_len(GI_MAX_WEEKS)
gi_kernel <- pgamma(gi_weeks * 7, GI_SHAPE, GI_RATE) -
             pgamma((gi_weeks - 1) * 7, GI_SHAPE, GI_RATE)
gi_kernel <- gi_kernel / sum(gi_kernel)

regional_weekly <- read.csv(file.path(MODEL_IN, "regional_weekly_renv.csv"),
                            stringsAsFactors = FALSE)
renv_lookup <- regional_weekly %>% distinct(region, year, week, week_renv)
renv_hash   <- setNames(renv_lookup$week_renv,
                        paste(renv_lookup$region, renv_lookup$year,
                              renv_lookup$week, sep = "_"))
renv_regional_mean <- regional_weekly %>%
  group_by(region) %>% summarise(m = mean(week_renv, na.rm = TRUE),
                                 .groups = "drop") %>%
  { setNames(.$m, .$region) }

get_renv_trajectory <- function(intro_year, intro_week, region, horizon) {
  r_env <- numeric(horizon)
  fallback <- renv_regional_mean[region]
  if (is.na(fallback)) fallback <- mean(renv_hash, na.rm = TRUE)
  for (t in seq_len(horizon)) {
    cw <- intro_week + t - 1L
    cy <- intro_year
    if (cw > 52L) { cy <- cy + (cw - 1L) %/% 52L
                    cw <- ((cw - 1L) %% 52L) + 1L }
    val <- renv_hash[paste(region, cy, cw, sep = "_")]
    r_env[t] <- if (is.na(val)) fallback else val
  }
  r_env
}

## Modified simulator: returns a MATRIX of cumulative infections,
## one row per intro, one column per stochastic replicate.
simulate_intro_rep <- function(alpha, beta_geno, k, is_2II,
                               r_env, gi_kernel,
                               n_sim, N_eff = N_EFF, S_floor = S_FLOOR) {
  horizon <- length(r_env)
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
      S <- max(S - I[t - 1] / N_eff, S_floor)
      r_eff_t <- mult * r_env[t] * S
      s_max <- min(K, t - 1L)
      lambda_t <- sum(I[(t - s_max):(t - 1L)] *
                      rev(gi_kernel[seq_len(s_max)]))
      mu_t <- r_eff_t * lambda_t
      if (mu_t > 1e-10) {
        nc <- rnbinom(1L, size = k, mu = mu_t)
        nc <- min(nc, as.integer(S * N_eff))
        I[t] <- nc
        if (nc > 0L) { cum <- cum + nc; last_active <- t; dead_since <- 0L }
        else         { dead_since <- dead_since + 1L }
      } else dead_since <- dead_since + 1L
    }
    cumulative[sim]  <- cum
    persistence[sim] <- last_active
  }
  list(cum = cumulative, persist = persistence)
}

## ----- introductions frame (same logic as multilayer_renewal_simple) -----
load_intro <- function(p, g) {
  read.delim(p, stringsAsFactors = FALSE) %>% mutate(genotype = g)
}
raw <- bind_rows(
  load_intro(file.path(MODEL_IN, "posterior_introductions_2II.tsv"), "2II"),
  load_intro(file.path(MODEL_IN, "posterior_introductions_2V.tsv"),  "2V"))

region_order <- c("Northern_Vietnam", "Central_Vietnam", "Southern_Vietnam")
model_df <- raw %>%
  rename(region = target_location) %>%
  filter(region %in% region_order) %>%
  mutate(intro_time  = tmrca,
         intro_year  = as.integer(floor(intro_time)),
         intro_doy   = (intro_time - intro_year) * 365.25,
         intro_week  = as.integer(pmin(pmax(floor(intro_doy / 7) + 1, 1), 52)),
         is_2II      = as.integer(genotype == "2II"),
         lineage_uid = paste(genotype, posterior_sample, tree, lineage,
                              sep = "_")) %>%
  filter(intro_year >= min(regional_weekly$year)) %>%
  # explicit keep — used downstream when building the simulated-observed frame
  select(posterior_sample, genotype, region, source, intro_time,
         intro_year, intro_week, is_2II, lineage_uid)
cat(sprintf("\n%d introductions to simulate (2II=%d, 2V=%d)\n",
            nrow(model_df),
            sum(model_df$genotype == "2II"),
            sum(model_df$genotype == "2V")))

## ----- simulate per intro × per replicate cumulative C -------------------
##   We cache R_env trajectories by (region, year, week) and run
##   simulate_intro_rep once per intro, getting a vector of N_SIM replicates.
keys <- paste(model_df$region, model_df$intro_year, model_df$intro_week,
              sep = "|")
uniq <- unique(keys)
traj_cache <- lapply(uniq, function(k_) {
  p <- strsplit(k_, "\\|")[[1]]
  get_renv_trajectory(as.integer(p[2]), as.integer(p[3]), p[1],
                      SIM_HORIZON_WEEKS)
})
names(traj_cache) <- uniq

set.seed(2026)
cat("Running per-intro stochastic simulation (this takes ~3–5 min)...\n")
t0 <- Sys.time()
sim_C <- matrix(NA_integer_, nrow = nrow(model_df), ncol = N_SIM_PER_INTRO)
sim_P <- matrix(NA_integer_, nrow = nrow(model_df), ncol = N_SIM_PER_INTRO)
pb <- txtProgressBar(max = nrow(model_df), style = 3)
for (i in seq_len(nrow(model_df))) {
  r <- simulate_intro_rep(ALPHA, BETA, KAY, model_df$is_2II[i],
                          traj_cache[[keys[i]]], gi_kernel, N_SIM_PER_INTRO)
  sim_C[i, ] <- r$cum
  sim_P[i, ] <- r$persist
  if (i %% 500 == 0) setTxtProgressBar(pb, i)
}
setTxtProgressBar(pb, nrow(model_df)); close(pb)
cat(sprintf("  done in %.0fs\n",
            as.numeric(difftime(Sys.time(), t0, units = "secs"))))

## Save for later inspection
saveRDS(list(model_df = model_df, sim_C = sim_C, sim_P = sim_P,
             alpha = ALPHA, beta = BETA, k = KAY,
             rho = RHO_HAT, phi = PHI_HAT),
        file.path(ROOT, "sim_v3geo_perrep.rds"))

## ----- SANITY: re-derive per-region establishment + amp from sim_C,
##              must reproduce the v3-geomean tables to within MC noise.
estab_rep <- (sim_P >= ESTAB_MIN_WEEKS) & (sim_C >= ESTAB_MIN_CUMUL)
mean_C    <- rowMeans(sim_C)
p_estab_i <- rowMeans(estab_rep)
mean_C_per_tree <- tibble(genotype = model_df$genotype,
                          region   = model_df$region,
                          ps       = model_df$posterior_sample,
                          p_estab  = p_estab_i,
                          mean_C   = mean_C) %>%
  group_by(genotype, region, ps) %>%
  summarise(p_estab = mean(p_estab),
            mean_C  = mean(mean_C, na.rm = TRUE), .groups = "drop")

sanity_estab <- mean_C_per_tree %>%
  group_by(genotype, region) %>%
  summarise(mean_p = round(mean(p_estab), 3), .groups = "drop")
sanity_amp <- mean_C_per_tree %>%
  filter(mean_C > 0) %>%
  group_by(genotype, region) %>%
  summarise(median_C    = round(median(mean_C)),
            mean_log10C = round(mean(log10(mean_C)), 3),
            .groups = "drop")
cat("\n--- SANITY: this run vs v3-geomean tables ---\n")
ref_est <- read.csv(file.path(V3GM, "establishment_by_region_genotype.csv"))
ref_amp <- read.csv(file.path(V3GM, "amplification_by_region_genotype.csv"))
print(merge(sanity_estab, ref_est[, c("genotype","region","mean_p")],
            by = c("genotype","region"),
            suffixes = c(".this","ref")) %>%
      arrange(genotype, region))
print(merge(sanity_amp, ref_amp[, c("genotype","region",
                                    "median_C","mean_log10_C")],
            by = c("genotype","region")) %>%
      arrange(genotype, region))

## ----- TASK 1: model-implied OBSERVED Δlog10 -----------------------------
##
## For each (intro × sim replicate), draw n_taxa_rep ~ NegBin(mu = ρ·C_rep,
## size = φ).  Then for each replicate, build a "simulated observed" dataset
## by treating that draw as the introduction's observed ntaxa, collapse
## via intro_med (group by source × target × tmrca_year, take median), and
## compute mean(log10 ntaxa) per (Genotype, Region).  Restrict to ntaxa >= 1.

cat("\n=== Building model-implied observed Δlog10 distribution ===\n")
region_pretty <- c(Northern_Vietnam = "Northern Vietnam",
                   Central_Vietnam  = "Central Vietnam",
                   Southern_Vietnam = "Southern Vietnam")
N_DRAWS <- 200      # one sim-replicate draw per intro, drawn N_DRAWS times

set.seed(2027)
deltas <- vector("list", N_DRAWS)
for (k in seq_len(N_DRAWS)) {
  # Pick a random replicate column per intro
  rep_i <- sample.int(N_SIM_PER_INTRO, nrow(sim_C), replace = TRUE)
  C_k   <- sim_C[cbind(seq_len(nrow(sim_C)), rep_i)]
  # Draw NegBin descendant taxa using ρ, φ from calibrated observation model
  mu_k  <- pmax(RHO_HAT * C_k, 0)
  ntaxa_k <- rnbinom(length(mu_k), size = PHI_HAT, mu = mu_k)
  df_k <- tibble(genotype = model_df$genotype,
                 region   = model_df$region,
                 source   = model_df$source,
                 tmrca    = model_df$intro_time,
                 ntaxa    = ntaxa_k) %>%
    filter(ntaxa >= 1) %>%
    mutate(tmrca_year = floor(tmrca)) %>%
    group_by(genotype, region, source, target_location = region, tmrca_year) %>%
    summarise(ntaxa = median(ntaxa), .groups = "drop")
  contrasts_k <- df_k %>%
    filter(ntaxa >= 1) %>%
    group_by(region) %>%
    summarise(d = mean(log10(ntaxa[genotype == "2II"])) -
                  mean(log10(ntaxa[genotype == "2V"])),
              n_2II = sum(genotype == "2II"),
              n_2V  = sum(genotype == "2V"),
              .groups = "drop")
  deltas[[k]] <- contrasts_k %>% mutate(draw = k)
}

deltas_df <- bind_rows(deltas) %>%
  mutate(Region = factor(region_pretty[region], levels = region_pretty))

implied <- deltas_df %>%
  group_by(Region) %>%
  summarise(d_log10_med = round(median(d, na.rm = TRUE), 3),
            lo_95 = round(quantile(d, 0.025, na.rm = TRUE), 3),
            hi_95 = round(quantile(d, 0.975, na.rm = TRUE), 3),
            lo_50 = round(quantile(d, 0.25,  na.rm = TRUE), 3),
            hi_50 = round(quantile(d, 0.75,  na.rm = TRUE), 3),
            n_draws_valid = sum(!is.na(d)),
            .groups = "drop")

empirical <- tibble(
  Region = factor(c("Northern Vietnam","Central Vietnam","Southern Vietnam"),
                  levels = region_pretty),
  emp_d  = c(0.76, 0.27, 0.04),
  emp_lo = c(0.54, 0.04, -0.09),
  emp_hi = c(0.97, 0.46,  0.16))

cmp <- merge(empirical, implied, by = "Region")
cat("\n=== TASK 1 RESULT — Model-implied OBSERVED Δlog10 vs empirical ===\n")
print(cmp)
cat("\nDoes empirical fall within model-implied 95% CI?\n")
cmp <- cmp %>% mutate(emp_in_95 = emp_d >= lo_95 & emp_d <= hi_95)
print(cmp[, c("Region","emp_d","d_log10_med","lo_95","hi_95","emp_in_95")])

cat("\nLATENT (mean log10 C, from v3-geomean tables) per region:\n")
latent <- ref_amp %>%
  select(genotype, region, mean_log10_C) %>%
  pivot_wider(names_from = genotype, values_from = mean_log10_C) %>%
  mutate(latent_contrast = round(`2II` - `2V`, 3)) %>%
  transmute(Region = factor(region_pretty[region], levels = region_pretty),
            latent_contrast)
print(latent)

cat("\n--- compression check: latent vs model-implied observed ---\n")
print(merge(latent, implied[, c("Region","d_log10_med")], by = "Region") %>%
      mutate(compression_log10 = round(latent_contrast - d_log10_med, 3)))

cat("\nFor SOUTHERN VIETNAM specifically:\n")
s <- cmp[cmp$Region == "Southern Vietnam", ]
cat(sprintf("  latent (LATENT, mean log10 C contrast): +%.3f\n",
            latent$latent_contrast[latent$Region == "Southern Vietnam"]))
cat(sprintf("  model-implied OBSERVED Δlog10: %+.3f [%+.3f, %+.3f]\n",
            s$d_log10_med, s$lo_95, s$hi_95))
cat(sprintf("  EMPIRICAL Δlog10: %+.3f [%+.3f, %+.3f]\n",
            s$emp_d, s$emp_lo, s$emp_hi))
cat(sprintf("  empirical inside model-implied 95%% CI: %s\n", s$emp_in_95))
