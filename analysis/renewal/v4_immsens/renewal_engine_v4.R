#!/usr/bin/env Rscript
# ==============================================================================
# DENV-2 Vietnam renewal framework — v4 ENGINE (shared library)
#
# This file defines FUNCTIONS ONLY (no top-level execution).  Driver scripts
# (run_renewal_v4.R, calibration_robustness_v4.R, timing_counterfactual_v4.R,
# observation_model_v4.R) source() it and call the functions below.
#
# Design goals of v4 (see the audit spec, sections 1–4):
#   * Establishment is defined at TWO clearly-separated levels:
#       - LATENT epidemiological establishment (simulated): a stochastic
#         renewal replicate is "established" iff persistence >= ESTAB_MIN_WEEKS
#         AND cumulative infections >= ESTAB_MIN_CUMUL.
#       - SAMPLED lineage-establishment proxy (observed, from the phylogeny):
#         an introduction is "proxy-established" iff n_taxa >= a taxa threshold
#         AND its sampling span (last_seen - first_seen) >= a duration threshold.
#     These are NOT the same definition; both are recorded in the run metadata.
#   * AMPLIFICATION is CONDITIONAL ON (latent) ESTABLISHMENT: it is summarised
#     over ESTABLISHED REPLICATES ONLY, and is NA when no replicate establishes.
#     The unconditional cumulative mean is retained only as a diagnostic and is
#     never labelled "amplification after establishment".
#   * ONE documented amplification ESTIMAND is used everywhere:
#       per (posterior tree x genotype x region):
#         A = mean over introductions of  mean_{established reps} log10(cumulative)
#       i.e. the mean (across established replicates, then across introductions)
#       of log10 cumulative infections — equivalently the log10 geometric mean.
#       The genotype contrast is A(2II) - A(2V) within each tree, summarised
#       across trees by the median (primary) and 2.5%/97.5% quantiles.
#     The OBSERVED analogue restricts to proxy-established introductions and
#     uses mean(log10(n_taxa)) within (tree x genotype x region).
#
# The stochastic simulator is REPLICATE-VECTORISED (all n_sim replicates of one
# introduction advance together as vectors) and the introduction loop is
# multicore (parallel::mclapply).  Each introduction is simulated under a
# DETERMINISTIC per-introduction seed, so results are reproducible independently
# of core count / chunking, and common random numbers (CRN) can be enforced
# between factual and counterfactual runs by reusing the same per-intro seed.
#
# The renewal process itself is UNCHANGED from v3:
#   R_eff(t) = alpha * R_env(t) * exp(beta_geno * is_2II) * S(t)
#   I(t) ~ NegBin(mu = R_eff(t) * lambda(t), size = k),  lambda = sum I(t-s) w(s)
# so v4 results are statistically equivalent to v3 (they differ only in the RNG
# stream ordering introduced by vectorisation + per-intro seeding).
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(parallel)
})

WEEKS_PER_YEAR <- 365.25 / 7   # 52.17857, used for decimal-year -> week spans

# ------------------------------------------------------------------------------
# Configuration constructor.  Everything that affects a run lives here so it can
# be dumped verbatim into the reproducibility manifest.
# ------------------------------------------------------------------------------
make_engine_config <- function(
    base_dir   = "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal/model_input",
    # PRIMARY input is the population-weighted R_env (audit Task 6); fall back to
    # the legacy bounding-box area-weighted file if the rebuild has not been run.
    renv_file  = "regional_weekly_renv_population_weighted.csv",
    out_dir,                                    # required, caller supplies
    year_min   = NULL,        # NULL => min(regional_weekly$year); 2017 / 2019 for subsets
    # --- generation interval (corrected 16 d mean, 5 d SD dengue GI) ----------
    gi_mean_days = 16, gi_sd_days = 5, gi_max_weeks = 6,
    # --- simulation -----------------------------------------------------------
    sim_horizon_weeks = 156,
    n_sim_per_intro   = 200,  # production replicates (>=200 per spec)
    n_sim_calib       = 100,  # replicates during calibration (>=100 per spec)
    N_eff = 5000, s_floor = 0.05,
    # --- Task B (immsens): genotype-specific INITIAL susceptibility -----------
    # Newcomer 2II faces a full pool S0=1; incumbent 2V (prior circulation) faces
    # S0 = 1 - phi_immunity. phi_immunity = 0 reproduces the primary engine exactly.
    phi_immunity = 0,
    # --- latent (simulated) establishment: primary definition -----------------
    estab_min_weeks = 6, estab_min_cumul = 5,
    # --- sampled (observed) establishment proxy: primary + sensitivity ladder -
    # Each definition = list(min_taxa, min_span_weeks).  Primary is "n2_d3".
    proxy_defs = list(
      n2_d0 = list(min_taxa = 2, min_span_weeks = 0),
      n2_d2 = list(min_taxa = 2, min_span_weeks = 2),
      n2_d3 = list(min_taxa = 2, min_span_weeks = 3),   # PRIMARY
      n2_d4 = list(min_taxa = 2, min_span_weeks = 4),
      n2_d6 = list(min_taxa = 2, min_span_weeks = 6),
      n3_d3 = list(min_taxa = 3, min_span_weeks = 3)
    ),
    # PRIMARY sampled proxy = >=2 taxa, NO duration threshold (audit R2: the
    # >=3-week filter collapses the sparse Northern 2V cell 1055->46 and
    # interacts strongly with clustered sampling).  >=2 taxa & >=3 wk (n2_d3) is
    # retained as the principal persistence sensitivity.
    proxy_primary = "n2_d0",
    # --- calibration ----------------------------------------------------------
    n_calib_trees = 50,
    # --- reproducibility ------------------------------------------------------
    base_seed = 20240101L,      # per-intro seeds are base_seed + global intro idx
    calib_seed = 42L,           # tree-subsample seed for the primary calibration
    cores = max(1L, parallel::detectCores() - 1L)) {

  if (missing(out_dir)) stop("make_engine_config(): out_dir is required")
  renv_path <- if (grepl("^/", renv_file)) renv_file else file.path(base_dir, renv_file)
  if (!file.exists(renv_path)) {           # graceful fallback to legacy file
    fb <- file.path(base_dir, "regional_weekly_renv.csv")
    warning(sprintf("renv file %s not found; falling back to %s", renv_path, fb))
    renv_path <- fb
  }

  gi_shape <- (gi_mean_days / gi_sd_days)^2
  gi_rate  <- gi_mean_days / gi_sd_days^2
  gi_weeks <- seq_len(gi_max_weeks)
  gi_kernel <- pgamma(gi_weeks * 7, gi_shape, gi_rate) -
               pgamma((gi_weeks - 1) * 7, gi_shape, gi_rate)
  gi_cov <- pgamma(gi_max_weeks * 7, gi_shape, gi_rate)
  if (gi_cov < 0.99)
    stop(sprintf("GI kernel covers only %.1f%% of mass in %d weeks; raise gi_max_weeks",
                 100 * gi_cov, gi_max_weeks))
  gi_kernel <- gi_kernel / sum(gi_kernel)

  list(
    base_dir = base_dir, renv_path = renv_path, out_dir = out_dir,
    year_min = year_min,
    gi_mean_days = gi_mean_days, gi_sd_days = gi_sd_days,
    gi_max_weeks = gi_max_weeks, gi_shape = gi_shape, gi_rate = gi_rate,
    gi_kernel = gi_kernel, gi_coverage = gi_cov,
    sim_horizon_weeks = sim_horizon_weeks,
    n_sim_per_intro = n_sim_per_intro, n_sim_calib = n_sim_calib,
    N_eff = N_eff, s_floor = s_floor, phi_immunity = phi_immunity,
    estab_min_weeks = estab_min_weeks, estab_min_cumul = estab_min_cumul,
    proxy_defs = proxy_defs, proxy_primary = proxy_primary,
    n_calib_trees = n_calib_trees,
    base_seed = base_seed, calib_seed = calib_seed, cores = cores,
    target_genotypes = c("2V", "2II"), reference_genotype = "2V",
    region_order = c("Northern_Vietnam", "Central_Vietnam", "Southern_Vietnam"),
    estimand_label = paste0(
      "per (tree x genotype x region): established simulation replicates POOLED ",
      "across introductions, mean log10(cumulative) [= establishment-probability-",
      "weighted; NOT an equal-per-introduction mean]; contrast 2II-2V per tree, ",
      "summarised across trees by median + 2.5/97.5% quantiles"),
    engine_version = "v4"
  )
}

# ------------------------------------------------------------------------------
# Data loading + per-introduction frame (incl. sampled-proxy establishment).
# ------------------------------------------------------------------------------
load_engine_inputs <- function(cfg) {
  raw_2II <- read_tsv(file.path(cfg$base_dir, "posterior_introductions_2II.tsv"),
                      show_col_types = FALSE) %>% mutate(genotype = "2II")
  raw_2V  <- read_tsv(file.path(cfg$base_dir, "posterior_introductions_2V.tsv"),
                      show_col_types = FALSE) %>% mutate(genotype = "2V")
  raw_all <- bind_rows(raw_2II, raw_2V)

  regional_weekly <- read_csv(cfg$renv_path, show_col_types = FALSE)

  renv_lookup <- regional_weekly %>% distinct(region, year, week, week_renv)
  renv_hash <- setNames(renv_lookup$week_renv,
                        paste(renv_lookup$region, renv_lookup$year,
                              renv_lookup$week, sep = "_"))
  renv_regional_mean <- regional_weekly %>%
    group_by(region) %>%
    summarise(m = mean(week_renv, na.rm = TRUE), .groups = "drop") %>%
    { setNames(.$m, .$region) }

  year_min <- if (is.null(cfg$year_min)) min(regional_weekly$year) else cfg$year_min

  model_df <- raw_all %>%
    rename(region = target_location) %>%
    mutate(
      intro_time = tmrca,
      intro_year = as.integer(floor(intro_time)),
      intro_doy  = (intro_time - intro_year) * 365.25,
      intro_week = as.integer(pmin(pmax(floor(intro_doy / 7) + 1, 1), 52)),
      is_2II     = as.integer(genotype == "2II"),
      # Sampling span of the introduction's descendant taxa, in weeks.
      # ntaxa==0 introductions carry a first_seen==0 sentinel (no sampled
      # descendants); force their span to 0 so the sentinel never leaks into
      # diagnostics.  These rows fail every ntaxa>=2 proxy regardless.
      span_weeks = ifelse(first_seen < 1900 | ntaxa < 2, 0,
                          pmax((last_seen - first_seen) * WEEKS_PER_YEAR, 0)),
      lineage_uid = paste(genotype, posterior_sample, tree, lineage, sep = "_")
    ) %>%
    filter(intro_year >= year_min, region %in% cfg$region_order)

  # attach sampled-proxy establishment flags for every definition in the ladder
  for (nm in names(cfg$proxy_defs)) {
    d <- cfg$proxy_defs[[nm]]
    model_df[[paste0("proxy_", nm)]] <-
      (model_df$ntaxa >= d$min_taxa) & (model_df$span_weeks >= d$min_span_weeks)
  }

  n_uniq_ps   <- n_distinct(model_df$posterior_sample)
  n_uniq_pair <- n_distinct(paste(model_df$posterior_sample, model_df$tree))
  if (n_uniq_ps != n_uniq_pair)
    stop("posterior_sample does not uniquely identify a tree; build a composite id")

  list(model_df = model_df, regional_weekly = regional_weekly,
       renv_hash = renv_hash, renv_regional_mean = renv_regional_mean,
       year_min = year_min, n_trees = n_uniq_ps)
}

# ------------------------------------------------------------------------------
# R_env trajectory for one (region, intro_year, intro_week) over `horizon`.
# Missing weekly keys are imputed as the regional mean (final backstop = global
# mean).  Returns the trajectory; miss/hit counts handled by the caller if needed.
# ------------------------------------------------------------------------------
get_renv_trajectory <- function(intro_year, intro_week, region,
                                renv_hash, renv_regional_mean, horizon) {
  r_env <- numeric(horizon)
  fallback <- renv_regional_mean[region]
  if (is.na(fallback)) fallback <- mean(renv_hash, na.rm = TRUE)
  for (t in seq_len(horizon)) {
    cw <- intro_week + t - 1L; cy <- intro_year
    if (cw > 52L) { cy <- cy + (cw - 1L) %/% 52L; cw <- ((cw - 1L) %% 52L) + 1L }
    val <- renv_hash[paste(region, cy, cw, sep = "_")]
    r_env[t] <- if (is.na(val)) fallback else val
  }
  r_env
}

# ------------------------------------------------------------------------------
# REPLICATE-VECTORISED single-introduction simulator.
# Advances all n_sim replicates together.  Returns per-replicate cumulative
# infections and persistence (week of last activity).  A deterministic `seed`
# makes the draw reproducible and enables common random numbers.
# ------------------------------------------------------------------------------
simulate_intro_vec <- function(mult, k, renv_traj, gi_kernel, n_sim,
                               N_eff, s_floor, seed, s0 = 1.0) {
  if (!is.null(seed)) set.seed(seed)
  horizon <- length(renv_traj)
  K       <- length(gi_kernel)

  I <- matrix(0L, nrow = n_sim, ncol = horizon)
  I[, 1] <- 1L
  S          <- rep(s0, n_sim)    # Task B: genotype-specific initial susceptibility
  cum        <- rep(1L,  n_sim)
  last_active<- rep(1L,  n_sim)
  dead_since <- rep(0L,  n_sim)

  for (t in 2:horizon) {
    if (all(dead_since >= K)) break            # every replicate extinct -> stop
    S <- pmax(S - I[, t - 1] / N_eff, s_floor)
    s_max <- min(K, t - 1L)
    w <- rev(gi_kernel[seq_len(s_max)])
    lambda <- as.vector(I[, (t - s_max):(t - 1L), drop = FALSE] %*% w)
    mu <- mult * renv_traj[t] * S * lambda      # R_eff * lambda, per replicate

    nc <- integer(n_sim)
    active <- mu > 1e-10
    if (any(active)) {
      draws <- rnbinom(sum(active), size = k, mu = mu[active])
      cap <- as.integer(S[active] * N_eff)
      nc[active] <- pmin(draws, cap)
    }
    I[, t] <- nc
    grew <- nc > 0L
    cum <- cum + nc
    last_active[grew] <- t
    dead_since[grew]  <- 0L
    dead_since[!grew] <- dead_since[!grew] + 1L
  }
  list(cumulative = cum, persistence = last_active)
}

# ------------------------------------------------------------------------------
# Per-introduction summary from replicate vectors.  This is where the
# conditional-vs-unconditional amplification distinction is enforced.
# ------------------------------------------------------------------------------
summarise_intro <- function(cum, persist, cfg) {
  estab <- (persist >= cfg$estab_min_weeks) & (cum >= cfg$estab_min_cumul)
  n_est <- sum(estab)
  sum_log10_est <- if (n_est > 0) sum(log10(cum[estab])) else 0
  list(
    p_estab            = mean(estab),
    n_estab            = n_est,
    # For the PROBABILITY-WEIGHTED estimand: the sum of established-replicate
    # log10(cumulative) and their count, so a tree cell can be aggregated as
    # sum(sum_log10_cond)/sum(n_estab) = pooled established-replicate mean, which
    # naturally weights each introduction by its establishment probability.
    sum_log10_cond     = sum_log10_est,
    # CONDITIONAL amplification (established replicates only; NA if none) — the
    # equal-per-introduction summary, kept for reference/diagnostics.
    amp_cond_log10     = if (n_est > 0) mean(log10(cum[estab]))        else NA_real_,
    amp_cond_mean      = if (n_est > 0) mean(cum[estab])               else NA_real_,
    amp_cond_median    = if (n_est > 0) as.numeric(median(cum[estab])) else NA_real_,
    # UNCONDITIONAL cumulative infections (DIAGNOSTIC ONLY — all replicates)
    amp_uncond_mean    = mean(cum),
    amp_uncond_log10   = mean(log10(pmax(cum, 1))),
    mean_persistence   = mean(persist)
  )
}

# ------------------------------------------------------------------------------
# Build (or reuse) the R_env trajectory cache for a set of introductions, keyed
# by unique (region|year|week).  Returned as list(traj_cache, keys) so callers
# that simulate the SAME intro set repeatedly (e.g. the calibration objective)
# can build it once and pass it back in.
# ------------------------------------------------------------------------------
build_traj_cache <- function(intro_df, cfg) {
  keys <- paste(intro_df$region, intro_df$intro_year, intro_df$intro_week, sep = "|")
  uniq <- unique(keys)
  traj_cache <- lapply(uniq, function(k_) {
    p <- strsplit(k_, "\\|")[[1]]
    get_renv_trajectory(as.integer(p[2]), as.integer(p[3]), p[1],
                        cfg$renv_hash_env$renv_hash,
                        cfg$renv_hash_env$renv_regional_mean,
                        cfg$sim_horizon_weeks)
  })
  names(traj_cache) <- uniq
  list(traj_cache = traj_cache, keys = keys)
}

# ------------------------------------------------------------------------------
# Simulate a batch of introductions (one row out per introduction), multicore.
#   params: list(alpha, beta_geno, k)
#   seeds : optional integer vector length nrow(intro_df) for CRN control;
#           default = cfg$base_seed + row index.
#   traj_cache/keys: optional precomputed cache from build_traj_cache() to avoid
#           rebuilding it (important when calibrating: many evals, same intros).
#   keep_replicates: if TRUE, also return the per-replicate cum/persist matrices
#           (needed for establishment-definition sensitivity + CRN diagnostics).
# ------------------------------------------------------------------------------
simulate_batch_v4 <- function(intro_df, params, cfg,
                              n_sim = cfg$n_sim_per_intro,
                              seeds = NULL, cores = cfg$cores,
                              traj_cache = NULL, keys = NULL,
                              keep_replicates = FALSE) {
  n <- nrow(intro_df)
  if (n == 0) return(tibble())
  if (is.null(seeds)) seeds <- cfg$base_seed + seq_len(n)

  if (is.null(traj_cache) || is.null(keys)) {
    tc <- build_traj_cache(intro_df, cfg)
    traj_cache <- tc$traj_cache; keys <- tc$keys
  }

  mult_vec <- params$alpha * exp(params$beta_geno * intro_df$is_2II)

  # Task B: incumbent 2V starts from a partly-immune pool S0 = 1 - phi_immunity;
  # newcomer 2II starts from S0 = 1. phi_immunity defaults to 0 (primary engine).
  phi_imm <- if (is.null(cfg$phi_immunity)) 0 else cfg$phi_immunity
  s0_vec <- ifelse(intro_df$is_2II == 1, 1.0, 1 - phi_imm)
  worker <- function(i) {
    r <- simulate_intro_vec(mult_vec[i], params$k, traj_cache[[keys[i]]],
                            cfg$gi_kernel, n_sim, cfg$N_eff, cfg$s_floor, seeds[i],
                            s0 = s0_vec[i])
    s <- summarise_intro(r$cumulative, r$persistence, cfg)
    if (keep_replicates)
      list(summary = s, cum = r$cumulative, persist = r$persistence)
    else s
  }

  idx <- seq_len(n)
  res <- if (cores > 1L)
    parallel::mclapply(idx, worker, mc.cores = cores, mc.preschedule = TRUE)
  else lapply(idx, worker)

  # detect mclapply worker failures (returned try-error) early
  bad <- which(vapply(res, function(x) inherits(x, "try-error") || is.null(x), logical(1)))
  if (length(bad))
    stop(sprintf("simulate_batch_v4: %d worker(s) failed (first at row %d)",
                 length(bad), bad[1]))

  summ <- if (keep_replicates) lapply(res, `[[`, "summary") else res
  out <- tibble(
    lineage_uid      = intro_df$lineage_uid,
    posterior_sample = intro_df$posterior_sample,
    genotype         = intro_df$genotype,
    region           = intro_df$region,
    intro_year       = intro_df$intro_year,
    intro_week       = intro_df$intro_week,
    is_2II           = intro_df$is_2II,
    ntaxa_obs        = intro_df$ntaxa,
    span_weeks       = intro_df$span_weeks,
    p_estab          = vapply(summ, `[[`, numeric(1), "p_estab"),
    n_estab          = vapply(summ, `[[`, numeric(1), "n_estab"),
    sum_log10_cond   = vapply(summ, `[[`, numeric(1), "sum_log10_cond"),
    amp_cond_log10   = vapply(summ, `[[`, numeric(1), "amp_cond_log10"),
    amp_cond_mean    = vapply(summ, `[[`, numeric(1), "amp_cond_mean"),
    amp_cond_median  = vapply(summ, `[[`, numeric(1), "amp_cond_median"),
    amp_uncond_mean  = vapply(summ, `[[`, numeric(1), "amp_uncond_mean"),
    amp_uncond_log10 = vapply(summ, `[[`, numeric(1), "amp_uncond_log10"),
    mean_persistence = vapply(summ, `[[`, numeric(1), "mean_persistence")
  )

  if (keep_replicates) {
    cum_mat     <- do.call(rbind, lapply(res, `[[`, "cum"))
    persist_mat <- do.call(rbind, lapply(res, `[[`, "persist"))
    attr(out, "cum_mat")     <- cum_mat
    attr(out, "persist_mat") <- persist_mat
  }
  out
}

# ------------------------------------------------------------------------------
# THE ESTIMAND (simulated side).  Per (tree x genotype x region):
#   A = sum_i (sum of established-replicate log10 C) / sum_i (n established reps)
#     = the establishment-PROBABILITY-WEIGHTED mean of log10 cumulative among
#       established simulations (equivalently the pooled established-replicate
#       mean).  This matches how observed established lineages are naturally
#       weighted by each introduction's establishment probability (audit R2).
#   NA when the cell has no established replicate anywhere.
# Returns the per-tree-cell table; downstream code forms 2II-2V contrasts.
# ------------------------------------------------------------------------------
estimand_by_tree_cell <- function(sim_df) {
  sim_df %>%
    group_by(posterior_sample, genotype, region) %>%
    summarise(
      p_estab        = mean(p_estab),
      tot_log10      = sum(sum_log10_cond),
      tot_n_estab    = sum(n_estab),
      A_amp_log10    = ifelse(tot_n_estab > 0, tot_log10 / tot_n_estab, NA_real_),
      n_intro        = n(),
      n_intro_estab  = sum(!is.na(amp_cond_log10)),
      .groups = "drop"
    ) %>%
    select(-tot_log10, -tot_n_estab)
}

# Contrast (2II - 2V) per tree x region, summarised across trees.
contrast_across_trees <- function(tree_cell) {
  wide <- tree_cell %>%
    pivot_wider(id_cols = c(posterior_sample, region),
                names_from = genotype,
                values_from = c(p_estab, A_amp_log10))
  # establishment log-odds contrast + amplification log10 contrast per tree
  lor <- function(p, eps = 0.01) { p <- pmin(pmax(p, eps), 1 - eps); log(p / (1 - p)) }
  wide %>%
    mutate(
      estab_lor_2II_2V = lor(p_estab_2II) - lor(p_estab_2V),
      amp_log10_2II_2V = A_amp_log10_2II - A_amp_log10_2V
    )
}

summarise_contrast <- function(contrast_df, by_region = TRUE) {
  q <- function(x, p) as.numeric(quantile(x, p, na.rm = TRUE))
  grp <- if (by_region) contrast_df %>% group_by(region) else contrast_df %>% mutate(region = "ALL") %>% group_by(region)
  grp %>%
    summarise(
      estab_lor_median = median(estab_lor_2II_2V, na.rm = TRUE),
      estab_lor_q025   = q(estab_lor_2II_2V, 0.025),
      estab_lor_q975   = q(estab_lor_2II_2V, 0.975),
      amp_log10_median = median(amp_log10_2II_2V, na.rm = TRUE),
      amp_log10_q025   = q(amp_log10_2II_2V, 0.025),
      amp_log10_q975   = q(amp_log10_2II_2V, 0.975),
      n_trees          = sum(is.finite(amp_log10_2II_2V)),
      .groups = "drop"
    )
}

# ------------------------------------------------------------------------------
# OBSERVED (phylogenetic) analogue of the estimand, per proxy definition.
#   proxy_col e.g. "proxy_n2_d3".  Restrict to proxy-established introductions,
#   compute mean(log10(ntaxa)) per (tree x genotype x region); contrast 2II-2V.
# Also returns the observed proxy-establishment rate per (tree x geno x region).
# ------------------------------------------------------------------------------
observed_by_tree_cell <- function(model_df, proxy_col) {
  est_rate <- model_df %>%
    group_by(posterior_sample, genotype, region) %>%
    summarise(p_estab_obs = mean(.data[[proxy_col]]),
              n_intro = n(), .groups = "drop")
  amp <- model_df %>%
    filter(.data[[proxy_col]]) %>%
    group_by(posterior_sample, genotype, region) %>%
    summarise(obs_amp_log10 = mean(log10(ntaxa)),
              n_intro_estab = n(), .groups = "drop")
  est_rate %>% left_join(amp, by = c("posterior_sample", "genotype", "region"))
}

# Pooled observed establishment + amplification contrast (across all trees) for a
# proxy definition — used as the calibration target and for the Task-3 table.
observed_pooled_contrast <- function(model_df, proxy_col) {
  est <- model_df %>%
    group_by(genotype, region) %>%
    summarise(p_estab_obs = mean(.data[[proxy_col]]),
              n_intro = n(),
              n_estab = sum(.data[[proxy_col]]), .groups = "drop")
  amp <- model_df %>%
    filter(.data[[proxy_col]]) %>%
    group_by(genotype, region) %>%
    summarise(obs_amp_log10 = mean(log10(ntaxa)), .groups = "drop")
  est %>% left_join(amp, by = c("genotype", "region"))
}

# ------------------------------------------------------------------------------
# Convenience: stash the renv hash + regional mean on the cfg so workers can see
# them without capturing large objects repeatedly.  Call once after loading.
# ------------------------------------------------------------------------------
attach_renv <- function(cfg, inputs) {
  cfg$renv_hash_env <- list(renv_hash = inputs$renv_hash,
                            renv_regional_mean = inputs$renv_regional_mean)
  cfg
}

# Sentinel so a sourcing script can confirm the engine loaded.
RENEWAL_ENGINE_V4_LOADED <- TRUE
