#!/usr/bin/env Rscript
# ==============================================================================
# DENV-2 Vietnam renewal — v4 CALIBRATION (functions; sourced, no execution)
#
# Calibrates c(alpha, beta_geno, k) so the SIMULATED latent genotype contrasts
# match the OBSERVED phylogenetic (proxy) genotype contrasts:
#   * establishment: log-odds contrast logit(p_2II) - logit(p_2V)
#       simulated  = latent establishment rate (persistence>=6 wk & cumul>=5)
#       observed   = sampled-proxy rate (primary: ntaxa>=2 & span>=3 wk)
#   * amplification: CONDITIONAL log10 contrast  A(2II) - A(2V)
#       simulated  = mean over intros of mean_{established reps} log10(cumulative)
#       observed   = mean over proxy-established intros of log10(ntaxa)
# The amplification is CONDITIONAL ON ESTABLISHMENT throughout (audit Task 1/2).
#
# alpha is weakly identified (absorbed by the scale-free ratio losses); beta_geno
# is the scientific quantity.  The optimiser explicitly allows beta_geno = 0 and
# negative values.  Grid + optimisation bounds are recorded (calib_grid_spec()).
# ==============================================================================

# PRIMARY calibration weights (audit R3): establishment-only. Amplification is an
# EXTERNAL VALIDATION statistic and must never enter the primary objective. Pass
# primary_weights explicitly at every primary/robustness/profile call site;
# amplification-weighted fits are allowed only as labelled dual_target_sensitivity.
primary_weights <- c(w_estab = 1, w_amp = 0)

# ------------------------------------------------------------------------------
# Grid + bounds specification (reported verbatim in the manifest).
# ------------------------------------------------------------------------------
calib_grid_spec <- function() {
  list(
    grid = list(
      alpha     = c(0.5, 1.0, 1.5, 2.0),
      beta_geno = c(-1.0, -0.5, -0.3, 0.0, 0.3, 0.6, 1.0, 1.4, 2.0),  # spans <=0
      k         = c(0.1, 0.3, 0.7, 1.0)
    ),
    bounds = list(
      log_alpha = c(-log(4), log(4)),   # alpha in [0.25, 4]
      beta_geno = c(-3, 3),             # allows 0 and negative
      k         = c(1e-3, 1.5)
    ),
    primary_weights = c(w_estab = 1, w_amp = 0),   # establishment-only (audit R3)
    dual_target_sensitivity_weights = c(w_estab = 4, w_amp = 2),  # labelled sensitivity only
    reg = "0.05*log_alpha^2 + 0.01*beta_geno^2 + 0.02*log_k^2 (scaled by reg_scale)"
  )
}

lor_clip <- function(p, eps = 0.01) { p <- pmin(pmax(p, eps), 1 - eps); log(p / (1 - p)) }

# ------------------------------------------------------------------------------
# Build the TREE-BALANCED calibration target (audit R2): the observed
# establishment log-odds contrast and amplification contrast are computed WITHIN
# each posterior tree, then averaged across trees with EQUAL tree weight (not by
# pooling introduction rows, which over-weights trees with more introductions).
# ------------------------------------------------------------------------------
make_calib_target <- function(df, proxy_col) {
  d2 <- df %>% mutate(.proxy = .data[[proxy_col]])
  per_tree <- d2 %>%
    group_by(posterior_sample, genotype) %>%
    summarise(p   = mean(.proxy),
              amp = if (any(.proxy)) mean(log10(ntaxa[.proxy])) else NA_real_,
              .groups = "drop")
  w <- per_tree %>% pivot_wider(names_from = genotype, values_from = c(p, amp))
  estab_lor_tree <- lor_clip(w$p_2II) - lor_clip(w$p_2V)
  amp_tree       <- w$amp_2II - w$amp_2V
  # pooled genotype summaries retained for reporting only
  obs_estab <- df %>% group_by(genotype) %>%
    summarise(p_estab_obs = mean(.data[[proxy_col]]), n = n(), .groups = "drop")
  obs_amp <- df %>% filter(.data[[proxy_col]]) %>% group_by(genotype) %>%
    summarise(mean_log10_ntaxa = mean(log10(ntaxa)), n_estab = n(), .groups = "drop")
  list(estab_lor = mean(estab_lor_tree, na.rm = TRUE),
       amp_contrast = mean(amp_tree, na.rm = TRUE),
       proxy_col = proxy_col, obs_estab = obs_estab, obs_amp = obs_amp,
       n_trees_estab = sum(is.finite(estab_lor_tree)),
       n_trees_amp = sum(is.finite(amp_tree)))
}

# ------------------------------------------------------------------------------
# Calibration objective.
#   free_par : the FREE parameters, in the order implied by fix_alpha / fix_k:
#              - both free      -> c(log_alpha, beta_geno, log_k)
#              - fix_alpha set   -> c(beta_geno, log_k)
#              - fix_k set       -> c(log_alpha, beta_geno)
#              - both fixed      -> c(beta_geno)
#   Common random numbers: a fixed sim_seed makes the objective surface
#   deterministic for the optimiser.
# ------------------------------------------------------------------------------
calib_objective <- function(free_par, df_sub, cfg, target,
                            weights = primary_weights,
                            reg_scale = 1, n_sim = cfg$n_sim_calib,
                            sim_seed = 2024, fix_alpha = NULL, fix_k = NULL,
                            traj_cache = NULL, keys = NULL, cores = 1L,
                            return_components = FALSE) {
  # unpack free params into (log_alpha, beta_geno, log_k)
  if (is.null(fix_alpha) && is.null(fix_k)) {
    log_alpha <- free_par[1]; beta_geno <- free_par[2]; log_k <- free_par[3]
  } else if (!is.null(fix_alpha) && is.null(fix_k)) {
    log_alpha <- log(fix_alpha); beta_geno <- free_par[1]; log_k <- free_par[2]
  } else if (is.null(fix_alpha) && !is.null(fix_k)) {
    log_alpha <- free_par[1]; beta_geno <- free_par[2]; log_k <- log(fix_k)
  } else {
    log_alpha <- log(fix_alpha); beta_geno <- free_par[1]; log_k <- log(fix_k)
  }
  k <- exp(log_k)
  # The k upper bound (1.5) applies ONLY when k is a FREE calibration parameter.
  # When k is FIXED (nuisance alpha x k grid / fixed-k profiles) the user-chosen
  # value is trusted, so k up to 5 is permitted (audit R3 nuisance fix).
  k_bad <- k <= 1e-3 || (is.null(fix_k) && k > 1.5)
  bad <- (!all(is.finite(c(log_alpha, beta_geno, log_k)))) ||
         k_bad || abs(log_alpha) > log(4) || abs(beta_geno) > 3
  if (bad) return(if (return_components) list(total_loss = Inf) else Inf)

  params <- list(alpha = exp(log_alpha), beta_geno = beta_geno, k = k)
  # deterministic per-intro seeds tied to sim_seed for a smooth optimiser surface
  seeds <- sim_seed + seq_len(nrow(df_sub))
  sim <- tryCatch(
    simulate_batch_v4(df_sub, params, cfg, n_sim = n_sim, seeds = seeds,
                      cores = cores, traj_cache = traj_cache, keys = keys),
    error = function(e) NULL)
  if (is.null(sim) || nrow(sim) == 0)
    return(if (return_components) list(total_loss = Inf) else Inf)

  # TREE-BALANCED simulated contrasts: compute within each tree, average across
  # trees with equal weight (matches the reported estimand + the observed target).
  # Amplification uses the probability-weighted pooled established-replicate mean.
  per_tree_sim <- sim %>% group_by(posterior_sample, genotype) %>%
    summarise(p = mean(p_estab),
              A = if (sum(n_estab) > 0) sum(sum_log10_cond) / sum(n_estab) else NA_real_,
              .groups = "drop")
  ws <- per_tree_sim %>% pivot_wider(names_from = genotype, values_from = c(p, A))
  if (!all(c("p_2II", "p_2V") %in% names(ws)))
    return(if (return_components) list(total_loss = Inf) else Inf)
  sim_estab_lor <- mean(lor_clip(ws$p_2II) - lor_clip(ws$p_2V), na.rm = TRUE)
  sim_amp <- mean(ws$A_2II - ws$A_2V, na.rm = TRUE)
  loss_estab <- (sim_estab_lor - target$estab_lor)^2
  loss_amp   <- if (is.finite(sim_amp)) (sim_amp - target$amp_contrast)^2 else 1

  reg <- reg_scale * (0.05 * log_alpha^2 + 0.01 * beta_geno^2 + 0.02 * log_k^2)
  total <- weights["w_estab"] * loss_estab + weights["w_amp"] * loss_amp + reg
  if (!is.finite(total)) total <- Inf

  if (return_components)
    list(total_loss = as.numeric(total), loss_estab = as.numeric(loss_estab),
         loss_amp = as.numeric(loss_amp), reg = as.numeric(reg),
         alpha = exp(log_alpha), beta_geno = beta_geno, k = k,
         obs_estab_lor = target$estab_lor, fit_estab_lor = sim_estab_lor,
         resid_estab_lor = sim_estab_lor - target$estab_lor,
         obs_amp_contrast = target$amp_contrast, fit_amp_contrast = sim_amp,
         resid_amp_contrast = sim_amp - target$amp_contrast)
  else as.numeric(total)
}

# ------------------------------------------------------------------------------
# One calibration: grid search -> Nelder-Mead refinement.  Returns fitted params
# + convergence diagnostics.  Supports fixing alpha and/or k (for profiling).
# ------------------------------------------------------------------------------
calibrate_once_v4 <- function(df_sub, cfg, target,
                              weights = primary_weights,
                              reg_scale = 1, n_sim = cfg$n_sim_calib,
                              sim_seed = 2024, fix_alpha = NULL, fix_k = NULL,
                              verbose = FALSE) {
  spec <- calib_grid_spec()
  g <- expand.grid(
    log_alpha = if (is.null(fix_alpha)) log(spec$grid$alpha) else log(fix_alpha),
    beta_geno = spec$grid$beta_geno,
    log_k     = if (is.null(fix_k)) log(spec$grid$k) else log(fix_k))

  to_free <- function(la, bg, lk) {
    if (is.null(fix_alpha) && is.null(fix_k)) c(la, bg, lk)
    else if (!is.null(fix_alpha) && is.null(fix_k)) c(bg, lk)
    else if (is.null(fix_alpha) && !is.null(fix_k)) c(la, bg)
    else c(bg)
  }
  # Build the R_env trajectory cache ONCE (the intro set is fixed across evals).
  tc <- build_traj_cache(df_sub, cfg)
  # Grid evals: single-core each, distributed across cores over grid POINTS
  # (avoids per-eval fork overhead when many cheap evals run).
  obj_grid <- function(free) calib_objective(free, df_sub, cfg, target, weights,
                                             reg_scale, n_sim, sim_seed, fix_alpha, fix_k,
                                             traj_cache = tc$traj_cache, keys = tc$keys,
                                             cores = 1L)
  # Nelder-Mead evals: sequential, so each eval uses ALL cores (at production
  # subset size the per-eval compute dominates the fork overhead).
  obj_nm <- function(free) calib_objective(free, df_sub, cfg, target, weights,
                                           reg_scale, n_sim, sim_seed, fix_alpha, fix_k,
                                           traj_cache = tc$traj_cache, keys = tc$keys,
                                           cores = cfg$cores)

  grid_losses <- unlist(parallel::mclapply(seq_len(nrow(g)), function(i)
    obj_grid(to_free(g$log_alpha[i], g$beta_geno[i], g$log_k[i])),
    mc.cores = cfg$cores))
  best <- which.min(grid_losses)
  init <- to_free(g$log_alpha[best], g$beta_geno[best], g$log_k[best])

  opt <- if (length(init) >= 2) {
    tryCatch(optim(init, obj_nm, method = "Nelder-Mead",
                   control = list(maxit = 250, reltol = 1e-4)),
             error = function(e) list(par = init, value = grid_losses[best],
                                      convergence = 99L))
  } else {  # 1-D: use optimize over beta
    o <- optimize(function(b) obj_nm(b), interval = c(-3, 3))
    list(par = o$minimum, value = o$objective, convergence = 0L)
  }

  # reconstruct full params
  fp <- opt$par
  if (is.null(fix_alpha) && is.null(fix_k)) {
    alpha <- exp(fp[1]); beta <- fp[2]; k <- exp(fp[3])
  } else if (!is.null(fix_alpha) && is.null(fix_k)) {
    alpha <- fix_alpha; beta <- fp[1]; k <- exp(fp[2])
  } else if (is.null(fix_alpha) && !is.null(fix_k)) {
    alpha <- exp(fp[1]); beta <- fp[2]; k <- fix_k
  } else { alpha <- fix_alpha; beta <- fp[1]; k <- fix_k }

  comp <- calib_objective(fp, df_sub, cfg, target, weights, reg_scale, n_sim,
                          sim_seed, fix_alpha, fix_k,
                          traj_cache = tc$traj_cache, keys = tc$keys, cores = 1L,
                          return_components = TRUE)
  list(alpha = alpha, beta_geno = beta, k = k,
       loss = opt$value, loss_estab = comp$loss_estab, loss_amp = comp$loss_amp,
       reg = comp$reg, converged = opt$convergence == 0 && is.finite(opt$value),
       grid_best_loss = grid_losses[best], n_sim = n_sim,
       weights = weights, reg_scale = reg_scale,
       fix_alpha = if (is.null(fix_alpha)) NA_real_ else fix_alpha,
       fix_k = if (is.null(fix_k)) NA_real_ else fix_k,
       # target-vs-fit (audit R2): observed target, fitted value, residual
       obs_estab_lor = comp$obs_estab_lor, fit_estab_lor = comp$fit_estab_lor,
       resid_estab_lor = comp$resid_estab_lor,
       obs_amp_contrast = comp$obs_amp_contrast, fit_amp_contrast = comp$fit_amp_contrast,
       resid_amp_contrast = comp$resid_amp_contrast)
}

# ------------------------------------------------------------------------------
# Multi-start calibration (audit R3): fit from several dispersed beta starts with
# a large Nelder-Mead iteration budget + one restart from the grid-best solution.
# Returns the lowest-objective CONVERGED solution (or lowest-objective overall,
# flagged non-converged) plus every attempt for the restart-diagnostics table.
# ------------------------------------------------------------------------------
calibrate_multistart_v4 <- function(df_sub, cfg, target, weights = primary_weights,
                                    reg_scale = 1, n_sim = cfg$n_sim_calib, sim_seed = 2024,
                                    beta_starts = c(-0.5, 0, 0.7, 1.5, 3.0), maxit = 2000) {
  tc <- build_traj_cache(df_sub, cfg)
  obj <- function(free) calib_objective(free, df_sub, cfg, target, weights, reg_scale,
                                        n_sim, sim_seed, NULL, NULL,
                                        tc$traj_cache, tc$keys, cfg$cores)
  spec <- calib_grid_spec()
  g <- expand.grid(log_alpha = log(spec$grid$alpha), beta_geno = spec$grid$beta_geno,
                   log_k = log(spec$grid$k))
  gl <- unlist(parallel::mclapply(seq_len(nrow(g)), function(i)
    obj(c(g$log_alpha[i], g$beta_geno[i], g$log_k[i])), mc.cores = cfg$cores))
  gb <- which.min(gl)
  la0 <- g$log_alpha[gb]; lk0 <- g$log_k[gb]
  # dispersed beta starts + a restart from the grid-best beta
  start_list <- c(as.list(beta_starts), list(g$beta_geno[gb]))
  start_lab  <- c(sprintf("beta0=%.2g", beta_starts), "restart_grid_best")
  attempts <- lapply(seq_along(start_list), function(j) {
    p0 <- c(la0, start_list[[j]], lk0)
    o <- tryCatch(optim(p0, obj, method = "Nelder-Mead",
                        control = list(maxit = maxit, reltol = 1e-6)),
                  error = function(e) list(par = p0, value = Inf, convergence = 99L))
    comp <- calib_objective(o$par, df_sub, cfg, target, weights, reg_scale, n_sim, sim_seed,
                            NULL, NULL, tc$traj_cache, tc$keys, 1L, return_components = TRUE)
    data.frame(start = start_lab[j], start_beta = start_list[[j]],
               alpha = exp(o$par[1]), beta_geno = o$par[2], exp_beta_geno = exp(o$par[2]),
               k = exp(o$par[3]), convergence = o$convergence, objective = o$value,
               obs_estab_lor = comp$obs_estab_lor, fit_estab_lor = comp$fit_estab_lor,
               resid_estab_lor = comp$resid_estab_lor, reg = comp$reg)
  })
  att <- bind_rows(attempts)
  conv <- att[att$convergence == 0 & is.finite(att$objective), ]
  best <- if (nrow(conv) > 0) conv[which.min(conv$objective), ] else att[which.min(att$objective), ]
  list(best = best, attempts = att, any_converged = nrow(conv) > 0)
}

CALIBRATION_V4_LOADED <- TRUE
