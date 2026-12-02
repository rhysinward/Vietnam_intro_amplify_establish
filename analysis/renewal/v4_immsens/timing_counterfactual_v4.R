#!/usr/bin/env Rscript
# ==============================================================================
# DENV-2 Vietnam renewal — v4 TIMING COUNTERFACTUAL (audit Task 5)
#
# Two distinct counterfactuals for the 2II introductions:
#   A. SEASON-ONLY : keep each 2II introduction's YEAR, replace only its
#      week-of-year with a week drawn from 2V introductions, matched within
#      (posterior tree, region) where possible (else region-pooled).
#   B. FULL TIMING : replace the paired (year, week) with a 2V introduction's
#      (year, week), matched within (posterior tree, region) where possible.
#
# For each counterfactual the temporal reassignment is repeated N_REASSIGN>=200
# times.  COMMON RANDOM NUMBERS: within a reassignment replicate, the factual
# and both counterfactual simulations of the same base introduction use the SAME
# per-intro transmission seed (isolating the timing effect); seeds vary across
# reassignment replicates (so transmission stochasticity enters the interval).
# Uncertainty therefore combines (1) posterior-tree variation, (2) temporal
# reassignment, (3) stochastic transmission.
#
# Establishment = latent definition (persistence>=6 wk & cumulative>=5).
#
# Usage: Rscript timing_counterfactual_v4.R [period]      (default final)
# Env:   V4_CF_REASSIGN (default 200)  V4_CF_NSIM (default 100)
#        V4_CF_TREES (default 200)     V4_TAG (dir suffix, must match run)
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(ggplot2); library(patchwork)
})
V4 <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal/v4"
source(file.path(V4, "renewal_engine_v4.R"))

args   <- commandArgs(trailingOnly = TRUE)
period <- if (length(args) >= 1) args[1] else "final"
year_min <- c(final = NA, y2017 = 2017, y2019 = 2019)[[period]]
if (is.na(year_min)) year_min <- NULL
RROOT   <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal"
tag     <- Sys.getenv("V4_TAG", "")
out_dir <- file.path(RROOT, paste0("results_renewal_simple_v4_", period, tag))
stopifnot(dir.exists(out_dir))

geti <- function(v, d) { x <- Sys.getenv(v); if (nzchar(x)) as.integer(x) else d }
N_REASSIGN <- geti("V4_CF_REASSIGN", 200L)
CF_NSIM    <- geti("V4_CF_NSIM", 100L)
CF_TREES   <- geti("V4_CF_TREES", 200L)

## ---- inputs + calibrated params ---------------------------------------------
cfg <- make_engine_config(out_dir = out_dir, year_min = year_min, n_sim_per_intro = CF_NSIM)
inp <- load_engine_inputs(cfg); cfg <- attach_renv(cfg, inp)
model_df <- inp$model_df
cp <- read_csv(file.path(out_dir, "tables", "calibrated_parameters.csv"),
               show_col_types = FALSE, col_types = cols(.default = "c"))
getp <- function(p) as.numeric(cp$value[cp$parameter == p])
params <- list(alpha = getp("alpha"), beta_geno = getp("beta_geno"), k = getp("k"))
cat(sprintf("Timing CF [%s]: alpha=%.3f beta=%.3f k=%.3f | reassign=%d nsim=%d trees=%d cores=%d\n",
            period, params$alpha, params$beta_geno, params$k,
            N_REASSIGN, CF_NSIM, CF_TREES, cfg$cores))

## ---- tree subsample (posterior-tree variation source) -----------------------
set.seed(2024)
trees_all <- sort(unique(model_df$posterior_sample))
cf_trees  <- sort(sample(trees_all, min(CF_TREES, length(trees_all))))
mdf <- model_df %>% filter(posterior_sample %in% cf_trees)
d2II <- mdf %>% filter(genotype == "2II") %>%
  mutate(base_idx = row_number())
d2V  <- mdf %>% filter(genotype == "2V")
cat(sprintf("  subset: %d trees | 2II intros=%d | 2V intros=%d\n",
            length(cf_trees), nrow(d2II), nrow(d2V)))

## ---- 2V donor pools (tree+region, with region-pooled fallback) --------------
pool_tr  <- d2V %>% group_by(posterior_sample, region) %>%
  summarise(yr = list(intro_year), wk = list(intro_week), .groups = "drop")
pool_tr_key <- setNames(seq_len(nrow(pool_tr)),
                        paste(pool_tr$posterior_sample, pool_tr$region, sep = "_"))
pool_reg <- d2V %>% group_by(region) %>%
  summarise(yr = list(intro_year), wk = list(intro_week), .groups = "drop")
pool_reg_key <- setNames(seq_len(nrow(pool_reg)), pool_reg$region)

# For each 2II intro precompute its donor pool (tree+region if non-empty else region)
donor_for <- lapply(seq_len(nrow(d2II)), function(i) {
  k_tr <- paste(d2II$posterior_sample[i], d2II$region[i], sep = "_")
  if (!is.na(pool_tr_key[k_tr])) {
    j <- pool_tr_key[[k_tr]]; list(yr = pool_tr$yr[[j]], wk = pool_tr$wk[[j]])
  } else {
    j <- pool_reg_key[[d2II$region[i]]]; list(yr = pool_reg$yr[[j]], wk = pool_reg$wk[[j]])
  }
})
donor_n <- vapply(donor_for, function(x) length(x$wk), integer(1))

## ---- 2V baseline establishment (per tree x region), simulated once ----------
sim2V <- simulate_batch_v4(d2V, params, cfg, n_sim = CF_NSIM,
                           seeds = 777000L + seq_len(nrow(d2V)), cores = cfg$cores)
base2V <- sim2V %>% group_by(posterior_sample, region) %>%
  summarise(p_estab = mean(p_estab), .groups = "drop") %>%
  group_by(region) %>%
  summarise(p_2V = mean(p_estab),
            p_2V_lo = quantile(p_estab, 0.025), p_2V_hi = quantile(p_estab, 0.975),
            .groups = "drop")

## ---- reassignment loop (factual + season-CF + full-CF, CRN within replicate) -
run_scenarios_for_replicate <- function(r) {
  set.seed(90000L + r)  # reproducible timing draws for this replicate
  pick <- vapply(seq_len(nrow(d2II)), function(i) sample.int(donor_n[i], 1L), integer(1))
  cf_year <- vapply(seq_len(nrow(d2II)), function(i) donor_for[[i]]$yr[pick[i]], numeric(1))
  cf_week <- vapply(seq_len(nrow(d2II)), function(i) donor_for[[i]]$wk[pick[i]], numeric(1))

  base <- d2II
  fact <- base %>% mutate(scenario = "factual")
  seas <- base %>% mutate(intro_week = as.integer(cf_week), scenario = "season_cf")  # keep year
  full <- base %>% mutate(intro_year = as.integer(cf_year),
                          intro_week = as.integer(cf_week), scenario = "full_cf")
  allsc <- bind_rows(fact, seas, full)
  # CRN: same seed for the 3 scenarios of a base intro; varies with replicate r
  seeds <- (as.integer(base$base_idx) %% 1000000L) + r * 1000000L + 13L
  seeds <- rep(seeds, times = 3)   # fact, seas, full share per-base seed
  sim <- simulate_batch_v4(allsc, params, cfg, n_sim = CF_NSIM,
                           seeds = seeds, cores = cfg$cores)
  sim$scenario <- allsc$scenario
  sim %>% group_by(scenario, posterior_sample, region) %>%
    summarise(p_estab = mean(p_estab), .groups = "drop") %>%
    mutate(reassign = r)
}

cat(sprintf("  running %d reassignment replicates ...\n", N_REASSIGN))
t0 <- Sys.time()
rep_list <- vector("list", N_REASSIGN)
for (r in seq_len(N_REASSIGN)) {
  rep_list[[r]] <- run_scenarios_for_replicate(r)
  if (r %% 25 == 0)
    cat(sprintf("    %d/%d (%.1f min)\n", r, N_REASSIGN,
                as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
reps <- bind_rows(rep_list)   # per (scenario, tree, region, reassign)

## ---- replicates table (per reassignment x tree x region) --------------------
reps_wide <- reps %>%
  pivot_wider(names_from = scenario, values_from = p_estab) %>%
  mutate(timing_pp_season = factual - season_cf,   # timing contribution (pp)
         timing_pp_full   = factual - full_cf)
write_csv(reps_wide, file.path(out_dir, "tables", "timing_counterfactual_replicates.csv"))

## ---- summary per region (mean + THREE interval types; audit R2) -------------
## Bug fix: the timing-pp quantiles are computed BEFORE the column is overwritten
## by its mean (previously the quantiles were taken of the scalar mean -> lo=hi).
## Interval types: JOINT (full tree x reassignment x transmission spread),
## TREE-averaged (average reassignments within tree, then quantile over trees),
## and REASSIGNMENT-averaged (average trees within reassignment).
ql <- function(x) quantile(x, 0.025, na.rm = TRUE); qh <- function(x) quantile(x, 0.975, na.rm = TRUE)
joint <- reps_wide %>% group_by(region) %>%
  summarise(
    fac_lo = ql(factual),   fac_hi = qh(factual),
    sea_lo = ql(season_cf), sea_hi = qh(season_cf),
    ful_lo = ql(full_cf),   ful_hi = qh(full_cf),
    tps_joint_lo = ql(timing_pp_season), tps_joint_hi = qh(timing_pp_season),
    tpf_joint_lo = ql(timing_pp_full),   tpf_joint_hi = qh(timing_pp_full),
    p_2II_factual = mean(factual), p_2II_season_cf = mean(season_cf),
    p_2II_full_cf = mean(full_cf),
    timing_pp_season = mean(timing_pp_season), timing_pp_full = mean(timing_pp_full),
    .groups = "drop")
tree_avg <- reps_wide %>% group_by(region, posterior_sample) %>%
  summarise(tps = mean(timing_pp_season), tpf = mean(timing_pp_full), .groups = "drop") %>%
  group_by(region) %>%
  summarise(tps_tree_lo = ql(tps), tps_tree_hi = qh(tps),
            tpf_tree_lo = ql(tpf), tpf_tree_hi = qh(tpf), .groups = "drop")
reassign_avg <- reps_wide %>% group_by(region, reassign) %>%
  summarise(tps = mean(timing_pp_season), tpf = mean(timing_pp_full), .groups = "drop") %>%
  group_by(region) %>%
  summarise(tps_reassign_lo = ql(tps), tps_reassign_hi = qh(tps),
            tpf_reassign_lo = ql(tpf), tpf_reassign_hi = qh(tpf), .groups = "drop")
summ <- joint %>% left_join(tree_avg, by = "region") %>%
  left_join(reassign_avg, by = "region") %>% left_join(base2V, by = "region")
write_csv(summ, file.path(out_dir, "tables", "timing_counterfactual_summary.csv"))
cat("\nTiming counterfactual summary (pp = factual - CF; JOINT 95% interval):\n")
print(summ %>% mutate(across(where(is.numeric), ~round(.x, 3))) %>%
        select(region, p_2V, p_2II_factual, p_2II_season_cf, p_2II_full_cf,
               timing_pp_season, tps_joint_lo, tps_joint_hi,
               timing_pp_full, tpf_joint_lo, tpf_joint_hi))

## ---- diagnostics PDF ---------------------------------------------------------
region_lab <- c(Northern_Vietnam = "North", Central_Vietnam = "Central",
                Southern_Vietnam = "South")
long_sc <- reps_wide %>%
  select(region, factual, season_cf, full_cf) %>%
  pivot_longer(-region, names_to = "scenario", values_to = "p_estab") %>%
  mutate(region = factor(region_lab[region], levels = region_lab),
         scenario = factor(scenario, levels = c("full_cf","season_cf","factual"),
                           labels = c("full-timing CF","season-only CF","factual 2II")))
p1 <- ggplot(long_sc, aes(p_estab, scenario, fill = scenario)) +
  ggplot2::geom_violin(alpha = 0.6, colour = NA) +
  geom_vline(data = base2V %>% mutate(region = factor(region_lab[region], levels = region_lab)),
             aes(xintercept = p_2V), linetype = 2, colour = "red") +
  facet_wrap(~ region) +
  labs(x = "P(establishment)", y = NULL,
       title = "2II establishment: factual vs timing counterfactuals",
       subtitle = "red dashed = 2V baseline; distributions over tree x reassignment x transmission") +
  theme_minimal(base_size = 11) + theme(legend.position = "none")

pp_long <- reps_wide %>% select(region, timing_pp_season, timing_pp_full) %>%
  pivot_longer(-region, names_to = "which", values_to = "pp") %>%
  mutate(region = factor(region_lab[region], levels = region_lab),
         which = factor(which, labels = c("full-timing","season-only")))
p2 <- ggplot(pp_long, aes(pp, fill = which)) +
  geom_histogram(bins = 40, alpha = 0.6, position = "identity") +
  geom_vline(xintercept = 0, linetype = 2) +
  facet_wrap(~ region) +
  labs(x = "timing contribution (pp) = factual - counterfactual", y = "count",
       title = "Timing contribution to 2II establishment", fill = NULL) +
  theme_minimal(base_size = 11)

ggsave(file.path(out_dir, "tables", "..", "figures", "timing_counterfactual_diagnostics.pdf"),
       p1 / p2, width = 9, height = 9)
cat("\nDONE timing CF. replicates + summary + diagnostics written.\n")
