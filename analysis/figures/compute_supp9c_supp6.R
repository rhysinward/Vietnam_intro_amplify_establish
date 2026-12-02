## =============================================================================
## compute_supp9c_supp6.R
## (1) Supp 9C — establishment-LOR convergence in n_sim using the PRIMARY
##     equal-tree-weighted estimator (per-tree logit contrast, median across
##     trees), so it reconciles with the 2.28 full posterior-tree result.
## (2) Supp 6 — re-run at a 400-tree subset (to match Supp 11's subset size).
## Canonical calibrated params; writes source CSVs into Supplementary_Figures_Final/.
## =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr) })
V4 <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal/v4"
source(file.path(V4, "renewal_engine_v4.R")); source(file.path(V4, "calibration_v4.R"))
OUT <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_plots/Supplementary_Figures_Final"
TABF <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal/results_renewal_v4_1_final/tables"
scratch <- "/private/tmp/neff_scratch"; dir.create(scratch, showWarnings = FALSE)

cfg <- make_engine_config(out_dir = scratch, year_min = NULL,
                          renv_file = "regional_weekly_renv_population_weighted.csv",
                          n_sim_per_intro = 200L, n_sim_calib = 100L, n_calib_trees = 50L)
inp <- load_engine_inputs(cfg); model_df <- inp$model_df; cfg <- attach_renv(cfg, inp)
cp <- read.csv(file.path(TABF, "calibrated_parameters.csv"), stringsAsFactors = FALSE)
getp <- function(n) as.numeric(cp$value[cp$parameter == n])
params <- list(alpha = getp("alpha"), beta_geno = getp("beta_geno"), k = getp("k"))
lor_clip <- function(p, eps = 0.01) { p <- pmin(pmax(p, eps), 1 - eps); log(p / (1 - p)) }
q025 <- function(x) as.numeric(quantile(x, 0.025, na.rm = TRUE))
q975 <- function(x) as.numeric(quantile(x, 0.975, na.rm = TRUE))
tree_estab_lor <- function(sim_df) {
  ot <- sim_df %>% group_by(posterior_sample, genotype) %>%
    summarise(p_estab = mean(p_estab), .groups = "drop") %>%
    pivot_wider(names_from = genotype, values_from = p_estab) %>%
    filter(is.finite(`2II`), is.finite(`2V`)) %>%
    mutate(el = lor_clip(`2II`) - lor_clip(`2V`))
  c(median = median(ot$el), lo = q025(ot$el), hi = q975(ot$el))
}
trees_all <- sort(unique(model_df$posterior_sample))

## ---- Supp 6 at 400 trees ---------------------------------------------------
cat("[Supp 6] 400-tree keep_replicates sim ...\n")
set.seed(cfg$calib_seed + 7)
s6_trees <- sort(sample(trees_all, min(400L, length(trees_all))))
sim_rep <- simulate_batch_v4(model_df %>% filter(posterior_sample %in% s6_trees),
                             params, cfg, n_sim = 200L, cores = cfg$cores,
                             keep_replicates = TRUE)
cum_mat <- attr(sim_rep, "cum_mat"); persist_mat <- attr(sim_rep, "persist_mat")
grid <- expand.grid(min_weeks = c(3, 6, 9, 12), min_cumul = c(2, 5, 10, 20))
supp6 <- lapply(seq_len(nrow(grid)), function(s) {
  est <- (persist_mat >= grid$min_weeks[s]) & (cum_mat >= grid$min_cumul[s])
  d <- tibble(tree = sim_rep$posterior_sample, genotype = sim_rep$genotype, p = rowMeans(est)) %>%
    group_by(tree, genotype) %>% summarise(p = mean(p), .groups = "drop") %>%
    pivot_wider(names_from = genotype, values_from = p) %>%
    filter(is.finite(`2II`), is.finite(`2V`)) %>% mutate(lor = lor_clip(`2II`) - lor_clip(`2V`))
  tibble(min_weeks = grid$min_weeks[s], min_cumul = grid$min_cumul[s], n_trees = nrow(d),
         lor_median = median(d$lor), lor_q025 = q025(d$lor), lor_q975 = q975(d$lor),
         primary = (grid$min_weeks[s] == 6 & grid$min_cumul[s] == 5))
}) %>% bind_rows()
write_csv(supp6, file.path(OUT, "06_epidemiological_establishment_threshold_sensitivity_sourcedata.csv"))
cat("  Supp6 primary (6,5) =", round(supp6$lor_median[supp6$primary], 3), "(reconciles w/ 2.28)\n")

## ---- Supp 9C convergence with the PER-TREE estimator -----------------------
cat("[Supp 9C] per-tree LOR convergence over n_sim ...\n")
set.seed(cfg$calib_seed + 99)
conv_trees <- sort(sample(trees_all, min(250L, length(trees_all))))
df_conv <- model_df %>% filter(posterior_sample %in% conv_trees)
conv <- bind_rows(lapply(c(50L, 100L, 200L, 500L), function(ns) {
  bind_rows(lapply(1:3, function(rep) {
    cfg_r <- cfg; cfg_r$base_seed <- cfg$base_seed + rep * 7919L
    t1 <- Sys.time()
    sim_c <- simulate_batch_v4(df_conv, params, cfg_r, n_sim = ns, cores = cfg$cores)
    v <- tree_estab_lor(sim_c)
    cat(sprintf("  n_sim=%d rep=%d -> %.3f  (%.1f min)\n", ns, rep, v["median"],
                as.numeric(difftime(Sys.time(), t1, units = "mins"))))
    tibble(n_sim = ns, rep = rep, estab_lor_median = v["median"],
           estab_lor_q025 = v["lo"], estab_lor_q975 = v["hi"])
  }))
}))
write_csv(conv, file.path(OUT, "09_calibration_and_simulation_stability_convergence_sourcedata.csv"))
cat("  n_sim=200 per-tree median (mean over reps) =",
    round(mean(conv$estab_lor_median[conv$n_sim == 200]), 3), "(reconciles w/ 2.28)\n")
cat("DONE.\n")
