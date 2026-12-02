## =============================================================================
## compute_supp_sensitivities.R
## Tree-level recomputation of Supp 5 (sampled proxy) & Supp 6 (latent threshold),
## and an N_eff sensitivity sweep — all with the SAME per-tree estimand used in the
## primary analysis (logit(p_2II) - logit(p_2V) per tree; median + 95% quantile),
## at the CANONICAL calibrated parameters from results_renewal_v4_1_final.
## Writes source-data CSVs directly into Supplementary_Figures_Final/.
## =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr) })
V4 <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal/v4"
source(file.path(V4, "renewal_engine_v4.R"))
source(file.path(V4, "calibration_v4.R"))
OUT <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_plots/Supplementary_Figures_Final"
TABF <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal/results_renewal_v4_1_final/tables"
scratch <- "/private/tmp/neff_scratch"; dir.create(scratch, showWarnings = FALSE)

cfg <- make_engine_config(out_dir = scratch, year_min = NULL,
                          renv_file = "regional_weekly_renv_population_weighted.csv",
                          n_sim_per_intro = 200L, n_sim_calib = 100L, n_calib_trees = 50L)
inp <- load_engine_inputs(cfg); model_df <- inp$model_df; cfg <- attach_renv(cfg, inp)

## CANONICAL calibrated parameters (do NOT re-calibrate)
cp <- read.csv(file.path(TABF, "calibrated_parameters.csv"), stringsAsFactors = FALSE)
getp <- function(n) as.numeric(cp$value[cp$parameter == n])
params <- list(alpha = getp("alpha"), beta_geno = getp("beta_geno"), k = getp("k"))
cat(sprintf("params: alpha=%.4f beta=%.4f k=%.4f | intros=%d trees=%d | proxies: %s\n",
            params$alpha, params$beta_geno, params$k, nrow(model_df),
            n_distinct(model_df$posterior_sample), paste(names(cfg$proxy_defs), collapse=",")))

lor_clip <- function(p, eps = 0.01) { p <- pmin(pmax(p, eps), 1 - eps); log(p / (1 - p)) }
q025 <- function(x) as.numeric(quantile(x, 0.025, na.rm = TRUE))
q975 <- function(x) as.numeric(quantile(x, 0.975, na.rm = TRUE))

## per-tree contrast (regions pooled within tree) — the PRIMARY estimand
tree_contrast <- function(sim_df) {
  ot <- sim_df %>% group_by(posterior_sample, genotype) %>%
    summarise(p_estab = mean(p_estab),
              A = ifelse(sum(n_estab) > 0, sum(sum_log10_cond) / sum(n_estab), NA_real_),
              .groups = "drop") %>%
    pivot_wider(names_from = genotype, values_from = c(p_estab, A)) %>%
    filter(is.finite(A_2II), is.finite(A_2V)) %>%
    mutate(el = lor_clip(p_estab_2II) - lor_clip(p_estab_2V), al = A_2II - A_2V)
  tibble(estab_lor_median = median(ot$el), estab_lor_q025 = q025(ot$el),
         estab_lor_q975 = q975(ot$el), amp_log10_median = median(ot$al),
         amp_log10_q025 = q025(ot$al), amp_log10_q975 = q975(ot$al), n_trees = nrow(ot))
}

## ---- Supp 5: sampled-proxy establishment, TREE-LEVEL LOR --------------------
cat("\n[Supp 5] sampled-proxy tree-level LOR ...\n")
supp5 <- lapply(names(cfg$proxy_defs), function(nm) {
  pc <- paste0("proxy_", nm)
  per_tree <- model_df %>% group_by(posterior_sample, genotype) %>%
    summarise(p = mean(.data[[pc]]), .groups = "drop") %>%
    pivot_wider(names_from = genotype, values_from = p) %>%
    filter(is.finite(`2II`), is.finite(`2V`)) %>%
    mutate(lor = lor_clip(`2II`) - lor_clip(`2V`))
  tibble(definition = nm, min_taxa = cfg$proxy_defs[[nm]]$min_taxa,
         min_span_weeks = cfg$proxy_defs[[nm]]$min_span_weeks,
         p_estab_2II = mean(per_tree$`2II`), p_estab_2V = mean(per_tree$`2V`),
         lor_median = median(per_tree$lor), lor_q025 = q025(per_tree$lor),
         lor_q975 = q975(per_tree$lor), n_trees = nrow(per_tree),
         primary = (nm == cfg$proxy_primary))
}) %>% bind_rows()
write_csv(supp5, file.path(OUT, "05_sampled_establishment_definition_sensitivity_sourcedata.csv"))
cat("  primary (n2_d0) tree-level LOR =", round(supp5$lor_median[supp5$primary], 3),
    "[", round(supp5$lor_q025[supp5$primary],3), ",", round(supp5$lor_q975[supp5$primary],3),
    "]  (should reconcile with calibration target 2.155)\n")

## ---- Supp 6: latent establishment threshold, TREE-LEVEL LOR ----------------
cat("\n[Supp 6] latent threshold tree-level LOR (keep_replicates sim, 200 trees) ...\n")
set.seed(cfg$calib_seed + 7)
trees_all <- sort(unique(model_df$posterior_sample))
sens_trees <- sort(sample(trees_all, min(200L, length(trees_all))))
df_sens <- model_df %>% filter(posterior_sample %in% sens_trees)
t0 <- Sys.time()
sim_rep <- simulate_batch_v4(df_sens, params, cfg, n_sim = 200L, cores = cfg$cores,
                             keep_replicates = TRUE)
cat(sprintf("  sim done in %.1f min\n", as.numeric(difftime(Sys.time(), t0, units="mins"))))
cum_mat <- attr(sim_rep, "cum_mat"); persist_mat <- attr(sim_rep, "persist_mat")
grid <- expand.grid(min_weeks = c(3, 6, 9, 12), min_cumul = c(2, 5, 10, 20))
supp6 <- lapply(seq_len(nrow(grid)), function(s) {
  est <- (persist_mat >= grid$min_weeks[s]) & (cum_mat >= grid$min_cumul[s])
  d <- tibble(tree = sim_rep$posterior_sample, genotype = sim_rep$genotype,
              p = rowMeans(est)) %>%
    group_by(tree, genotype) %>% summarise(p = mean(p), .groups = "drop") %>%
    pivot_wider(names_from = genotype, values_from = p) %>%
    filter(is.finite(`2II`), is.finite(`2V`)) %>%
    mutate(lor = lor_clip(`2II`) - lor_clip(`2V`))
  tibble(min_weeks = grid$min_weeks[s], min_cumul = grid$min_cumul[s],
         lor_median = median(d$lor), lor_q025 = q025(d$lor), lor_q975 = q975(d$lor),
         primary = (grid$min_weeks[s] == cfg$estab_min_weeks &
                    grid$min_cumul[s] == cfg$estab_min_cumul))
}) %>% bind_rows()
write_csv(supp6, file.path(OUT, "06_epidemiological_establishment_threshold_sensitivity_sourcedata.csv"))
cat("  primary (6wk,5) tree-level LOR =", round(supp6$lor_median[supp6$primary], 3),
    "[", round(supp6$lor_q025[supp6$primary],3), ",", round(supp6$lor_q975[supp6$primary],3),
    "]  (should reconcile with main posterior-tree 2.28)\n")

## ---- Supp 11: N_eff sweep (2000 / 5000 / 10000), TREE-LEVEL -----------------
cat("\n[Supp 11] N_eff sweep on a fixed 400-tree subset ...\n")
set.seed(cfg$calib_seed + 11)
neff_trees <- sort(sample(trees_all, min(400L, length(trees_all))))
df_ne <- model_df %>% filter(posterior_sample %in% neff_trees)
neff <- bind_rows(lapply(c(2000L, 5000L, 10000L), function(ne) {
  cfg_ne <- cfg; cfg_ne$N_eff <- ne
  t1 <- Sys.time()
  sim_ne <- simulate_batch_v4(df_ne, params, cfg_ne, n_sim = 200L, cores = cfg$cores)
  cat(sprintf("  N_eff=%d done in %.1f min\n", ne,
              as.numeric(difftime(Sys.time(), t1, units="mins"))))
  tree_contrast(sim_ne) %>% mutate(N_eff = ne)
}))
neff <- neff %>% select(N_eff, everything())
write_csv(neff, file.path(OUT, "11_Renv_and_Neff_sensitivity_Neff_sourcedata.csv"))
cat("  N_eff sweep (establishment LOR | amplification log10):\n")
print(as.data.frame(neff %>% mutate(across(where(is.numeric), ~round(.x, 3)))))
cat("  (N_eff=5000 subset should reconcile with full-data 2.28 / 0.435)\n")

saveRDS(list(supp5 = supp5, supp6 = supp6, neff = neff),
        file.path(scratch, "supp_sensitivities.rds"))
cat("\nDONE.\n")
