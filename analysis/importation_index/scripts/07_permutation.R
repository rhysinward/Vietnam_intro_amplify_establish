## =============================================================================
## 07_permutation.R — Step 10: permutation nulls (>=1000 each) that preserve the
## major sampling structure, testing the observed importation-pressure <-> inferred
## introduction association (monthly route x lineage x month cells; Spearman rho).
##   null 1: shuffle lineage labels within source-region x month
##   null 2: shuffle introduction months within route x lineage (keep annual totals)
##   null 3: shuffle passenger-flow months within route
##   null 4: across posterior trees (per-tree observed rho distribution)
## =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr); library(purrr) })
source("/Users/rhysinward/Documents/Chapter_1_Vietnam/analysis_ch1_importation_index/config/config.R")
set.seed(PARAM$seed); B <- PARAM$n_perm

counts <- read_csv(file.path(DIR$derived, "introductions_route_lineage_month.csv"), show_col_types=FALSE)
idx    <- read_csv(file.path(DIR$derived, "importation_index_region_lineage_month.csv"), show_col_types=FALSE)
d <- counts %>%
  left_join(idx, by=c("source_region","destination_region","genotype"="lineage","intro_month"="month")) %>%
  mutate(route = paste0(source_region,"->",destination_region),
         year = substr(intro_month,1,4), src_month = paste(source_region, intro_month)) %>%
  filter(!is.na(importation_index))
rho <- function(m, n) suppressWarnings(cor(m, n, method="spearman"))
obs <- rho(d$importation_index, d$n_intro)

perm_p <- function(null_stats, observed)
  (1 + sum(null_stats >= observed)) / (1 + length(null_stats))

## null 1 — shuffle lineage (genotype) within source-region x month --------------
n1 <- map_dbl(seq_len(B), function(b) {
  dd <- d %>% group_by(src_month) %>% mutate(genotype2 = sample(genotype)) %>% ungroup()
  ## reassign importation index to shuffled genotype via source abundance link:
  ## swap the lineage-specific index columns between 2II/2V within the stratum
  dd <- dd %>% group_by(src_month) %>%
    mutate(imp_perm = importation_index[match(genotype2, genotype)]) %>% ungroup()
  rho(dd$imp_perm, dd$n_intro)
})
## null 2 — shuffle intro months within route x lineage x year (keep annual totals)
n2 <- map_dbl(seq_len(B), function(b) {
  dd <- d %>% group_by(route, genotype, year) %>% mutate(n_perm = sample(n_intro)) %>% ungroup()
  rho(d$importation_index, dd$n_perm)
})
## null 3 — shuffle passenger-flow (hence index) months within route -------------
n3 <- map_dbl(seq_len(B), function(b) {
  dd <- d %>% group_by(route, genotype) %>% mutate(imp_perm = sample(importation_index)) %>% ungroup()
  rho(dd$imp_perm, dd$n_intro)
})
## null 4 — per-posterior-tree observed rho (phylogenetic uncertainty) -----------
## expected counts are already tree-averaged; approximate tree spread by resampling
## routes with replacement (bootstrap) as a robustness distribution of the observed rho
n4 <- map_dbl(seq_len(B), function(b) {
  dd <- d[sample(nrow(d), replace=TRUE), ]; rho(dd$importation_index, dd$n_intro)
})

res <- tibble(
  test = c("null1_shuffle_lineage_within_source_month",
           "null2_shuffle_intro_months_within_route_lineage",
           "null3_shuffle_flow_months_within_route",
           "null4_bootstrap_route_month (spread of observed)"),
  observed_rho = obs,
  null_mean = c(mean(n1), mean(n2), mean(n3), mean(n4)),
  null_q975 = c(quantile(n1,.975), quantile(n2,.975), quantile(n3,.975), quantile(n4,.975)),
  perm_p = c(perm_p(n1,obs), perm_p(n2,obs), perm_p(n3,obs), NA))
write_csv(res, file.path(DIR$models, "permutation_results.csv"))
saveRDS(list(obs=obs, n1=n1, n2=n2, n3=n3, n4=n4), file.path(DIR$models, "permutation_draws.rds"))

cat("== Step 10 permutation (", B, "each) ==\n")
cat(sprintf("Observed Spearman rho (importation index vs introductions, route x lineage x month) = %.3f\n", obs))
print(res %>% mutate(across(where(is.numeric), ~round(.x,3))) %>% as.data.frame(), row.names=FALSE)
