## =============================================================================
## 08_sensitivity.R — Step 11: recompute the two headline statistics
##   (i)  route x lineage rank correlation (importation pressure vs introductions)
##   (ii) importation-adjusted DENV-2II establishment odds ratio
## across analysis choices. Writes tables/table_sensitivity_summary.csv.
## =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(sandwich); library(lmtest)
})
source("/Users/rhysinward/Documents/Chapter_1_Vietnam/analysis_ch1_importation_index/config/config.R")
eps <- PARAM$eps_log; z <- function(x) as.numeric(scale(x))

idx <- read_csv(file.path(DIR$derived, "importation_index_region_lineage_month.csv"), show_col_types=FALSE)
counts <- read_csv(file.path(DIR$derived, "introductions_route_lineage_month.csv"), show_col_types=FALSE)
aln <- read_csv(file.path(DIR$derived, "introductions_aligned.csv"), show_col_types=FALSE)
lf <- read_csv(file.path(DIR$derived, "lineage_frequency_region_month.csv"), show_col_types=FALSE)

## helper: cumulative route x lineage rho for a chosen index column + window ------
rho_for <- function(index_col, mmax = PARAM$index_month_max) {
  ii <- idx %>% filter(month <= mmax) %>%
    group_by(source_region, destination_region, lineage) %>%
    summarise(M = sum(.data[[index_col]], na.rm=TRUE), .groups="drop")
  cc <- counts %>% filter(intro_month <= mmax) %>%
    group_by(source_region, destination_region, genotype) %>%
    summarise(n = sum(n_intro), .groups="drop") %>% rename(lineage=genotype)
  d <- ii %>% left_join(cc, by=c("source_region","destination_region","lineage"))
  suppressWarnings(cor(d$M, d$n, method="spearman"))
}
## helper: importation-adjusted 2II establishment OR for a chosen index column ----
or_for <- function(index_col, mmax = PARAM$index_month_max) {
  if (!index_col %in% names(aln)) return(NA_real_)   # variant not carried on introductions
  e <- aln %>% filter(within_vn, !is.na(.data[[index_col]]), !is.na(renv_year),
                      intro_month <= mmax) %>%
    mutate(logM = z(log(.data[[index_col]] + eps)), renv_z = z(renv_year),
           geno2II = as.integer(genotype=="2II"), dest = factor(destination_region),
           cl = factor(posterior_sample))
  if (n_distinct(e$dest) < 2 || sum(e$geno2II)==0) return(NA_real_)
  m <- glm(sampled_established ~ geno2II + logM + renv_z + dest, data=e, family=binomial)
  exp(coef(m)["geno2II"])
}

grid <- tribble(
  ~sensitivity,                              ~index_col,                    ~mmax,
  "primary (total passengers, kernel V, full window)", "importation_index",         PARAM$index_month_max,
  "nonstop passenger volume",                "importation_index_nonstop",   PARAM$index_month_max,
  "immediate incidence V (no GI kernel)",    "importation_index_simpleV",   PARAM$index_month_max,
  "row-normalised connectivity",             "importation_index_normalised",PARAM$index_month_max,
  "pre-COVID window (2018-2019)",            "importation_index",           PARAM$precovid_month_max,
  "nonstop x pre-COVID",                     "importation_index_nonstop",   PARAM$precovid_month_max)

sens <- grid %>% rowwise() %>%
  mutate(route_lineage_rho = rho_for(index_col, mmax),
         estab_2II_OR_adjusted = or_for(index_col, mmax)) %>% ungroup()

## lineage-frequency estimator + min-genome sensitivity (route x lineage rho only,
## recomputing abundance-weighted index would need re-derivation; report frequency
## estimator stability via the correlation among freq variants instead)
fv <- lf %>% filter(n_total >= 1) %>%
  summarise(cor_obs_roll = suppressWarnings(cor(freq_obs, freq_roll3, use="complete.obs")),
            cor_roll_bb  = cor(freq_roll3, freq_bb, use="complete.obs"),
            cor_bb_quarterly = cor(freq_bb, freq_quarterly, use="complete.obs"),
            n_months_ge10 = sum(n_total>=10), n_months_ge5 = sum(n_total>=5),
            n_months_ge20 = sum(n_total>=20), n_months_ge30 = sum(n_total>=30))
write_csv(sens, file.path(DIR$tables, "table_sensitivity_summary.csv"))
write_csv(fv, file.path(DIR$tables, "table_frequency_estimator_stability.csv"))

cat("== Step 11 sensitivity ==\n")
print(sens %>% mutate(across(where(is.numeric), ~round(.x,2))) %>% as.data.frame(), row.names=FALSE)
cat("\nLineage-frequency estimator stability (correlations among variants):\n")
print(fv %>% mutate(across(starts_with("cor"), ~round(.x,2))) %>% as.data.frame(), row.names=FALSE)
