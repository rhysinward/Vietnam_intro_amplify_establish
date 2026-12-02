## =============================================================================
## 06_models.R — Steps 7-9.
## 7: NegBin introduction-count model ladder (M0-M5) with sequencing-effort adj.
## 8: establishment model — does the DENV-2II advantage survive adjustment for
##    estimated importation opportunity? (sampled proxy; cluster-robust by tree)
## 9: amplification model — does importation pressure explain post-establishment
##    amplification? (expected: no; genotype does)
## =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(MASS)
  library(sandwich); library(lmtest); library(broom); library(purrr)
})
source("/Users/rhysinward/Documents/Chapter_1_Vietnam/analysis_ch1_importation_index/config/config.R")
eps <- PARAM$eps_log; set.seed(PARAM$seed)
z <- function(x) as.numeric(scale(x))

## =============================================================================
## Step 7 — introduction-count model (route x lineage x month cells)
## =============================================================================
counts <- read_csv(file.path(DIR$derived, "introductions_route_lineage_month.csv"), show_col_types=FALSE)
idx    <- read_csv(file.path(DIR$derived, "importation_index_region_lineage_month.csv"), show_col_types=FALSE)
cm <- counts %>%
  left_join(idx, by=c("source_region","destination_region","genotype"="lineage","intro_month"="month")) %>%
  mutate(route = paste0(PARAM$region_short[source_region],"->",PARAM$region_short[destination_region]),
         year = as.integer(substr(intro_month,1,4)), mon = as.integer(substr(intro_month,6,7)),
         yearc = year - mean(year), sinm = sin(2*pi*mon/12), cosm = cos(2*pi*mon/12),
         logP = z(log(total_passengers + 1)),
         logV = z(log(infectious_prevalence_proxy + eps)),
         logM = z(log(importation_index + eps)),
         log_samp_dest = log(genomic_sampling_destination + 1)) %>%
  filter(!is.na(logM))

## f(t) = seasonal harmonics + linear trend (generalises across held-out years)
nb <- function(f) tryCatch(MASS::glm.nb(f, data=cm), error=function(e) glm(f, family=poisson, data=cm))
models <- list(
  M0 = nb(n_intro ~ log_samp_dest + yearc + sinm + cosm),
  M1 = nb(n_intro ~ log_samp_dest + yearc + sinm + cosm + logP),
  M2 = nb(n_intro ~ log_samp_dest + yearc + sinm + cosm + logV),
  M3 = nb(n_intro ~ log_samp_dest + yearc + sinm + cosm + logP + logV),
  M4 = nb(n_intro ~ log_samp_dest + yearc + sinm + cosm + logM),
  M5 = nb(n_intro ~ log_samp_dest + yearc + sinm + cosm + logM + genotype))
mtab <- imap_dfr(models, function(m, nm) {
  co <- tryCatch(coef(summary(m)), error=function(e) NULL)
  keyv <- intersect(c("logP","logV","logM","genotype2V"), rownames(co))
  data.frame(model=nm, AIC=AIC(m), df=length(coef(m)),
             term=if(length(keyv)) keyv else NA,
             estimate=if(length(keyv)) co[keyv,1] else NA,
             se=if(length(keyv)) co[keyv,2] else NA,
             p=if(length(keyv)) co[keyv,4] else NA)
})
write_csv(mtab, file.path(DIR$tables, "table_introduction_model_results.csv"))
## leave-one-year-out predictive RMSE for the key ladder rungs
loo <- function(f) {
  e <- sapply(sort(unique(cm$year)), function(yr) {
    tr <- cm[cm$year!=yr,]; te <- cm[cm$year==yr,]
    m <- tryCatch(MASS::glm.nb(f, data=tr), error=function(e) glm(f, family=poisson, data=tr))
    sqrt(mean((te$n_intro - predict(m, te, type="response"))^2))
  }); mean(e)
}
loo_tab <- data.frame(
  model=c("M0","M3","M4"),
  loo_rmse=c(loo(n_intro ~ log_samp_dest + yearc + sinm + cosm),
             loo(n_intro ~ log_samp_dest + yearc + sinm + cosm + logP + logV),
             loo(n_intro ~ log_samp_dest + yearc + sinm + cosm + logM)))
write_csv(loo_tab, file.path(DIR$tables, "table_introduction_model_loo.csv"))
saveRDS(models, file.path(DIR$models, "introduction_count_models.rds"))

## =============================================================================
## Step 8 — establishment model (within-VN introductions; sampled proxy)
## =============================================================================
aln <- read_csv(file.path(DIR$derived, "introductions_aligned.csv"), show_col_types=FALSE)
est <- aln %>% filter(within_vn, !is.na(importation_index), !is.na(renv_year)) %>%
  mutate(logM = z(log(importation_index + eps)), renv_z = z(renv_year),
         geno2II = as.integer(genotype=="2II"),
         dest = factor(destination_region), cl = factor(posterior_sample))
crob <- function(m, cl) coeftest(m, vcov = vcovCL(m, cluster = cl))
## unadjusted (genotype only) vs importation-adjusted
m_est0 <- glm(sampled_established ~ geno2II + renv_z + dest, data=est, family=binomial)
m_est1 <- glm(sampled_established ~ geno2II + logM + renv_z + dest, data=est, family=binomial)
ct0 <- crob(m_est0, est$cl); ct1 <- crob(m_est1, est$cl)
est_tab <- bind_rows(
  data.frame(model="establishment ~ genotype (unadjusted)", term=rownames(ct0),
             estimate=ct0[,1], se=ct0[,2], p=ct0[,4]),
  data.frame(model="establishment ~ genotype + log importation index", term=rownames(ct1),
             estimate=ct1[,1], se=ct1[,2], p=ct1[,4])) %>%
  filter(term %in% c("geno2II","logM")) %>%
  mutate(odds_ratio = exp(estimate), or_lo = exp(estimate-1.96*se), or_hi = exp(estimate+1.96*se))
write_csv(est_tab, file.path(DIR$tables, "table_establishment_adjusted_results.csv"))
saveRDS(list(m0=m_est0, m1=m_est1), file.path(DIR$models, "establishment_models.rds"))

## =============================================================================
## Step 9 — amplification model (sampled-established introductions)
## =============================================================================
amp <- aln %>% filter(within_vn, sampled_established==1, !is.na(amp_cond_log10),
                      !is.na(importation_index), !is.na(renv_year)) %>%
  mutate(logM = z(log(importation_index + eps)), renv_z = z(renv_year),
         geno2II = as.integer(genotype=="2II"), dest = factor(destination_region),
         cl = factor(posterior_sample))
m_amp <- lm(amp_cond_log10 ~ logM + geno2II + renv_z + dest, data=amp)
cta <- crob(m_amp, amp$cl)
amp_tab <- data.frame(term=rownames(cta), estimate=cta[,1], se=cta[,2], p=cta[,4]) %>%
  filter(term %in% c("logM","geno2II"))
write_csv(amp_tab, file.path(DIR$tables, "table_amplification_adjusted_results.csv"))
saveRDS(m_amp, file.path(DIR$models, "amplification_model.rds"))

cat("== Steps 7-9 models ==\n")
cat("\n[7] Introduction-count ladder (AIC; lower=better):\n")
print(mtab %>% distinct(model, AIC, df) %>% arrange(AIC), row.names=FALSE)
cat("\nLOO-year RMSE:\n"); print(loo_tab, row.names=FALSE)
cat("\n[8] Establishment: DENV-2II (geno2II) log-odds, unadjusted vs importation-adjusted:\n")
print(est_tab %>% mutate(across(where(is.numeric), ~round(.x,3))) %>%
        dplyr::select(model, term, estimate, odds_ratio, or_lo, or_hi, p), row.names=FALSE)
cat("\n[9] Amplification ~ log importation index + genotype (cluster-robust):\n")
print(amp_tab %>% mutate(across(where(is.numeric), ~round(.x,3))), row.names=FALSE)
