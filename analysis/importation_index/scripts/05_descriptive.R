## =============================================================================
## 05_descriptive.R — Step 6: descriptive validation.
## Route totals, rank correlations (importation pressure vs inferred introductions),
## S->C / S->N shares, temporal correspondence, and the DENV-2V vs DENV-2II
## introduction / (sampled) establishment / amplification comparison per unit
## importation pressure. Establishment uses the SAMPLED proxy (>=2 descendant taxa),
## which discriminates (2II~0.99 vs 2V~0.38); the renewal latent binary saturates.
## =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr) })
source("/Users/rhysinward/Documents/Chapter_1_Vietnam/analysis_ch1_importation_index/config/config.R")
short <- PARAM$region_short; n_trees <- 1000

idx    <- read_csv(file.path(DIR$derived, "importation_index_region_lineage_month.csv"), show_col_types=FALSE)
counts <- read_csv(file.path(DIR$derived, "introductions_route_lineage_month.csv"), show_col_types=FALSE)
aln    <- read_csv(file.path(DIR$derived, "introductions_aligned.csv"), show_col_types=FALSE)

## ---- (a) route x lineage table (within-VN): passengers, pressure, intros -----
press <- idx %>% group_by(source_region, destination_region, lineage) %>%
  summarise(total_passengers = sum(total_passengers), cum_importation_index = sum(importation_index, na.rm=TRUE),
            .groups="drop")
intro_route <- counts %>% group_by(source_region, destination_region, genotype) %>%
  summarise(exp_intros_per_tree = sum(expected_intro_per_tree), .groups="drop") %>% rename(lineage=genotype)
estab_route <- aln %>% filter(within_vn) %>% group_by(source_region, destination_region, genotype) %>%
  summarise(exp_sampled_estab_per_tree = sum(sampled_established, na.rm=TRUE)/n_trees,
            n_lineages = n(), sampled_estab_rate = mean(sampled_established, na.rm=TRUE),
            mean_amp_log10 = mean(amp_cond_log10[sampled_established==1], na.rm=TRUE), .groups="drop") %>%
  rename(lineage=genotype)
route_tab <- press %>% left_join(intro_route, by=c("source_region","destination_region","lineage")) %>%
  left_join(estab_route, by=c("source_region","destination_region","lineage")) %>%
  mutate(route = paste0(short[source_region],"->",short[destination_region])) %>%
  arrange(lineage, desc(cum_importation_index))
write_csv(route_tab %>% select(route, source_region, destination_region, lineage,
            total_passengers, cum_importation_index, exp_intros_per_tree,
            exp_sampled_estab_per_tree, n_lineages, sampled_estab_rate, mean_amp_log10),
          file.path(DIR$tables, "table_importation_pressure_by_route_lineage.csv"))

## ---- (b) rank correlations: importation pressure vs introductions ------------
rc <- route_tab %>% filter(!is.na(exp_intros_per_tree))
sp_all <- suppressWarnings(cor.test(rc$cum_importation_index, rc$exp_intros_per_tree, method="spearman"))
sp_by <- rc %>% group_by(lineage) %>%
  summarise(rho = cor(cum_importation_index, exp_intros_per_tree, method="spearman"), .groups="drop")
monthly <- idx %>% select(source_region,destination_region,lineage,month,importation_index) %>%
  left_join(counts %>% rename(lineage=genotype, month=intro_month),
            by=c("source_region","destination_region","lineage","month")) %>%
  mutate(expected_intro_per_tree = coalesce(expected_intro_per_tree,0))
sp_month <- suppressWarnings(cor.test(monthly$importation_index, monthly$expected_intro_per_tree, method="spearman"))

## ---- (c) South->Central / South->North shares --------------------------------
key <- c("South->Central","South->North")
share <- route_tab %>% mutate(k = route %in% key, fs = source_region=="Southern_Vietnam") %>%
  summarise(press_SCSN = sum(cum_importation_index[k])/sum(cum_importation_index),
            intro_SCSN = sum(exp_intros_per_tree[k], na.rm=TRUE)/sum(exp_intros_per_tree, na.rm=TRUE),
            press_fromS = sum(cum_importation_index[fs])/sum(cum_importation_index),
            intro_fromS = sum(exp_intros_per_tree[fs], na.rm=TRUE)/sum(exp_intros_per_tree, na.rm=TRUE))

## ---- (d) DENV-2V vs DENV-2II -------------------------------------------------
## headline (sampled) establishment contrast over ALL introductions into VN
estab_all <- aln %>% group_by(genotype) %>%
  summarise(n_intros = n(), sampled_estab_rate = mean(sampled_established),
            mean_p_estab = mean(p_estab, na.rm=TRUE),
            mean_amp_log10 = mean(amp_cond_log10[sampled_established==1], na.rm=TRUE), .groups="drop")
## within-VN pressure-standardised metrics
cmp <- route_tab %>% group_by(lineage) %>%
  summarise(total_importation_pressure = sum(cum_importation_index),
            total_intros_per_tree = sum(exp_intros_per_tree, na.rm=TRUE),
            total_sampled_estab_per_tree = sum(exp_sampled_estab_per_tree, na.rm=TRUE), .groups="drop") %>%
  left_join(estab_all %>% rename(lineage=genotype), by="lineage") %>%
  mutate(intros_per_unit_pressure = total_intros_per_tree / total_importation_pressure,
         sampled_estab_per_unit_pressure = total_sampled_estab_per_tree / total_importation_pressure)
write_csv(cmp, file.path(DIR$tables, "table_lineage_comparison_per_pressure.csv"))

g <- function(df,l,col) df[[col]][df$lineage==l]
val <- c("# Step 6 — descriptive validation summary\n",
  "## Q1/Q4 — do mobility-informed importation pressures reproduce introductions?\n",
  sprintf("- Spearman rho (cumulative importation pressure vs expected introductions, 12 route x lineage cells): **rho=%.2f**, p=%.3g.", sp_all$estimate, sp_all$p.value),
  sprintf("- Within lineage: 2II rho=%.2f, 2V rho=%.2f (6 routes each).", sp_by$rho[sp_by$lineage=="2II"], sp_by$rho[sp_by$lineage=="2V"]),
  sprintf("- Monthly route-level correspondence: Spearman rho=%.2f, p=%.3g.", sp_month$estimate, sp_month$p.value),
  sprintf("- South->{Central,North} share: **%.0f%%** of importation pressure, **%.0f%%** of introductions; South-origin share: pressure %.0f%%, introductions %.0f%%.",
          100*share$press_SCSN, 100*share$intro_SCSN, 100*share$press_fromS, 100*share$intro_fromS),
  "\n## Q2/Q3/Q5 — DENV-2V vs DENV-2II (importation opportunity vs success)\n",
  "| metric | DENV-2II | DENV-2V |", "|---|---|---|",
  sprintf("| total within-VN importation pressure | %.0f | %.0f |", g(cmp,"2II","total_importation_pressure"), g(cmp,"2V","total_importation_pressure")),
  sprintf("| expected within-VN introductions / tree | %.2f | %.2f |", g(cmp,"2II","total_intros_per_tree"), g(cmp,"2V","total_intros_per_tree")),
  sprintf("| introductions per unit pressure | %.4f | %.4f |", g(cmp,"2II","intros_per_unit_pressure"), g(cmp,"2V","intros_per_unit_pressure")),
  sprintf("| **sampled establishment rate (all intros into VN)** | **%.2f** | **%.2f** |", g(cmp,"2II","sampled_estab_rate"), g(cmp,"2V","sampled_estab_rate")),
  sprintf("| mean amplification log10 (sampled-established) | %.2f | %.2f |", g(cmp,"2II","mean_amp_log10"), g(cmp,"2V","mean_amp_log10")),
  sprintf("\n**Interpretation:** DENV-2V had ~%.1fx the within-VN importation pressure of DENV-2II (%.0f vs %.0f) and far more introductions, yet DENV-2II's sampled establishment rate was much higher (%.2f vs %.2f) and its amplification greater (%.2f vs %.2f log10). Mobility-informed importation opportunity does not explain the DENV-2II establishment/amplification advantage.",
          g(cmp,"2V","total_importation_pressure")/g(cmp,"2II","total_importation_pressure"),
          g(cmp,"2V","total_importation_pressure"), g(cmp,"2II","total_importation_pressure"),
          g(cmp,"2II","sampled_estab_rate"), g(cmp,"2V","sampled_estab_rate"),
          g(cmp,"2II","mean_amp_log10"), g(cmp,"2V","mean_amp_log10")))
writeLines(val, file.path(DIR$report, "step6_descriptive_summary.md"))
cat(paste(val, collapse="\n"), "\n")
