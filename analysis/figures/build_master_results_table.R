## =============================================================================
## build_master_results_table.R
## Machine-readable master table of EVERY numerical result in the manuscript.
## Renewal-model numbers come ONLY from results_renewal_v4_1_final/.
## Model-free (Fig 3B/3C), decomposition (Fig 4D/4E), GLM (Fig 2D) and
## phylogeographic (Fig 2A/B) numbers are sourced and flagged explicitly.
## Output: master_results_table.csv  (+ copy into Supplementary_Figures_Final/)
## =============================================================================
suppressPackageStartupMessages({ library(dplyr) })
TAB <- "../data_for_renweal/results_renewal_v4_1_final/tables"
ATN <- "audit_text_numbers"
rr  <- function(...) read.csv(file.path(...), stringsAsFactors = FALSE)
row_ <- function(estimand, analysis_type, genotype, region, tree_set,
                 point, lo95, hi95, source_table, main_text, fig_panel, supp)
  data.frame(estimand, analysis_type, genotype, region,
             posterior_tree_set = tree_set, point, lo95, hi95,
             source_table, main_text_location = main_text,
             figure_panel = fig_panel, supplementary_figure = supp,
             stringsAsFactors = FALSE)
M <- list()

## ---- 1. Establishment probability (Fig 4B) ---------------------------------
e <- rr(TAB, "establishment_latent_by_region_genotype.csv")
M[["estab"]] <- do.call(rbind, Map(function(g, r, p, lo, hi)
  row_("establishment probability", "renewal establishment (latent)",
       paste0("DENV-", g), gsub("_", " ", r), "1000",
       round(p,3), round(lo,3), round(hi,3),
       "establishment_latent_by_region_genotype.csv",
       "Results: Renewal-model dynamics", "Fig 4B", "-"),
  e$genotype, e$region, e$mean_p, e$q025, e$q975))

## ---- 2. Establishment log-odds ratio, per region + overall (Supp 04) --------
tc <- rr(TAB, "estimand_tree_contrast_summary.csv")
M[["estab_lor"]] <- do.call(rbind, Map(function(r, m, lo, hi)
  row_("establishment log-odds ratio", "renewal LOR across posterior trees",
       "DENV-2II vs DENV-2V",
       ifelse(r=="OVERALL_genotype","Overall (pooled)", gsub("_"," ",r)), "1000",
       round(m,2), round(lo,2), round(hi,2),
       "estimand_tree_contrast_summary.csv",
       ifelse(r=="OVERALL_genotype","Results: Renewal-model dynamics (2.28)","-"),
       "-", "Supp 04"),
  tc$region, tc$estab_lor_median, tc$estab_lor_q025, tc$estab_lor_q975))

## ---- 3. Amplification log10 contrast, per region + overall ------------------
M[["amp"]] <- do.call(rbind, Map(function(r, m, lo, hi)
  row_("amplification log10 contrast", "renewal amplification across trees",
       "DENV-2II vs DENV-2V",
       ifelse(r=="OVERALL_genotype","Overall (pooled)", gsub("_"," ",r)), "1000",
       round(m,3), round(lo,3), round(hi,3),
       "estimand_tree_contrast_summary.csv",
       ifelse(r=="OVERALL_genotype","Results: amplification (2.72-fold = 10^0.435)","-"),
       "Fig 4C", "Supp 04"),
  tc$region, tc$amp_log10_median, tc$amp_log10_q025, tc$amp_log10_q975))

## ---- 4. Cumulative infections per established lineage (Fig 4C) ---------------
ac <- rr(TAB, "amplification_conditional_by_region_genotype.csv")
M[["cuminf"]] <- do.call(rbind, Map(function(g, r, m, lo, hi)
  row_("cumulative infections per established lineage (log10)",
       "renewal conditional amplification", paste0("DENV-", g),
       gsub("_"," ",r), "1000", round(m,3), round(lo,3), round(hi,3),
       "amplification_conditional_by_region_genotype.csv",
       "Results: amplification", "Fig 4C", "-"),
  ac$genotype, ac$region, ac$mean_log10_C, ac$q025, ac$q975))

## ---- 5. Genotype term exp(beta_geno) ---------------------------------------
cp  <- rr(TAB, "calibrated_parameters.csv")
sub <- rr(TAB, "calibration_subset_results.csv")
M[["beta"]] <- row_("exp(beta_geno) multiplicative R_eff contrast",
  "renewal genotype term", "DENV-2II vs DENV-2V", "all", "primary + 10 subsets",
  round(as.numeric(cp$value[cp$parameter=="beta_geno_ratio"]),2),
  round(min(sub$exp_beta_geno),2), round(max(sub$exp_beta_geno),2),
  "calibrated_parameters.csv; calibration_subset_results.csv",
  "Results: Renewal-model dynamics (3.79; subset range 3.32-3.80, median 3.45)",
  "Fig 4A legend", "Supp 09")

## ---- 6. Fig 3B establishment excess over permutation null -------------------
b3 <- rr(ATN, "fig3B_establishment_excess_over_null.csv")
M[["fig3b"]] <- do.call(rbind, Map(function(g, r, m, lo, hi)
  row_("sampled-establishment excess over permutation null (pp)",
       "model-free permutation null", g, r, "1000",
       m, lo, hi, "audit_text_numbers/fig3B... (make_figure3.R)",
       "Results: Lineage persistence, establishment, expansion", "Fig 3B", "-"),
  b3$Genotype, b3$Region, b3$excess_pp, b3$ci95_lo_pp, b3$ci95_hi_pp))

## ---- 7. Fig 3C observed descendant-taxa contrast ---------------------------
c3 <- rr(ATN, "fig3C_descendant_taxa_contrast.csv")
M[["fig3c"]] <- do.call(rbind, Map(function(r, m, lo, hi)
  row_("observed descendant-taxa contrast (delta log10)",
       "phylogenetic descendant-taxa expansion", "DENV-2II vs DENV-2V",
       r, "1000", round(m,2), round(lo,2), round(hi,2),
       "audit_text_numbers/fig3C... (make_figure3.R)",
       "Results: Lineage persistence, establishment, expansion", "Fig 3C", "-"),
  c3$Region, c3$d_logmed, c3$lo, c3$hi))

## ---- 8. Fig 4D decomposition (env / residual / net) ------------------------
d4 <- rr(ATN, "fig4D_decomposition.csv")
M[["fig4d"]] <- do.call(rbind, lapply(seq_len(nrow(d4)), function(i) rbind(
  row_("establishment decomposition: environmental opportunity (pp)",
       "renewal decomposition", "DENV-2II - DENV-2V", d4$Region[i], "1000",
       d4$env_pp[i], NA, NA, "timing_counterfactual_summary.csv + establishment_latent",
       "Results: Renewal-model dynamics (rewritten)", "Fig 4D", "-"),
  row_("establishment decomposition: residual genotype/susceptibility (pp)",
       "renewal decomposition", "DENV-2II - DENV-2V", d4$Region[i], "1000",
       d4$residual_pp[i], NA, NA, "timing_counterfactual_summary.csv + establishment_latent",
       "Results: Renewal-model dynamics (rewritten)", "Fig 4D", "-"),
  row_("establishment decomposition: net difference (pp)",
       "renewal decomposition", "DENV-2II - DENV-2V", d4$Region[i], "1000",
       d4$net_pp[i], NA, NA, "establishment_latent_by_region_genotype.csv",
       "Results: Renewal-model dynamics (rewritten)", "Fig 4D", "-"))))

## ---- 9. Fig 4E validation (observed vs model-implied establishment Dp) ------
v4 <- rr(ATN, "fig4E_validation.csv")
M[["fig4e"]] <- do.call(rbind, lapply(seq_len(nrow(v4)), function(i) rbind(
  row_("observed establishment contrast Dp (2II-2V)", "phylogenetic sampled proxy",
       "DENV-2II - DENV-2V", v4$Region[i], "1000",
       v4$observed_dp[i], v4$observed_lo[i], v4$observed_hi[i],
       "make_figure4.R (posterior introductions)", "Discussion", "Fig 4E", "-"),
  row_("model-implied establishment contrast Dp (2II-2V)", "renewal model-implied",
       "DENV-2II - DENV-2V", v4$Region[i], "1000",
       v4$model_implied_dp[i], NA, NA,
       "establishment_latent_by_region_genotype.csv", "Discussion", "Fig 4E", "-"))))

## ---- 10. Timing counterfactual (Northern; season / full) -------------------
tw <- rr(TAB, "timing_counterfactual_summary.csv")
tn <- tw[tw$region=="Northern_Vietnam",]
M[["timing"]] <- rbind(
  row_("timing counterfactual effect, season-only (pp)", "renewal timing counterfactual",
       "DENV-2II", "Northern Vietnam", "1000",
       round(-tn$timing_pp_season*100,1), round(tn$tps_tree_lo*100,1),
       round(tn$tps_tree_hi*100,1), "timing_counterfactual_summary.csv",
       "Results: Renewal-model dynamics (moved to supplement)", "-", "Supp 07"),
  row_("timing counterfactual effect, full (pp)", "renewal timing counterfactual",
       "DENV-2II", "Northern Vietnam", "1000",
       round(-tn$timing_pp_full*100,1), round(tn$tpf_tree_lo*100,1),
       round(tn$tpf_tree_hi*100,1), "timing_counterfactual_summary.csv",
       "Results: Renewal-model dynamics (moved to supplement)", "-", "Supp 07"))

## ---- 11. GLM key predictors (Fig 2D) — inclusion prob + conditional coef ----
glm <- rbind(
  c("border_adjacency","DENV-2V",1.00,2.72,2.05,3.44),
  c("border_adjacency","DENV-2II",0.10,1.33,0.34,2.08),
  c("destination_sample_size","DENV-2II",1.00,1.78,1.30,2.26),
  c("destination_sample_size","DENV-2V",1.00,1.31,0.99,1.61),
  c("origin_sample_size","DENV-2II",0.35,-0.76,-1.07,-0.40),
  c("origin_sample_size","DENV-2V",0.00,NA,NA,NA),
  c("log_distance","DENV-2II",0.95,-0.56,-0.79,-0.35),
  c("destination_aridity","DENV-2V",1.00,1.00,0.74,1.31),
  c("destination_min_temp","DENV-2II",1.00,-0.74,-0.98,-0.50))
M[["glm"]] <- do.call(rbind, lapply(seq_len(nrow(glm)), function(i){
  g <- glm[i,]
  rbind(
    row_(paste0("GLM inclusion probability: ", g[1]), "phylogeographic GLM (BSSVS)",
         g[2], "region-to-region", "posterior", as.numeric(g[3]), NA, NA,
         "data_glm_logs/lineage_*_glm_dta_combined.location.glm.log",
         "Results: Cross-region spread", "Fig 2D (left)", "-"),
    row_(paste0("GLM conditional coefficient: ", g[1]), "phylogeographic GLM (BSSVS)",
         g[2], "region-to-region", "posterior", as.numeric(g[4]),
         as.numeric(g[5]), as.numeric(g[6]),
         "data_glm_logs/lineage_*_glm_dta_combined.location.glm.log",
         "Results: Cross-region spread", "Fig 2D (right)", "-"))}))

## ---- 12. Phylogeographic spread shares (Fig 2A/B inset) — reported as-is ----
ph <- rbind(
  c("Southern VN -> Central VN introductions","DENV-2",83,67,93),
  c("within-VN -> Northern VN introductions","DENV-2",76,56,88),
  c("Central VN -> Northern VN introductions","DENV-2",40,12,67),
  c("Southern VN -> Northern VN introductions","DENV-2",37,14,67),
  c("Central VN -> Southern VN introductions","DENV-2V",56,31,73),
  c("Thailand -> Southern VN introductions","DENV-2V",25,10,45),
  c("Cambodia -> Southern VN introductions","DENV-2II",27,0,43),
  c("Indonesia -> Southern VN introductions","DENV-2II",26,12,43),
  c("Singapore -> Southern VN introductions","DENV-2II",13,0,33))
M[["phylo"]] <- do.call(rbind, lapply(seq_len(nrow(ph)), function(i){
  p <- ph[i,]
  row_(paste0("source contribution share (%): ", p[1]),
       "phylogeographic Markov-jump (NOT from v4_1_final)", p[2],
       "see estimand", "1000 (BEAST posterior)", as.numeric(p[3]),
       as.numeric(p[4]), as.numeric(p[5]),
       "figure_2_data (Markov jumps)", "Results: Cross-region spread",
       "Fig 2A/B inset", "-")}))

master <- do.call(rbind, M)
write.csv(master, "master_results_table.csv", row.names = FALSE)
write.csv(master, "Supplementary_Figures_Final/master_results_table.csv",
          row.names = FALSE)
cat("master_results_table.csv rows:", nrow(master), "\n")
print(table(master$analysis_type))
