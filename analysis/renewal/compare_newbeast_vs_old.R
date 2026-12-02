#!/usr/bin/env Rscript
## Same pipeline, same settings, same R_env — only the posterior introductions differ.
##   OLD: results_renewal_simple_v4_final          (12 Jul 2026, 1,000 trees, May BEAST run)
##   NEW: results_renewal_simple_v4_final_newbeast ( 2 Dec 2026, 2,700 trees, corrected-prior run)
## This isolates the effect of the new GLM-DTA run on the renewal results, which a
## comparison against results_daily_* could not do (different pipeline provenance).
suppressPackageStartupMessages({ library(dplyr); library(readr) })
R <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal"
OLD <- file.path(R, "results_renewal_simple_v4_final", "tables")
NEW <- file.path(R, "results_renewal_simple_v4_final_newbeast", "tables")
rd <- function(d, f) { p <- file.path(d, f); if (file.exists(p)) read_csv(p, show_col_types = FALSE) else NULL }

cat("=== tree counts ===\n")
for (nm in c(OLD = OLD, NEW = NEW)) {
  t <- rd(nm, "estimand_tree_contrast_summary.csv")
  if (!is.null(t)) cat(sprintf("  %-4s n_trees = %s\n",
      if (identical(nm, OLD)) "OLD" else "NEW", paste(unique(t$n_trees), collapse = ", ")))
}

cat("\n=== introductions by region x genotype ===\n")
a <- rd(OLD, "intro_counts_by_region_genotype.csv"); b <- rd(NEW, "intro_counts_by_region_genotype.csv")
if (!is.null(a) && !is.null(b))
  print(as.data.frame(full_join(a, b, by = c("genotype", "region"), suffix = c("_old", "_new")) %>%
    mutate(ratio = round(n_intro_new / n_intro_old, 2))), row.names = FALSE)

cat("\n=== latent establishment probability (mean_p) ===\n")
a <- rd(OLD, "establishment_latent_by_region_genotype.csv"); b <- rd(NEW, "establishment_latent_by_region_genotype.csv")
if (!is.null(a) && !is.null(b))
  print(as.data.frame(full_join(select(a, genotype, region, mean_p, q025, q975),
                                select(b, genotype, region, mean_p, q025, q975),
                                by = c("genotype", "region"), suffix = c("_old", "_new")) %>%
    mutate(across(where(is.numeric), ~round(.x, 4)), delta = round(mean_p_new - mean_p_old, 4))),
    row.names = FALSE)

cat("\n=== genotype contrast: establishment LOR and amplification ===\n")
a <- rd(OLD, "estimand_tree_contrast_summary.csv"); b <- rd(NEW, "estimand_tree_contrast_summary.csv")
if (!is.null(a) && !is.null(b))
  print(as.data.frame(full_join(
      select(a, region, estab_lor_median, estab_lor_q025, estab_lor_q975, amp_log10_median),
      select(b, region, estab_lor_median, estab_lor_q025, estab_lor_q975, amp_log10_median),
      by = "region", suffix = c("_old", "_new")) %>%
    mutate(across(where(is.numeric), ~round(.x, 3)),
           lor_delta = round(estab_lor_median_new - estab_lor_median_old, 3),
           amp_fold_old = round(10^amp_log10_median_old, 2),
           amp_fold_new = round(10^amp_log10_median_new, 2))), row.names = FALSE)

cat("\nHEADLINE CHECKS\n")
if (!is.null(a) && !is.null(b)) {
  o <- filter(a, region == "OVERALL_genotype"); n <- filter(b, region == "OVERALL_genotype")
  if (nrow(o) && nrow(n)) {
    cat(sprintf("  establishment LOR (2II vs 2V): %.2f [%.2f, %.2f]  ->  %.2f [%.2f, %.2f]\n",
        o$estab_lor_median, o$estab_lor_q025, o$estab_lor_q975,
        n$estab_lor_median, n$estab_lor_q025, n$estab_lor_q975))
    cat(sprintf("  amplification fold:            %.2f  ->  %.2f\n",
        10^o$amp_log10_median, 10^n$amp_log10_median))
    cat(sprintf("  DIRECTION PRESERVED (2II > 2V): %s\n",
        if (sign(o$estab_lor_median) == sign(n$estab_lor_median)) "YES" else "NO - the headline changes"))
  }
}
