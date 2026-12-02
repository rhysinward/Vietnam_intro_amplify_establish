#!/usr/bin/env Rscript
## =============================================================================
## run_all.R — master script for the mobility-informed importation-index analysis.
## Runs the full pipeline in order. Each step reads canonical Chapter 1 inputs and
## writes ONLY inside analysis_ch1_importation_index/. Existing phylogenetic,
## renewal, figure and manuscript outputs are never modified.
##   Rscript run_all.R
## =============================================================================
A <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/analysis_ch1_importation_index"
steps <- c(
  "scripts/00_input_audit.R",        # validate inputs; STOP if essential missing
  "scripts/01_mobility.R",           # Step 1: airport->region + regional flows
  "scripts/02_source_abundance.R",   # Steps 2-3: lineage frequency + infectious prevalence
  "scripts/03_importation_index.R",  # Step 4: importation index M_ijgt (+ variants)
  "scripts/04_align_introductions.R",# Step 5: align inferred introductions + outcomes
  "scripts/05_descriptive.R",        # Step 6: descriptive validation
  "scripts/06_models.R",             # Steps 7-9: count / establishment / amplification models
  "scripts/07_permutation.R",        # Step 10: permutation nulls
  "scripts/08_sensitivity.R",        # Step 11: sensitivity analyses
  "scripts/09_figures.R",            # main + supplementary figures
  "scripts/10_international_optional.R") # optional: international connectivity (supplement)
for (s in steps) {
  cat("\n", strrep("=", 70), "\n>>> ", s, "\n", strrep("=", 70), "\n", sep = "")
  t0 <- Sys.time()
  source(file.path(A, s), echo = FALSE)
  cat(sprintf("<<< done (%.1fs)\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
cat("\nPIPELINE COMPLETE. See report/ch1_importation_index_report.md\n")
