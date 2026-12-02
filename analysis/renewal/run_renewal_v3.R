#!/usr/bin/env Rscript
# Wrapper that re-runs multilayer_renewal_simple.R against the v3 R_env
# dataset while writing into a fresh output directory so the original
# (v2) results stay untouched for comparison.

ROOT      <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal"
ORIG_BASE <- "/Users/rhysinward/Documents/multilayer_analysis_vietnam"
NEW_BASE  <- file.path(ROOT, "model_input")

# Stage new inputs in a temporary base directory mirroring the original
dir.create(NEW_BASE, showWarnings = FALSE, recursive = TRUE)
file.copy(file.path(ROOT, "regional_weekly_renv.csv"),
          file.path(NEW_BASE, "regional_weekly_renv.csv"), overwrite = TRUE)
file.copy(file.path(ROOT, "posterior_introductions_2II.tsv"),
          file.path(NEW_BASE, "posterior_introductions_2II.tsv"), overwrite = TRUE)
file.copy(file.path(ROOT, "posterior_introductions_2V.tsv"),
          file.path(NEW_BASE, "posterior_introductions_2V.tsv"), overwrite = TRUE)

# Patched copy of the model that points at NEW_BASE and writes to v3 outputs
SCRIPT_SRC <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/code/multilayer_renewal_simple.R"
SCRIPT_DST <- file.path(ROOT, "multilayer_renewal_simple_v3.R")
src <- readLines(SCRIPT_SRC)
src <- gsub('base_dir <- "/Users/rhysinward/Documents/multilayer_analysis_vietnam"',
            sprintf('base_dir <- "%s"', NEW_BASE), src, fixed = TRUE)
src <- gsub('out_dir  <- file.path(base_dir, "results_renewal_simple")',
            sprintf('out_dir  <- "%s"',
                    file.path(ROOT, "results_renewal_simple_v3")),
            src, fixed = TRUE)
writeLines(src, SCRIPT_DST)

source(SCRIPT_DST)
