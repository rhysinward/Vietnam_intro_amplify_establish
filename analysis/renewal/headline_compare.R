#!/usr/bin/env Rscript
## headline_compare.R <dirA> [dirB]
## Print the calibration + contrast headline numbers for one results
## .../tables directory, or a BEFORE/AFTER comparison of two of them.
## Used across the 7-task brief to report how headline numbers move after
## each model change (GI fix, harmonisation, 2019+ sensitivity, etc.).

suppressPackageStartupMessages({ library(dplyr) })

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1)
  stop("usage: Rscript headline_compare.R <tables_dirA> [tables_dirB]")

read_headline <- function(d) {
  cp  <- read.csv(file.path(d, "calibrated_parameters.csv"),
                  stringsAsFactors = FALSE)
  getv <- function(p) { v <- cp$value[cp$parameter == p]; if (length(v)) v else NA_real_ }
  est <- read.csv(file.path(d, "establishment_by_region_genotype.csv"))
  amp <- read.csv(file.path(d, "amplification_by_region_genotype.csv"))
  tc  <- read.csv(file.path(d, "tree_contrast_summary.csv"))
  obs <- read.csv(file.path(d, "observation_model_params.csv"))
  contrast <- function(df, col, reg) {
    a <- df[[col]][df$genotype == "2II" & df$region == reg]
    b <- df[[col]][df$genotype == "2V"  & df$region == reg]
    if (length(a) && length(b)) a - b else NA_real_
  }
  tcm <- function(m) { v <- tc$median[tc$metric == m]; if (length(v)) v else NA_real_ }
  regs <- c("Northern_Vietnam", "Central_Vietnam", "Southern_Vietnam")
  data.frame(
    metric = c("alpha", "beta_geno", "beta_geno_ratio", "k", "total_loss",
               "loss_estab", "loss_amp", "rho", "phi",
               paste0("estab_contrast_", regs),
               paste0("latentC_contrast_", regs),
               "tree_estab_lor", "tree_amp_log10_contrast"),
    value = c(getv("alpha"), getv("beta_geno"), getv("beta_geno_ratio"),
              getv("k"), getv("total_loss"), getv("loss_estab"),
              getv("loss_amp"),
              obs$value[obs$parameter == "rho"], obs$value[obs$parameter == "phi"],
              as.numeric(sapply(regs, function(r) contrast(est, "mean_p", r))),
              as.numeric(sapply(regs, function(r) contrast(amp, "mean_log10_C", r))),
              tcm("estab_lor"), tcm("amp_log10_contrast")),
    stringsAsFactors = FALSE)
}

A <- read_headline(args[1])
if (length(args) >= 2) {
  B <- read_headline(args[2])
  out <- A %>% rename(before = value) %>%
    mutate(after = B$value, delta = after - before)
  cat(sprintf("BEFORE = %s\nAFTER  = %s\n\n", args[1], args[2]))
  print(format(out, digits = 4, nsmall = 3), row.names = FALSE)
} else {
  cat(sprintf("DIR = %s\n\n", args[1]))
  print(format(A, digits = 4, nsmall = 3), row.names = FALSE)
}
