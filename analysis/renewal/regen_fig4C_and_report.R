## Regenerate Figure 4 Panel C against the geometric-mean amplification
## outputs, and print the BEFORE/AFTER table.
##
## To be sourced after run_renewal_v3_geomean.R finishes writing into
## results_renewal_simple_v3_geomean/.

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(ggpubr)
  library(scales); library(patchwork); library(readr)
})

ROOT <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal"
V3      <- file.path(ROOT, "results_renewal_simple_v3", "tables")
V3GM    <- file.path(ROOT, "results_renewal_simple_v3_geomean", "tables")
PLOTROOT <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_plots"
setwd(PLOTROOT)
source("_theme_nc.R")

geno_pal <- GENO_PAL
region_order <- c("Northern Vietnam", "Central Vietnam", "Southern Vietnam")
region_map_lookup <- c(Southern_Vietnam = "Southern Vietnam",
                       Central_Vietnam  = "Central Vietnam",
                       Northern_Vietnam = "Northern Vietnam")

## ---- BEFORE / AFTER table ------------------------------------------------
cat("\n=================== BEFORE  vs  AFTER  =====================\n")
read_tbl <- function(d, fn) read.csv(file.path(d, fn))

cal_before <- read_tbl(V3,   "calibrated_parameters.csv")
cal_after  <- read_tbl(V3GM, "calibrated_parameters.csv")
cal_join   <- merge(cal_before, cal_after, by = "parameter",
                    suffixes = c(".before", ".after"))
cat("\n-- Calibrated parameters --\n"); print(cal_join)

estab_before <- read_tbl(V3,   "establishment_by_region_genotype.csv")
estab_after  <- read_tbl(V3GM, "establishment_by_region_genotype.csv")
estab_cmp <- merge(estab_before, estab_after,
                   by = c("genotype","region"),
                   suffixes = c(".before",".after")) %>%
  transmute(genotype, region,
            p_estab.before = round(mean_p.before, 3),
            p_estab.after  = round(mean_p.after,  3),
            Δ = round(mean_p.after - mean_p.before, 3))
cat("\n-- Per-region establishment probability (SANITY CHECK — must not move) --\n")
print(estab_cmp)

amp_before <- read_tbl(V3,   "amplification_by_region_genotype.csv")
amp_after  <- read_tbl(V3GM, "amplification_by_region_genotype.csv")

# Pooled amplification ratios from per-region medians
ratios <- function(a) {
  a %>% select(genotype, region, median_C) %>%
    pivot_wider(names_from = genotype, values_from = median_C) %>%
    mutate(ratio_2II_2V = `2II` / `2V`)
}
cat("\n-- Per-region median cumulative infections + ratio --\n")
cat("BEFORE (v3, median objective):\n")
print(ratios(amp_before))
cat("AFTER  (v3 + geometric-mean objective):\n")
print(ratios(amp_after))

# Geometric-mean primary column (after only)
if ("mean_log10_C" %in% colnames(amp_after)) {
  cat("\n-- Per-region geometric-mean amplification (mean(log10 C), AFTER) --\n")
  gm <- amp_after %>%
    select(genotype, region, mean_log10_C,
           mean_log10_C_q025, mean_log10_C_q975) %>%
    pivot_wider(names_from = genotype, values_from = c(mean_log10_C,
                mean_log10_C_q025, mean_log10_C_q975)) %>%
    mutate(contrast = round(mean_log10_C_2II - mean_log10_C_2V, 3))
  print(gm)
}

# Pooled per-tree contrast
tc_before <- read_tbl(V3,   "tree_contrast_summary.csv")
tc_after  <- read_tbl(V3GM, "tree_contrast_summary.csv")
cat("\n-- Pooled per-tree contrasts (median [95% interval] across trees) --\n")
cat("BEFORE:\n"); print(tc_before)
cat("AFTER :\n"); print(tc_after)

## ---- Regenerate Figure 4C ------------------------------------------------
# Switch SDIR to the geomean output so make_figure4.R reads the new tables.
SDIR_ORIG <- "/Users/rhysinward/Documents/multilayer_analysis_vietnam/results_renewal_simple/tables"
SDIR_NEW  <- V3GM

# We only rebuild Panel C here, then save it as a standalone preview.
amp <- read.csv(file.path(SDIR_NEW, "amplification_by_region_genotype.csv"),
                stringsAsFactors = FALSE)
geno_factor <- function(x) factor(paste0("DENV-", x), levels = names(geno_pal))
region_factor <- function(x) factor(region_map_lookup[x], levels = region_order)

# Primary plot: geometric-mean (log10 cumulative infections | established)
amp_long <- amp %>%
  transmute(Genotype = geno_factor(genotype),
            Region   = region_factor(region),
            est      = mean_log10_C,
            lo       = mean_log10_C_q025,
            hi       = mean_log10_C_q975)

pos_dodge <- position_dodge(width = 0.55)
pC <- ggplot(amp_long, aes(x = Region, y = est,
                           colour = Genotype, group = Genotype)) +
  geom_linerange(aes(ymin = lo, ymax = hi),
                 position = pos_dodge, linewidth = 0.55) +
  geom_point(aes(fill = Genotype), position = pos_dodge,
             shape = 21, size = 3.4, stroke = 0.55, colour = "grey15") +
  scale_fill_manual(values = geno_pal, name = NULL) +
  scale_colour_manual(values = geno_pal, guide = "none") +
  scale_y_continuous(name = expression(log[10]*" cumulative infections | established")) +
  labs(x = NULL, title = "Model-estimated amplification (geometric mean)") +
  nc_theme() +
  theme(legend.position = "top", legend.justification = "left",
        legend.margin = margin(0, 0, -2, 0))

ggsave(file.path(ROOT, "Figure4C_geomean_preview.pdf"), pC,
       width = 6, height = 4.5, device = cairo_pdf, bg = "white")
ggsave(file.path(ROOT, "Figure4C_geomean_preview.png"), pC,
       width = 6, height = 4.5, dpi = 350, bg = "white")

cat(sprintf("\nWrote Figure4C_geomean_preview.{pdf,png} → %s\n", ROOT))
cat("\nTo bake the new amplification into Figure 4 proper, repoint\n",
    "SDIR in make_figure4.R from:\n  ", SDIR_ORIG, "\n",
    "to:\n  ", SDIR_NEW, "\n", sep = "")
