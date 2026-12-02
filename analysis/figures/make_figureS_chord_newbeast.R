## Supplementary Figure — Posterior introductions chord diagrams
##
## Mirrors the existing
##   ~/Documents/multilayer_analysis_vietnam/posterior_introductions_chord.png
## DENV-2II and DENV-2V chord diagrams side-by-side; each shows international
## source locations → N/C/S Vietnam regions, weighted by mean introductions
## per posterior tree.
##
## Output: FigureS_chord.pdf / FigureS_chord.png

suppressPackageStartupMessages({
  library(dplyr); library(patchwork); library(ggplot2)
  library(png); library(grid); library(circlize)
})

ROOT  <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_plots"
F2DIR <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/figure_2_data_newbeast"  # 2026-12-02: new GLM-DTA runs, 2,700 posterior trees
setwd(ROOT)

source("_theme_nc.R")      # first: the chord helper uses its palette
source("_chord_helper.R")
source("_save_nc.R")   # cairo is broken in this R install; see _save_nc.R

intro_2II <- read.delim(file.path(F2DIR, "posterior_introductions_2II.tsv"),
                        stringsAsFactors = FALSE)
intro_2V  <- read.delim(file.path(F2DIR, "posterior_introductions_2V.tsv"),
                        stringsAsFactors = FALSE)

chord_png_2II <- file.path(ROOT, "FigureS_chord_2II.png")
chord_png_2V  <- file.path(ROOT, "FigureS_chord_2V.png")

render_chord_png(intro_2II, chord_png_2II,
                 width_px      = 2000, height_px = 2000, res = 260,
                 min_flow      = 0.05,
                 top_n_sources = 8)
render_chord_png(intro_2V,  chord_png_2V,
                 width_px      = 2000, height_px = 2000, res = 260,
                 min_flow      = 0.05,
                 top_n_sources = 8)

pA <- chord_panel(chord_png_2II)
pB <- chord_panel(chord_png_2V)

fig <- (pA | pB) +
  plot_annotation(
    tag_levels = "a",
    theme   = theme(plot.tag = element_text(face = "bold", size = NC_TAG_SIZE,
                                            colour = "grey10"))
  )

save_nc(fig, "FigureS_chord", w = NC_FIG_WIDTH, h = 6.5)

## Canonical supplement output (02 — international source attribution; 600 dpi).
.supp <- "Supplementary_Figures_Final"
dir.create(.supp, showWarnings = FALSE)
save_nc(fig, file.path(.supp, "02_international_source_attribution"), w = NC_FIG_WIDTH, h = 4.4)
cat("Saved FigureS_chord + 02_international_source_attribution\n")
