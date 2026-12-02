## Figure 3 — Introduction fate of DENV-2II and DENV-2V
##
##   A. Introduction persistence by region   (posterior-median scatter)
##   B. Seasonal timing of introductions     (posterior mean timing curves
##                                            by region, with R_env overlay)
##   C. Sampled lineage size                 (per-introduction jitter +
##                                            median/IQR)
##   D. Establishment relative to null       (observed vs permutation null)
##
## All panels are posterior-aware:
##   * Panels A and C work from posterior-median summaries per inferred event
##     (source × target × TMRCA-year), so events that recur across posterior
##     trees appear once with their median ntaxa / persistence.
##   * Panels B and D compute summaries *per posterior tree* first, then
##     average across trees so each tree contributes equally.

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(ggpubr)
  library(stringr); library(scales); library(patchwork); library(lubridate)
  library(purrr); library(png); library(grid)
})

# Load the baltic-rendered MCC trees as raster panels
load_mcc_panel <- function(path, label) {
  img <- png::readPNG(path)
  wrap_elements(full = rasterGrob(img, interpolate = TRUE)) +
    plot_annotation(title = label)
}
mcc_pA <- wrap_elements(full = rasterGrob(
  png::readPNG("mcc_tree_2II.png"), interpolate = TRUE))
mcc_pB <- wrap_elements(full = rasterGrob(
  png::readPNG("mcc_tree_2V.png"),  interpolate = TRUE))

# Shared legend strip rendered as a tiny dummy ggplot whose only visible
# element is the legend itself.  Colours / shapes match the Tsui-aesthetic
# trees in mcc_tree_plot.py.
# Canonical region palette (matches REGION_PAL in _theme_nc.R, hard-coded here
# because this block runs before that file is sourced).
mcc_legend_cols <- c("Northern Vietnam"          = "#80B1D3",
                     "Central Vietnam"           = "#8DD3A7",
                     "Southern Vietnam"          = "#FDB462",
                     "Introduction into Vietnam" = "#1A1A2E")
mcc_legend_shapes <- c("Northern Vietnam"          = 16,
                       "Central Vietnam"           = 16,
                       "Southern Vietnam"          = 16,
                       "Introduction into Vietnam" = 124)   # "|"
mcc_legend_strip <- ggplot(
  tibble::tibble(label = factor(names(mcc_legend_cols),
                                levels = names(mcc_legend_cols)),
                 x = seq_along(mcc_legend_cols)),
  aes(x = x, y = 1, colour = label, shape = label)) +
  geom_point(size = 0, na.rm = TRUE) +
  scale_colour_manual(values = mcc_legend_cols, name = NULL,
                      drop = FALSE) +
  scale_shape_manual(values = mcc_legend_shapes, name = NULL,
                     drop = FALSE) +
  guides(colour = guide_legend(nrow = 1, byrow = TRUE,
                               override.aes = list(size = c(3, 3, 3, 5),
                                                   stroke = 1.2))) +
  theme_void() +
  theme(legend.position = "top",
        legend.justification = "center",
        legend.text = element_text(size = 6, colour = "black"),
        legend.key.size = unit(10, "pt"),
        legend.spacing.x = unit(8, "pt"),
        plot.margin = margin(0, 0, 0, 0))

ROOT  <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_plots"
F2DIR <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/figure_2_data_newbeast"  # 2026-12-02 new GLM-DTA run
setwd(ROOT)

FONT <- "sans"

## ----- Palettes / theme ----------------------------------------------------
source("_theme_nc.R")
source("_save_nc.R")   # cairo_pdf writes nothing in this R install
region_pastel <- REGION_PASTEL
region_line   <- REGION_PAL
region_order  <- names(region_pastel)

base_theme <- nc_theme()
geno_pal <- GENO_PAL    # sourced from _theme_nc.R
geno_shape <- GENO_SHAPE
region_map_lookup <- c(Southern_Vietnam = "Southern Vietnam",
                       Central_Vietnam  = "Central Vietnam",
                       Northern_Vietnam = "Northern Vietnam")

## ----- Load posterior introductions ----------------------------------------
decimal2Date <- function(x) {
  y <- floor(x); frac <- x - y
  leap <- (y %% 4 == 0 & y %% 100 != 0) | (y %% 400 == 0)
  diy  <- ifelse(leap, 366, 365)
  as.Date(paste0(y, "-01-01")) + round(frac * diy)
}
load_introductions <- function(path, label) {
  read.delim(path, stringsAsFactors = FALSE) %>%
    filter(!is.na(tmrca), tmrca > 1900,
           !is.na(first_seen), first_seen > 1900,
           !is.na(last_seen),  last_seen  > 1900,
           last_seen >= first_seen,
           ntaxa >= 1,
           target_location %in% names(region_map_lookup)) %>%
    transmute(posterior_sample,
              Genotype = label,
              Region   = factor(region_map_lookup[target_location],
                                levels = region_order),
              tmrca, first_seen, last_seen,
              persistence_yr = pmax(last_seen - tmrca, 0),
              persistence_wk = pmax(last_seen - first_seen, 0) * 52,
              tmrca_date     = decimal2Date(tmrca),
              tmrca_doy      = yday(tmrca_date),
              ntaxa,
              source,
              target_location)
}
intro <- bind_rows(
  load_introductions(file.path(F2DIR, "posterior_introductions_2II.tsv"),
                     "DENV-2II"),
  load_introductions(file.path(F2DIR, "posterior_introductions_2V.tsv"),
                     "DENV-2V")
) %>% mutate(Genotype = factor(Genotype, levels = names(geno_pal)))

# Posterior-median event summary: match introductions across trees by
# (source × target × TMRCA-year) and collapse to one row each.
intro_med <- intro %>%
  mutate(tmrca_year = floor(tmrca)) %>%
  group_by(Genotype, Region, source, target_location, tmrca_year) %>%
  summarise(tmrca          = median(tmrca),
            persistence_yr = median(persistence_yr),
            persistence_wk = median(persistence_wk),
            ntaxa          = median(ntaxa),
            tmrca_doy      = median(tmrca_doy),
            .groups = "drop")

## ============================================================================
## Panel C — Lexis diagram of MCC-derived sampled lineages by region
##           (was Panel A; MCC trees moved to A/B at the top of the figure)
## Each lineage = one introduction event inferred on the MCC tree;
## a horizontal bar from TMRCA → last sampled descendant.  Bars whose
## right edge touches the most-recent sampling date are still actively
## detected.
## ============================================================================
mcc_path <- "mcc_introductions.csv"
mcc <- read.csv(mcc_path, stringsAsFactors = FALSE) %>%
  mutate(Genotype = factor(Genotype, levels = names(geno_pal)),
         Region   = factor(region_map_lookup[target], levels = region_order),
         last_seen_yr = last_seen) %>%
  filter(!is.na(Region))

## x-axis covers everything in the MCC introductions table — extend back
## far enough to reveal any ancestral lineages.  Buffer of 1 yr either side.
x_min_A <- floor(min(mcc$tmrca,        na.rm = TRUE)) - 1
## Per-genotype sampling end, taken from each tree's own most-recent TIP
## (mcc_introductions.py writes it as most_recent_vn_tip), NOT from the last
## sampled descendant of an introduction.
## Why this changed: the two genotypes no longer end at the same date - 2II runs
## to 2025.71 and 2V to 2024.75. A single pooled cut-off put every 2V lineage
## more than 0.5 yr from "the" study end, so EVERY 2V lineage was forced to
## "no longer detected" by construction, which reads as a biological result
## (2V dies out, 2II persists) when it only reflects 2II being sampled longer.
## Use the most-recent VIETNAM tip, not the most-recent tip anywhere in the
## tree: 2II's latest sequence overall is a 2025.7 non-Vietnam sample, and
## judging Vietnamese persistence against a foreign sample marks every
## Vietnamese lineage extinct. Vietnam sampling ends 2023.79 for 2II and
## 2022.25 for 2V - a 1.5 yr difference that belongs in the caption.
## Not drawn on the figure (the sampling-end rules were removed); retained
## because still_circulating and the x-axis bound are both derived from it.
geno_end <- mcc %>%
  dplyr::group_by(Genotype) %>%
  dplyr::summarise(end_yr = max(most_recent_vn_tip, na.rm = TRUE), .groups = "drop") %>%
  dplyr::mutate(lab = paste0(sub("^DENV-", "", as.character(Genotype)), " VN sampling ends"))
x_max_A <- ceiling(max(c(mcc$last_seen, geno_end$end_yr), na.rm = TRUE)) + 0.5

# One-panel Lexis: stack regions vertically (Northern at top, Southern at
# bottom) with horizontal band separators.  Avoids the wasted-space problem
# that facet_wrap(scales="free_y") creates with very different per-region
# event counts.
intro_A <- mcc %>%
  arrange(Region, desc(tmrca)) %>%
  group_by(Region) %>%
  mutate(within_row = row_number()) %>%
  ungroup() %>%
  mutate(still_circulating = (most_recent_vn_tip - last_seen_yr) < 0.5)

# Global y-position: regions stacked with a small gap between
region_gap <- 1L
region_counts <- intro_A %>% count(Region) %>% arrange(Region)
region_counts$cum <- cumsum(region_counts$n + region_gap) - region_counts$n
intro_A <- intro_A %>%
  left_join(region_counts %>% select(Region, cum), by = "Region") %>%
  mutate(row_id = cum + within_row)

# Region label anchors (mid of each block)
region_anchors <- region_counts %>%
  mutate(y = cum + (n + 1) / 2)

y_max_A <- max(intro_A$row_id) + 1
band_alpha <- 0.18
band_df_A <- tibble::tibble(
  Region = factor(region_order, levels = region_order),
  ymin   = region_counts$cum + 0.5,
  ymax   = region_counts$cum + region_counts$n + 0.5,
  fill_col = REGION_PASTEL[as.character(region_counts$Region)]
)

## Axis break: years before BREAK_YEAR are drawn at BREAK_SQUEEZE of the scale
## of later years, which frees width for the 2017-2021 cluster.  The break is
## marked by a dotted rule and stated in the axis title; say so in the caption.
BREAK_YEAR    <- 2015
BREAK_SQUEEZE <- 0.2
year_break_trans <- scales::trans_new(
  "year_break",
  transform = function(x) ifelse(x < BREAK_YEAR, BREAK_YEAR + (x - BREAK_YEAR) * BREAK_SQUEEZE, x),
  inverse   = function(x) ifelse(x < BREAK_YEAR, BREAK_YEAR + (x - BREAK_YEAR) / BREAK_SQUEEZE, x))
pre_from   <- 10 * ceiling(x_min_A / 10)
breaks_pre <- if (pre_from <= BREAK_YEAR - 5) seq(pre_from, BREAK_YEAR - 5, by = 10) else numeric(0)
breaks_A   <- c(breaks_pre, seq(BREAK_YEAR, x_max_A, by = 2))

pA <- ggplot(intro_A, aes(y = row_id, colour = Genotype)) +
  # Region-coloured bands (very pale) so the reader can read region at a glance
  geom_rect(data = band_df_A,
            aes(xmin = -Inf, xmax = Inf,
                ymin = ymin, ymax = ymax, fill = Region),
            inherit.aes = FALSE, alpha = band_alpha, show.legend = FALSE) +
  # compressed zone before the axis break, the break mark, and a label for the dashed line
  annotate("rect", xmin = -Inf, xmax = BREAK_YEAR, ymin = -Inf, ymax = Inf,
           fill = "grey40", alpha = 0.07) +
  annotate("text", x = BREAK_YEAR, y = y_max_A, label = "//", size = pt7,
           fontface = "bold", colour = "black") +
  geom_vline(xintercept = BREAK_YEAR, linetype = "dotted",
             colour = "black", linewidth = 0.35) +
  geom_segment(aes(x = tmrca, xend = last_seen_yr,
                   y = row_id, yend = row_id,
                   linewidth = ntaxa),
               alpha = 0.9, lineend = "round") +
  geom_point(aes(x = last_seen_yr,
                 shape = still_circulating, fill = Genotype),
             size = 2.1, stroke = 0.5) +   # outline in the genotype colour, so lone circles are identifiable
  # Region labels on the left
  geom_text(data = region_anchors,
            aes(y = y, x = x_min_A + 0.4, label = sub(" Vietnam$", "", Region)),
            inherit.aes = FALSE,
            hjust = 0, vjust = 0.5, size = pt6, fontface = "bold",
            colour = "black") +
  scale_colour_manual(values = geno_pal, name = NULL,
                      guide = guide_legend(order = 1,
                        override.aes = list(linewidth = 2, shape = NA))) +
  scale_fill_manual(values = c(geno_pal, REGION_PASTEL),
                    breaks = names(geno_pal), guide = "none") +
  scale_shape_manual(name = NULL,
                     values = c(`TRUE` = 21, `FALSE` = 1),
                     labels = c(`TRUE`  = "still circulating",
                                `FALSE` = "no longer detected (lone circle: single sequence)"),
                     guide  = guide_legend(order = 2,
                       override.aes = list(fill = "grey60",
                                           colour = "grey15",
                                           size = 2.4, stroke = 0.4))) +
  scale_linewidth_continuous(name = "Lineage size",
                             range  = c(0.7, 3.0),
                             breaks = c(1, 5, 15, 30),
                             guide  = guide_legend(order = 3)) +
  scale_x_continuous(trans = year_break_trans,
                     limits = c(x_min_A, x_max_A),
                     breaks = breaks_A,
                     expand = c(0.01, 0.01)) +
  scale_y_reverse(limits = c(y_max_A, 0),
                  expand = expansion(mult = c(0.01, 0.01))) +
  coord_cartesian(clip = "off") +   # lets the // break mark sit on the axis line
  labs(x = "Year", y = NULL) +
  base_theme +
  theme(panel.spacing.x = unit(10, "pt"),
        axis.text.x = element_text(angle = 0, hjust = 0.5),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        legend.position = "top",
        legend.justification = "left",
        legend.margin = margin(0, 0, -2, 0),
        # Panel A spans the full width and carries the figure's only key.
        legend.box = "horizontal",
        legend.spacing.x = unit(14, "pt"),
        strip.text = element_text(face = "bold", size = NC_LEGEND_SIZE))

## ============================================================================
## Panel B — Seasonal timing of introductions (posterior mean, by region)
## ============================================================================
grid_doy <- seq(1, 366, by = 2)         # coarser grid for a smoother curve
bw_doy   <- 30                          # slightly wider bandwidth

per_tree_density <- function(d) {
  if (nrow(d) < 2) return(data.frame(doy = integer(0), dens = numeric(0)))
  k <- density(d$tmrca_doy, from = 1, to = 366,
               n = length(grid_doy), bw = bw_doy)
  data.frame(doy = grid_doy, dens = k$y)
}

cat("Computing per-tree timing densities ...\n")
tree_dens <- intro %>%
  group_by(Genotype, Region, posterior_sample) %>%
  group_modify(~per_tree_density(.x)) %>%
  ungroup()

# Posterior mean + 50% across-tree interval
post_dens <- tree_dens %>%
  group_by(Genotype, Region, doy) %>%
  summarise(mean_d = mean(dens),
            lo50   = quantile(dens, 0.25),
            hi50   = quantile(dens, 0.75),
            .groups = "drop")

# Regional R_env climatology — POPULATION-WEIGHTED series (the primary renewal-
# model input; exact province polygons + WorldPop weighting), so the seasonal
# suitability shown here matches the R_env used by the renewal model.
RENV_PATH <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/renv_pipeline/model_input_daily/regional_weekly_renv_population_weighted.csv"
renv <- read.csv(RENV_PATH, stringsAsFactors = FALSE) %>%
  mutate(Region = region_map_lookup[region],
         doy    = yday(as.Date(date))) %>%
  filter(!is.na(Region))
roll_mean <- function(x, k = 28) {
  n <- length(x); out <- rep(NA_real_, n); h <- (k - 1) %/% 2
  for (i in seq_len(n)) out[i] <- mean(x[max(1, i - h):min(n, i + h)],
                                       na.rm = TRUE); out
}
renv_clim <- renv %>%
  group_by(Region, doy) %>%
  summarise(mean_r = mean(week_renv, na.rm = TRUE),
            q25    = quantile(week_renv, 0.25, na.rm = TRUE),
            q75    = quantile(week_renv, 0.75, na.rm = TRUE),
            .groups = "drop") %>%
  arrange(Region, doy) %>%
  group_by(Region) %>%
  mutate(mean_r_s = roll_mean(mean_r, 28),
         q25_s    = roll_mean(q25, 28),
         q75_s    = roll_mean(q75, 28)) %>%
  ungroup() %>%
  mutate(Region = factor(Region, levels = region_order))

dens_top <- max(post_dens$hi50, na.rm = TRUE) * 1.08
# Drive the R_env axis cap from the data so the line isn't clipped (real R_env ~3).
renv_top <- max(3.5, ceiling(max(renv_clim$mean_r_s, na.rm = TRUE) * 10) / 10)
scale_renv <- function(r) r / renv_top * dens_top
inv_renv   <- function(d) d / dens_top * renv_top

month_breaks <- c(1, 122, 244)
month_labels <- c("Jan", "May", "Sep")

## R_env drawn as a grey background area (same in every facet), so no region
## colour competes with the genotype curves in front of it.
renv_layers <- list(
  geom_line(data = renv_clim, aes(x = doy, y = scale_renv(mean_r_s)),
            colour = "grey55", linewidth = 0.5)
)

## Panel d: env-suitability (R_env) is now drawn INTO the introduction-density
## panel as a soft grey background area with its own right-hand axis, rather
## than as a separate strip above.  Introduction-density curves stay the
## headline; R_env reads as seasonal context behind them.
pB <- ggplot() +
  # Env. suitability (R_env) — grey background area, right-hand axis.
  renv_layers +
  geom_text(data = data.frame(Region = factor(region_order[1], levels = region_order),
                              x = 10, y = dens_top * 0.95),
            aes(x = x, y = y), label = "R[env]", parse = TRUE, hjust = 0,
            size = pt5, colour = "grey45", inherit.aes = FALSE) +
  # Introduction density (headline) — thick, opaque genotype curves on top
  geom_ribbon(data = post_dens,
              aes(x = doy, ymin = lo50, ymax = hi50,
                  fill = Genotype, group = Genotype),
              alpha = 0.15, show.legend = FALSE) +
  geom_line(data = post_dens,
            aes(x = doy, y = mean_d, colour = Genotype, group = Genotype),
            linewidth = 0.8, alpha = 1) +
  facet_wrap(~Region, ncol = 3,
             labeller = as_labeller(function(x) sub(" Vietnam", "", x))) +
  scale_fill_manual(values = geno_pal, name = NULL,
                    breaks = names(geno_pal)) +
  scale_colour_manual(values = geno_pal, name = NULL) +
  scale_x_continuous(breaks = month_breaks, labels = month_labels,
                     limits = c(1, 366), expand = c(0, 0)) +
  scale_y_continuous(name = "Posterior mean density\nof introductions",
                     limits = c(0, dens_top), expand = c(0, 0),
                     sec.axis = sec_axis(~ inv_renv(.), breaks = 0:3,
                                         name = expression(R[env]~"(env. suitability)"))) +
  labs(x = "Month of inferred introduction (TMRCA)") +
  base_theme +
  theme(strip.text  = element_text(face = "bold", size = NC_LEGEND_SIZE),
        axis.title.y.right = element_text(colour = "grey45", angle = 90,
                                          lineheight = 0.95),
        axis.text.y.right  = element_text(colour = "grey45"),
        axis.line.y.right  = element_line(colour = "grey75", linewidth = 0.3),
        axis.ticks.y.right = element_line(colour = "grey75", linewidth = 0.3),
        panel.spacing.x = unit(12, "pt"),
        legend.position  = "top",
        legend.justification = "left",
        legend.margin = margin(0, 0, -2, 0))

## ============================================================================
## Panel C — Sampled lineage size by region (per-introduction summary)
## ============================================================================
medians_C <- intro_med %>%
  group_by(Genotype, Region) %>%
  summarise(n      = dplyr::n(),
            med    = median(ntaxa),
            q025   = quantile(ntaxa, 0.025),   # 95% CI lo
            q25    = quantile(ntaxa, 0.25),    # 50% CI lo
            q75    = quantile(ntaxa, 0.75),    # 50% CI hi
            q975   = quantile(ntaxa, 0.975),   # 95% CI hi
            .groups = "drop")

n_labels_C <- medians_C %>%
  group_by(Region) %>%
  summarise(label = sprintf("DENV-2II n = %s  ·  DENV-2V n = %s",
                            n[match("DENV-2II", Genotype)],
                            n[match("DENV-2V",  Genotype)]),
            .groups = "drop")

# 2II − 2V contrast (the actual claim).
#
# Previously the contrast was log10(median(ntaxa_2II)) − log10(median(ntaxa_2V))
# with a non-stratified bootstrap CI on the same.  With n=12–32 introductions
# per genotype per region and ntaxa being a small integer, the bootstrap
# median collapses onto a handful of discrete values (e.g. only 5 distinct
# Δ values across 5000 resamples in Central VN) — so the 97.5% quantile
# coincided with the point estimate, producing CIs like (+0.30, +0.54) where
# the upper bound equals the observed contrast.  That was a discreteness
# artefact, not a real CI.
#
# Fix: use difference of mean(log10 ntaxa) — i.e. log10 of the geometric
# mean of ntaxa per genotype, which is continuous, well-behaved on small
# samples, and has the same biological interpretation.
set.seed(11)
contrast_C <- intro_med %>%
  group_by(Region) %>%
  group_modify(~{
    d  <- .x
    a0 <- log10(d$ntaxa[d$Genotype == "DENV-2II"])
    b0 <- log10(d$ntaxa[d$Genotype == "DENV-2V"])
    obs <- mean(a0) - mean(b0)
    boot <- replicate(5000, {
      mean(sample(a0, length(a0), replace = TRUE)) -
        mean(sample(b0, length(b0), replace = TRUE))
    })
    tibble(d_logmed = obs,
           lo = quantile(boot, 0.025),
           hi = quantile(boot, 0.975))
  }) %>% ungroup()

# --- AUDIT: lock Panel C text numbers (observed descendant-taxa Delta log10) ---
dir.create("audit_text_numbers", showWarnings = FALSE)
write.csv(contrast_C, "audit_text_numbers/fig3C_descendant_taxa_contrast.csv",
          row.names = FALSE)

pos_dodge_C <- position_dodge(width = 0.55)

pC <- ggplot() +
  # Brief #2: point estimate solid + thin CI line; dodge 2II/2V cleanly,
  # no background jitter swamping the signal.
  geom_linerange(data = medians_C,
                 aes(x = Region, ymin = q025, ymax = q975,
                     colour = Genotype),
                 position = pos_dodge_C, linewidth = 0.45) +
  geom_linerange(data = medians_C,
                 aes(x = Region, ymin = q25, ymax = q75, colour = Genotype),
                 position = pos_dodge_C, linewidth = 1.6) +   # thick 50% interval, as in panel B
  geom_point(data = medians_C,
             aes(x = Region, y = med, fill = Genotype, shape = Genotype),
             position = pos_dodge_C, size = 3.4, stroke = NC_POINT_STROKE,
             colour = "grey15") +
  scale_fill_manual(values = geno_pal, name = NULL) +
  scale_colour_manual(values = geno_pal, name = NULL) +
  scale_shape_manual(values = geno_shape, name = NULL) +
  scale_y_log10(labels = label_number(),
                breaks = c(1, 3, 10, 30, 100, 300),
                ## was a hard-coded 320; the largest lineage now has 380
                ## descendant taxa and scale_y_log10 DROPS out-of-limit points,
                ## so that lineage vanished from the panel entirely.
                limits = c(0.9, 10^ceiling(log10(max(mcc$ntaxa, na.rm = TRUE)))),
                expand = expansion(mult = c(0.01, 0.05))) +
  # Contrast annotation per region — already in log10 units after the fix
  geom_text(data = contrast_C %>%
              # difference only; the interval is in the caption and the audit CSV
              mutate(lbl = minus(paste0(ifelse(row_number() == 1, "\u0394log\u2081\u2080 = ", ""),
                                       sprintf("%+.2f", d_logmed)))),
            aes(x = Region, y = 250, label = lbl),
            inherit.aes = FALSE, size = pt5, colour = COUNT_COLOUR,
            lineheight = 0.95) +
  scale_x_discrete(labels = region_short) +
  labs(x = NULL,
       y = expression(paste("Descendant taxa per introduction (",
                            log[10], " scale)"))) +
  base_theme +
  theme(legend.position = "top",
        legend.justification = "left",
        legend.margin = margin(0, 0, -2, 0))

## ============================================================================
## Panel D — Establishment relative to null
##   Establishment definition = the FINAL primary sampled-lineage proxy:
##     ntaxa >= 2  (at least two sampled taxa; NO sampling-duration threshold).
##   Additional sampling-span thresholds (>=2/3/4/6 weeks) are sensitivity
##   analyses only, so the headline figure uses the >=2-taxa definition.
## ============================================================================
min_cumul <- 2; min_weeks <- 0
intro <- intro %>%
  mutate(established = ntaxa >= min_cumul & persistence_wk >= min_weeks)

# Per-tree observed establishment rate
per_tree_obs <- intro %>%
  group_by(Genotype, Region, posterior_sample) %>%
  summarise(p_obs = mean(established), .groups = "drop")

# Per-tree, per-permutation null
set.seed(1)
B <- 25
intro_lite <- intro %>%
  transmute(posterior_sample, Genotype, Region, established)
null_rows <- intro_lite %>%
  group_split(posterior_sample, Region) %>%
  map_dfr(function(d) {
    if (nrow(d) < 2 || length(unique(d$Genotype)) < 2) return(NULL)
    map_dfr(seq_len(B), function(b) {
      d %>%
        mutate(Genotype = sample(Genotype)) %>%
        group_by(Genotype) %>%
        summarise(p_null = mean(established), .groups = "drop") %>%
        mutate(posterior_sample = d$posterior_sample[1],
               Region = d$Region[1])
    })
  })

# Per-tree mean null per (Genotype, Region) then take observed - null
per_tree_null <- null_rows %>%
  group_by(Genotype, Region, posterior_sample) %>%
  summarise(p_null_tree = mean(p_null), .groups = "drop")

delta_tree <- per_tree_obs %>%
  inner_join(per_tree_null, by = c("Genotype", "Region", "posterior_sample")) %>%
  mutate(delta = p_obs - p_null_tree)

panelD <- delta_tree %>%
  group_by(Genotype, Region) %>%
  summarise(mean_delta = mean(delta),
            lo50  = quantile(delta, 0.25),
            hi50  = quantile(delta, 0.75),
            lo95  = quantile(delta, 0.025),
            hi95  = quantile(delta, 0.975),
            .groups = "drop") %>%
  mutate(Region = factor(Region, levels = region_order))

# --- AUDIT: lock Panel B/D text numbers (establishment excess over null) ------
# NOTE: manuscript labels this Figure 3B; internal object name is pD (anchor).
dir.create("audit_text_numbers", showWarnings = FALSE)
write.csv(
  panelD %>%
    transmute(Genotype, Region,
              excess_pp        = round(mean_delta * 100),
              ci95_lo_pp       = round(lo95 * 100),
              ci95_hi_pp       = round(hi95 * 100),
              definition       = "sampled establishment: >=2 taxa, no duration"),
  "audit_text_numbers/fig3B_establishment_excess_over_null.csv",
  row.names = FALSE)

pos_dodge_D <- position_dodge(width = 0.55)

pD <- ggplot(panelD, aes(x = Region, group = Genotype, colour = Genotype)) +
  geom_hline(yintercept = 0, linetype = "dashed",
             colour = "grey15", linewidth = 0.55) +
  geom_linerange(aes(ymin = lo95, ymax = hi95),
                 position = pos_dodge_D, linewidth = 0.45) +
  geom_linerange(aes(ymin = lo50, ymax = hi50),
                 position = pos_dodge_D, linewidth = 1.6) +
  geom_point(aes(y = mean_delta, fill = Genotype),
             position = pos_dodge_D,
             shape = 21, size = 3.6, stroke = NC_POINT_STROKE, colour = "grey15") +
  scale_fill_manual(values = geno_pal, name = NULL) +
  scale_colour_manual(values = geno_pal, guide = "none") +
  scale_y_continuous(labels = lab_pct,
                     expand = expansion(mult = c(0.05, 0.05))) +
  scale_x_discrete(labels = region_short) +
  labs(x = NULL,
       y = expression(Delta * "p(establishment), observed − null")) +
  base_theme +
  theme(legend.position = "top",
        legend.justification = "left",
        legend.margin = margin(0, 0, -2, 0))

## ----- Compose --------------------------------------------------------------
## 180 x 120 mm.
##   A  (top, full width)  lineage timelines            = pA  (carries the only key)
##   B  (bottom-left)      establishment vs null        = pD
##   C  (bottom-middle)    per-introduction expansion   = pC
##   D  (bottom-right)     seasonal timing              = pB
no_key  <- theme(legend.position = "none")
bottom3 <- ((pD + no_key) | (pC + no_key) | (pB + no_key)) +
  plot_layout(widths = c(1, 1, 2.1))
fig3 <- pA / bottom3 +
  plot_layout(heights = c(1, 1.2)) +
  plot_annotation(
    tag_levels = NC_TAG_LEVELS,
    theme = theme(plot.tag = element_text(face = "bold", size = NC_TAG_SIZE,
                                          colour = "black"))
  ) & nc_tag_theme()

F3_HEIGHT <- 120 / 25.4
save_nc(fig3, "Figure3", w = NC_FIG_WIDTH, h = F3_HEIGHT)
## ----- Supplementary: MCC trees + full seasonal panel -----------------------
supp_trees <- mcc_legend_strip /
              (mcc_pA | mcc_pB) +
  plot_layout(heights = c(0.10, 1)) +
  plot_annotation(
    tag_levels = list(c("", "A", "B")),
    theme = theme(plot.tag = element_text(face = "bold", size = NC_TAG_SIZE,
                                          colour = "black"))
  )

save_nc(supp_trees, "Figure3_supp_MCCtrees", w = NC_FIG_WIDTH, h = 3.69)
for (ext in c("pdf", "png"))      # canonical supplementary copy (Supp 03)
  file.copy(paste0("Figure3_supp_MCCtrees.", ext),
            file.path("Supplementary_Figures_Final", paste0("03_MCC_trees.", ext)), overwrite = TRUE)
cat("Saved Figure3.pdf / Figure3.png and Figure3_supp_MCCtrees.{pdf,png}\n")
