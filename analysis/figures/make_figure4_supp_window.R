## Figure 4 — Supplementary: sensitivity of the renewal-model establishment
## contrast to the analysis START YEAR (introduction-cohort window).
##
##   Primary analysis = full window (intro_year >= 1999).
##   Sensitivity      = restrict the introduction cohort to intro_year >= 2017
##                      and intro_year >= 2019, recalibrating the model on each
##                      subset (separate runs: results_*_y2017 / _y2019).
##
##   Panels mirror the main Figure 4:
##     A  (mirrors 4B) Model-estimated establishment probability by
##                     region x genotype, faceted by window.
##     B  (mirrors 4E) Observed vs model-implied Dp(establishment), 2II-2V,
##                     per region, faceted by window, with the 1:1 line.
##     C               Introduction sample sizes entering each calibration
##                     (pooled across 1000 posterior trees), with thin cells
##                     flagged — context for reading A/B.
##
##   Full window stays PRIMARY; the 2019+ Central 2II cohort is critically thin
##   (n = 23 pooled, ~0.02 introductions/tree) and is flagged accordingly.

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2)
  library(stringr); library(scales); library(patchwork); library(readr)
})

ROOT  <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_plots"
F2DIR <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/figure_2_data"
RBASE <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal"
setwd(ROOT)

source("_theme_nc.R")
base_theme <- nc_theme()
geno_pal   <- GENO_PAL
region_order <- c("Northern Vietnam", "Central Vietnam", "Southern Vietnam")
region_map_lookup <- c(Southern_Vietnam = "Southern Vietnam",
                       Central_Vietnam  = "Central Vietnam",
                       Northern_Vietnam = "Northern Vietnam")
geno_to_label   <- function(x) factor(paste0("DENV-", x), levels = names(geno_pal))
region_to_label <- function(x) factor(region_map_lookup[x], levels = region_order)
logit <- function(p) log(p / (1 - p))

## Full-window cutoff = first year of the weekly R_env series (matches the model)
min_year <- read_csv(file.path(RBASE, "regional_weekly_renv.csv"),
                     show_col_types = FALSE) %>% pull(year) %>% min()
message("Full-window intro_year cutoff (min regional_weekly year): ", min_year)

## Window registry: label, table dir, intro_year cutoff
WIN <- tibble(
  window = factor(c("Full (primary)", "2017+", "2019+"),
                  levels = c("Full (primary)", "2017+", "2019+")),
  tabdir = c(file.path(RBASE, "results_renewal_simple_v3_geomean",      "tables"),
             file.path(RBASE, "results_renewal_simple_v3_geomean_y2017", "tables"),
             file.path(RBASE, "results_renewal_simple_v3_geomean_y2019", "tables")),
  ycut   = c(min_year, 2017, 2019)
)

## ============================================================================
## Sample sizes (pooled across 1000 trees) entering each calibration.
##   Source: each window's sensitivity_horizon_coverage.csv (definition=="full")
## ============================================================================
nsize <- WIN %>%
  rowwise() %>%
  do({
    w <- .
    read_csv(file.path(w$tabdir, "sensitivity_horizon_coverage.csv"),
             show_col_types = FALSE) %>%
      filter(definition == "full") %>%
      transmute(window = w$window,
                Genotype = geno_to_label(genotype),
                Region   = region_to_label(region),
                n_intros = n_intros)
  }) %>% ungroup() %>%
  mutate(per_tree = n_intros / 1000,
         thin     = n_intros < 100)            # < ~0.1 introductions / tree

## Report the 2V per-region sample sizes explicitly (brief: TASK 6)
cat("\n==== Introduction sample sizes (pooled across 1000 trees) ====\n")
nsize %>%
  select(window, Genotype, Region, n_intros, per_tree, thin) %>%
  arrange(window, Genotype, Region) %>%
  as.data.frame() %>% print(row.names = FALSE)
write_csv(nsize %>% mutate(Genotype = as.character(Genotype),
                           Region = as.character(Region)),
          file.path(ROOT, "figure4_supp_window_sample_sizes.csv"))

## ============================================================================
## Panel A (mirrors 4B) — establishment probability by region x genotype
## ============================================================================
estab <- WIN %>%
  rowwise() %>%
  do({
    w <- .
    read_csv(file.path(w$tabdir, "establishment_by_region_genotype.csv"),
             show_col_types = FALSE) %>%
      transmute(window = w$window,
                Genotype = geno_to_label(genotype),
                Region   = region_to_label(region),
                p_mean = mean_p, p_lo95 = q025, p_hi95 = q975)
  }) %>% ungroup()

## attach sample size + thin flag for annotation
estab <- estab %>%
  left_join(nsize %>% select(window, Genotype, Region, n_intros, thin),
            by = c("window", "Genotype", "Region"))

pos_dodge <- position_dodge(width = 0.6)

pA <- ggplot(estab, aes(x = Region, y = p_mean,
                        colour = Genotype, group = Genotype)) +
  geom_linerange(aes(ymin = p_lo95, ymax = p_hi95),
                 position = pos_dodge, linewidth = 0.5) +
  geom_point(aes(fill = Genotype), position = pos_dodge,
             shape = 21, size = 3.2, stroke = 0.5, colour = "grey15") +
  # flag critically-thin cohorts (e.g. 2019+ Central 2II, n = 23)
  geom_point(data = subset(estab, thin),
             aes(x = Region, y = p_mean), inherit.aes = FALSE,
             shape = 4, size = 3.6, stroke = 1.1, colour = "grey10",
             position = pos_dodge) +
  facet_wrap(~ window, nrow = 1) +
  scale_fill_manual(values = geno_pal, name = NULL) +
  scale_colour_manual(values = geno_pal, guide = "none") +
  scale_x_discrete(labels = function(x) sub(" Vietnam$", "", x)) +
  scale_y_continuous(labels = percent_format(accuracy = 1),
                     limits = c(0, 1), expand = expansion(mult = c(0, 0.05))) +
  labs(x = NULL, y = "Pr(establishment)",
       subtitle = "A   Model-estimated establishment by genotype × region (× = critically thin cohort)") +
  base_theme +
  theme(legend.position = "top", legend.justification = "left",
        legend.margin = margin(0, 0, -2, 0),
        plot.subtitle = element_text(face = "bold", size = 10))

## ============================================================================
## Panel B (mirrors 4E) — observed vs model-implied Dp(establishment), 2II-2V
## ============================================================================
## Observed side: raw posterior introductions, filtered to each window's cohort
## (floor(tmrca) >= ycut), per-tree mean(ntaxa>=2), Dp per tree, summarise.
intro_raw <- bind_rows(
  read.delim(file.path(F2DIR, "posterior_introductions_2II.tsv"),
             stringsAsFactors = FALSE) %>% mutate(Genotype = "DENV-2II"),
  read.delim(file.path(F2DIR, "posterior_introductions_2V.tsv"),
             stringsAsFactors = FALSE) %>% mutate(Genotype = "DENV-2V")
) %>%
  filter(!is.na(tmrca), tmrca > 1900, ntaxa >= 1,
         target_location %in% names(region_map_lookup)) %>%
  transmute(posterior_sample,
            Genotype = factor(Genotype, levels = names(geno_pal)),
            Region   = region_to_label(target_location),
            intro_year = as.integer(floor(tmrca)),
            ntaxa)

obs_one <- function(ycut) {
  intro_raw %>%
    filter(intro_year >= ycut) %>%
    group_by(Genotype, Region, posterior_sample) %>%
    summarise(p_est = mean(ntaxa >= 2), .groups = "drop") %>%
    pivot_wider(names_from = Genotype, values_from = p_est) %>%
    mutate(delta = `DENV-2II` - `DENV-2V`) %>%
    group_by(Region) %>%
    summarise(obs_mean = mean(delta, na.rm = TRUE),
              obs_lo   = quantile(delta, 0.025, na.rm = TRUE),
              obs_hi   = quantile(delta, 0.975, na.rm = TRUE),
              .groups  = "drop")
}
obs_win <- WIN %>% rowwise() %>%
  do(cbind(window = .$window, obs_one(.$ycut))) %>% ungroup()

## Implied side: per window p_2II - p_2V from establishment_by
impl_win <- estab %>%
  group_by(window, Region) %>%
  summarise(p_2II = p_mean[Genotype == "DENV-2II"],
            p_2V  = p_mean[Genotype == "DENV-2V"],
            implied_delta = p_2II - p_2V, .groups = "drop")

calib_win <- obs_win %>%
  left_join(impl_win %>% select(window, Region, implied_delta),
            by = c("window", "Region"))

cat("\n==== Observed vs model-implied Dp(establishment) by window ====\n")
calib_win %>% mutate(across(where(is.numeric), ~round(.x, 3))) %>%
  as.data.frame() %>% print(row.names = FALSE)

## Regions whose observed contrast is UNDEFINED (cohort too thin to pair
## genotypes within a tree, e.g. 2019+ Central) — annotate, do not silently drop.
calib_ok    <- calib_win %>% filter(!is.na(obs_mean))
calib_undef <- calib_win %>% filter(is.na(obs_mean)) %>%
  mutate(x = 0.5, y = 0.12)

pB <- ggplot(calib_ok, aes(x = obs_mean, y = implied_delta, colour = Region)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed",
              colour = "grey45", linewidth = 0.45) +
  geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_linerange(aes(xmin = obs_lo, xmax = obs_hi),
                 linewidth = 0.9, alpha = 0.7) +
  geom_point(aes(fill = Region), shape = 21, colour = "grey15",
             size = 3.6, stroke = 0.45) +
  geom_text(data = calib_undef, inherit.aes = FALSE,
            aes(x = x, y = y,
                label = paste0(sub(" Vietnam$", "", Region),
                               ": 2II cohort too thin\n(observed Δ undefined)")),
            size = 2.5, colour = "#C2185B", fontface = "italic") +
  facet_wrap(~ window, nrow = 1) +
  scale_fill_manual(values = REGION_PAL, guide = "none") +
  scale_colour_manual(values = REGION_PAL, name = NULL) +
  scale_x_continuous(labels = percent_format(accuracy = 1),
                     limits = c(0, 1), expand = c(0.01, 0.01)) +
  scale_y_continuous(labels = percent_format(accuracy = 1),
                     limits = c(0, 1), expand = c(0.01, 0.01)) +
  coord_equal() +
  labs(x = expression("Observed " * Delta * "p(establishment),  2II − 2V"),
       y = expression("Model-implied " * Delta * "p"),
       subtitle = "B   Observed vs model-implied establishment contrast (dashed = 1:1)") +
  base_theme +
  theme(legend.position = "top", legend.justification = "left",
        legend.margin = margin(0, 0, -2, 0),
        axis.text.x = element_text(size = 8),
        plot.subtitle = element_text(face = "bold", size = 10))

## ============================================================================
## Panel C — introduction sample sizes per window x region x genotype
## ============================================================================
nsize_lab <- nsize %>%
  mutate(lab = ifelse(thin,
                      sprintf("%d*\n(%.2f/tree)", n_intros, per_tree),
                      sprintf("%d\n(%.2f/tree)", n_intros, per_tree)))

pC <- ggplot(nsize_lab, aes(x = window, y = Region, fill = log10(n_intros))) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_tile(data = subset(nsize_lab, thin), fill = NA,
            colour = "#C2185B", linewidth = 1.1) +
  geom_text(aes(label = lab), size = 2.5, colour = "grey10") +
  facet_wrap(~ Genotype, nrow = 1) +
  scale_fill_gradient(low = "#F2F6FB", high = "#80B1D3",
                      name = expression(log[10]~n)) +
  scale_y_discrete(limits = rev(region_order),
                   labels = function(x) sub(" Vietnam$", "", x)) +
  labs(x = NULL, y = NULL,
       subtitle = "C   Introductions entering each calibration (pooled over 1000 trees; * = thin, red box)") +
  base_theme +
  theme(legend.position = "right",
        panel.grid = element_blank(),
        plot.subtitle = element_text(face = "bold", size = 10))

## ============================================================================
## Compose
## ============================================================================
cap <- str_wrap(paste0(
  "Sensitivity of the renewal-model establishment contrast to the analysis ",
  "start year. The full window (intro_year >= ", min_year, ") is the PRIMARY ",
  "analysis; 2017+ and 2019+ recalibrate the model on progressively more recent ",
  "introduction cohorts. Restricting to 2017+ sharpens the 2II>2V establishment ",
  "contrast but at a much worse calibration fit, and 2019+ leaves the Northern/",
  "Central/Southern ordering intact; however the 2019+ Central 2II cohort is ",
  "critically thin (n = 23 pooled, ~0.02 introductions/tree, flagged) so its ",
  "near-certain establishment is not reliably estimated. The persistent finding ",
  "across windows is that 2II out-establishes 2V in every region, most strongly ",
  "in the North."), width = 150)

fig <- (pA / pB / pC) +
  plot_layout(heights = c(1.0, 1.15, 0.8)) +
  plot_annotation(
    title = "Supplementary Figure — establishment contrast across introduction-cohort windows",
    caption = cap,
    theme = theme(plot.title = element_text(face = "bold", size = 12),
                  plot.caption = element_text(hjust = 0, size = 7.5,
                                              colour = "grey30")))

OUT <- file.path(ROOT, "figure4_supp_window.png")
ggsave(OUT, fig, width = 10.5, height = 12, dpi = 300, bg = "white")
message("Wrote ", OUT)
