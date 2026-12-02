## Figure 4 — Renewal-equation decomposition of DENV-2II/2V replacement
##  (using the SIMPLE renewal-model output)
##
##   A. Renewal model framework (schematic)
##   B. Model-estimated establishment probability by genotype × region
##   C. Model-estimated amplification (cumulative infections | established)
##   D. Decomposition of the DENV-2II establishment advantage
##      (environmental opportunity + residual genotype/susceptibility +
##       unexplained), via timing counterfactual and calibrated parameters
##   E. Model fit to observed establishment contrasts
##   F. Robustness to establishment threshold

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(ggpubr)
  library(stringr); library(scales); library(patchwork); library(purrr)
  library(readr); library(png); library(grid)
})

ROOT  <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_plots"
F2DIR <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/figure_2_data_newbeast"   # 2026-12-02: new GLM-DTA introductions, 2,700 trees
## FINAL renewal-model outputs (v4_1): establishment-only tree-balanced
## calibration, probability-weighted conditional amplification, population-
## weighted R_env; audit-corrected (2026-07).
SDIR  <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal/results_newbeast_final/tables"  # renewal re-run on the new introductions
## results_newbeast_final is the daily-climate refit re-run (refit_daily_newbeast on
## bio-lp-dl02) with ONLY the posterior introductions changed; same engine, same daily
## R_env, same calibration settings as the results_daily_final that this figure used before.
setwd(ROOT)

FONT <- "sans"

## ----- Palettes / theme -----------------------------------------------------
source("_theme_nc.R")
source("_save_nc.R")   # cairo_pdf writes nothing in this R install
base_theme <- nc_theme()
# Region names as used in every figure.
REGION_COMPASS <- c(Northern_Vietnam = "Northern", Central_Vietnam = "Central", Southern_Vietnam = "Southern", "Northern Vietnam" = "Northern", "Central Vietnam" = "Central", "Southern Vietnam" = "Southern")
geno_pal <- GENO_PAL    # sourced from _theme_nc.R
geno_shape <- GENO_SHAPE
region_order <- c("Northern Vietnam", "Central Vietnam", "Southern Vietnam")
region_map_lookup <- c(Southern_Vietnam = "Southern Vietnam",
                       Central_Vietnam  = "Central Vietnam",
                       Northern_Vietnam = "Northern Vietnam")
# Two-component decomposition.  The earlier "Unexplained" category is dropped
# because it is +0 pp by construction (total − env − resid reduces to zero on
# the probability scale); any genuine model–data residual is exposed in
# Panel E (model-fit), not in Panel D.
component_pal <- c(
  "Environmental opportunity"              = COMPONENT_LIGHT,
  "Residual genotype/susceptibility advantage" = COMPONENT_DARK
)

geno_to_label <- function(x) {
  factor(paste0("DENV-", x), levels = names(geno_pal))
}
region_to_label <- function(x) {
  factor(region_map_lookup[x], levels = region_order)
}

## ============================================================================
## Panel A — Renewal-model framework
## Drawn in ggplot as a vector, left to right:
##   introduction -> R_eff (four inputs beneath) -> renewal process -> outcomes.
## Coordinates are on a 100 x 30 canvas.  The two parenthetical notes from the
## old PNG ("nuisance scaling parameter", "residual multiplier") belong in the
## caption.
## ============================================================================
sch_box <- function(x0, x1, y0, y1, fill = "grey96")
  annotate("rect", xmin = x0, xmax = x1, ymin = y0, ymax = y1,
           fill = fill, colour = "black", linewidth = 0.25)
sch_arrow <- function(x, y, xend, yend)
  annotate("segment", x = x, y = y, xend = xend, yend = yend, linewidth = 0.3,
           colour = "black",
           arrow = arrow(length = unit(3, "pt"), type = "closed"))
sch_head <- function(x, y, label)
  annotate("text", x = x, y = y, label = label, fontface = "bold",
           size = pt6, colour = "black", lineheight = 0.9, family = NC_FONT)
sch_plain <- function(x, y, label)
  annotate("text", x = x, y = y, label = label, size = pt6, colour = "black",
           lineheight = 0.95, family = NC_FONT)
sch_math <- function(x, y, label, size = pt6)
  annotate("text", x = x, y = y, label = label, parse = TRUE, size = size,
           colour = "black", family = NC_FONT)

## Two type styles only: 6 pt bold headings, 6 pt regular text and maths.
inp_w  <- 10.75                              # four input boxes span the R_eff box
inp_x  <- 16 + (0:3) * (inp_w + 1)
inp_cx <- inp_x + inp_w / 2
inp_head <- c("Baseline\ntransmission\nscale", "Environmental\nsuitability",
              "Genotype-\nassociated\nterm", "Susceptible\nfraction")
inp_math <- c("alpha", "R[env*','*t]", "exp(beta[geno]*I['2II'])", "S[t]")

pA <- ggplot() +
  # 1 introduction
  sch_box(0, 13, 16, 27) +
  sch_head(6.5, 23.6, "Inferred\nintroduction") +
  sch_math(6.5, 18.6, "'region'~italic(r)*','~'week'~tau") +
  sch_arrow(13, 21.5, 16, 21.5) +
  # 2 effective reproduction number and its four inputs
  sch_box(16, 62, 16, 27) +
  sch_math(39, 21.5,
           "R[eff*','*t] == alpha %*% R[env*','*t] %*% exp(beta[geno]*I['2II']) %*% S[t]") +
  lapply(seq_along(inp_x), function(i) list(
    sch_box(inp_x[i], inp_x[i] + inp_w, 0.5, 12.5, fill = "white"),
    sch_head(inp_cx[i], 8.6, inp_head[i]),
    sch_math(inp_cx[i], 2.8, inp_math[i]),
    sch_arrow(inp_cx[i], 12.5, inp_cx[i], 16))) +
  sch_arrow(62, 21.5, 66, 21.5) +
  # 3 renewal process (same height as the other top-row boxes)
  sch_box(66, 81, 16, 27) +
  sch_head(73.5, 25.1, "Renewal process") +
  sch_math(73.5, 21.6, "mu[t] == R[eff*','*t] %*% lambda[t]") +
  sch_math(73.5, 18.2, "I[t] %~% NegBin(mu[t]*','~k)") +
  # 4 outcomes
  sch_arrow(81, 23, 84.5, 23) +
  sch_arrow(81, 19, 84.5, 8) +
  sch_box(84.5, 100, 17, 29) +
  sch_head(92.25, 26.4, "Establishment") +
  sch_plain(92.25, 21.3, "Persistence \u2265 6 weeks\nand cumulative\ninfections \u2265 5") +
  sch_box(84.5, 100, 1, 13) +
  sch_head(92.25, 10.5, "Amplification") +
  sch_plain(92.25, 5.4, "Cumulative infections\namong established\nlineages") +
  coord_cartesian(xlim = c(0, 100), ylim = c(0, 30), expand = FALSE, clip = "off") +
  theme_void() +
  theme(plot.margin = margin(2, 2, 6, 2))

## ============================================================================
## Panel B — Model-estimated establishment probability
## (Identification / nuisance-scale caveat lives in the manuscript legend.)
## ============================================================================
estab <- read.csv(file.path(SDIR, "establishment_latent_by_region_genotype.csv"),
                  stringsAsFactors = FALSE) %>%
  transmute(Genotype = geno_to_label(genotype),
            Region   = region_to_label(region),
            p_mean   = mean_p,
            p_lo95   = q025,
            p_hi95   = q975) %>%
  # Approximate 50% interval as mean ± 0.5 × (95%-half-width)
  mutate(half_95 = (p_hi95 - p_lo95) / 2,
         p_lo50  = pmax(0, p_mean - 0.5 * half_95),
         p_hi50  = pmin(1, p_mean + 0.5 * half_95))

pos_dodge <- position_dodge(width = 0.55)

pB <- ggplot(estab, aes(x = Region, y = p_mean,
                        colour = Genotype, group = Genotype)) +
  geom_linerange(aes(ymin = p_lo95, ymax = p_hi95),
                 position = pos_dodge, linewidth = 0.45) +
  geom_linerange(aes(ymin = p_lo50, ymax = p_hi50),
                 position = pos_dodge, linewidth = 1.6) +
  geom_point(aes(fill = Genotype),
             position = pos_dodge,
             shape = 21, size = 3.4, stroke = NC_POINT_STROKE, colour = "grey15") +
  scale_fill_manual(values = geno_pal, name = NULL) +
  scale_colour_manual(values = geno_pal, guide = "none") +
  scale_y_continuous(labels = percent_format(accuracy = 1),
                     limits = c(0, 1),
                     expand = expansion(mult = c(0, 0.05))) +
  scale_x_discrete(labels = function(x) unname(REGION_COMPASS[x])) +
  labs(x = NULL, y = "Pr(establishment)") +
  base_theme +
  theme(legend.position = "top", legend.justification = "left",
        legend.margin = margin(0, 0, -2, 0))

## ============================================================================
## Panel C — Model-estimated amplification (probability-weighted conditional
##  estimand): within each posterior tree x genotype x region we pool established
##  simulation replicates across introductions and take the mean log10 cumulative
##  infections (plotted here as the geometric mean, 10^mean(log10 C), on a log10
##  axis; CIs are the per-tree quantiles).  Amplification did NOT enter the
##  primary calibration objective (establishment-only) — it is an external
##  validation quantity, and the model overstates its magnitude relative to the
##  observed descendant-taxa contrast (Fig 3c), so it is reported qualitatively.
##  The y-axis is the LATENT per-lineage cumulative infections, distinct from the
##  observed descendant-taxa expansion in Fig 3c by the rho*C observation model.
## ============================================================================
amp <- read.csv(file.path(SDIR, "amplification_conditional_by_region_genotype.csv"),
                stringsAsFactors = FALSE) %>%
  transmute(Genotype = geno_to_label(genotype),
            Region   = region_to_label(region),
            # Geometric mean on linear scale = 10^mean(log10 C); plotted on
            # log10 axis below.  CIs come straight from the per-tree
            # quantiles of log10(C).
            p_mean   = 10 ^ mean_log10_C,
            p_lo95   = 10 ^ q025,
            p_hi95   = 10 ^ q975) %>%
  mutate(half_95_log10 = (log10(p_hi95) - log10(p_lo95)) / 2,
         p_lo50 = 10 ^ (log10(p_mean) - 0.5 * half_95_log10),
         p_hi50 = 10 ^ (log10(p_mean) + 0.5 * half_95_log10))

pC <- ggplot(amp, aes(x = Region, y = p_mean,
                      colour = Genotype, group = Genotype)) +
  geom_linerange(aes(ymin = p_lo95, ymax = p_hi95),
                 position = pos_dodge, linewidth = 0.45) +
  geom_linerange(aes(ymin = p_lo50, ymax = p_hi50),
                 position = pos_dodge, linewidth = 1.6) +
  geom_point(aes(fill = Genotype),
             position = pos_dodge,
             shape = 21, size = 3.4, stroke = NC_POINT_STROKE, colour = "grey15") +
  scale_fill_manual(values = geno_pal, name = NULL) +
  scale_colour_manual(values = geno_pal, guide = "none") +
  scale_y_log10(labels = label_comma(),
                breaks = c(10, 30, 100, 300, 1000, 3000, 10000),
                expand = expansion(mult = c(0.05, 0.10))) +
  scale_x_discrete(labels = function(x) unname(REGION_COMPASS[x])) +
  labs(x = NULL,
       y = "Cumulative infections per established lineage\n(geometric mean, log₁₀; latent)") +
  base_theme +
  theme(legend.position = "top", legend.justification = "left",
        legend.margin = margin(0, 0, -2, 0))

## ============================================================================
## Panel D — Decomposition of the DENV-2II establishment advantage
##   Per region, decompose total Δ log-odds(establishment, 2II−2V) into:
##     • Environmental opportunity = logit(p_2II,actual) − logit(p_2II,2V-timing)
##                                   (gain that 2II's seasonal timing buys it)
##     • Residual genotype/susceptibility advantage = β_geno (calibrated)
##     • Unexplained = total − (env + residual genotype)
##
##   Total per region is approximated from the renewal-model establishment
##   probabilities (panel B), Δlogit(p) = logit(p_2II) − logit(p_2V).
## ============================================================================
## β_geno is read here for any downstream use (none on the plot itself —
## see manuscript legend for the value and interpretation).
calib <- read.csv(file.path(SDIR, "calibrated_parameters.csv"),
                  stringsAsFactors = FALSE)
beta_geno_cal <- calib %>% filter(parameter == "beta_geno") %>% pull(value)

# v4_1 timing summary is already wide (factual / season-only CF / full CF / 2V).
# The FULL year+week counterfactual (p_2II_full_cf) is the analogue of the v3
# swap-both "2V-timing" scenario, so it drives the environmental-opportunity
# component here; the season-only counterfactual is reported in the manuscript.
timing_wide <- read.csv(file.path(SDIR, "timing_counterfactual_summary.csv"),
                        stringsAsFactors = FALSE) %>%
  transmute(Region      = region_to_label(region),
            p2II_actual = p_2II_factual,
            p2II_2Vtime = p_2II_full_cf,
            p2V_actual  = p_2V)

logit  <- function(p) log(p / (1 - p))
expit  <- function(x) 1 / (1 + exp(-x))

## Two-component decomposition on the Δp(establishment) scale:
##   Total Δp = p_2II_actual − p_2V_actual            (the genotype contrast)
##   Env_Δp   = p_2II_actual − p_2II_2V-timing        (timing-driven gain)
##   Resid_Δp = p_2II_2V-timing − p_2V_actual         (genotype + everything else)
## By construction env_dp + resid_dp = total_dp, so we plot those two
## components side-by-side and let the diamond (total) confirm the sum.  Any
## model–data residual lives in Panel E, not here.
decomp <- timing_wide %>%
  mutate(total_dp = p2II_actual - p2V_actual,
         env_dp   = p2II_actual - p2II_2Vtime,
         resid_dp = p2II_2Vtime - p2V_actual) %>%
  mutate(Region = factor(Region, levels = region_order))

# TASK 4 guard: the two stacked components must reconstruct the diamond exactly.
# (Telescoping identity; also fails loudly if the three p-values ever come from
# mismatched aggregations.)  timing_counterfactual is now per-tree-then-mean,
# matching establishment_by, so the diamond reconciles with Panel B.
stopifnot(all(abs((decomp$env_dp + decomp$resid_dp) - decomp$total_dp) < 1e-9))

decomp_long <- decomp %>%
  select(Region,
         `Environmental opportunity`              = env_dp,
         `Residual genotype/susceptibility advantage` = resid_dp) %>%
  pivot_longer(-Region, names_to = "Component", values_to = "value") %>%
  mutate(Component = factor(Component, levels = names(component_pal)))

total_pts <- decomp %>% transmute(Region, total = total_dp)

# --- AUDIT: lock Fig 4D decomposition numbers (env / residual / net, pp) -------
dir.create("audit_text_numbers", showWarnings = FALSE)
write.csv(
  decomp %>% transmute(Region,
                       env_pp      = round(env_dp   * 100),
                       residual_pp = round(resid_dp * 100),
                       net_pp      = round(total_dp * 100)),
  "audit_text_numbers/fig4D_decomposition.csv", row.names = FALSE)

pos_d <- position_dodge(width = 0.78)

decomp_long <- decomp_long %>%
  mutate(value_lbl = ifelse(abs(value * 100) < 0.5, "≈0 pp",
                            minus(sprintf("%+.0f pp", value * 100))))

# Labels sit above whichever is higher, the bar or the total diamond, so the
# diamond never covers a number.
lbl_gap <- max(abs(decomp_long$value)) * 0.10
decomp_long <- decomp_long %>%
  left_join(total_pts %>% select(Region, total), by = "Region") %>%
  ## Both component labels previously sat at the SAME height (max(value, total)),
  ## so where one component is near zero the dodged labels overlapped and read as
  ## one string (e.g. "~0 pp11 pp" in Southern). Stagger them vertically.
  mutate(lbl_y = ifelse(value >= 0, pmax(value, total) + lbl_gap, value - lbl_gap * 0.5),
         lbl_y = lbl_y + ifelse(value >= 0 &
                                Component == "Environmental opportunity",
                                lbl_gap * 2.1, 0))

pD <- ggplot(decomp_long, aes(x = Region, y = value, fill = Component)) +
  geom_hline(yintercept = 0, colour = "grey15", linewidth = 0.6) +
  # Side-by-side contributions; diamond confirms env + residual = total.
  geom_col(width = 0.72, position = pos_d,
           colour = BAR_OUTLINE, linewidth = 0.25, alpha = 0.92) +
  geom_text(aes(label = value_lbl, y = lbl_y, vjust = ifelse(value >= 0, 0, 1)),
            position = pos_d,
            size = pt5, colour = COUNT_COLOUR) +
  # Diamond = total Δp (renewal-model implied contrast)
  geom_point(data = total_pts,
             aes(x = Region, y = total, shape = "Total (2II \u2212 2V)"),
             inherit.aes = FALSE,
             fill = "white", colour = "grey10", size = 3, stroke = 0.4) +
  scale_shape_manual(values = 23, name = NULL, guide = guide_legend(order = 2)) +   # diamond in the key
  scale_fill_manual(values = component_pal, name = NULL,
                    # wrapped so the key is no wider than the panel
                    labels = function(x) sub("/susceptibility", "/\nsusceptibility", x, fixed = TRUE),
                    guide = guide_legend(ncol = 1, order = 1)) +
  scale_y_continuous(labels = lab_pct,
                     expand = expansion(mult = c(0.08, 0.12))) +
  scale_x_discrete(labels = function(x) unname(REGION_COMPASS[x])) +
  labs(x = NULL,
       y = expression(Delta * "p(establishment),  2II − 2V")) +
  base_theme +
  theme(legend.position = "top", legend.justification = "left",
        legend.box = "vertical", legend.box.just = "left", legend.spacing.y = unit(3, "pt"),
        legend.key.spacing.y = unit(2, "pt"),   # room for the two-line key label
        legend.margin = margin(0, 0, -2, 0))

## ============================================================================
## Panel E — Model fit to observed establishment contrasts
##   Observed: phylogenetic tree-derived contrast (tree_contrast_summary)
##   Model-implied: per-region logit(p_2II) − logit(p_2V) from panel B
## ============================================================================
# Observed per-region establishment contrast is built directly from the
# posterior introductions below (proxy: ntaxa >= 2, matching the primary
# calibration target); the model-implied contrast comes from Panel B.

# Per-region: convert model logits back to Δp
implied <- estab %>%
  group_by(Region) %>%
  summarise(p_2II = p_mean[Genotype == "DENV-2II"],
            p_2V  = p_mean[Genotype == "DENV-2V"],
            .groups = "drop") %>%
  mutate(delta_p   = p_2II - p_2V,
         delta_lor = logit(p_2II) - logit(p_2V))

# Observed per-region Δp: use empirical p_est(ntaxa≥2) from raw posterior data.
# Threshold is ntaxa>=2 to match the calibration establishment target
# (obs_estab = mean(ntaxa >= 2)); was ntaxa>=3, which over-stated the contrast.
intro_post <- function(path, label) {
  read.delim(path, stringsAsFactors = FALSE) %>%
    filter(!is.na(tmrca), tmrca > 1900, ntaxa >= 1,
           target_location %in% names(region_map_lookup)) %>%
    transmute(posterior_sample,
              Genotype = label,
              Region   = factor(region_map_lookup[target_location],
                                levels = region_order),
              ntaxa)
}
intro <- bind_rows(
  intro_post(file.path(F2DIR, "posterior_introductions_2II.tsv"), "DENV-2II"),
  intro_post(file.path(F2DIR, "posterior_introductions_2V.tsv"),  "DENV-2V")
) %>% mutate(Genotype = factor(Genotype, levels = names(geno_pal)))

per_tree_est <- intro %>%
  group_by(Genotype, Region, posterior_sample) %>%
  summarise(p_est = mean(ntaxa >= 2), .groups = "drop")
per_tree_delta <- per_tree_est %>%
  pivot_wider(names_from = Genotype, values_from = p_est) %>%
  mutate(delta = `DENV-2II` - `DENV-2V`)
obs_summary <- per_tree_delta %>%
  group_by(Region) %>%
  summarise(obs_mean = mean(delta, na.rm = TRUE),
            obs_lo   = quantile(delta, 0.025, na.rm = TRUE),
            obs_hi   = quantile(delta, 0.975, na.rm = TRUE),
            .groups = "drop")

calib_df <- obs_summary %>%
  left_join(implied %>% select(Region, implied_delta = delta_p),
            by = "Region")

# --- AUDIT: lock Fig 4E validation numbers (observed vs model-implied Dp) ------
dir.create("audit_text_numbers", showWarnings = FALSE)
write.csv(
  calib_df %>% transmute(Region,
                         observed_dp    = round(obs_mean, 3),
                         observed_lo    = round(obs_lo, 3),
                         observed_hi    = round(obs_hi, 3),
                         model_implied_dp = round(implied_delta, 3),
                         model_minus_obs  = round(implied_delta - obs_mean, 3)),
  "audit_text_numbers/fig4E_validation.csv", row.names = FALSE)

## Panel E: observed-vs-implied scatter.
## x = observed Δp (with horizontal 95% CI); y = model-implied Δp.
## Region palette comes from the global REGION_PAL in _theme_nc.R.
region_pt_pal <- REGION_PAL

## Square, data-driven window for panel E: must contain every plotted value,
## including the ends of the observed 95% intervals, and must include 0 so the
## 1:1 line and the sign of each contrast are readable.
pE_vals <- c(calib_df$obs_mean, calib_df$obs_lo, calib_df$obs_hi,
             calib_df$implied_delta, 0)
pE_pad  <- 0.05
pE_lim  <- c(floor((min(pE_vals, na.rm = TRUE) - pE_pad) * 4) / 4,
             ceiling((max(pE_vals, na.rm = TRUE) + pE_pad) * 4) / 4)
pE_breaks <- seq(pE_lim[1], pE_lim[2], by = 0.25)
stopifnot(all(pE_vals >= pE_lim[1] - 1e-9), all(pE_vals <= pE_lim[2] + 1e-9))
message(sprintf("panel E window: %.2f to %.2f", pE_lim[1], pE_lim[2]))

pE <- ggplot(calib_df, aes(x = obs_mean, y = implied_delta, colour = Region)) +
  geom_abline(intercept = 0, slope = 1,
              linetype = "dashed", colour = "grey45", linewidth = 0.45) +
  geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_linerange(aes(xmin = obs_lo, xmax = obs_hi),
                 linewidth = 0.9, alpha = 0.7) +
  geom_point(shape = 21, aes(fill = Region),
             colour = "grey15", size = 3.6, stroke = NC_POINT_STROKE) +
  # Regions are named in the legend; direct labels overlapped each other.
  scale_fill_manual(values = region_pt_pal, name = NULL, labels = function(x) unname(REGION_COMPASS[x]),
                    guide = guide_legend(override.aes = list(size = 2.2))) +
  scale_colour_manual(values = region_pt_pal, guide = "none") +
  scale_x_continuous(labels = percent_format(accuracy = 1), breaks = pE_breaks) +
  scale_y_continuous(labels = percent_format(accuracy = 1), breaks = pE_breaks) +
  ## Window derived from the data, not fixed at 0-0.75. Under the new run
  ## Northern's model-implied dp is -0.031 and Central's OBSERVED dp is -0.098,
  ## so a window starting at 0 hid two of the three regions - and they are the
  ## two where model and observation disagree most (-0.26 and +0.26), leaving a
  ## single well-behaved point that reads as successful validation.
  coord_equal(xlim = pE_lim, ylim = pE_lim, expand = FALSE) +
  labs(x = expression("Observed " * Delta * "p, 2II " - " 2V"),
       y = expression("Model-implied " * Delta * "p")) +
  base_theme +
  ## Was bottom-right, which is now occupied by the Northern point (it only
  ## became visible once the window was widened to include negatives).
  theme(legend.position = "inside", legend.position.inside = c(0.02, 0.98),
        legend.justification = c(0, 1), legend.key.size = unit(7, "pt"),
        legend.spacing.y = unit(0, "pt"))

## ----- Compose -------------------------------------------------------------
## 180 x 115 mm.
##   A  (top, full width)  schematic, drawn as a left-to-right flow
##   B | C | D | E         the four data panels in one row
## One genotype key for the figure, on panel B.
bottom4 <- (pB | (pC + theme(legend.position = "none")) | pD | pE) +
  plot_layout(widths = c(1.2, 1.2, 1.2, 1.3))   # wider E: the square panel gains height
fig <- pA / bottom4 +
  plot_layout(heights = c(1, 1.55)) +
  plot_annotation(
    tag_levels = NC_TAG_LEVELS,
    theme = theme(plot.tag = element_text(face = "bold", size = NC_TAG_SIZE,
                                          colour = "black"))
  ) & nc_tag_theme()   # theme_void() on the schematic dropped the bold tag

F4_HEIGHT <- 115 / 25.4
save_nc(fig, "Figure4", w = NC_FIG_WIDTH, h = F4_HEIGHT)
cat("Saved Figure4.pdf / Figure4.png\n")
