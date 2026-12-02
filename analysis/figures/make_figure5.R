## Supplementary figure 12 (was the draft Figure 5) — can anything other than a
## genotype effect explain the establishment gap? Panel letters in the output:
## A = A, B = B, C = D below, D = E below; panel C below goes to Supp 10.
##  A. Counterfactual with no genotype effect (beta_geno = 0), nothing recalibrated:
##     simulated establishment contrast against DENV-2V starting susceptibility,
##     for all five climate-lag pairings. Dashed line = observed contrast.
##  B. Genotype multiplier still needed when beta_geno is re-fitted at each
##     starting susceptibility (alpha and k fixed at the primary fit).
##  C. Genotype multiplier re-fitted across the alpha x k grid it cannot be
##     separated from (starting susceptibility 1).
##  D. Region-specific counterfactual (beta_geno = 0): each region's DENV-2V
##     starts at 1 - its seroprevalence ceiling (central, generous); observed vs
##     simulated establishment contrast with introductions pooled across trees,
##     95% interval from resampling trees.
##  E. Shared serotype immunity: DENV-2II starts at 1 - phi, beta_geno re-fitted.
## Shading in A and B: starting susceptibilities consistent with DENV-2
## seroprevalence (ceilings per region, results_immsens_v2).

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(patchwork); library(readr); library(scales)
})
ROOT <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_plots"
RES  <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/renv_pipeline/results"
setwd(ROOT)
source("_theme_nc.R")
base_theme <- nc_theme()

cf   <- read_csv(file.path(RES, "counterfactual_no_genotype_effect_daily.csv"), show_col_types = FALSE)
bs   <- read_csv(file.path(RES, "beta_sensitivity_daily.csv"), show_col_types = FALSE)
reg  <- read_csv(file.path(RES, "fig5_region_counterfactual_daily.csv"), show_col_types = FALSE)
shr  <- read_csv(file.path(RES, "fig5_shared_immunity_daily.csv"), show_col_types = FALSE)
ceil <- read_csv("../data_for_renweal/results_immsens_v2/tables/plausible_phi_ceiling.csv", show_col_types = FALSE) %>%
  transmute(region = sub("_Vietnam", "", region), s0 = 1 - phi_ceiling)

observed  <- cf$lor_observed[1]
PRIMARY   <- "T4_P6"
s0_floor  <- min(ceil$s0)                       # most immunity any region could plausibly have
x_scale   <- scale_x_reverse(breaks = c(1, 0.8, 0.6, 0.4), labels = lab_num,
                             expand = expansion(mult = c(0.06, 0.06)))
plausible <- annotate("rect", xmin = 1.02, xmax = s0_floor, ymin = -Inf, ymax = Inf,
                      fill = "grey93", colour = NA)
ceiling_marks <- list(
  geom_segment(data = ceil, aes(x = s0, xend = s0, y = -Inf, yend = Inf),
               inherit.aes = FALSE, colour = "grey70", linewidth = 0.25, linetype = "dotted"))

## ----- A: no genotype effect -------------------------------------------------
cfA <- cf %>% filter(beta_geno == 0)
pA <- ggplot(cfA, aes(s0_2V, lor_sim)) +
  plausible + ceiling_marks +
  geom_hline(yintercept = observed, colour = REFERENCE, linetype = "dashed", linewidth = 0.4) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.25) +
  geom_line(data = filter(cfA, lag_pair != PRIMARY), aes(group = lag_pair),
            colour = "grey70", linewidth = 0.3) +
  geom_linerange(data = filter(cfA, lag_pair == PRIMARY), aes(ymin = lor_q025, ymax = lor_q975),
                 colour = TSUI[["slate"]], linewidth = 0.5) +
  geom_line(data = filter(cfA, lag_pair == PRIMARY), colour = TSUI[["slate"]], linewidth = 0.6) +
  geom_point(data = filter(cfA, lag_pair == PRIMARY), shape = 21, fill = TSUI[["slate"]],
             colour = "black", stroke = NC_POINT_STROKE, size = 2) +
  geom_text(data = ceil, aes(x = s0, y = 2.75, label = region), inherit.aes = FALSE,
            size = COUNT_SIZE, colour = COUNT_COLOUR, angle = 90, hjust = 1, vjust = -0.4) +
  annotate("text", x = 0.97, y = observed, label = "observed", size = COUNT_SIZE,
           colour = REFERENCE, hjust = 0, vjust = -0.5) +
  x_scale +
  scale_y_continuous(labels = lab_num, limits = c(-0.8, 2.8)) +
  labs(x = expression("DENV-2V starting susceptibility, " * S[0]),
       y = "Establishment contrast, 2II − 2V\n(log-odds, no genotype effect)") +
  base_theme

## ----- B: genotype multiplier still needed -----------------------------------
bsB <- bs %>% filter(set == "susceptibility")
pB <- ggplot(bsB, aes(s0_2V, exp_beta_geno)) +
  plausible + ceiling_marks +
  geom_hline(yintercept = 1, colour = "grey60", linewidth = 0.25) +
  geom_line(colour = HIGHLIGHT, linewidth = 0.6) +
  geom_point(shape = 21, fill = HIGHLIGHT, colour = "black", stroke = NC_POINT_STROKE, size = 2) +
  geom_text(aes(label = sprintf("%.1f×", exp_beta_geno)), size = COUNT_SIZE,
            colour = COUNT_COLOUR, vjust = -1.1) +
  annotate("text", x = 0.42, y = 1, label = "no genotype effect", size = COUNT_SIZE,
           colour = COUNT_COLOUR, hjust = 1, vjust = -0.5) +
  x_scale +
  scale_y_continuous(limits = c(0, 5.6), breaks = c(0, 1, 2, 3, 4, 5), labels = lab_num) +
  labs(x = expression("DENV-2V starting susceptibility, " * S[0]),
       y = expression("Genotype multiplier, exp(" * beta[geno] * ")")) +
  base_theme

## ----- C: alpha x k -----------------------------------------------------------
bsC <- bs %>% filter(set == "alpha_k") %>%
  mutate(alpha_f = factor(sprintf("%.2f", alpha)), k_f = factor(k))
prim <- bsB %>% filter(s0_2V == 1)
pC <- ggplot(bsC, aes(k_f, alpha_f, fill = exp_beta_geno)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.1f", exp_beta_geno),
                colour = exp_beta_geno > 20), size = pt6, show.legend = FALSE) +
  scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "white")) +
  scale_fill_gradientn(colours = RAMP_SEQUENTIAL, trans = "log10", name = expression(exp(beta[geno])),
                       breaks = c(3, 10, 30, 90), labels = lab_num) +
  labs(x = "Dispersion, k", y = expression("Baseline scale, " * alpha)) +
  coord_equal() +
  base_theme +
  theme(legend.position = "right", legend.key.height = unit(14, "pt"), legend.key.width = unit(6, "pt"))

## ----- D: region-specific counterfactual --------------------------------------
SCEN <- c(observed = "Observed", none = "No immunity", phi_ceiling = "Seroprevalence ceiling",
          phi_ceiling_generous = "Generous ceiling")
SCEN_PAL <- setNames(c(REFERENCE, "white", TSUI[["slate"]], tint(TSUI[["slate"]], 0.55)), SCEN)
regD <- reg %>%
  select(region, scenario, median = pooled_sim, lo = pooled_sim_q025, hi = pooled_sim_q975, share_of_observed = pooled_share) %>%
  bind_rows(reg %>% distinct(region, median = pooled_obs, lo = pooled_obs_q025, hi = pooled_obs_q975) %>% mutate(scenario = "observed")) %>%
  mutate(scenario = factor(SCEN[scenario], SCEN), region = factor(region, c("Northern", "Central", "Southern")))
nD <- reg %>% distinct(region, n_per_tree_2II, n_per_tree_2V) %>%
  mutate(region = factor(region, levels(regD$region)), lab = sprintf("%g / %g", n_per_tree_2II, n_per_tree_2V))
dodge <- position_dodge(width = 0.7)
pD <- ggplot(regD, aes(region, median, fill = scenario)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.25) +
  geom_linerange(aes(ymin = lo, ymax = hi, colour = scenario), position = dodge, linewidth = 0.5, show.legend = FALSE) +
  geom_point(position = dodge, shape = 21, colour = "black", stroke = NC_POINT_STROKE, size = 2) +
  geom_text(aes(y = hi, label = ifelse(scenario %in% SCEN[c("phi_ceiling", "phi_ceiling_generous")],
                                        minus(sprintf("%.0f%%", 100 * share_of_observed)), "")),
            position = dodge, size = COUNT_SIZE, colour = COUNT_COLOUR, vjust = -0.6) +
  geom_text(data = nD, aes(region, -0.55, label = lab), inherit.aes = FALSE, size = COUNT_SIZE, colour = COUNT_COLOUR) +
  scale_fill_manual(values = SCEN_PAL, name = NULL) +
  scale_colour_manual(values = replace(SCEN_PAL, "No immunity", "grey60")) +
  scale_y_continuous(labels = lab_num, limits = c(-0.6, 2.25), breaks = seq(0, 2, 0.5)) +
  labs(x = NULL, y = "Establishment contrast, 2II − 2V\n(log-odds, pooled across trees)") +
  base_theme +
  theme(legend.position = "right")

## ----- E: shared serotype immunity --------------------------------------------
pE <- ggplot(shr, aes(s0_2II, exp_beta_geno)) +
  geom_hline(yintercept = 1, colour = "grey60", linewidth = 0.25) +
  geom_line(colour = HIGHLIGHT, linewidth = 0.6) +
  geom_point(shape = 21, fill = HIGHLIGHT, colour = "black", stroke = NC_POINT_STROKE, size = 2) +
  geom_text(aes(label = sprintf("%.1f×", exp_beta_geno)), size = COUNT_SIZE,
            colour = COUNT_COLOUR, vjust = -1.1) +
  scale_x_reverse(breaks = shr$s0_2II, labels = lab_num, expand = expansion(mult = 0.08)) +
  scale_y_continuous(limits = c(0, 7.6), breaks = 0:7, labels = lab_num) +
  labs(x = expression("DENV-2II starting susceptibility, " * S[0]),
       y = expression("Genotype multiplier, exp(" * beta[geno] * ")")) +
  base_theme

## ----- Compose ----------------------------------------------------------------
## Supplementary figure 12. The alpha x k grid (panel C above) is shown once, in
## Supplementary figure 10, so it is not composed here.
OUT <- "Supplementary_Figures_Final"
fig <- ((pA | pB) + plot_layout(widths = c(1.15, 1))) / ((pD | pE) + plot_layout(widths = c(1.9, 1))) +
  plot_annotation(tag_levels = NC_TAG_LEVELS) & nc_tag_theme()
S12_HEIGHT <- 140 / 25.4
ggsave(file.path(OUT, "12_no_genotype_counterfactual.pdf"), fig, width = NC_FIG_WIDTH, height = S12_HEIGHT,
       device = cairo_pdf, bg = "white")
ggsave(file.path(OUT, "12_no_genotype_counterfactual.png"), fig, width = NC_FIG_WIDTH, height = S12_HEIGHT,
       dpi = 300, bg = "white")
write_csv(bind_rows(cfA %>% mutate(panel = "A"), bsB %>% mutate(panel = "B"),
                    reg %>% mutate(panel = "C"), shr %>% mutate(panel = "D")),
          file.path(OUT, "12_no_genotype_counterfactual_sourcedata.csv"))
cat("Saved Supplementary figure 12\n")
