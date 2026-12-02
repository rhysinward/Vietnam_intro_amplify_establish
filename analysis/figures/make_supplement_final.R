## =============================================================================
## make_supplement_final.R
## Canonical supplementary figures — data-driven set: 04,05,06,07,09,10,11.
## Source of record: results_daily_final/ (daily-climate primary run).
## Clean style: NO title/heading/subheading, NO embedded caption, panel letters
## only, identical palette / fonts / point sizes / line widths / theme to the
## main figures. Every figure: PDF + 600-dpi PNG + source-data CSV.
## (01 env, 02 chord, 03 MCC, 08 temporal window come from companion scripts.)
## Observation-model and sampling-tipping analyses are intentionally EXCLUDED.
## =============================================================================
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr)
  library(patchwork); library(scales)
})
source("_theme_nc.R")

TAB    <- "../data_for_renweal/results_daily_final/tables"
TAB_AW <- "../data_for_renweal/results_daily_final_areaweighted/tables"
OUT    <- "Supplementary_Figures_Final"
dir.create(OUT, showWarnings = FALSE)

## Region names as in the main figures (Northern / Central / Southern).
reg_lab <- function(x) {
  out <- ifelse(x == "OVERALL_genotype", "Overall", region_short(gsub("_", " ", x)))
  factor(out, levels = c(region_short(REGION_ORDER), "Overall"))
}
reg_pal_ov <- c(setNames(REGION_PAL, region_short(names(REGION_PAL))), "Overall" = TSUI[["charcoal"]])
tag_theme  <- nc_tag_theme()

## Headline numbers read from the current primary run, not typed in.
.cp <- read.csv(file.path(TAB, "calibrated_parameters.csv"))
PRIMARY_EXP_BETA <- as.numeric(.cp$value[.cp$parameter == "beta_geno_ratio"])
.tc <- read.csv(file.path(TAB, "estimand_tree_contrast_summary.csv"))
PRIMARY_LOR <- .tc$estab_lor_median[.tc$region == "OVERALL_genotype"]

save_supp <- function(p, name, h, w = NC_FIG_WIDTH) {
  ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w, height = h,
         device = cairo_pdf)
  ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h,
         dpi = 300, bg = "white")
  message("  saved ", name)
}
write_src <- function(df, name) {
  write.csv(df, file.path(OUT, paste0(name, "_sourcedata.csv")), row.names = FALSE)
}

## =============================================================================
## 04 — Posterior-tree contrasts (empirical genotype contrast across 1000 trees)
##   a establishment log-odds ratio   b amplification log10 contrast
##   median + 95% range, by region and overall.
## =============================================================================
message("04 posterior-tree contrasts ...")
tc <- read.csv(file.path(TAB, "estimand_tree_contrast_summary.csv")) %>%
  mutate(region = reg_lab(region))
forest_panel <- function(df, ycol, lo, hi, xlab) {
  ggplot(df, aes(y = region, colour = region)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey35",
               linewidth = 0.45) +
    geom_linerange(aes(xmin = .data[[lo]], xmax = .data[[hi]]), linewidth = 0.5) +
    geom_point(aes(x = .data[[ycol]]), shape = 21, fill = "white",
               size = 2, stroke = NC_POINT_STROKE) +
    scale_colour_manual(values = reg_pal_ov, guide = "none") +
    scale_y_discrete(limits = rev(c(region_short(REGION_ORDER), "Overall"))) +
    labs(x = xlab, y = NULL) + nc_theme()
}
F04 <- (forest_panel(tc, "estab_lor_median", "estab_lor_q025", "estab_lor_q975",
                     "Establishment log-odds ratio (DENV-2II − DENV-2V)") /
        forest_panel(tc, "amp_log10_median", "amp_log10_q025", "amp_log10_q975",
                     expression(paste("Amplification ", log[10],
                                      " contrast (DENV-2II − DENV-2V)")))) +
  plot_annotation(tag_levels = NC_TAG_LEVELS) & tag_theme
save_supp(F04, "04_posterior_tree_renewal_contrasts", h = 4.2)
write_src(read.csv(file.path(TAB, "estimand_tree_contrast_summary.csv")),
          "04_posterior_tree_renewal_contrasts")

## =============================================================================
## 05 — Sampled-establishment definition sensitivity
##   LOR (2II−2V) across sampled proxies (>=2/3 taxa, 0/2/3/4/6-week spans).
## =============================================================================
## Source data written by compute_supp_sensitivities.R (TREE-LEVEL estimand:
## per-tree logit(p_2II)-logit(p_2V), median + 95% quantile across trees — the
## same statistic as the main analysis; primary cells reconcile with it).
message("05 sampled-establishment definition sensitivity (tree-level) ...")
sp <- read.csv(file.path(OUT, "05_sampled_establishment_definition_sensitivity_sourcedata.csv"))
sp_lab <- c(n2_d0 = "≥2 taxa", n2_d2 = "≥2 taxa\n≥2 wk", n2_d3 = "≥2 taxa\n≥3 wk",
            n2_d4 = "≥2 taxa\n≥4 wk", n2_d6 = "≥2 taxa\n≥6 wk", n3_d3 = "≥3 taxa\n≥3 wk")
sp <- sp %>% mutate(deflab = factor(sp_lab[definition], levels = sp_lab))
s05a <- ggplot(sp, aes(deflab, lor_median)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey45", linewidth = 0.3) +
  geom_linerange(aes(ymin = lor_q025, ymax = lor_q975), colour = "grey55", linewidth = 0.5) +
  geom_point(aes(fill = primary), shape = 21, colour = "black", size = 2, stroke = NC_POINT_STROKE) +
  geom_text(aes(label = sprintf("%.2f", lor_median)), hjust = -0.4, size = pt5,
            colour = "grey25") +
  scale_fill_manual(values = c(`TRUE` = GENO_PAL[["DENV-2II"]], `FALSE` = "white"),
                    guide = "none") +
  scale_y_continuous(limits = c(0, 3.8), expand = expansion(mult = c(0, 0.05))) +
  labs(x = NULL, y = "Establishment log-odds ratio\n(DENV-2II − DENV-2V), per tree") +
  nc_theme()
spp <- sp %>% select(deflab, `DENV-2II` = p_estab_2II, `DENV-2V` = p_estab_2V) %>%
  pivot_longer(-deflab, names_to = "Genotype", values_to = "p")
s05b <- ggplot(spp, aes(deflab, p, colour = Genotype, group = Genotype)) +
  geom_line(linewidth = 0.5) +
  geom_point(aes(fill = Genotype), shape = 21, colour = "black", size = 2, stroke = NC_POINT_STROKE) +
  scale_colour_manual(values = GENO_PAL, name = NULL) +
  scale_fill_manual(values = GENO_PAL, name = NULL) +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1)) +
  labs(x = NULL, y = "Sampled establishment probability\n(per-tree mean)") +
  nc_theme() + theme(legend.position = "top")
F05 <- (s05a / s05b) + plot_annotation(tag_levels = NC_TAG_LEVELS) & tag_theme
save_supp(F05, "05_sampled_establishment_definition_sensitivity", h = 4.6)

## =============================================================================
## 06 — Epidemiological (latent) establishment threshold sensitivity (TREE-LEVEL)
##   Per-tree LOR (2II−2V) across persistence x cumulative-infection thresholds.
## =============================================================================
message("06 epidemiological establishment threshold sensitivity (tree-level) ...")
sd <- read.csv(file.path(OUT, "06_epidemiological_establishment_threshold_sensitivity_sourcedata.csv"))
sd$cumlab <- factor(paste0("cumulative ≥ ", sd$min_cumul),
                    levels = paste0("cumulative ≥ ", sort(unique(sd$min_cumul))))
F06 <- ggplot(sd, aes(factor(min_weeks), lor_median)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey45", linewidth = 0.3) +
  geom_linerange(aes(ymin = lor_q025, ymax = lor_q975), colour = "grey55", linewidth = 0.5) +
  geom_point(aes(fill = primary), shape = 21, colour = "black", size = 2, stroke = NC_POINT_STROKE) +
  scale_fill_manual(values = c(`TRUE` = GENO_PAL[["DENV-2II"]], `FALSE` = "white"),
                    guide = "none") +
  facet_wrap(~ cumlab, nrow = 1) +
  labs(x = "Minimum persistence (weeks)",
       y = "Establishment log-odds ratio\n(DENV-2II − DENV-2V), per tree") +
  nc_theme()
save_supp(F06, "06_epidemiological_establishment_threshold_sensitivity", h = 3.0)

## =============================================================================
## 07 — Timing counterfactuals
##   Establishment probability by region: DENV-2V, DENV-2II own timing,
##   DENV-2II under DENV-2V season-only and full timing (posterior mean, 95% CI).
## =============================================================================
message("07 timing counterfactuals ...")
tcf <- read.csv(file.path(TAB, "timing_counterfactual_summary.csv"))
tim <- bind_rows(
  data.frame(region = tcf$region, series = "DENV-2V",
             p = tcf$p_2V, lo = tcf$p_2V_lo, hi = tcf$p_2V_hi),
  data.frame(region = tcf$region, series = "DENV-2II (own timing)",
             p = tcf$p_2II_factual, lo = tcf$fac_lo, hi = tcf$fac_hi),
  data.frame(region = tcf$region, series = "DENV-2II (2V season timing)",
             p = tcf$p_2II_season_cf, lo = tcf$sea_lo, hi = tcf$sea_hi),
  data.frame(region = tcf$region, series = "DENV-2II (2V full timing)",
             p = tcf$p_2II_full_cf, lo = tcf$ful_lo, hi = tcf$ful_hi)) %>%
  mutate(region = reg_lab(region),
         series = factor(series, levels = c("DENV-2V", "DENV-2II (own timing)",
                          "DENV-2II (2V season timing)", "DENV-2II (2V full timing)")))
tim_pal <- c("DENV-2V" = unname(GENO_PAL[["DENV-2V"]]),
             "DENV-2II (own timing)" = unname(GENO_PAL[["DENV-2II"]]),
             "DENV-2II (2V season timing)" = tint(HIGHLIGHT, 0.45),
             "DENV-2II (2V full timing)" = TSUI[["darkred"]])
p7a <- ggplot(tim, aes(region, p, colour = series, group = series)) +
  geom_linerange(aes(ymin = lo, ymax = hi),
                 position = position_dodge(width = 0.6), linewidth = 0.5) +
  geom_point(aes(fill = series), shape = 21, colour = "black",
             position = position_dodge(width = 0.6), size = 2, stroke = NC_POINT_STROKE) +
  scale_colour_manual(values = tim_pal, name = NULL) +
  scale_fill_manual(values = tim_pal, name = NULL) +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1)) +
  labs(x = NULL, y = "Establishment probability") +
  nc_theme() + theme(legend.position = "top") +
  guides(colour = guide_legend(nrow = 2), fill = guide_legend(nrow = 2))
## Panel b — the timing EFFECT (counterfactual minus factual) with JOINT 95%
## intervals and a zero line; effect = -(factual - cf), interval = -[cf..fac] q.
eff <- bind_rows(
  data.frame(region = tcf$region, scenario = "DENV-2V season-only timing",
             effect = -tcf$timing_pp_season, lo = -tcf$tps_joint_hi, hi = -tcf$tps_joint_lo),
  data.frame(region = tcf$region, scenario = "DENV-2V full timing",
             effect = -tcf$timing_pp_full, lo = -tcf$tpf_joint_hi, hi = -tcf$tpf_joint_lo)) %>%
  mutate(region = reg_lab(region),
         scenario = factor(scenario, levels = c("DENV-2V season-only timing",
                                                "DENV-2V full timing")))
eff_pal <- c("DENV-2V season-only timing" = tint(HIGHLIGHT, 0.45), "DENV-2V full timing" = TSUI[["darkred"]])
p7b <- ggplot(eff, aes(region, effect, colour = scenario, group = scenario)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey45", linewidth = 0.3) +
  geom_linerange(aes(ymin = lo, ymax = hi),
                 position = position_dodge(width = 0.5), linewidth = 0.5) +
  geom_point(aes(fill = scenario), shape = 21, colour = "black",
             position = position_dodge(width = 0.5), size = 2, stroke = NC_POINT_STROKE) +
  scale_colour_manual(values = eff_pal, name = NULL) +
  scale_fill_manual(values = eff_pal, name = NULL) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(x = NULL, y = "Δ establishment probability\n(counterfactual − factual)") +
  nc_theme() + theme(legend.position = "top")
F07 <- (p7a / p7b) + plot_annotation(tag_levels = NC_TAG_LEVELS) & tag_theme
save_supp(F07, "07_timing_counterfactuals", h = 5.0)
write_src(bind_rows(
  tim %>% transmute(panel = "a_probability", region = as.character(region),
                    series, value = p, lo, hi),
  eff %>% transmute(panel = "b_effect_cf_minus_factual", region = as.character(region),
                    series = scenario, value = effect, lo, hi)),
  "07_timing_counterfactuals")

## =============================================================================
## 09 — Calibration and simulation stability
##   a exp(beta) across 10 posterior-tree subsets (primary 3.79; median 3.45)
##   b calibration target vs fit (establishment fitted; amplification validation)
##   c simulation-replicate convergence of the establishment LOR
## =============================================================================
message("09 calibration and simulation stability ...")
sub <- read.csv(file.path(TAB, "calibration_subset_results.csv"))
prim_beta <- PRIMARY_EXP_BETA; med_beta <- median(sub$exp_beta_geno)
s09a <- ggplot(sub, aes(reorder(factor(subset), exp_beta_geno), exp_beta_geno)) +
  geom_hline(yintercept = prim_beta, colour = GENO_PAL[["DENV-2II"]], linewidth = 0.5) +
  geom_hline(yintercept = med_beta, linetype = "dashed", colour = "grey35",
             linewidth = 0.45) +
  geom_point(shape = 21, fill = "white", colour = "black", size = 2, stroke = NC_POINT_STROKE) +
  annotate("text", x = 1, y = prim_beta, label = sprintf("primary %.2f", prim_beta), hjust = 0,
           vjust = -0.6, size = pt5, colour = GENO_PAL[["DENV-2II"]]) +
  annotate("text", x = 1, y = med_beta, label = sprintf("median %.2f", med_beta), hjust = 0,
           vjust = 1.6, size = pt5, colour = "grey35") +
  labs(x = "Posterior-tree subset",
       y = expression(paste("Genotype term  exp(", beta[geno], ")"))) +
  nc_theme() + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
tvf <- read.csv(file.path(TAB, "calibration_target_vs_fit.csv")) %>%
  mutate(lab = ifelse(grepl("establishment", quantity),
                      "Establishment LOR\n(calibrated)",
                      "Amplification log10\n(external comparison,\nnot fitted)"))
lim <- range(c(tvf$observed_target, tvf$model_implied)) + c(-0.1, 0.25)
s09b <- ggplot(tvf, aes(observed_target, model_implied)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey35",
              linewidth = 0.45) +
  geom_point(aes(fill = role), shape = 21, size = 2, stroke = NC_POINT_STROKE, colour = "black") +
  ggrepel::geom_text_repel(aes(label = lab), size = pt5, colour = "grey25", seed = 1,
                           box.padding = 0.7, min.segment.length = 0) +
  scale_fill_manual(values = c("CALIBRATED" = GENO_PAL[["DENV-2II"]],
                               "VALIDATION (not fitted)" = OTHER_COLOUR), name = NULL) +
  coord_equal(xlim = lim, ylim = lim) +
  labs(x = "Observed (phylogenetic) target", y = "Model-implied") +
  nc_theme() + theme(legend.position = "none")
## Panel c — convergence of the PRIMARY per-tree estimator (per-tree
## logit(p_2II)-logit(p_2V), median across trees) in n_sim; reconciles with the
## full posterior-tree result 2.28 (dashed reference), unlike a pooled estimator.
sc <- read.csv(file.path(OUT, "09_calibration_and_simulation_stability_convergence_sourcedata.csv"))
s09c <- ggplot(sc, aes(factor(n_sim), estab_lor_median)) +
  geom_hline(yintercept = PRIMARY_LOR, linetype = "dashed",
             colour = GENO_PAL[["DENV-2II"]], linewidth = 0.45) +
  geom_point(shape = 21, fill = "white", colour = "black", size = 2, stroke = NC_POINT_STROKE,
             position = position_jitter(width = 0.08, height = 0, seed = 1)) +
  stat_summary(fun = mean, geom = "point", shape = 23, fill = GENO_PAL[["DENV-2II"]],
               colour = "black", size = 2) +
  annotate("text", x = 0.6, y = PRIMARY_LOR, label = sprintf("%.2f", PRIMARY_LOR), hjust = 0, vjust = -0.5,
           size = pt5, colour = GENO_PAL[["DENV-2II"]]) +
  # range follows the data and always includes the full-data reference line
  scale_y_continuous(limits = range(c(sc$estab_lor_median, PRIMARY_LOR)) + c(-0.15, 0.15)) +
  labs(x = "Simulations per introduction",
       y = "Establishment log-odds ratio\n(per-tree median)") +
  nc_theme()
F09 <- (s09a | s09b | s09c) + plot_annotation(tag_levels = NC_TAG_LEVELS) & tag_theme
save_supp(F09, "09_calibration_and_simulation_stability", h = 2.7)
## source data = plotted values from ALL three panels
write_src(bind_rows(
  sub %>% transmute(panel = "a_exp_beta_subsets", label = paste0("subset_", subset),
                    x = NA_real_, y = exp_beta_geno),
  tvf %>% transmute(panel = "b_target_vs_fit", label = quantity,
                    x = observed_target, y = model_implied),
  sc %>% transmute(panel = "c_sim_convergence_pertree",
                   label = paste0("nsim", n_sim, "_rep", rep),
                   x = n_sim, y = estab_lor_median)),
  "09_calibration_and_simulation_stability")

## =============================================================================
## 10 — alpha x k nuisance sensitivity
##   Overall establishment LOR across baseline-scale (alpha) x NB-size (k) grid.
## =============================================================================
message("10 alpha-k nuisance sensitivity ...")
## All 16 cells shown. The alpha=1.5, k=5 cell is a SATURATED BOUNDARY CASE:
## the genotype term reached its upper bound (exp(beta) ~ 400) and could not
## reproduce the establishment target (large target residual) — it is shown
## greyed and labelled, not silently dropped.
nz <- read.csv(file.path(TAB, "nuisance_parameter_sensitivity.csv")) %>%
  mutate(saturated = !target_reachable)
## A: the genotype multiplier needed in each cell (the quantity that moves);
## B: the establishment contrast each cell reproduces (the fit check).
.tile <- function(fill_col, lab_fmt, ramp, name, log = FALSE) {
  ggplot(nz, aes(factor(k), factor(alpha), fill = .data[[fill_col]])) +
    geom_tile(colour = "white", linewidth = 0.6) +
    geom_text(aes(label = sprintf(lab_fmt, .data[[fill_col]]),
                  colour = .data[[fill_col]] > if (log) 20 else Inf), size = pt6, show.legend = FALSE) +
    scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "white")) +
    scale_fill_gradientn(colours = ramp, name = name, trans = if (log) "log10" else "identity",
                         labels = lab_num) +
    labs(x = "Dispersion, k", y = expression("Baseline scale, " * alpha)) +
    coord_equal() + nc_theme() +
    theme(legend.position = "right", legend.key.height = unit(14, "pt"), legend.key.width = unit(6, "pt"))
}
p10a <- .tile("exp_beta_geno", "%.1f", RAMP_SEQUENTIAL, expression(exp(beta[geno])), log = TRUE)
p10b <- .tile("overall_estab_lor", "%.2f", c("white", tint(TSUI[["slate"]], 0.3)), "Fitted\ncontrast")
F10 <- (p10a | p10b) + plot_annotation(tag_levels = NC_TAG_LEVELS) & tag_theme
save_supp(F10, "10_alpha_k_nuisance_sensitivity", h = 3.0)
write_src(nz %>% select(alpha, k, overall_estab_lor, target_reachable, well_fitted,
                        exp_beta_geno, target_residual, saturated),
          "10_alpha_k_nuisance_sensitivity")

## =============================================================================
## 11 — N_eff and environmental-aggregation sensitivity
##   a,b  establishment LOR & amplification contrast across N_eff (2k/5k/10k)
##   c,d  the same under population- vs area-weighted R_env
##   All tree-level (median + 95% quantile). N_eff sweep source data from
##   compute_supp_sensitivities.R (canonical calibrated params, 400-tree subset;
##   N_eff=5000 reconciles with the full-data 2.28 / 0.44).
## =============================================================================
message("11 N_eff + R_env aggregation sensitivity ...")
ne <- read.csv(file.path(OUT, "11_Renv_and_Neff_sensitivity_Neff_sourcedata.csv"))
neff_panel <- function(mid, lo, hi, ylab) {
  ggplot(ne, aes(factor(N_eff), .data[[mid]])) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey45", linewidth = 0.3) +
    geom_linerange(aes(ymin = .data[[lo]], ymax = .data[[hi]]), colour = "grey55", linewidth = 0.5) +
    geom_point(shape = 21, fill = GENO_PAL[["DENV-2II"]], size = 2, stroke = NC_POINT_STROKE, colour = "black") +
    scale_x_discrete(labels = function(x) format(as.integer(x), big.mark = ",")) +
    labs(x = expression(N[eff]), y = ylab) + nc_theme()
}
p11a <- neff_panel("estab_lor_median", "estab_lor_q025", "estab_lor_q975",
                   "Establishment log-odds ratio\n(DENV-2II − DENV-2V)")
p11b <- neff_panel("amp_log10_median", "amp_log10_q025", "amp_log10_q975",
                   expression(atop("Amplification " * log[10] * " contrast",
                                   "(DENV-2II − DENV-2V)")))
pop <- read.csv(file.path(TAB, "estimand_tree_contrast_summary.csv")) %>%
  filter(region == "OVERALL_genotype") %>% mutate(method = "Population-\nweighted")
aw  <- read.csv(file.path(TAB_AW, "estimand_tree_contrast_summary.csv")) %>%
  filter(region == "OVERALL_genotype") %>% mutate(method = "Area-\nweighted")
agg <- bind_rows(pop, aw) %>%
  mutate(method = factor(method, levels = c("Population-\nweighted", "Area-\nweighted")))
agg_panel <- function(mid, lo, hi, xlab) {
  ggplot(agg, aes(.data[[mid]], method)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey45", linewidth = 0.3) +
    geom_linerange(aes(xmin = .data[[lo]], xmax = .data[[hi]]), linewidth = 0.5, colour = "grey55") +
    geom_point(shape = 21, fill = GENO_PAL[["DENV-2II"]], size = 2, stroke = NC_POINT_STROKE, colour = "black") +
    labs(x = xlab, y = NULL) + nc_theme()
}
p11c <- agg_panel("estab_lor_median", "estab_lor_q025", "estab_lor_q975",
                  "Establishment LOR (2II − 2V)")
p11d <- agg_panel("amp_log10_median", "amp_log10_q025", "amp_log10_q975",
                  expression("Amplification " * log[10] * " contrast (2II − 2V)"))
F11 <- (p11a | p11b) / (p11c | p11d) + plot_annotation(tag_levels = NC_TAG_LEVELS) & tag_theme
save_supp(F11, "11_Renv_and_Neff_sensitivity", h = 5.0)
write_src(bind_rows(
  ne %>% transmute(axis = "N_eff", level = as.character(N_eff),
                   estab_lor_median, estab_lor_q025, estab_lor_q975,
                   amp_log10_median, amp_log10_q025, amp_log10_q975),
  agg %>% transmute(axis = "R_env_aggregation", level = gsub("\n", "", method),
                    estab_lor_median, estab_lor_q025, estab_lor_q975,
                    amp_log10_median, amp_log10_q025, amp_log10_q975)),
  "11_Renv_and_Neff_sensitivity")

## =============================================================================
## 08 — Temporal robustness (Full / 2017+ / 2019+), CANONICAL v4_1
##   Establishment recomputed over progressively narrower co-circulation windows.
##   a establishment probability by region x genotype (× = critically thin cohort)
##   b overall establishment log-odds ratio per window (median + 95% range)
##   c introductions entering each calibration (log scale; × = thin)
## =============================================================================
message("08 temporal robustness (canonical v4_1) ...")
WIN  <- c("Full (primary)" = "results_daily_final",
          "2017+"          = "results_daily_y2017",
          "2019+"          = "results_daily_y2019")
rd8  <- function(dir, f) read.csv(file.path("../data_for_renweal", dir, "tables", f))
gl   <- function(f, fn) bind_rows(lapply(names(WIN), function(w) fn(rd8(WIN[[w]], f), w)))
estab8 <- gl("establishment_latent_by_region_genotype.csv", function(d, w)
  transmute(d, window = w, Genotype = paste0("DENV-", genotype),
            region = reg_lab(region), p = mean_p, lo = q025, hi = q975))
n8 <- gl("intro_counts_by_region_genotype.csv", function(d, w)
  transmute(d, window = w, Genotype = paste0("DENV-", genotype),
            region = reg_lab(region), n_intro, per_tree = n_intro / 1000))
lor8 <- gl("estimand_tree_contrast_summary.csv", function(d, w)
  transmute(filter(d, region == "OVERALL_genotype"), window = w,
            lor = estab_lor_median, lo = estab_lor_q025, hi = estab_lor_q975))
wl <- names(WIN)
estab8$window <- factor(estab8$window, wl); n8$window <- factor(n8$window, wl)
lor8$window <- factor(lor8$window, wl); n8$thin <- n8$n_intro < 100
estab8 <- estab8 %>% left_join(n8 %>% select(window, Genotype, region, thin),
                               by = c("window", "Genotype", "region"))
dodge8 <- position_dodge(width = 0.6)
p8a <- ggplot(estab8, aes(region, p, colour = Genotype, group = Genotype)) +
  geom_linerange(aes(ymin = lo, ymax = hi), position = dodge8, linewidth = 0.5) +
  geom_point(aes(fill = Genotype), position = dodge8, shape = 21, size = 2,
             stroke = NC_POINT_STROKE, colour = "black") +
  geom_point(data = subset(estab8, thin), aes(region, p), inherit.aes = FALSE,
             shape = 4, size = 2.2, stroke = 0.5, colour = "black", position = dodge8) +
  facet_wrap(~ window, nrow = 1) +
  scale_fill_manual(values = GENO_PAL, name = NULL) +
  scale_colour_manual(values = GENO_PAL, guide = "none") +
  scale_x_discrete(labels = function(x) sub(" Vietnam$", "", x)) +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1),
                     expand = expansion(mult = c(0, 0.05))) +
  labs(x = NULL, y = "Establishment probability") +
  nc_theme() + theme(legend.position = "top")
p8b <- ggplot(lor8, aes(window, lor)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey45", linewidth = 0.3) +
  geom_linerange(aes(ymin = lo, ymax = hi), linewidth = 0.5, colour = "grey30") +
  geom_point(shape = 21, fill = GENO_PAL[["DENV-2II"]], size = 2, stroke = NC_POINT_STROKE,
             colour = "black") +
  labs(x = NULL, y = "Establishment log-odds ratio\n(DENV-2II − DENV-2V)") +
  nc_theme()
p8c <- ggplot(n8, aes(region, n_intro, colour = Genotype, group = Genotype)) +
  geom_point(aes(fill = Genotype), position = dodge8, shape = 21, size = 2,
             stroke = NC_POINT_STROKE, colour = "black") +
  geom_point(data = subset(n8, thin), aes(region, n_intro), inherit.aes = FALSE,
             shape = 4, size = 2.2, stroke = 0.5, colour = "black", position = dodge8) +
  facet_wrap(~ window, nrow = 1) +
  scale_fill_manual(values = GENO_PAL, name = NULL) +
  scale_colour_manual(values = GENO_PAL, guide = "none") +
  scale_x_discrete(labels = function(x) substr(x, 1, 1)) +
  scale_y_log10(labels = label_number()) +
  labs(x = NULL, y = "Introductions (pooled over 1000 trees)") +
  nc_theme() + theme(legend.position = "none")
F08 <- (p8a / (p8b | p8c)) + plot_layout(heights = c(1, 1)) +
  plot_annotation(tag_levels = NC_TAG_LEVELS) & tag_theme
save_supp(F08, "08_temporal_robustness", h = 5.4)
write_src(bind_rows(
  estab8 %>% transmute(panel = "a_establishment", window, Genotype,
                       region = as.character(region), value = p, lo, hi),
  lor8 %>% transmute(panel = "b_estab_lor", window, Genotype = "overall",
                     region = "overall", value = lor, lo, hi),
  n8 %>% transmute(panel = "c_intro_count", window, Genotype,
                   region = as.character(region), value = n_intro, lo = NA, hi = NA)),
  "08_temporal_robustness")

message("Data-driven supplement figures (04,05,06,07,08,09,10,11) complete.")
