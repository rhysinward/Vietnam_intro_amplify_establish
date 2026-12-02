#!/usr/bin/env Rscript
# Compare renewal-model outputs under the v2 (old) and v3 (new, x24 precip)
# R_env datasets.

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
  library(readr); library(scales)
})

setwd("/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_plots")
source("_theme_nc.R")

V2_DIR <- "/Users/rhysinward/Documents/multilayer_analysis_vietnam/results_renewal_simple/tables"
V3_DIR <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal/results_renewal_simple_v3/tables"
OUT    <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal/Figure_v2_vs_v3.pdf"

geno_pal <- GENO_PAL
region_order <- c("Northern_Vietnam", "Central_Vietnam", "Southern_Vietnam")
region_pretty <- c(Northern_Vietnam = "Northern Vietnam",
                   Central_Vietnam  = "Central Vietnam",
                   Southern_Vietnam = "Southern Vietnam")

load_tbl <- function(d, name) {
  fp <- file.path(d, name)
  if (!file.exists(fp)) return(NULL)
  read.csv(fp, stringsAsFactors = FALSE)
}

## ---- 1) Calibrated parameters -------------------------------------------
cal_v2 <- load_tbl(V2_DIR, "calibrated_parameters.csv") %>% mutate(version = "v2 (old)")
cal_v3 <- load_tbl(V3_DIR, "calibrated_parameters.csv") %>% mutate(version = "v3 (new)")
cal <- bind_rows(cal_v2, cal_v3) %>%
  filter(parameter %in% c("alpha", "beta_geno", "k",
                          "beta_geno_ratio", "total_loss"))
cat("\n== Calibrated parameters ==\n")
print(cal %>% pivot_wider(names_from = version, values_from = value))

## ---- 2) Establishment probability per region/genotype -------------------
est_v2 <- load_tbl(V2_DIR, "establishment_by_region_genotype.csv") %>%
  mutate(version = "v2 (old)")
est_v3 <- load_tbl(V3_DIR, "establishment_by_region_genotype.csv") %>%
  mutate(version = "v3 (new)")
est <- bind_rows(est_v2, est_v3) %>%
  mutate(Region = factor(region_pretty[region], levels = region_pretty),
         Genotype = factor(paste0("DENV-", genotype), levels = names(geno_pal)),
         version = factor(version, levels = c("v2 (old)", "v3 (new)")))

p_est <- ggplot(est, aes(x = Region, y = mean_p,
                         colour = Genotype, shape = version)) +
  geom_linerange(aes(ymin = q025, ymax = q975),
                 position = position_dodge(0.5), linewidth = 0.5) +
  geom_point(position = position_dodge(0.5), size = 3, stroke = 0.5,
             fill = "white") +
  scale_colour_manual(values = geno_pal, name = NULL) +
  scale_shape_manual(values = c(`v2 (old)` = 1, `v3 (new)` = 19),
                     name = NULL) +
  scale_y_continuous(labels = percent_format(accuracy = 1),
                     limits = c(0, 1)) +
  labs(x = NULL, y = "Pr(establishment)",
       title = "Establishment — v2 vs v3 R_env") +
  nc_theme()

## ---- 3) Amplification per region/genotype --------------------------------
amp_v2 <- load_tbl(V2_DIR, "amplification_by_region_genotype.csv") %>%
  mutate(version = "v2 (old)")
amp_v3 <- load_tbl(V3_DIR, "amplification_by_region_genotype.csv") %>%
  mutate(version = "v3 (new)")
amp <- bind_rows(amp_v2, amp_v3) %>%
  mutate(Region = factor(region_pretty[region], levels = region_pretty),
         Genotype = factor(paste0("DENV-", genotype), levels = names(geno_pal)),
         version = factor(version, levels = c("v2 (old)", "v3 (new)")))

p_amp <- ggplot(amp, aes(x = Region, y = median_C,
                         colour = Genotype, shape = version)) +
  geom_linerange(aes(ymin = q025, ymax = q975),
                 position = position_dodge(0.5), linewidth = 0.5) +
  geom_point(position = position_dodge(0.5), size = 3, stroke = 0.5,
             fill = "white") +
  scale_colour_manual(values = geno_pal, name = NULL) +
  scale_shape_manual(values = c(`v2 (old)` = 1, `v3 (new)` = 19),
                     name = NULL) +
  scale_y_continuous(labels = comma) +
  labs(x = NULL, y = "Cumulative infections | established",
       title = "Amplification — v2 vs v3 R_env") +
  nc_theme()

## ---- 4) Timing counterfactual --------------------------------------------
tc_v2 <- load_tbl(V2_DIR, "timing_counterfactual.csv") %>% mutate(version = "v2 (old)")
tc_v3 <- load_tbl(V3_DIR, "timing_counterfactual.csv") %>% mutate(version = "v3 (new)")
tc <- bind_rows(tc_v2, tc_v3) %>%
  mutate(Region = factor(region_pretty[region], levels = region_pretty),
         version = factor(version, levels = c("v2 (old)", "v3 (new)")))

p_tc <- ggplot(tc, aes(x = Region, y = mean_p_estab,
                       colour = scenario, shape = version)) +
  geom_point(position = position_dodge(0.5), size = 2.6, stroke = 0.5,
             fill = "white") +
  scale_shape_manual(values = c(`v2 (old)` = 1, `v3 (new)` = 19),
                     name = NULL) +
  scale_y_continuous(labels = percent_format(accuracy = 1),
                     limits = c(0, 1)) +
  labs(x = NULL, y = "Pr(establishment)",
       title = "Timing counterfactual — v2 vs v3") +
  nc_theme() +
  theme(legend.position = "right")

## ---- compose -------------------------------------------------------------
fig <- (p_est | p_amp) / p_tc + plot_layout(heights = c(1, 1)) +
  plot_annotation(tag_levels = "a",
                  theme = theme(plot.tag = element_text(face = "bold",
                                                        size = 12,
                                                        colour = "grey15")))

ggsave(OUT, fig, width = 12, height = 9, device = cairo_pdf, bg = "white")
ggsave(sub("\\.pdf$", ".png", OUT), fig, width = 12, height = 9,
       dpi = 350, bg = "white")
cat(sprintf("\nWrote %s\n", OUT))
