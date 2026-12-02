## =============================================================================
## 09_figures.R — main 4-panel figure + supplementary figures.
## Uses the Chapter 1 shared theme (GENO_PAL / REGION_PAL). No embedded titles.
## Exports PDF + 600-dpi PNG.
## =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(ggplot2); library(patchwork); library(scales)
})
source("/Users/rhysinward/Documents/Chapter_1_Vietnam/analysis_ch1_importation_index/config/config.R")
source(IN$theme)   # GENO_PAL, REGION_PAL, NC_FIG_WIDTH, nc theme helpers
GP <- c(`2II` = unname(GENO_PAL[["DENV-2II"]]), `2V` = unname(GENO_PAL[["DENV-2V"]]))
glab <- c(`2II`="DENV-2II", `2V`="DENV-2V")
short <- PARAM$region_short
base <- theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(), legend.position = "top",
        legend.title = element_blank(), strip.background = element_rect(fill="grey95"))
save2 <- function(p, name, w=NC_FIG_WIDTH, h=4.2) {
  ggsave(file.path(DIR$fig_main, paste0(name,".pdf")), p, width=w, height=h, device=cairo_pdf)
  ggsave(file.path(DIR$fig_main, paste0(name,".png")), p, width=w, height=h, dpi=600)
}
save2s <- function(p, name, w=NC_FIG_WIDTH, h=4.2) {
  ggsave(file.path(DIR$fig_supp, paste0(name,".pdf")), p, width=w, height=h, device=cairo_pdf)
  ggsave(file.path(DIR$fig_supp, paste0(name,".png")), p, width=w, height=h, dpi=600)
}

flows  <- read_csv(file.path(DIR$derived,"regional_flows_month.csv"), show_col_types=FALSE) %>%
  filter(!within_region, month>=PARAM$index_month_min, month<=PARAM$index_month_max)
idx    <- read_csv(file.path(DIR$derived,"importation_index_region_lineage_month.csv"), show_col_types=FALSE)
route_tab <- read_csv(file.path(DIR$tables,"table_importation_pressure_by_route_lineage.csv"), show_col_types=FALSE)
cmp    <- read_csv(file.path(DIR$tables,"table_lineage_comparison_per_pressure.csv"), show_col_types=FALSE)
lf     <- read_csv(file.path(DIR$derived,"lineage_frequency_region_month.csv"), show_col_types=FALSE)

## ---- Panel A: monthly directed passenger flows among N/C/S -------------------
fa <- flows %>% mutate(route = paste0(short[origin_region],"→",short[destination_region]),
                       date = as.Date(paste0(month,"-01")))
pA <- ggplot(fa, aes(date, total_passengers/1e3, colour=route)) +
  geom_line(linewidth=0.5) +
  scale_colour_viridis_d(option="C", end=0.9) +
  scale_y_continuous(labels=comma) +
  labs(x=NULL, y="Passengers per month (thousands)") + base +
  guides(colour=guide_legend(nrow=2))

## ---- Panel B: cumulative importation pressure by route x lineage -------------
pb <- route_tab %>% mutate(route=factor(route, levels=rev(unique(route[order(cum_importation_index)]))),
                           lineage=glab[lineage])
pB <- ggplot(pb, aes(cum_importation_index, route, fill=lineage)) +
  geom_col(position=position_dodge(width=0.7), width=0.65) +
  scale_fill_manual(values=setNames(GP, glab[names(GP)])) +
  labs(x="Cumulative importation pressure (index)", y=NULL) + base

## ---- Panel C: introductions vs importation pressure (route x lineage) --------
pc <- route_tab %>% filter(exp_intros_per_tree>0, cum_importation_index>0) %>% mutate(lineage=glab[lineage])
rho_c <- suppressWarnings(cor(route_tab$cum_importation_index, route_tab$exp_intros_per_tree, method="spearman"))
pC <- ggplot(pc, aes(cum_importation_index, exp_intros_per_tree, colour=lineage)) +
  geom_smooth(aes(group=1), method="lm", se=FALSE, colour="grey60", linewidth=0.5, linetype="dashed") +
  geom_point(size=2.6, alpha=0.9) +
  ggrepel::geom_text_repel(aes(label=route), size=2.4, show.legend=FALSE, max.overlaps=20) +
  scale_colour_manual(values=setNames(GP, glab[names(GP)])) +
  scale_x_log10(labels=comma) + scale_y_log10() +
  annotate("text", x=min(pc$cum_importation_index), y=max(pc$exp_intros_per_tree),
           label=sprintf("Spearman rho = %.2f", rho_c), hjust=0, vjust=1, size=3) +
  labs(x="Cumulative importation pressure (index, log)", y="Inferred introductions / tree (log)") + base

## ---- Panel D: 2V vs 2II standardised for importation pressure ----------------
pd <- cmp %>% transmute(lineage=glab[lineage],
  `Importation\npressure` = total_importation_pressure/max(total_importation_pressure),
  `Introductions\n/ tree` = total_intros_per_tree/max(total_intros_per_tree),
  `Sampled\nestablishment` = sampled_estab_rate,
  `Amplification\n(log10)` = mean_amp_log10/max(mean_amp_log10)) %>%
  pivot_longer(-lineage, names_to="metric", values_to="value") %>%
  mutate(metric=factor(metric, levels=c("Importation\npressure","Introductions\n/ tree",
                                         "Sampled\nestablishment","Amplification\n(log10)")))
pD <- ggplot(pd, aes(metric, value, fill=lineage)) +
  geom_col(position=position_dodge(width=0.7), width=0.65) +
  scale_fill_manual(values=setNames(GP, glab[names(GP)])) +
  labs(x=NULL, y="Relative value (max = 1)") + base +
  theme(axis.text.x=element_text(size=7))

main <- (pA | pB) / (pC | pD) + plot_annotation(tag_levels="A") &
  theme(plot.tag=element_text(face="bold", size=11))
save2(main, "figure_main_importation_index", h=6.6)

## ---- Supplement: total vs nonstop importation index --------------------------
tv <- idx %>% group_by(source_region,destination_region,lineage) %>%
  summarise(total=sum(importation_index,na.rm=TRUE), nonstop=sum(importation_index_nonstop,na.rm=TRUE), .groups="drop") %>%
  mutate(lineage=glab[lineage])
sS1 <- ggplot(tv, aes(total, nonstop, colour=lineage)) + geom_abline(linetype="dashed", colour="grey60") +
  geom_point(size=2.4) + scale_colour_manual(values=setNames(GP, glab[names(GP)])) +
  scale_x_log10() + scale_y_log10() +
  labs(x="Importation index (total passengers)", y="Importation index (nonstop)") + base
save2s(sS1, "supp_total_vs_nonstop", h=3.6)

## ---- Supplement: lineage-frequency uncertainty by region/time ----------------
lfp <- lf %>% filter(n_total>0) %>% mutate(region=short[region], date=as.Date(paste0(month,"-01")))
sS2 <- ggplot(lfp, aes(date, freq_primary)) +
  geom_ribbon(aes(ymin=freq_bb_lo, ymax=freq_bb_hi), alpha=0.2, fill=GP[["2II"]]) +
  geom_line(colour=GP[["2II"]], linewidth=0.5) +
  geom_point(aes(size=n_total), colour=GP[["2II"]], alpha=0.7) +
  facet_wrap(~region) + scale_size_area(max_size=3) +
  labs(x=NULL, y="DENV-2II frequency (beta-binomial, 95% CrI)") + base
save2s(sS2, "supp_lineage_frequency_uncertainty", h=3.4)

## ---- Supplement: route-specific importation pressure time series -------------
rt <- idx %>% mutate(route=paste0(short[source_region],"→",short[destination_region]),
                     date=as.Date(paste0(month,"-01")), lineage=glab[lineage])
sS3 <- ggplot(rt, aes(date, importation_index, colour=lineage)) + geom_line(linewidth=0.4) +
  facet_wrap(~route, scales="free_y") + scale_colour_manual(values=setNames(GP, glab[names(GP)])) +
  labs(x=NULL, y="Importation pressure (index)") + base
save2s(sS3, "supp_route_time_series", h=4.2)

## ---- Supplement: permutation-null distributions ------------------------------
pd_draws <- readRDS(file.path(DIR$models,"permutation_draws.rds"))
nd <- bind_rows(
  tibble(test="1: shuffle lineage", rho=pd_draws$n1),
  tibble(test="2: shuffle intro months", rho=pd_draws$n2),
  tibble(test="3: shuffle flow months", rho=pd_draws$n3))
sS4 <- ggplot(nd, aes(rho)) + geom_histogram(bins=40, fill="grey75", colour="white") +
  geom_vline(xintercept=pd_draws$obs, colour=GP[["2II"]], linewidth=0.8) +
  facet_wrap(~test, ncol=1) +
  labs(x="Spearman rho (importation pressure vs introductions)", y="Permutations") + base
save2s(sS4, "supp_permutation_nulls", h=4.6)

cat("Figures written to figures_main/ and figures_supplement/.\n")
cat(sprintf("Panel C Spearman rho = %.2f\n", rho_c))
