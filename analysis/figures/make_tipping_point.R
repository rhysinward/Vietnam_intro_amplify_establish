## Sampling tipping-point figure — is the DENV-2II establishment advantage a
## sampling artifact?
##
## The renewal model fits a genotype-specific sampling fraction rho_g and an
## observed-establishment proxy  P(ntaxa >= 2) = 1 - pnbinom(1, phi, mu = rho_g*C).
## Holding rho_2II fixed and scaling rho_2V = r * rho_2II, r_star is the 2V:2II
## sampling ratio at which 2V's OBSERVED establishment probability rises to equal
## 2II's (i.e. the genotype contrast is erased).  We compare r_star to the
## ACTUAL observed 2V:2II sampling ratio (actual_rho_ratio).
##   r_star >> actual  ->  advantage cannot be explained by differential sampling
##   r_star <= actual  ->  the existing sampling difference already accounts for it
##
## Source table: results_renewal_simple_v3_geomean/tables/sampling_tipping_point.csv
## Output:       tipping_point.pdf / tipping_point.png  (this dir)

suppressPackageStartupMessages({
  library(dplyr); library(ggplot2); library(scales)
})

ROOT <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_plots"
SDIR <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal/results_renewal_simple_v3_geomean/tables"
setwd(ROOT)

source("_theme_nc.R")
base_theme <- nc_theme()

## ----- Data -----------------------------------------------------------------
tp <- read.csv(file.path(SDIR, "sampling_tipping_point.csv"),
               stringsAsFactors = FALSE)

scope_lab <- c(ALL = "All regions",
               Northern_Vietnam = "Northern Vietnam",
               Central_Vietnam  = "Central Vietnam",
               Southern_Vietnam = "Southern Vietnam")
# Top-to-bottom: Northern, Central, Southern, then the pooled "All regions".
scope_levels <- rev(c("Northern Vietnam", "Central Vietnam",
                      "Southern Vietnam", "All regions"))

actual_ratio <- unique(tp$actual_rho_ratio)
stopifnot(length(actual_ratio) == 1)

dat <- tp %>%
  mutate(Scope = factor(scope_lab[scope], levels = scope_levels),
         # unreachable ceiling (r_star = NA / Inf) -> draw to the right edge
         reachable = as.logical(reachable),
         r_plot = ifelse(is.finite(r_star) & reachable, r_star, Inf),
         # verdict relative to the observed sampling ratio
         robust  = r_plot > actual_ratio,
         lab = ifelse(!is.finite(r_plot), "ceiling\n(unreachable)",
               ifelse(r_plot >= 10, sprintf("%.0f×", r_plot),
                                    sprintf("%.1f×", r_plot))))

# Colour by region; pooled row in neutral grey.
pal <- c(REGION_PAL, "All regions" = "#6E6E6E")

x_hi <- 500                       # upper axis limit (Northern r* ~ 263)
dat <- dat %>% mutate(r_plot_capped = pmin(r_plot, x_hi * 0.92))

## ----- Plot -----------------------------------------------------------------
p <- ggplot(dat, aes(y = Scope)) +
  # "explainable by sampling" zone: r_star at or below the observed ratio
  annotate("rect", xmin = 1, xmax = actual_ratio, ymin = -Inf, ymax = Inf,
           fill = "grey85", alpha = 0.55) +
  # lollipop stems from equal sampling (r = 1) out to r_star
  geom_segment(aes(x = 1, xend = r_plot_capped, yend = Scope, colour = Scope),
               linewidth = 1.1, alpha = 0.9, lineend = "round",
               show.legend = FALSE) +
  # observed 2V:2II sampling ratio
  geom_vline(xintercept = actual_ratio, linetype = "dashed",
             colour = "grey30", linewidth = 0.5) +
  # tipping-point markers
  geom_point(aes(x = r_plot_capped, fill = Scope),
             shape = 21, size = 4.4, stroke = 0.55, colour = "grey15",
             show.legend = FALSE) +
  geom_text(aes(x = r_plot_capped, label = lab),
            hjust = 0.5, vjust = -1.05, size = 3.0, colour = "grey20",
            fontface = "bold", lineheight = 0.85) +
  # annotation for the dashed observed-ratio line
  annotate("text", x = actual_ratio, y = 4.62,
           label = sprintf("observed 2V:2II sampling = %.1f×", actual_ratio),
           hjust = -0.03, vjust = 0.5, size = 2.8, colour = "grey30",
           fontface = "italic") +
  annotate("text", x = sqrt(1 * actual_ratio), y = 0.52,
           label = "sampling alone\ncould erase it", hjust = 0.5, vjust = 0,
           size = 2.5, colour = "grey45", fontface = "italic", lineheight = 0.85) +
  scale_colour_manual(values = pal) +
  scale_fill_manual(values = pal) +
  scale_x_log10(breaks = c(1, 2, 3, 5, 10, 30, 100, 300),
                labels = function(b) paste0(b, "×"),
                expand = expansion(mult = c(0.01, 0.06))) +
  coord_cartesian(xlim = c(1, x_hi), ylim = c(0.4, 4.9), clip = "off") +
  labs(
    title = "Is the DENV-2II establishment advantage a sampling artifact?",
    subtitle = expression(
      "Fold-increase in DENV-2V sampling (vs DENV-2II) needed to erase the observed establishment advantage (" *
        italic(r) * "*)"),
    x = expression("Required 2V:2II sampling ratio  " * italic(r) * "*  (log scale)"),
    y = NULL) +
  base_theme +
  theme(panel.grid.major.x = element_line(colour = "grey93", linewidth = 0.3),
        axis.text.y = element_text(size = 9.5, colour = "grey15"),
        plot.subtitle = element_text(size = 8, colour = "grey30"),
        plot.margin = margin(6, 40, 6, 6))

ggsave("tipping_point.pdf", p, width = 8.6, height = 4.3,
       device = cairo_pdf, bg = "white")
ggsave("tipping_point.png", p, width = 8.6, height = 4.3,
       dpi = 400, bg = "white")
cat("Saved tipping_point.pdf / tipping_point.png\n\n")

## ----- Console verdict ------------------------------------------------------
dat %>%
  transmute(Scope = as.character(Scope),
            `r*` = round(r_plot, 2),
            observed = round(actual_ratio, 2),
            verdict = ifelse(robust,
                             "robust (r* > observed)",
                             "marginal (r* <= observed)")) %>%
  arrange(match(Scope, rev(scope_levels))) %>%
  as.data.frame() %>% print(row.names = FALSE)
