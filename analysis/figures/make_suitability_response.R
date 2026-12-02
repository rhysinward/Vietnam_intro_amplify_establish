## Supplementary figure — fitted climate-suitability response functions.
##
## The admin-1 monthly case model:
##   log mu_{i,c,t} = log N_i + gamma_c + a1 T_{t-1} + a2 P_{t-1}
##                                       + a3 T^2_{t-1} + a4 P^2_{t-1}
## Quadratics are concave (a3,a4 < 0), so the suitability-maximising optima are
## the parabola vertices  T_opt = -a1/(2 a3),  P_opt = -a2/(2 a4).
## We plot the marginal relative responses:
##   rel_T(T) = exp(a1 T + a3 T^2) / exp(a1 T_opt + a3 T_opt^2)
##   rel_P(P) = exp(a2 P + a4 P^2) / exp(a2 P_opt + a4 P_opt^2)
##
## Coefficients are read from the global attributes of
##   data_for_renweal/vietnam_r0_environmental_v3.nc   (perkins_a1..a4, *_opt)
## Output: suitability_response.pdf / .png  (this dir)

suppressPackageStartupMessages({
  library(dplyr); library(ggplot2); library(patchwork)
})

ROOT <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_plots"
NC   <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal/vietnam_r0_environmental_v3.nc"
setwd(ROOT)
source("_theme_nc.R")
base_theme <- nc_theme()

## ----- Read fitted coefficients from the netCDF global attributes -----------
read_perkins_attrs <- function(nc) {
  hdr <- tryCatch(system(paste("ncdump -h", shQuote(nc)), intern = TRUE),
                  error = function(e) character(0))
  get1 <- function(key) {
    ln <- grep(paste0(":", key, " = "), hdr, value = TRUE)
    if (!length(ln)) return(NA_real_)
    as.numeric(sub(".*= *([-0-9.eE]+).*", "\\1", ln[1]))
  }
  vals <- sapply(c("perkins_a1","perkins_a2","perkins_a3","perkins_a4",
                   "perkins_T_opt_celsius","perkins_P_opt_mm_per_month",
                   "competence_lag_months"), get1)
  vals
}
# Rebuilt calibration (renv_pipeline step 2) replaces the values stored in the v3 netCDF.
co <- read.csv("/Users/rhysinward/Documents/Chapter_1_Vietnam/renv_pipeline/results/calibration_coefficients_daily.csv")
A <- c(perkins_a1 = co$a1, perkins_a2 = co$a2, perkins_a3 = co$a3, perkins_a4 = co$a4,
       perkins_T_opt_celsius = co$T_opt, perkins_P_opt_mm_per_month = co$P_opt,
       competence_lag_months = co$lag_T_weeks / 4)
# Fallback to the v3 fitted values if ncdump is unavailable.
if (any(is.na(A))) A <- c(perkins_a1 = 1.88197632538236,
                          perkins_a2 = 0.00355540471292877,
                          perkins_a3 = -0.035855987635131,
                          perkins_a4 = -8.8212246944445e-06,
                          perkins_T_opt_celsius = 26.2435432616343,
                          perkins_P_opt_mm_per_month = 201.525572473396,
                          competence_lag_months = 1)
a1 <- A[["perkins_a1"]]; a2 <- A[["perkins_a2"]]
a3 <- A[["perkins_a3"]]; a4 <- A[["perkins_a4"]]
T_opt <- A[["perkins_T_opt_celsius"]]; P_opt <- A[["perkins_P_opt_mm_per_month"]]
lag_m <- A[["competence_lag_months"]]
cat(sprintf("a1=%.4f a2=%.5f a3=%.5f a4=%.3e | T_opt=%.2f C  P_opt=%.1f mm  lag=%g mo\n",
            a1, a2, a3, a4, T_opt, P_opt, lag_m))

## ----- Build marginal response curves ---------------------------------------
peakT <- exp(a1 * T_opt + a3 * T_opt^2)
peakP <- exp(a2 * P_opt + a4 * P_opt^2)
tempd  <- tibble(T = seq(15, 38, by = 0.05)) %>%
  mutate(rel = exp(a1 * T + a3 * T^2) / peakT)
precd  <- tibble(P = seq(0, 800, by = 1)) %>%
  mutate(rel = exp(a2 * P + a4 * P^2) / peakP)

## Colours: NC palette crimson for the fitted optimum line.
opt_col <- REFERENCE              # house colour for dashed reference lines
curve_col <- "grey15"

## Literature dengue thermal optimum (Mordecai et al. 2017, ~29.1 C) — the grey
## dotted reference in the original thermal_response.png.  Set to NA to drop it.
LIT_T_OPT <- 29.1

## ----- Panel A — temperature ------------------------------------------------
pA <- ggplot(tempd, aes(T, rel)) +
  { if (!is.na(LIT_T_OPT)) geom_vline(xintercept = LIT_T_OPT, linetype = "dotted",
                                      colour = "grey55", linewidth = 0.5) } +
  geom_vline(xintercept = T_opt, linetype = "dashed",
             colour = opt_col, linewidth = 0.6) +
  geom_line(colour = curve_col, linewidth = 1.1, lineend = "round") +
  annotate("text", x = T_opt - 0.4, y = 0.5,
           label = sprintf("Optimum\n%.1f °C", T_opt),
           hjust = 1, vjust = 0.5, size = 2.9, colour = opt_col,
           fontface = "bold", lineheight = 0.9) +
  { if (!is.na(LIT_T_OPT)) annotate("text", x = LIT_T_OPT + 0.3, y = 0.93,
           label = sprintf("Mordecai 2017\n(%.1f °C)", LIT_T_OPT),
           hjust = 0, vjust = 1, size = 2.5, colour = "grey45",
           fontface = "italic", lineheight = 0.9) } +
  scale_x_continuous(breaks = seq(15, 35, 5), expand = expansion(mult = c(0.01, 0.02))) +
  scale_y_continuous(limits = c(0, 1.05), expand = expansion(mult = c(0, 0))) +
  labs(x = "Temperature (°C)", y = "Relative response") +
  base_theme

## ----- Panel B — precipitation ----------------------------------------------
pB <- ggplot(precd, aes(P, rel)) +
  geom_vline(xintercept = P_opt, linetype = "dashed",
             colour = opt_col, linewidth = 0.6) +
  geom_line(colour = curve_col, linewidth = 1.1, lineend = "round") +
  annotate("text", x = P_opt - 12, y = 0.55,
           label = sprintf("Optimum\n%.0f mm month⁻¹", P_opt),
           hjust = 1, vjust = 0.5, size = 2.9, colour = opt_col,
           fontface = "bold", lineheight = 0.9) +
  scale_x_continuous(breaks = seq(0, 800, 200), expand = expansion(mult = c(0.01, 0.02))) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.05))) +
  labs(x = "Precipitation (mm month⁻¹)", y = "Relative response") +
  base_theme

## ----- Compose --------------------------------------------------------------
## Clean supplement style: NO title, panel letters only.
fig <- pA + pB +
  plot_annotation(tag_levels = "a") &
  nc_tag_theme()

ggsave("suitability_response.pdf", fig, width = 9.4, height = 3.9,
       device = cairo_pdf, bg = "white")
ggsave("suitability_response.png", fig, width = 9.4, height = 3.9,
       dpi = 400, bg = "white")

## Canonical supplement output (01 — environmental calibration; 600 dpi).
.supp <- "Supplementary_Figures_Final"
dir.create(.supp, showWarnings = FALSE)
ggsave(file.path(.supp, "01_environmental_calibration.pdf"), fig,
       width = NC_FIG_WIDTH, height = 3.2, device = cairo_pdf, bg = "white")
ggsave(file.path(.supp, "01_environmental_calibration.png"), fig,
       width = NC_FIG_WIDTH, height = 3.2, dpi = 600, bg = "white")

## Source data = the COMPLETE plotted x-y for both response curves, plus the
## fitted parameters used to draw them (P_opt reported as round(201.5)=202).
src01 <- rbind(
  data.frame(panel = "a_thermal_response", x = round(tempd$T, 3),
             x_unit = "temperature_degC", relative_response = round(tempd$rel, 6)),
  data.frame(panel = "b_precipitation_response", x = round(precd$P, 3),
             x_unit = "precipitation_mm_per_month", relative_response = round(precd$rel, 6)))
write.csv(src01, file.path(.supp, "01_environmental_calibration_sourcedata.csv"),
          row.names = FALSE)
write.csv(data.frame(
  parameter = c("a1","a2","a3","a4","T_opt_degC","P_opt_mm_per_month","competence_lag_months"),
  value = c(a1, a2, a3, a4, round(T_opt, 2), round(P_opt), lag_m)),
  file.path(.supp, "01_environmental_calibration_fitted_parameters.csv"), row.names = FALSE)
cat("Saved suitability_response + 01_environmental_calibration (+ source data)\n")
