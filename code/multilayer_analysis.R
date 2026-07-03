#!/usr/bin/env Rscript
# ==============================================================================
# Multilayer Analysis v2 — FIXES:
#
#   1. Lineage IDs are sequential per posterior tree. lineage "5" in tree 1 ≠
#      lineage "5" in tree 47. All summaries now use lineage_uid or per-posterior
#      computation.
#
#   2. Added ptmrca (parent TMRCA) as alternative timing metric.
#      tmrca  = crown of introduced lineage (establishment/diversification)
#      ptmrca = stem of introduced lineage (closer to actual entry)
#      True importation is between ptmrca and tmrca.
#
#   3. Descriptive stats (KS, enrichment, timing) computed PER posterior
#      sample, then summarised with uncertainty.
#
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(sf)
  library(terra)
  library(ncdf4)
  library(lme4)
  library(glmmTMB)
  library(patchwork)
  library(scales)
})

has_circular <- requireNamespace("circular", quietly = TRUE)
if (has_circular) library(circular)

base_dir <- "~/vietnam_updated_analysis"
out_dir  <- file.path(base_dir, "results/env_phylo_model_v4")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

model_df        <- read_csv(file.path(out_dir, "model_ready_data_weekly.csv"), show_col_types = FALSE)
regional_weekly <- read_csv(file.path(out_dir, "regional_weekly_renv.csv"), show_col_types = FALSE)

cat(sprintf("Loaded: %d rows, %d genotypes, %d posterior samples\n",
            nrow(model_df), n_distinct(model_df$genotype), n_distinct(model_df$posterior_sample)))

# ==============================================================================
# Reconstruct ptmrca DOY (entry timing proxy)
# ==============================================================================
# ptmrca may have -Inf values (root lineages) — filter those
model_df <- model_df %>%
  mutate(
    ptmrca_doy = ifelse(is.finite(ptmrca),
                        (ptmrca - floor(ptmrca)) * 365.25,
                        NA_real_),
    # Midpoint between ptmrca and tmrca as "entry estimate"
    entry_doy = ifelse(is.finite(ptmrca),
                       ((ptmrca + tmrca) / 2 - floor((ptmrca + tmrca) / 2)) * 365.25,
                       tmrca_doy),
    # Stem length in years
    stem_years = ifelse(is.finite(ptmrca), tmrca - ptmrca, NA_real_)
  )

cat("\nTiming metrics by region:\n")
model_df %>%
  group_by(region) %>%
  summarise(
    med_tmrca_doy  = median(tmrca_doy),
    med_ptmrca_doy = median(ptmrca_doy, na.rm = TRUE),
    med_entry_doy  = median(entry_doy, na.rm = TRUE),
    med_stem_yr    = median(stem_years, na.rm = TRUE),
    pct_inf_ptmrca = 100 * mean(!is.finite(ptmrca)),
    .groups = "drop"
  ) %>%
  print()


# ==============================================================================
# HELPERS
# ==============================================================================

safe_scale <- function(x) {
  if (all(is.na(x))) return(rep(NA_real_, length(x)))
  s <- sd(x, na.rm = TRUE); m <- mean(x, na.rm = TRUE)
  if (!is.finite(s) || s == 0) return(rep(0, length(x)))
  (x - m) / s
}

rubins_pool <- function(estimates, ses) {
  valid <- is.finite(estimates) & is.finite(ses) & ses > 0
  estimates <- estimates[valid]; ses <- ses[valid]; m <- length(estimates)
  if (m == 0) return(tibble(estimate=NA_real_, se=NA_real_, ci_lower=NA_real_,
                            ci_upper=NA_real_, p_value=NA_real_, lambda=NA_real_,
                            B_sd=NA_real_, W_se=NA_real_, m=0L, pct_neg=NA_real_))
  if (m == 1) { Q<-estimates[1]; U<-ses[1]^2; B<-0; Tv<-U; lam<-0; df_v<-Inf
  } else { Q<-mean(estimates); U<-mean(ses^2); B<-var(estimates)
  Tv<-U+(1+1/m)*B; lam<-ifelse(Tv>0,(1+1/m)*B/Tv,0)
  df_v<-ifelse(lam>0,(m-1)/lam^2,Inf) }
  se<-sqrt(Tv); df_v<-min(df_v,1e6); tc<-qt(0.975,df_v)
  ts<-ifelse(se>0,Q/se,0)
  tibble(estimate=Q, se=se, ci_lower=Q-tc*se, ci_upper=Q+tc*se,
         p_value=2*pt(abs(ts),df_v,lower.tail=FALSE),
         lambda=lam, B_sd=sqrt(B), W_se=sqrt(U), m=as.integer(m),
         pct_neg=mean(estimates < 0)*100)
}

fit_rubins <- function(model_df, formula_str, model_name, family = "gaussian") {
  post_samples <- sort(unique(model_df$posterior_sample))
  cat(sprintf("  %s (%d trees, %s)...\n", model_name, length(post_samples), family))
  results <- list(); n_fail <- 0L; n_sing <- 0L
  for (ps in post_samples) {
    df_ps <- model_df %>% filter(posterior_sample == ps)
    tryCatch({
      if (family == "gaussian") {
        fit <- lmer(as.formula(formula_str), data = df_ps, REML = FALSE,
                    control = lmerControl(optimizer="bobyqa", optCtrl=list(maxfun=5000)))
        sing <- isSingular(fit, tol=1e-4)
        coefs <- fixef(fit); ses <- sqrt(diag(vcov(fit)))
      } else {
        fit <- glmmTMB(as.formula(formula_str), data = df_ps, family = nbinom2)
        sing <- (fit$fit$convergence != 0)
        coefs <- fixef(fit)$cond; ses <- sqrt(diag(vcov(fit)$cond))
      }
      if (sing) n_sing <<- n_sing + 1L
      for (i in seq_along(coefs)) {
        results[[length(results)+1]] <- tibble(
          posterior_sample=ps, term=names(coefs)[i],
          estimate=coefs[i], se=ses[i], singular=sing, n_obs=nobs(fit))
      }
    }, error = function(e) { n_fail <<- n_fail + 1L })
  }
  results_df <- bind_rows(results) %>% mutate(model = model_name)
  cat(sprintf("    Done: %d ok, %d failed, %d singular\n",
              length(post_samples)-n_fail, n_fail, n_sing))
  pooled <- results_df %>% filter(!is.na(term)) %>% group_by(term) %>%
    summarise(rubins_pool(estimate, se), n_singular=sum(singular,na.rm=TRUE), .groups="drop") %>%
    mutate(model = model_name)
  list(per_posterior = results_df, pooled = pooled)
}

colours <- c("Northern_Vietnam" = "#2166ac",
             "Central_Vietnam"  = "#4dac26",
             "Southern_Vietnam" = "#d6604d")
labels_short <- c("Northern_Vietnam" = "North (seasonal)",
                  "Central_Vietnam"  = "Central",
                  "Southern_Vietnam" = "South (endemic)")
region_order <- c("Northern_Vietnam", "Central_Vietnam", "Southern_Vietnam")


# ##############################################################################
#  LAYER 1: DESCRIPTIVE — Per-posterior-sample computation
# ##############################################################################
cat("\n", strrep("=", 80), "\n")
cat("LAYER 1: Descriptive alignment (per-posterior computation)\n")
cat(strrep("=", 80), "\n")

seasonal_cycle <- regional_weekly %>%
  group_by(region, doy) %>%
  summarise(mean_renv = mean(week_renv, na.rm = TRUE),
            q10 = quantile(week_renv, 0.1, na.rm = TRUE),
            q90 = quantile(week_renv, 0.9, na.rm = TRUE),
            .groups = "drop")

# --- 1a: Enrichment of introductions during R>1, computed per posterior ---
cat("\n--- Enrichment: intros during R>1 (per posterior sample) ---\n")

expected_above1 <- seasonal_cycle %>%
  group_by(region) %>%
  summarise(frac_year_above1 = mean(mean_renv > 1), .groups = "drop")

per_post_enrichment <- model_df %>%
  filter(!is.na(renv_at_tmrca)) %>%
  group_by(posterior_sample, region) %>%
  summarise(
    n_intros   = n(),
    frac_above = mean(renv_at_tmrca > 1),
    .groups    = "drop"
  ) %>%
  left_join(expected_above1, by = "region") %>%
  mutate(enrichment = frac_above / frac_year_above1)

enrichment_summary <- per_post_enrichment %>%
  group_by(region) %>%
  summarise(
    med_frac     = median(frac_above),
    q025_frac    = quantile(frac_above, 0.025),
    q975_frac    = quantile(frac_above, 0.975),
    frac_year    = first(frac_year_above1),
    med_enrich   = median(enrichment),
    .groups      = "drop"
  )

for (i in seq_len(nrow(enrichment_summary))) {
  r <- enrichment_summary[i, ]
  cat(sprintf("  %s: %.0f%% (%.0f%%–%.0f%%) intros during R>1 | %.0f%% of year R>1 | enrichment=%.2f×\n",
              r$region, r$med_frac*100, r$q025_frac*100, r$q975_frac*100,
              r$frac_year*100, r$med_enrich))
}

# --- 1b: KS test per posterior sample ---
cat("\n--- KS test (per posterior sample) ---\n")

ks_per_post <- tibble()

for (r in region_order) {
  for (ps in unique(model_df$posterior_sample)) {
    doys <- model_df %>%
      filter(region == r, posterior_sample == ps) %>%
      pull(tmrca_doy)
    
    if (length(doys) < 5) next
    
    ks <- ks.test(doys / 365, "punif")
    ks_per_post <- bind_rows(ks_per_post, tibble(
      region = r, posterior_sample = ps,
      ks_D = ks$statistic, ks_p = ks$p.value, n = length(doys)
    ))
  }
}

ks_summary <- ks_per_post %>%
  group_by(region) %>%
  summarise(
    med_D       = median(ks_D),
    med_p       = median(ks_p),
    pct_sig_005 = mean(ks_p < 0.05) * 100,
    .groups     = "drop"
  )

for (i in seq_len(nrow(ks_summary))) {
  r <- ks_summary[i, ]
  cat(sprintf("  %s: median KS D=%.3f, median p=%.2e, %.0f%% posterior trees p<0.05\n",
              r$region, r$med_D, r$med_p, r$pct_sig_005))
}

# --- 1c: Timing summary (per posterior sample, using tmrca AND ptmrca) ---
cat("\n--- Timing by region (median across posteriors, 95% CI) ---\n")

timing_per_post <- model_df %>%
  group_by(posterior_sample, region) %>%
  summarise(
    med_tmrca_doy  = median(tmrca_doy),
    med_ptmrca_doy = median(ptmrca_doy, na.rm = TRUE),
    med_entry_doy  = median(entry_doy, na.rm = TRUE),
    .groups = "drop"
  )

timing_summary <- timing_per_post %>%
  group_by(region) %>%
  summarise(
    tmrca_med  = median(med_tmrca_doy),
    tmrca_q025 = quantile(med_tmrca_doy, 0.025),
    tmrca_q975 = quantile(med_tmrca_doy, 0.975),
    ptmrca_med = median(med_ptmrca_doy, na.rm = TRUE),
    ptmrca_q025= quantile(med_ptmrca_doy, 0.025, na.rm = TRUE),
    ptmrca_q975= quantile(med_ptmrca_doy, 0.975, na.rm = TRUE),
    entry_med  = median(med_entry_doy, na.rm = TRUE),
    .groups = "drop"
  )

for (i in seq_len(nrow(timing_summary))) {
  r <- timing_summary[i, ]
  cat(sprintf("  %s:\n    tmrca:  day %.0f (%.0f–%.0f)\n    ptmrca: day %.0f (%.0f–%.0f)\n    entry:  day %.0f\n",
              r$region, r$tmrca_med, r$tmrca_q025, r$tmrca_q975,
              r$ptmrca_med, r$ptmrca_q025, r$ptmrca_q975,
              r$entry_med))
}


# ##############################################################################
#  LAYER 2: SPATIAL GRADIENT  (same as before — no lineage issues)
# ##############################################################################
cat("\n", strrep("=", 80), "\n")
cat("LAYER 2: Pixel-level spatial gradient\n")
cat(strrep("=", 80), "\n")

nc_file  <- "~/vietnam_r0_outputs_v1/csv_exports/vietnam_r0_environmental_v1.nc"
renv_csv <- "~/vietnam_r0_outputs_v1/csv_exports/vietnam_pixel_annual_R_env_v1.csv"

pixel_annual <- read_csv(renv_csv, show_col_types = FALSE)
pixel_means <- pixel_annual %>%
  group_by(lon, lat) %>%
  summarise(mean_renv = mean(mean_R_env, na.rm = TRUE),
            sd_renv = sd(mean_R_env, na.rm = TRUE), .groups = "drop")

lat_gradient <- pixel_means %>%
  mutate(lat_bin = round(lat * 2) / 2) %>%
  group_by(lat_bin) %>%
  summarise(mean_renv = mean(mean_renv, na.rm = TRUE),
            sd_renv = sd(mean_renv, na.rm = TRUE),
            n_pixels = n(), .groups = "drop")

lat_model <- lm(mean_renv ~ lat, data = pixel_means)
cat(sprintf("Latitude → R_env: β=%.4f/°lat, R²=%.3f, p=%.2e\n",
            coef(lat_model)[2], summary(lat_model)$r.squared,
            summary(lat_model)$coefficients[2,4]))

# Latitude-season heatmap from NC
nc <- nc_open(nc_file)
lon_vals <- ncvar_get(nc, "lon")
lat_vals <- ncvar_get(nc, "lat")
time_units <- ncatt_get(nc, "time", "units")
time_raw <- ncvar_get(nc, "time")
origin <- as.Date(str_extract(time_units$value, "\\d{4}-\\d{2}-\\d{2}"))
if (grepl("hours", time_units$value, ignore.case = TRUE)) {
  time_dates <- as.Date(origin + as.numeric(time_raw) / 24)
} else {
  time_dates <- as.Date(origin + as.numeric(time_raw))
}
time_dates <- as.Date(time_dates)
renv_array <- ncvar_get(nc, "R_env")
renv_array[renv_array == -9999] <- NA
nc_close(nc)

lat_seasons <- tibble()
lat_sample <- seq(8, 23, by = 1)
for (target_lat in lat_sample) {
  lat_idx <- which.min(abs(lat_vals - target_lat))
  renv_at_lat <- apply(renv_array[, lat_idx, ], 2, mean, na.rm = TRUE)
  doys <- as.integer(format(time_dates, "%j"))
  seasonal <- tibble(doy = doys, renv = renv_at_lat) %>%
    group_by(doy) %>%
    summarise(mean_renv = mean(renv, na.rm = TRUE), .groups = "drop") %>%
    mutate(lat = target_lat)
  lat_seasons <- bind_rows(lat_seasons, seasonal)
}


# ##############################################################################
#  LAYER 3: WITHIN-SEASON DYNAMICS  (uses lineage_uid correctly)
# ##############################################################################
cat("\n", strrep("=", 80), "\n")
cat("LAYER 3: Within-season dynamics\n")
cat(strrep("=", 80), "\n")

model_df <- model_df %>%
  mutate(
    renv_at_tmrca_z = safe_scale(renv_at_tmrca),
    region_year   = paste(region, tmrca_year, sep = "_"),
    region_year_f = factor(region_year),
    genotype_f    = factor(genotype),
    year_f        = factor(tmrca_year),
    region_f      = factor(region)
  ) %>%
  group_by(region, tmrca_year) %>%
  mutate(
    renv_inst_within_z = safe_scale(renv_at_tmrca),
    cum_post_within_z  = safe_scale(cum_renv_post_tmrca)
  ) %>%
  ungroup()

# --- L3a: Size ~ instantaneous R_env (within region-year) ---
cat("\n--- L3a: size ~ instant R_env (within region-year) ---\n")
l3a <- fit_rubins(model_df,
                  "ntaxa ~ renv_inst_within_z + (1 | region_year_f) + (1 | genotype_f)",
                  "L3a: size ~ instant R (within ry)", family = "negbin")

# --- L3b: Size ~ instant R_env (between-region) ---
cat("\n--- L3b: size ~ instant R_env (between) ---\n")
l3b <- fit_rubins(model_df,
                  "ntaxa ~ renv_at_tmrca_z + (1 | year_f) + (1 | genotype_f)",
                  "L3b: size ~ instant R (between)", family = "negbin")

# --- L3c: R_env at intro vs all weeks ---
cat("\n--- L3c: R_env at introduction vs random expectation ---\n")
intro_vs_random <- model_df %>%
  filter(!is.na(renv_at_tmrca)) %>%
  group_by(region) %>%
  summarise(mean_renv_at_intro = mean(renv_at_tmrca, na.rm = TRUE), .groups = "drop") %>%
  left_join(
    regional_weekly %>% group_by(region) %>%
      summarise(mean_renv_allweeks = mean(week_renv, na.rm = TRUE), .groups = "drop"),
    by = "region"
  ) %>%
  mutate(enrichment = mean_renv_at_intro / mean_renv_allweeks)

for (i in seq_len(nrow(intro_vs_random))) {
  r <- intro_vs_random[i, ]
  cat(sprintf("  %s: R_env at intro=%.3f, all weeks=%.3f, enrichment=%.3f\n",
              r$region, r$mean_renv_at_intro, r$mean_renv_allweeks, r$enrichment))
}

# --- L3d: Joint model ---
cat("\n--- L3d: size ~ instant + cumulative post (within region-year) ---\n")
l3d <- fit_rubins(model_df,
                  "ntaxa ~ renv_inst_within_z + cum_post_within_z + (1 | region_year_f) + (1 | genotype_f)",
                  "L3d: size ~ instant+cum (within ry)", family = "negbin")

all_pooled <- bind_rows(l3a$pooled, l3b$pooled, l3d$pooled)
all_per_post <- bind_rows(l3a$per_posterior, l3b$per_posterior, l3d$per_posterior)

# Print results
cat("\n\n", strrep("=", 110), "\n")
cat("LAYER 3 RESULTS\n")
cat(strrep("=", 110), "\n\n")

renv_results <- all_pooled %>% filter(!str_detect(term, "Intercept"))
cat(sprintf("%-55s %10s %24s %8s %6s %5s\n",
            "Model / Term", "Estimate", "95% CI", "p", "λ%", "sing"))
cat(strrep("-", 110), "\n")
for (i in seq_len(nrow(renv_results))) {
  r <- renv_results[i, ]
  sig <- case_when(r$p_value<0.001~"***",r$p_value<0.01~"**",r$p_value<0.05~"*",r$p_value<0.1~"†",TRUE~"")
  cat(sprintf("%-55s %10.3f (%8.3f, %8.3f) %7.4f%-3s %4.1f%% %4d\n",
              paste(r$model, r$term), r$estimate, r$ci_lower, r$ci_upper,
              r$p_value, sig, r$lambda*100, r$n_singular))
}

write_csv(all_pooled, file.path(out_dir, "layer3_pooled_v2.csv"))
write_csv(all_per_post, file.path(out_dir, "layer3_per_posterior_v2.csv"))


# ##############################################################################
#  FIGURE
# ##############################################################################
cat("\n=== Building figure ===\n")

# --- Panel A: Seasonal cycle + PROPER introduction densities ---
# Use one representative posterior sample for density (or all with transparency)
# Each row in model_df is already one intro per posterior sample — safe to plot all
# (the density naturally averages over posterior uncertainty)
p1a <- ggplot() +
  geom_ribbon(data = seasonal_cycle,
              aes(x = doy, ymin = q10, ymax = q90, fill = region), alpha = 0.1) +
  geom_line(data = seasonal_cycle,
            aes(x = doy, y = mean_renv, colour = region), linewidth = 0.8) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey40") +
  # Introduction density: use ALL rows (each posterior sample contributes equally)
  # This IS the posterior-averaged density
  geom_density(data = model_df,
               aes(x = tmrca_doy, y = after_stat(scaled) * 0.5 + 0.15,
                   colour = region),
               linewidth = 0.6, alpha = 0.5, show.legend = FALSE) +
  # Also show ptmrca density (dashed) for comparison
  geom_density(data = model_df %>% filter(is.finite(ptmrca_doy)),
               aes(x = ptmrca_doy, y = after_stat(scaled) * 0.5 + 0.15,
                   colour = region),
               linewidth = 0.4, linetype = "dashed", alpha = 0.3,
               show.legend = FALSE) +
  scale_colour_manual(values = colours, labels = labels_short) +
  scale_fill_manual(values = colours, labels = labels_short) +
  scale_x_continuous(breaks = c(1, 91, 182, 274), labels = c("Jan","Apr","Jul","Oct")) +
  coord_cartesian(ylim = c(0, 2.2)) +
  labs(title = "A) Introductions within R_env transmission windows",
       subtitle = "Solid density: tmrca | Dashed: ptmrca (entry proxy)",
       x = "Day of year", y = expression(R[env]),
       colour = NULL, fill = NULL) +
  theme_minimal(base_size = 11) +
  theme(legend.position = c(0.75, 0.2))

# --- Panel B: Enrichment ---
frac_plot <- enrichment_summary %>%
  select(region, med_frac, frac_year) %>%
  rename(Introductions = med_frac, `Year R>1` = frac_year) %>%
  pivot_longer(-region, names_to = "type", values_to = "fraction") %>%
  mutate(region = factor(region, levels = region_order))

p1b <- frac_plot %>%
  ggplot(aes(x = region, y = fraction, fill = type)) +
  geom_col(position = "dodge", alpha = 0.8) +
  scale_fill_manual(values = c("Introductions" = "steelblue", "Year R>1" = "grey60")) +
  scale_x_discrete(labels = labels_short) +
  scale_y_continuous(labels = percent) +
  labs(title = "B) Introductions enriched during R>1",
       x = NULL, y = "Fraction", fill = NULL) +
  theme_minimal(base_size = 11) +
  theme(legend.position = c(0.25, 0.85))

# --- Panel C: Pixel map ---
p2a <- pixel_means %>%
  ggplot(aes(x = lon, y = lat, fill = mean_renv)) +
  geom_tile() +
  scale_fill_viridis_c(option = "inferno", limits = c(0.5, 2),
                       oob = squish, name = expression(bar(R)[env])) +
  coord_quickmap() +
  labs(title = "C) Pixel-level R_env", x = "Longitude", y = "Latitude") +
  theme_minimal(base_size = 11)

# --- Panel D: Latitude gradient ---
p2b <- lat_gradient %>%
  ggplot(aes(x = lat_bin, y = mean_renv)) +
  geom_ribbon(aes(ymin = mean_renv - sd_renv, ymax = mean_renv + sd_renv),
              fill = "steelblue", alpha = 0.2) +
  geom_point(aes(size = n_pixels), colour = "steelblue", alpha = 0.7) +
  geom_smooth(method = "lm", colour = "black", linewidth = 0.8, se = FALSE) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey40") +
  annotate("rect", xmin=7, xmax=11.5, ymin=-Inf, ymax=Inf,
           fill=colours["Southern_Vietnam"], alpha=0.05) +
  annotate("rect", xmin=11.5, xmax=16, ymin=-Inf, ymax=Inf,
           fill=colours["Central_Vietnam"], alpha=0.05) +
  annotate("rect", xmin=16, xmax=24, ymin=-Inf, ymax=Inf,
           fill=colours["Northern_Vietnam"], alpha=0.05) +
  scale_size_continuous(range = c(1, 4), guide = "none") +
  labs(title = sprintf("D) Latitudinal gradient (β=%.3f/°lat, R²=%.2f)",
                       coef(lat_model)[2], summary(lat_model)$r.squared),
       x = "Latitude (°N)", y = expression(Mean~R[env])) +
  theme_minimal(base_size = 11)

# --- Panel E: Latitude-season heatmap ---
p2c <- lat_seasons %>%
  ggplot(aes(x = doy, y = factor(lat), fill = mean_renv)) +
  geom_tile() +
  scale_fill_viridis_c(option = "inferno", limits = c(0, 2.2),
                       oob = squish, name = expression(R[env])) +
  scale_x_continuous(breaks = c(1,91,182,274), labels = c("Jan","Apr","Jul","Oct")) +
  geom_hline(yintercept = which.min(abs(lat_sample - 16)) + 0.5,
             linetype = "dashed", colour = "white", linewidth = 0.5) +
  geom_hline(yintercept = which.min(abs(lat_sample - 11)) + 0.5,
             linetype = "dashed", colour = "white", linewidth = 0.5) +
  labs(title = "E) Seasonal R_env by latitude",
       x = "Day of year", y = "Latitude (°N)") +
  theme_minimal(base_size = 11)

# --- Panel F: tmrca vs ptmrca timing comparison ---
p_timing_comp <- timing_per_post %>%
  pivot_longer(cols = c(med_tmrca_doy, med_ptmrca_doy, med_entry_doy),
               names_to = "metric", values_to = "doy") %>%
  filter(!is.na(doy)) %>%
  mutate(
    metric_label = case_when(
      metric == "med_tmrca_doy"  ~ "tmrca\n(establishment)",
      metric == "med_ptmrca_doy" ~ "ptmrca\n(entry proxy)",
      metric == "med_entry_doy"  ~ "midpoint\n(best estimate)"
    ),
    region = factor(region, levels = region_order)
  ) %>%
  ggplot(aes(x = metric_label, y = doy, fill = region)) +
  geom_boxplot(alpha = 0.6, outlier.size = 0.3) +
  facet_wrap(~region, labeller = labeller(region = labels_short)) +
  scale_fill_manual(values = colours, guide = "none") +
  scale_y_continuous(breaks = c(1,91,182,274,365),
                     labels = c("Jan","Apr","Jul","Oct","Dec")) +
  labs(title = "F) Introduction timing: tmrca vs ptmrca vs midpoint",
       subtitle = "Per-posterior-sample medians (n=199 trees)",
       x = NULL, y = "Day of year") +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(size = 8))

# --- Panel G: Coefficients ---
p3b <- all_per_post %>%
  filter(!str_detect(term, "Intercept"), !is.na(estimate)) %>%
  mutate(model_short = case_when(
    str_detect(model, "L3a") ~ "Size ~ instant R_env\n(within region-year)",
    str_detect(model, "L3b") ~ "Size ~ instant R_env\n(between regions)",
    str_detect(model, "L3d") & str_detect(term, "inst") ~ "Size ~ instant R_env\n(joint: within ry)",
    str_detect(model, "L3d") & str_detect(term, "cum") ~ "Size ~ cum post-TMRCA\n(joint: within ry)",
    TRUE ~ paste(model, term)
  )) %>%
  ggplot(aes(x = estimate)) +
  geom_histogram(bins = 30, fill = "steelblue", alpha = 0.7) +
  geom_vline(xintercept = 0, linewidth = 1) +
  facet_wrap(~model_short, scales = "free", ncol = 2) +
  labs(title = "G) Coefficient distributions",
       x = "Coefficient (NB log-link)", y = "Count") +
  theme_minimal(base_size = 10)

# --- Assemble ---
fig <- (p1a | p1b) /
  (p2a | p2b | p2c) /
  (p_timing_comp | p3b) +
  plot_annotation(
    title = "Environmental Suitability Shapes Dengue Introduction Dynamics Across Vietnam",
    subtitle = "Layer 1: Seasonal alignment | Layer 2: Spatial gradient | Layer 3: Within-season growth",
    theme = theme(plot.title = element_text(size = 15, face = "bold"),
                  plot.subtitle = element_text(size = 11))
  ) +
  plot_layout(heights = c(1, 1, 1))

ggsave(file.path(out_dir, "fig_multilayer_v2.pdf"), fig, width = 18, height = 18)
ggsave(file.path(out_dir, "fig_multilayer_v2.png"), fig, width = 18, height = 18, dpi = 150)

cat("\n\nDone! Results in:", out_dir, "\n")
