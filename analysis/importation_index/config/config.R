## =============================================================================
## analysis_ch1_importation_index — central configuration
## Mobility-informed importation index for DENV-2 lineages (external validation
## of the Chapter 1 phylogeographic introductions). Self-contained: this analysis
## READS canonical Chapter 1 inputs but never writes outside its own folder.
## =============================================================================
suppressWarnings(suppressMessages({
  ok <- requireNamespace("dplyr", quietly = TRUE)
}))

## ---- roots ------------------------------------------------------------------
CH1        <- "/Users/rhysinward/Documents/Chapter_1_Vietnam"
BEAST      <- "/Users/rhysinward/Documents/grapevne_modules/Beast_Vietnam"
ANALYSIS   <- file.path(CH1, "analysis_ch1_importation_index")

DIR <- list(
  config     = file.path(ANALYSIS, "config"),
  scripts    = file.path(ANALYSIS, "scripts"),
  derived    = file.path(ANALYSIS, "derived_data"),
  models     = file.path(ANALYSIS, "model_outputs"),
  fig_main   = file.path(ANALYSIS, "figures_main"),
  fig_supp   = file.path(ANALYSIS, "figures_supplement"),
  tables     = file.path(ANALYSIS, "tables"),
  diag       = file.path(ANALYSIS, "diagnostics"),
  report     = file.path(ANALYSIS, "report")
)

## ---- INPUT FILES (canonical Chapter 1 sources; read-only) -------------------
IN <- list(
  ## passenger movements (IATA-derived, monthly, directional)
  flights_within = file.path(BEAST, "flight_data/flights_within_vietnam.csv"),
  flights_from   = file.path(BEAST, "flight_data/flights_from_vietnam.csv"),   # optional intl
  flights_to     = file.path(BEAST, "flight_data/flights_to_vietnam.csv"),     # optional intl

  ## region polygons (the Chapter 1 phylogeographic region definition; `location`)
  geojson_regions = file.path(BEAST, "visulisation/india_foi_combined_asia.geojson"),
  gadm_vnm_prov   = file.path(BEAST, "visulisation/gadm41_VNM_1.json"),        # province polygons

  ## dengue incidence (4 sentinel provinces, monthly, 1998-2020, per-capita built in)
  incidence = file.path(BEAST, "dengue_districts_19982020.csv"),

  ## inferred phylogeographic introductions (posterior; source/target/lineage/dates/taxa)
  intro_2II = file.path(CH1, "figure_2_data/posterior_introductions_2II.tsv"),
  intro_2V  = file.path(CH1, "figure_2_data/posterior_introductions_2V.tsv"),

  ## renewal-model per-introduction outcomes (establishment prob + amplification)
  sim_full   = file.path(CH1, "data_for_renweal/results_renewal_v4_1_final/sim_full.rds"),
  estab_tab  = file.path(CH1, "data_for_renweal/results_renewal_v4_1_final/tables/establishment_latent_by_region_genotype.csv"),
  amp_tab    = file.path(CH1, "data_for_renweal/results_renewal_v4_1_final/tables/amplification_conditional_by_region_genotype.csv"),
  contrast   = file.path(CH1, "data_for_renweal/results_renewal_v4_1_final/tables/estimand_tree_contrast_summary.csv"),

  ## environmental suitability at introduction (establishment-model covariate)
  renv = file.path(CH1, "data_for_renweal/model_input/regional_weekly_renv_population_weighted.csv"),

  ## shared Chapter 1 figure theme (GENO_PAL / REGION_PAL / NC_* sizing)
  theme = file.path(CH1, "data_for_plots/_theme_nc.R")
)

## ---- fixed analysis parameters ----------------------------------------------
PARAM <- list(
  regions = c("Northern_Vietnam", "Central_Vietnam", "Southern_Vietnam"),
  region_short = c(Northern_Vietnam = "North", Central_Vietnam = "Central",
                   Southern_Vietnam = "South"),
  genotypes = c("2II", "2V"),

  ## province -> region for the 4 sentinel incidence provinces (Chapter 1 definition;
  ## verified against the region geojson in 01_airport_region_mapping.R)
  incidence_prov_region = c(`Ha Noi` = "Northern_Vietnam",
                            `Khanh Hoa` = "Central_Vietnam",
                            `Dak Lak` = "Central_Vietnam",
                            `Dong Nai` = "Southern_Vietnam"),

  ## importation-index window = flights (2018-01..2023-11) INTERSECT incidence (..2021).
  ## Primary window 2018-2021 (full overlap); COVID years 2020-2021 excluded in sensitivity.
  index_month_min = "2018-01",
  index_month_max = "2021-12",
  precovid_month_max = "2019-12",   # sensitivity: pre-COVID only

  ## dengue infectiousness kernel = the Chapter 1 renewal generation interval
  ## (gamma, mean 16 d, SD 5 d). Used to convolve incidence into traveller-infectious prevalence.
  gi_mean_days = 16, gi_sd_days = 5, gi_horizon_weeks = 8,

  ## lineage-frequency smoothing
  min_genomes_primary = 10L,            # month needs >=10 DENV-2 genomes for observed freq
  min_genomes_grid = c(5L, 10L, 20L, 30L),
  rolling_window_months = 3L,
  beta_prior = c(a = 0.5, b = 0.5),     # Jeffreys prior for binomial smoothing

  ## small constant for log(M + eps)
  eps_log = 1e-6,

  ## primary establishment definition (matches renewal primary: persistence>=6wk & cumul>=5)
  estab_min_weeks = 6L, estab_min_cumul = 5L,

  n_perm = 1000L,
  seed = 20260720L
)

for (d in DIR) dir.create(d, showWarnings = FALSE, recursive = TRUE)
