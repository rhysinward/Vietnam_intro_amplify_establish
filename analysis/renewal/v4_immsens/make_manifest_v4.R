#!/usr/bin/env Rscript
# ==============================================================================
# DENV-2 Vietnam renewal — v4 REPRODUCIBILITY MANIFEST + methods_from_code
# (audit Task 10).  Run per period AFTER the renewal run for that period.
#
# Usage: Rscript make_manifest_v4.R [period]   (default final)
# ==============================================================================
suppressPackageStartupMessages({ library(yaml); library(digest); library(readr); library(dplyr) })
V4 <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal/v4"
source(file.path(V4, "renewal_engine_v4.R"))

args <- commandArgs(trailingOnly = TRUE)
period <- if (length(args) >= 1) args[1] else "final"
year_min <- c(final = NA, y2017 = 2017, y2019 = 2019)[[period]]; if (is.na(year_min)) year_min <- NULL
RROOT <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal"
DIRBASE <- Sys.getenv("V4_DIRBASE", "results_renewal_simple_v4_")
out_dir <- file.path(RROOT, paste0(DIRBASE, period))
cfg <- make_engine_config(out_dir = out_dir, year_min = year_min)
# audit R3: amplification is interpretable only for the full-period run; the
# restricted-period runs are establishment sensitivities and their amplification
# magnitudes must not be interpreted.
amplification_interpretable <- (period == "final")

sha <- function(f) if (file.exists(f)) digest(file = f, algo = "sha256") else NA
now <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")

## git: the snakemake pipeline repo is tracked; the analysis scripts are NOT.
git_hash <- tryCatch(system(
  "git -C /Users/rhysinward/Documents/Chapter_1_Vietnam/snakemake_workflow/workflow rev-parse HEAD",
  intern = TRUE), error = function(e) NA)
git_hash <- if (length(git_hash)) git_hash[1] else NA

v4_scripts <- list.files(V4, pattern = "\\.R$", full.names = TRUE)
v4_scripts <- c(v4_scripts,
                "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_plots/make_figure2D_v4.R")
inputs <- c(
  intro_2II = file.path(cfg$base_dir, "posterior_introductions_2II.tsv"),
  intro_2V  = file.path(cfg$base_dir, "posterior_introductions_2V.tsv"),
  renv_primary = cfg$renv_path,
  renv_area = file.path(cfg$base_dir, "regional_weekly_renv.csv"),
  r_env_netcdf = file.path(RROOT, "vietnam_r0_environmental_v3.nc"))

pkgs <- c("dplyr","tidyr","readr","ggplot2","patchwork","scales","coda","yaml",
          "jsonlite","digest","sf","terra","MASS","parallel","numDeriv")
pkg_ver <- sapply(pkgs, function(p)
  tryCatch(as.character(packageVersion(p)), error = function(e) NA))

## run facts from the produced tables
cp_path <- file.path(out_dir, "tables", "calibrated_parameters.csv")
cp <- if (file.exists(cp_path)) read_csv(cp_path, show_col_types = FALSE) else NULL
getp <- function(p) if (!is.null(cp)) cp$value[cp$parameter == p] else NA
n_trees <- tryCatch({
  s <- readRDS(file.path(out_dir, "sim_full.rds")); dplyr::n_distinct(s$sim_full$posterior_sample)
}, error = function(e) NA)

manifest <- list(
  run = list(period = period, year_min = ifelse(is.null(year_min), "all", year_min),
             datetime = now, out_dir = out_dir, engine_version = cfg$engine_version),
  version_control = list(
    snakemake_pipeline_git_hash = git_hash,
    snakemake_pipeline_remote = "https://github.com/rhysinward/Vietnam_intro_amplify_establish",
    CAVEAT = paste("The renewal/figure ANALYSIS scripts (data_for_renweal/v4, data_for_plots)",
                   "are NOT under version control; per-file SHA-256 checksums are recorded below.")),
  script_checksums_sha256 = setNames(lapply(v4_scripts, sha), basename(v4_scripts)),
  input_checksums_sha256 = setNames(lapply(inputs, sha), names(inputs)),
  seeds = list(base_seed = cfg$base_seed, calib_seed = cfg$calib_seed,
               sim_seed = 2024L, subset_seeds = "100 + 1..N (calibration_robustness)",
               timing_cf_reassign_seed = "90000 + r", note = "all seeds fixed & recorded"),
  software = list(R = R.version.string, platform = R.version$platform,
                  packages = as.list(pkg_ver)),
  data_dimensions = list(
    n_posterior_trees = n_trees,
    n_sim_per_intro_production = cfg$n_sim_per_intro,
    n_sim_calibration = cfg$n_sim_calib, n_calib_trees = cfg$n_calib_trees),
  calibration = list(
    mode = "establishment_only (primary)",
    objective = "tree-balanced phylogenetic establishment contrast only; amplification does NOT enter the objective and is an external validation check",
    primary_weights = "c(w_estab=1, w_amp=0)"),
  beta_geno_interpretation = list(
    definition = "exp(beta_geno) is the multiplicative effect associated with DENV-2II on R_eff within the renewal model, conditional on the modelled environment and susceptible depletion",
    is_NOT = "NOT an establishment odds ratio; NOT a directly identified intrinsic transmissibility estimate",
    nature = "a calibrated residual genotype-associated parameter that may absorb intrinsic viral properties, unmodelled immune context and other genotype-associated factors",
    note = "the establishment log-odds ratio is reported SEPARATELY from exp(beta_geno)"),
  amplification_interpretable = amplification_interpretable,
  estimator_definitions = list(
    amplification_estimand = "within each posterior tree, genotype and region, established simulation replicates are pooled across introductions and their mean log10 cumulative infections computed; this weights each introduction's conditional amplification by its simulated establishment probability (NOT an equal-weighted mean over introductions)",
    conditional_amplification = "cumulative infections among ESTABLISHED replicates only; NA if none establish",
    unconditional_diagnostic = "mean cumulative over ALL replicates (diagnostic only; not 'amplification after establishment')"),
  establishment_definitions = list(
    latent_epidemiological = sprintf("persistence >= %d weeks AND cumulative >= %d",
                                     cfg$estab_min_weeks, cfg$estab_min_cumul),
    sampled_proxy_primary = "at least two sampled taxa (no sampling-duration threshold)",
    sampled_proxy_sensitivities = "additional sampling-span requirements of 2, 3, 4 and 6 weeks; and a stricter definition of at least three sampled taxa spanning at least three weeks",
    sampled_proxy_ladder = names(cfg$proxy_defs)),
  R_env = list(primary_input = cfg$renv_path,
               method = "population-weighted over exact province polygons, land-masked",
               sensitivity = "bounding-box + cosine-area (legacy regional_weekly_renv.csv)"),
  calibrated_parameters = if (!is.null(cp))
    list(alpha = getp("alpha"), beta_geno = getp("beta_geno"),
         exp_beta_geno = getp("beta_geno_ratio"), k = getp("k"),
         converged = getp("converged")) else "run not yet complete")

write_yaml(manifest, file.path(out_dir, "tables", "run_manifest.yaml"))
cat("Wrote run_manifest.yaml for period", period, "\n")

## ---- methods_from_code.md (prose derived from the code, once, into final) ----
if (period == "final") {
  md <- c(
"# Methods derived from the v4 code",
"",
"*Auto-generated by `make_manifest_v4.R` from the executed code and configuration.",
"This describes exactly what the final code does; it does not reproduce manuscript wording.*",
"",
"## 1. Introductions",
"Posterior introductions for genotypes DENV-2II and DENV-2V are read from",
"`posterior_introductions_{2II,2V}.tsv` (1000 posterior trees each). Each introduction",
"has a target region (Northern/Central/Southern Vietnam), a TMRCA (decimal year, mapped",
"to an introduction year and ISO week), a descendant-taxon count `ntaxa`, and the",
"first/last sampling times of its descendants (`first_seen`,`last_seen`).",
"",
"## 2. Environmental suitability R_env",
"R_env is the gridded environmental reproduction number (Perkins suitability, forward-",
"smoothed) on a 0.25 deg grid. The PRIMARY regional weekly series is aggregated by",
"POPULATION weighting over exact GADM admin-1 province polygons dissolved into the three",
"regions (28/16/19 provinces), land-masked, using WorldPop `Asia_PPP_2020_adj_v2`. A",
"bounding-box + cosine-latitude area-weighted series is retained as a sensitivity.",
"",
"## 3. Latent renewal simulator",
"For each introduction, N stochastic replicates advance a weekly renewal process:",
"  R_eff(t) = alpha * R_env(region,t) * exp(beta_geno * 1{2II}) * S(t)",
"  I(t) ~ NegBinomial(mean = R_eff(t) * lambda(t), size = k),  lambda(t) = sum_s I(t-s) w(s)",
"where w is a discretised gamma generation-interval kernel (mean 16 d, SD 5 d, 6-week",
"support) and S(t) is susceptible depletion with effective pool N_eff and floor S_floor.",
"The simulator is replicate-vectorised; each introduction uses a deterministic seed",
"(reproducible; enables common random numbers in the timing counterfactual).",
"",
"## 4. Establishment (two distinct definitions)",
"LATENT epidemiological establishment (simulated): a replicate is established iff",
"persistence >= 6 weeks AND cumulative infections >= 5.",
"SAMPLED lineage establishment (observed, PRIMARY): we defined sampled lineage",
"establishment as an inferred introduction containing at least two sampled taxa. We",
"assessed sensitivity to additional sampling-span requirements of two, three, four and",
"six weeks and to a stricter definition requiring at least three sampled taxa spanning at",
"least three weeks. These two concepts are kept separate and both are recorded in metadata.",
"",
"## 5. Amplification (conditional on establishment; probability-weighted estimand)",
"Amplification is summarised over ESTABLISHED replicates ONLY, and is NA when no replicate",
"establishes; the unconditional cumulative mean (all replicates) is retained only as a",
"diagnostic. Within each posterior tree, genotype and region, we pooled established",
"simulation replicates across introductions and calculated their mean log10 cumulative",
"infections. This weights each introduction's conditional amplification according to its",
"simulated establishment probability (it is NOT an equal-weighted mean over introductions).",
"The genotype contrast is A(2II)-A(2V) within each tree, summarised across trees by the",
"median and 2.5/97.5% quantiles. The observed analogue restricts to proxy-established",
"introductions and uses mean(log10(ntaxa)).",
"",
"## 6. Calibration (establishment-only primary; amplification is validation)",
"We calibrated the renewal model to the tree-balanced phylogenetic establishment contrast.",
"Amplification did not contribute to the primary calibration objective; instead, we",
"compared model-implied conditional amplification with the observed descendant-taxa",
"contrast as an external validation check. c(alpha, beta_geno, k) are fitted by grid search",
"+ Nelder-Mead (the optimiser explicitly permits beta_geno <= 0).",
"exp(beta_geno) is the multiplicative effect associated with DENV-2II on R_eff within the",
"renewal model, conditional on the modelled environment and susceptible depletion. It is a",
"calibrated residual genotype-associated parameter, NOT an establishment odds ratio and NOT",
"a directly identified intrinsic transmissibility estimate; it may absorb intrinsic viral",
"properties, unmodelled immune context and other genotype-associated factors. The",
"establishment log-odds ratio is reported separately from exp(beta_geno).",
"Robustness (all establishment-only): >=10 independent tree subsets, a replicate-count",
"convergence analysis (50/100/200/500), parameter profiles over regularisation strength and",
"fixed k / fixed alpha, and an alpha x k nuisance grid fitting only beta_geno. Amplification-",
"weighted fits are retained only as a labelled dual-target sensitivity.",
"",
"## 7. Timing counterfactual",
"Two counterfactuals reassign 2II introduction timing from the 2V empirical distribution,",
"matched within tree+region where possible: (A) SEASON-ONLY replaces only week-of-year",
"(keeping year); (B) FULL replaces paired year+week. Each is repeated >=200 times with",
"common random numbers between factual and counterfactual; uncertainty combines posterior-",
"tree variation, temporal reassignment, and stochastic transmission.",
"",
"## 8. Observation model + sampling tipping",
"ntaxa is modelled as zero-truncated NegBinomial(mu = rho_g * C, size = phi) fitted by",
"maximum likelihood per posterior tree (C = simulated unconditional mean cumulative).",
"dispersion is genotype-specific (phi_2II, phi_2V) and the establishment-proxy",
"probability used in the tipping is conditioned on N>=1: P(N>=2|N>=1)=(1-P0-P1)/(1-P0).",
"The sampling tipping analysis asks by what factor 2V must be up-sampled before its",
">=2-taxa signal matches 2II's, propagating the fitted uncertainty; because phi_2V is not",
"internally identified (it sits at its bound), the tipping is reported as EXPLORATORY and",
"r* is not presented as a precise inferential threshold.",
"",
"## 9. Phylogeographic GLM (Figure 2D)",
"The discrete-trait GLM uses the 20-predictor model (origin/destination sample_size",
"retained). Predictor names and order are parsed from the XML design matrix (not hard-",
"coded). Replicate chains are recombined after a per-chain burn-in; convergence (ESS,",
"per-chain means, Gelman-Rubin, final states) is reported for coefficients, indicators,",
"CTI, likelihood, clock rate and the number of included predictors. Posterior inclusion",
"probability and the conditional coefficient (given inclusion) are displayed separately.",
"",
"## 10. Temporal sensitivities",
"The full-period analysis is primary. Restricted-period analyses (introductions from 2017",
"onward; from 2019 onward) repeat the entire pipeline into separate output directories and",
"are reported as ESTABLISHMENT sensitivities only. Their amplification magnitudes are NOT",
"interpreted (amplification_interpretable = FALSE); amplification outputs are retained only",
"as diagnostics. Regional estimates for cells with near-zero established introductions (e.g.",
"central Vietnam from 2019 onward) are suppressed and only the pooled direction is reported.")
  writeLines(md, file.path(out_dir, "tables", "methods_from_code.md"))
  cat("Wrote methods_from_code.md\n")
}
