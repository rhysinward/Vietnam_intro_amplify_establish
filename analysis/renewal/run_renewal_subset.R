## run_renewal_subset.R <YEAR_MIN>
## TASK 6 — recency sensitivity.  Re-run the full renewal pipeline (calibration
## + establishment/amplification contrasts) on the subset of introductions with
## intro_year >= YEAR_MIN, keeping the full-window (1999+) run as the PRIMARY
## result.  Applies the SAME six geomean patches as run_renewal_v3_geomean.R
## (so the amplification target is the Fig 3c geometric-mean estimator and the
## numbers are directly comparable), PLUS one extra patch that injects the
## intro_year >= YEAR_MIN cut into the model_df filter.  Fully isolated outputs.
##
## Usage:  Rscript run_renewal_subset.R 2019
##         Rscript run_renewal_subset.R 2017

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("usage: Rscript run_renewal_subset.R <YEAR_MIN>")
YEAR_MIN <- as.integer(args[1])
if (is.na(YEAR_MIN)) stop("YEAR_MIN must be an integer year")

ROOT       <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal"
NEW_BASE   <- file.path(ROOT, "model_input")
SCRIPT_SRC <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/code/multilayer_renewal_simple.R"
SCRIPT_DST <- file.path(ROOT, sprintf("multilayer_renewal_simple_subset%d.R", YEAR_MIN))
OUT_DIR    <- file.path(ROOT, sprintf("results_renewal_simple_v3_geomean_y%d", YEAR_MIN))

txt <- paste(readLines(SCRIPT_SRC), collapse = "\n")

# 0) Repoint inputs / outputs ------------------------------------------------
txt <- sub(
  'base_dir <- "/Users/rhysinward/Documents/multilayer_analysis_vietnam"',
  sprintf('base_dir <- "%s"', NEW_BASE), txt, fixed = TRUE)
txt <- sub(
  'out_dir  <- file.path(base_dir, "results_renewal_simple")',
  sprintf('out_dir  <- "%s"', OUT_DIR), txt, fixed = TRUE)

# 1) Observed amplification target: add mean(log10 ntaxa) --------------------
stopifnot(grepl(
  'obs_amp <- df_calib %>%\n  filter(ntaxa >= 2) %>%\n  group_by(genotype) %>%\n  summarise(median_ntaxa = median(ntaxa), .groups = "drop")',
  txt, fixed = TRUE))
txt <- sub(
'obs_amp <- df_calib %>%
  filter(ntaxa >= 2) %>%
  group_by(genotype) %>%
  summarise(median_ntaxa = median(ntaxa), .groups = "drop")',
'obs_amp <- df_calib %>%
  filter(ntaxa >= 2) %>%
  group_by(genotype) %>%
  summarise(mean_log10_ntaxa = mean(log10(ntaxa)),
            median_ntaxa     = median(ntaxa),
            .groups = "drop")',
txt, fixed = TRUE)

# 2) Calibration-objective amplification block — geometric-mean both sides. --
stopifnot(grepl(
'  # Amplification: log-ratio of median cumulative (established)
  sa <- sim %>% filter(p_estab > 0.1, is.finite(mean_cumulative)) %>%
    group_by(genotype) %>%
    summarise(med_C = median(mean_cumulative, na.rm = TRUE), .groups = "drop")
  loss_amp <- if (nrow(sa) == 2 && all(sa$med_C > 0)) {
    sim_ratio <- sa$med_C[sa$genotype == "2II"] / sa$med_C[sa$genotype == "2V"]
    obs_ratio <- obs_amp$median_ntaxa[obs_amp$genotype == "2II"] /
                 obs_amp$median_ntaxa[obs_amp$genotype == "2V"]
    (log(sim_ratio) - log(obs_ratio))^2
  } else 1',
  txt, fixed = TRUE))
txt <- sub(
'  # Amplification: log-ratio of median cumulative (established)
  sa <- sim %>% filter(p_estab > 0.1, is.finite(mean_cumulative)) %>%
    group_by(genotype) %>%
    summarise(med_C = median(mean_cumulative, na.rm = TRUE), .groups = "drop")
  loss_amp <- if (nrow(sa) == 2 && all(sa$med_C > 0)) {
    sim_ratio <- sa$med_C[sa$genotype == "2II"] / sa$med_C[sa$genotype == "2V"]
    obs_ratio <- obs_amp$median_ntaxa[obs_amp$genotype == "2II"] /
                 obs_amp$median_ntaxa[obs_amp$genotype == "2V"]
    (log(sim_ratio) - log(obs_ratio))^2
  } else 1',
'  sa <- sim %>%
    filter(p_estab > 0.1, is.finite(mean_cumulative), mean_cumulative > 0) %>%
    group_by(genotype) %>%
    summarise(mean_log10_C = mean(log10(mean_cumulative), na.rm = TRUE),
              .groups = "drop")
  loss_amp <- if (nrow(sa) == 2 && all(is.finite(sa$mean_log10_C))) {
    sim_contrast <- sa$mean_log10_C[sa$genotype == "2II"] -
                    sa$mean_log10_C[sa$genotype == "2V"]
    obs_contrast <- obs_amp$mean_log10_ntaxa[obs_amp$genotype == "2II"] -
                    obs_amp$mean_log10_ntaxa[obs_amp$genotype == "2V"]
    (sim_contrast - obs_contrast)^2
  } else 1',
txt, fixed = TRUE)

# 3) Observed-target printout line -------------------------------------------
old3 <- "  cat(sprintf(\"    %-4s: p_estab=%.2f, median_ntaxa=%d\\n\",\n              obs_estab$genotype[i], obs_estab$p_estab_obs[i],\n              obs_amp$median_ntaxa[obs_amp$genotype == obs_estab$genotype[i]]))"
new3 <- "  g <- obs_estab$genotype[i]\n  cat(sprintf(\"    %-4s: p_estab=%.2f, mean(log10 ntaxa)=%.3f (median %d)\\n\",\n              g, obs_estab$p_estab_obs[i],\n              obs_amp$mean_log10_ntaxa[obs_amp$genotype == g],\n              obs_amp$median_ntaxa[obs_amp$genotype == g]))"
stopifnot(grepl(old3, txt, fixed = TRUE)); txt <- sub(old3, new3, txt, fixed = TRUE)

# 4) Per-region amplification table — add mean_log10_C primary summary. ------
stopifnot(grepl(
'amplification_by <- per_tree %>%
  group_by(genotype, region) %>%
  summarise(median_C = median(mean_C),
            q025 = quantile(mean_C, 0.025),
            q975 = quantile(mean_C, 0.975),
            .groups = "drop")',
  txt, fixed = TRUE))
txt <- sub(
'amplification_by <- per_tree %>%
  group_by(genotype, region) %>%
  summarise(median_C = median(mean_C),
            q025 = quantile(mean_C, 0.025),
            q975 = quantile(mean_C, 0.975),
            .groups = "drop")',
'amplification_by <- per_tree %>%
  filter(mean_C > 0) %>%
  group_by(genotype, region) %>%
  summarise(mean_log10_C      = mean(log10(mean_C)),
            mean_log10_C_q025 = quantile(log10(mean_C), 0.025),
            mean_log10_C_q975 = quantile(log10(mean_C), 0.975),
            median_C = median(mean_C),
            q025 = quantile(mean_C, 0.025),
            q975 = quantile(mean_C, 0.975),
            .groups = "drop")',
txt, fixed = TRUE)

# 5) Per-tree contrast — add amp_log10_contrast ------------------------------
stopifnot(grepl(
'per_tree_geno <- sim_full %>%
  group_by(posterior_sample, genotype) %>%
  summarise(p_estab = mean(p_estab),
            med_C   = median(mean_cumulative), .groups = "drop")',
  txt, fixed = TRUE))
txt <- sub(
'per_tree_geno <- sim_full %>%
  group_by(posterior_sample, genotype) %>%
  summarise(p_estab = mean(p_estab),
            med_C   = median(mean_cumulative), .groups = "drop")',
'per_tree_geno <- sim_full %>%
  group_by(posterior_sample, genotype) %>%
  summarise(p_estab      = mean(p_estab),
            med_C        = median(mean_cumulative),
            mean_log10_C = mean(log10(pmax(mean_cumulative, 1)),
                                na.rm = TRUE),
            .groups = "drop")',
txt, fixed = TRUE)

stopifnot(grepl(
'tree_contrast <- per_tree_geno %>%
  pivot_wider(names_from = genotype, values_from = c(p_estab, med_C)) %>%
  filter(!is.na(p_estab_2II), !is.na(p_estab_2V),
         med_C_2II > 0, med_C_2V > 0) %>%
  mutate(
    estab_lor = log(p_estab_2II / pmax(1 - p_estab_2II, 0.01)) -
                log(p_estab_2V  / pmax(1 - p_estab_2V,  0.01)),
    amp_log_ratio = log(med_C_2II / med_C_2V)
  )',
  txt, fixed = TRUE))
txt <- sub(
'tree_contrast <- per_tree_geno %>%
  pivot_wider(names_from = genotype, values_from = c(p_estab, med_C)) %>%
  filter(!is.na(p_estab_2II), !is.na(p_estab_2V),
         med_C_2II > 0, med_C_2V > 0) %>%
  mutate(
    estab_lor = log(p_estab_2II / pmax(1 - p_estab_2II, 0.01)) -
                log(p_estab_2V  / pmax(1 - p_estab_2V,  0.01)),
    amp_log_ratio = log(med_C_2II / med_C_2V)
  )',
'tree_contrast <- per_tree_geno %>%
  pivot_wider(names_from = genotype,
              values_from = c(p_estab, med_C, mean_log10_C)) %>%
  filter(!is.na(p_estab_2II), !is.na(p_estab_2V),
         is.finite(mean_log10_C_2II), is.finite(mean_log10_C_2V)) %>%
  mutate(
    estab_lor          = log(p_estab_2II / pmax(1 - p_estab_2II, 0.01)) -
                         log(p_estab_2V  / pmax(1 - p_estab_2V,  0.01)),
    amp_log10_contrast = mean_log10_C_2II - mean_log10_C_2V,
    amp_log_ratio      = log(pmax(med_C_2II, 1) / pmax(med_C_2V, 1))
  )',
txt, fixed = TRUE)

stopifnot(grepl(
'tree_summary <- tibble(
  metric = c("estab_lor", "amp_log_ratio"),
  median = c(median(tree_contrast$estab_lor),
             median(tree_contrast$amp_log_ratio)),
  q025   = c(quantile(tree_contrast$estab_lor, 0.025),
             quantile(tree_contrast$amp_log_ratio, 0.025)),
  q975   = c(quantile(tree_contrast$estab_lor, 0.975),
             quantile(tree_contrast$amp_log_ratio, 0.975)),
  n_trees = nrow(tree_contrast)
)',
  txt, fixed = TRUE))
txt <- sub(
'tree_summary <- tibble(
  metric = c("estab_lor", "amp_log_ratio"),
  median = c(median(tree_contrast$estab_lor),
             median(tree_contrast$amp_log_ratio)),
  q025   = c(quantile(tree_contrast$estab_lor, 0.025),
             quantile(tree_contrast$amp_log_ratio, 0.025)),
  q975   = c(quantile(tree_contrast$estab_lor, 0.975),
             quantile(tree_contrast$amp_log_ratio, 0.975)),
  n_trees = nrow(tree_contrast)
)',
'tree_summary <- tibble(
  metric = c("estab_lor", "amp_log10_contrast", "amp_log_ratio"),
  median = c(median(tree_contrast$estab_lor),
             median(tree_contrast$amp_log10_contrast),
             median(tree_contrast$amp_log_ratio)),
  q025   = c(quantile(tree_contrast$estab_lor, 0.025),
             quantile(tree_contrast$amp_log10_contrast, 0.025),
             quantile(tree_contrast$amp_log_ratio, 0.025)),
  q975   = c(quantile(tree_contrast$estab_lor, 0.975),
             quantile(tree_contrast$amp_log10_contrast, 0.975),
             quantile(tree_contrast$amp_log_ratio, 0.975)),
  n_trees = nrow(tree_contrast)
)',
txt, fixed = TRUE)

old6 <- "cat(sprintf(\"    Amplification log-ratio : %.2f  [%.2f, %.2f]\\n\",\n            tree_summary$median[2], tree_summary$q025[2], tree_summary$q975[2]))"
new6 <- "cat(sprintf(\"    Amplification log10 contrast : %.3f  [%.3f, %.3f]\\n\",\n            tree_summary$median[2], tree_summary$q025[2], tree_summary$q975[2]))\ncat(sprintf(\"    [legacy] log ratio of medians : %.2f  [%.2f, %.2f]\\n\",\n            tree_summary$median[3], tree_summary$q025[3], tree_summary$q975[3]))"
stopifnot(grepl(old6, txt, fixed = TRUE)); txt <- sub(old6, new6, txt, fixed = TRUE)

# 6) TASK 6 year-filter patch — inject intro_year >= YEAR_MIN -----------------
stopifnot(grepl(
'  filter(intro_year >= min(regional_weekly$year),
         region %in% region_order)',
  txt, fixed = TRUE))
txt <- sub(
'  filter(intro_year >= min(regional_weekly$year),
         region %in% region_order)',
sprintf('  filter(intro_year >= %d,                 # TASK 6 recency cut
         region %%in%% region_order)', YEAR_MIN),
txt, fixed = TRUE)

dir.create(file.path(OUT_DIR, "tables"),  recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT_DIR, "figures"), recursive = TRUE, showWarnings = FALSE)
writeLines(txt, SCRIPT_DST)
cat(sprintf("TASK 6 subset run: YEAR_MIN=%d\n  script -> %s\n  out    -> %s\n",
            YEAR_MIN, SCRIPT_DST, OUT_DIR))
cat("Patch sanity — mean_log10_ntaxa:", sum(grepl("mean_log10_ntaxa", strsplit(txt,"\n")[[1]])),
    "| amp_log10_contrast:", sum(grepl("amp_log10_contrast", strsplit(txt,"\n")[[1]])),
    "| year filter:", sum(grepl(sprintf("intro_year >= %d", YEAR_MIN), strsplit(txt,"\n")[[1]])), "\n")

source(SCRIPT_DST)
