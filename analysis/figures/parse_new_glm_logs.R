## Summarise the new (aridity-era) combined GLM logs for 2II and 2V.
## Logs are thinned: only location.coefficientsTimesIndicators{1..18}.
## Inclusion prob recovered exactly as mean(CTI != 0)  [CTI=0 iff indicator=0].
suppressPackageStartupMessages({ library(dplyr) })

LOGDIR <- "/Users/rhysinward/Documents/Chapter_1_Vietnam"

## rep1 predictor order (identical for 2II & 2V), aridity at slots 11-12
predictor_order <- c(
  "origin_min_temp","destination_min_temp",
  "origin_max_precip","destination_max_precip",
  "origin_min_precip","destination_min_precip",
  "origin_population","destination_population",
  "origin_pop_density","destination_pop_density",
  "origin_aridity","destination_aridity",
  "origin_evi","destination_evi",
  "origin_proportion_below_1700","destination_proportion_below_1700",
  "log_distance","border_adjacency")

category <- c(
  origin_min_temp="Temperature", destination_min_temp="Temperature",
  origin_max_precip="Precipitation", destination_max_precip="Precipitation",
  origin_min_precip="Precipitation", destination_min_precip="Precipitation",
  origin_population="Demographic", destination_population="Demographic",
  origin_pop_density="Demographic", destination_pop_density="Demographic",
  origin_aridity="Climate", destination_aridity="Climate",
  origin_evi="Habitat", destination_evi="Habitat",
  origin_proportion_below_1700="Geography", destination_proportion_below_1700="Geography",
  log_distance="Connectivity", border_adjacency="Connectivity")

parse_glm_log <- function(path, burnin_frac = 0.10) {
  d <- read.delim(path, comment.char = "#", check.names = FALSE)
  n <- nrow(d); d <- d[seq(floor(n * burnin_frac) + 1, n), , drop = FALSE]
  bind_rows(lapply(seq_along(predictor_order), function(k) {
    cti <- d[[paste0("location.coefficientsTimesIndicators", k)]]
    data.frame(
      slot = k,
      predictor = predictor_order[k],
      category  = category[predictor_order[k]],
      mean_cti  = mean(cti),
      lo        = quantile(cti, 0.025),
      hi        = quantile(cti, 0.975),
      incl_prob = mean(cti != 0),     # exact: CTI==0 iff indicator==0
      row.names = NULL)
  })) %>% mutate(BF_support = ifelse(incl_prob >= 0.5, "*", ""))
}

for (g in c("2II","2V")) {
  cat(sprintf("\n================= DENV-%s  (n states after 10%% burnin) =================\n", g))
  res <- parse_glm_log(file.path(LOGDIR, sprintf("lineage_%s_glm_dta_combined.log", g)))
  res %>%
    transmute(slot, predictor, category,
              `mean(coef x incl)` = sprintf("%+.3f", mean_cti),
              `95% CI` = sprintf("[%+.2f, %+.2f]", lo, hi),
              `incl.prob` = sprintf("%.2f", incl_prob),
              sig = BF_support) %>%
    as.data.frame() %>% print(row.names = FALSE)
}
cat("\n(incl.prob >= 0.50 flagged with * ; these are the 'supported' predictors)\n")
