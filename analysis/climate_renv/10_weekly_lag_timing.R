#!/usr/bin/env Rscript
# Step 10. Lag timing from weekly cases and daily climate.
#
# Monthly counts cannot separate a 2-week lag from a 6-week lag, so the timing
# of the temperature and rainfall effects is estimated here from the national
# weekly series (Cambodia, Malaysia, Singapore, Vietnam; observed weeks only).
# For each week the covariates are mean temperature and total rainfall over a
# 28-day window ending `lag` weeks before the week starts, with the two lags
# varied independently from 0 to 12 weeks.
#
# Each country has its own seasonal cycle (annual and semi-annual harmonics)
# and its own level per year, so the climate terms are identified from weeks
# that were unusually warm or wet for the time of year, not from the seasons
# lining up. The response shape is NOT taken from here: national averages hide
# the within-country climate range, so shape comes from the province panel.

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr) })

pipe <- path.expand("~/Chapter_1_Vietnam/renv_pipeline")
out  <- file.path(pipe, "results")
window <- 28; lags <- 0:12

cases <- read_csv(file.path(out, "weekly_cases_observed.csv"), show_col_types = FALSE)
daily <- read_csv(file.path(pipe, "data/daily_country.csv"), show_col_types = FALSE) %>%
  filter(ISO_A0 %in% unique(cases$ISO_A0)) %>% arrange(ISO_A0, date)

# trailing 28-day mean temperature and total rainfall, complete windows only
roll <- function(x, f) { n <- length(x); o <- rep(NA_real_, n)
  if (n >= window) for (i in window:n) { v <- x[(i - window + 1):i]; if (!anyNA(v)) o[i] <- f(v) }
  o }
daily <- daily %>% group_by(ISO_A0) %>%
  mutate(T28 = roll(T_mean_C, mean), P28 = roll(P_mm, sum)) %>% ungroup() %>% select(ISO_A0, date, T28, P28)

covariate <- function(var, lag)      # window ends the day before the week starts, minus the lag
  daily %>% transmute(ISO_A0, week_start = date + 1 + 7 * lag, !!var := .data[[var]])

base <- cases %>% mutate(doy = as.numeric(format(week_start, "%j")), yr = format(week_start, "%Y"),
                         s1 = sin(2 * pi * doy / 365.25), c1 = cos(2 * pi * doy / 365.25),
                         s2 = sin(4 * pi * doy / 365.25), c2 = cos(4 * pi * doy / 365.25),
                         level = interaction(ISO_A0, yr, drop = TRUE))
# same weeks for every lag pairing, so deviances are comparable
complete <- Reduce(function(d, l) d %>% semi_join(filter(covariate("T28", l), !is.na(T28)), by = c("ISO_A0", "week_start")) %>%
                     semi_join(filter(covariate("P28", l), !is.na(P28)), by = c("ISO_A0", "week_start")), range(lags), base)
form <- function(extra) as.formula(paste("cases ~ level + ISO_A0:(s1 + c1 + s2 + c2)", extra))
seasonal_only <- deviance(glm(form(""), quasipoisson, complete))

fits <- bind_rows(lapply(lags, function(lt) bind_rows(lapply(lags, function(lp) {
  d <- complete %>% inner_join(covariate("T28", lt), by = c("ISO_A0", "week_start")) %>%
    inner_join(covariate("P28", lp), by = c("ISO_A0", "week_start"))
  f <- glm(form("+ T28 + P28 + I(T28^2) + I(P28^2)"), quasipoisson, d); b <- coef(f)
  tibble(lag_T_weeks = lt, lag_P_weeks = lp, n = nrow(d), a1 = b[["T28"]], a3 = b[["I(T28^2)"]],
         a2 = b[["P28"]], a4 = b[["I(P28^2)"]], extra_explained = 1 - deviance(f) / seasonal_only)
}))))
write_csv(fits, file.path(out, "weekly_lag_timing.csv"))

cat(sprintf("weeks used: %d across %d countries\n", nrow(complete), n_distinct(complete$ISO_A0)))
cat("\nextra deviance explained beyond season and year (rows: temperature lag in weeks, columns: rainfall lag)\n")
print(as.data.frame(fits %>% transmute(lag_T_weeks, lp = paste0("P", lag_P_weeks), v = round(extra_explained, 3)) %>%
                      pivot_wider(names_from = lp, values_from = v)), row.names = FALSE)
cat("\nbest by temperature lag (max over rainfall lags) and by rainfall lag (max over temperature lags):\n")
print(as.data.frame(fits %>% group_by(lag_T_weeks) %>% summarise(best = round(max(extra_explained), 3))), row.names = FALSE)
print(as.data.frame(fits %>% group_by(lag_P_weeks) %>% summarise(best = round(max(extra_explained), 3))), row.names = FALSE)
