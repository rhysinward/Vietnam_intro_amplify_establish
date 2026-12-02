#!/usr/bin/env Rscript
# Step 11. Suitability model fitted on daily-derived climate.
#
# Same Poisson model as step 2 (province-month counts, country fixed effects,
# population offset per 100,000), but temperature and rainfall are built from
# daily data and each has its own lag in weeks, chosen from step 10b:
#   temperature = mean daily temperature over the case month shifted back lag_T weeks
#   rainfall    = total over the case month shifted back lag_P weeks, per 30 days
# Usage: Rscript 11_fit_calibration_daily.R [lag_T_weeks lag_P_weeks]   (default 4 6, the primary)
# Other pairings are written with a _T<lag>_P<lag> suffix for the sensitivity runs.

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr) })

pipe <- path.expand("~/Chapter_1_Vietnam/renv_pipeline")
out  <- file.path(pipe, "results")
args <- as.integer(commandArgs(trailingOnly = TRUE)); if (length(args) < 2) args <- c(4L, 6L)
tag  <- if (identical(args, c(4L, 6L))) "" else sprintf("_T%d_P%d", args[1], args[2])

cases <- read_csv(file.path(out, "calibration_cases.csv"), show_col_types = FALSE)
pop   <- read_csv(file.path(out, "calibration_climate.csv"), show_col_types = FALSE) %>% distinct(ISO_A0, gadm_name, population)
daily <- read_csv(file.path(pipe, "data/daily_province.csv"), show_col_types = FALSE) %>%
  mutate(unit = ifelse(ISO_A0 == "SGP", "Singapore", unit)) %>%          # OpenDengue reports Singapore as one unit
  group_by(ISO_A0, unit, date) %>% summarise(Tc = mean(T_mean_C), P = mean(P_mm), .groups = "drop") %>%
  arrange(ISO_A0, unit, date)

# running sums per province, so any window is two look-ups; a window with a missing day is dropped
day0 <- min(daily$date)
sums <- lapply(split(daily, paste(daily$ISO_A0, daily$unit)), function(d) {
  n <- as.integer(max(d$date) - day0) + 1; i <- as.integer(d$date - day0) + 1
  Tc <- rep(NA_real_, n); P <- Tc; Tc[i] <- d$Tc; P[i] <- d$P
  list(Tc = c(0, cumsum(ifelse(is.na(Tc), 0, Tc))), nT = c(0, cumsum(!is.na(Tc))),
       P = c(0, cumsum(ifelse(is.na(P), 0, P))), nP = c(0, cumsum(!is.na(P))))
})
window <- function(key, from, to, var, n_var) {       # sum and count of days, from..to inclusive
  a <- as.integer(from - day0) + 1; b <- as.integer(to - day0) + 1
  mapply(function(k, a, b) { s <- sums[[k]]; if (is.null(s) || a < 1 || b + 1 > length(s[[var]])) return(NA_real_)
    if (s[[n_var]][b + 1] - s[[n_var]][a] < b - a + 1) NA_real_ else s[[var]][b + 1] - s[[var]][a] }, key, a, b)
}

panel <- cases %>% inner_join(pop, by = c("ISO_A0", "gadm_name")) %>% filter(population > 0) %>%
  mutate(key = paste(ISO_A0, gadm_name), from = as.Date(sprintf("%d-%02d-01", year, month)),
         to = as.Date(sprintf("%d-%02d-01", year + month %/% 12, month %% 12 + 1)) - 1, days = as.integer(to - from) + 1)

fit <- function(lag_T, lag_P) {
  d <- panel %>% mutate(Tc = window(key, from - 7 * lag_T, to - 7 * lag_T, "Tc", "nT") / days,
                        P  = window(key, from - 7 * lag_P, to - 7 * lag_P, "P", "nP") * 30 / days) %>%
    filter(!is.na(Tc), !is.na(P))
  f <- glm(dengue_total ~ Tc + P + I(Tc^2) + I(P^2) + country + offset(log(population / 1e5)), poisson, d)
  b <- coef(f); fe <- b[grepl("^country", names(b))]
  tibble(lag_T_weeks = lag_T, lag_P_weeks = lag_P, n = nrow(d), a1 = b[["Tc"]], a2 = b[["P"]],
         a3 = b[["I(Tc^2)"]], a4 = b[["I(P^2)"]], T_opt = -a1 / (2 * a3), P_opt = -a2 / (2 * a4),
         kappa = exp(b[["(Intercept)"]] + mean(c(0, fe))),
         peak = kappa * exp(a1 * T_opt + a2 * P_opt + a3 * T_opt^2 + a4 * P_opt^2),
         deviance_explained = 1 - deviance(f) / f$null.deviance)
}

primary <- fit(args[1], args[2])
stopifnot(primary$a3 < 0, primary$a4 < 0)                       # an interior optimum in both
write_csv(primary, file.path(out, paste0("calibration_coefficients_daily", tag, ".csv")))
print(as.data.frame(primary), row.names = FALSE, digits = 4)

