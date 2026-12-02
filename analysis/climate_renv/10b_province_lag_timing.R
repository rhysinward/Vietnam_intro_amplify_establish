#!/usr/bin/env Rscript
# Step 10b. Lag timing in weeks from the province-month panel.
#
# The national weekly series (step 10) are too few to pin the lags down, so the
# same question is asked of the province panel, which has ~43,000 province-months.
# Climate is built from daily data: the case month shifted back by 0-12 weeks,
# separately for temperature and rainfall. Each country has its own
# calendar-month effect, so the lags are identified from months that were
# unusually warm or wet for the time of year, not from the seasons lining up.
# A null is run alongside: the same lags with climate taken from the year before.

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr) })

pipe <- path.expand("~/Chapter_1_Vietnam/renv_pipeline")
out  <- file.path(pipe, "results")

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

panel <- panel %>% mutate(season = interaction(country, month), off = log(population / 1e5))
covs <- function(lag_T, lag_P, shift = 0)
  panel %>% mutate(Tc = window(key, from - 7 * lag_T - shift, to - 7 * lag_T - shift, "Tc", "nT") / days,
                   P  = window(key, from - 7 * lag_P - shift, to - 7 * lag_P - shift, "P", "nP") * 30 / days)
# keep province-months that have climate at every lag, so fits are comparable
keep <- !is.na(covs(12, 12, 364)$Tc) & !is.na(covs(12, 12, 364)$P) & !is.na(covs(0, 0)$Tc) & !is.na(covs(0, 0)$P)
seasonal_only <- deviance(glm(dengue_total ~ season + offset(off), poisson, panel[keep, ]))

fit <- function(lag_T, lag_P, shift = 0) {
  d <- covs(lag_T, lag_P, shift)[keep, ]
  f <- glm(dengue_total ~ Tc + P + I(Tc^2) + I(P^2) + season + offset(off), poisson, d); b <- coef(f)
  tibble(lag_T_weeks = lag_T, lag_P_weeks = lag_P, shift_days = shift, n = nrow(d), a1 = b[["Tc"]], a3 = b[["I(Tc^2)"]],
         a2 = b[["P"]], a4 = b[["I(P^2)"]], T_opt = -a1 / (2 * a3), P_opt = -a2 / (2 * a4),
         extra_explained = 1 - deviance(f) / seasonal_only)
}
g <- expand.grid(lt = 0:12, lp = 0:12)
fits <- bind_rows(parallel::mcmapply(fit, g$lt, g$lp, SIMPLIFY = FALSE, mc.cores = 24))
null <- bind_rows(parallel::mcmapply(fit, c(0, 4, 8, 0, 4, 8), c(0, 0, 0, 4, 4, 4), 364, SIMPLIFY = FALSE, mc.cores = 6))
write_csv(bind_rows(fits, null), file.path(out, "province_lag_timing_weeks.csv"))

cat(sprintf("province-months used: %d\n", sum(keep)))
cat("\nextra deviance explained beyond each country's seasonal cycle (rows: temperature lag in weeks, columns: rainfall lag)\n")
print(as.data.frame(fits %>% transmute(lag_T_weeks, lp = paste0("P", lag_P_weeks), v = round(extra_explained, 3)) %>%
                      pivot_wider(names_from = lp, values_from = v)), row.names = FALSE)
cat("\nnull (climate from a year earlier):", round(null$extra_explained, 3), "\n")
cat("\ntemperature response by temperature lag (rain lag 4):\n")
print(as.data.frame(fits %>% filter(lag_P_weeks == 4) %>% transmute(lag_T_weeks, a1, a3, T_opt = ifelse(a3 < 0, T_opt, NA))), row.names = FALSE, digits = 3)
cat("\nrainfall response by rainfall lag (temperature lag 4):\n")
print(as.data.frame(fits %>% filter(lag_T_weeks == 4) %>% transmute(lag_P_weeks, a2, a4, P_opt = ifelse(a4 < 0, P_opt, NA))), row.names = FALSE, digits = 3)
