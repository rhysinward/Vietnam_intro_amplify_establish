#!/usr/bin/env Rscript
# Step 9. Are the lags in step 8 biology or seasonal phase?
#
# Temperature, rainfall and dengue all follow the annual cycle, so a lag can
# fit well simply because it lines two seasonal curves up. Here each country
# gets its own calendar-month effect, which absorbs the average seasonal cycle;
# the climate terms are then identified only from months that were unusually
# warm or wet for the time of year. Lags 0-6 months for each variable.

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr) })

out   <- path.expand("~/Chapter_1_Vietnam/renv_pipeline/results")
cases <- read_csv(file.path(out, "calibration_cases.csv"), show_col_types = FALSE)
clim  <- read_csv(file.path(out, "calibration_climate.csv"), show_col_types = FALSE) %>% mutate(t = year * 12 + month - 1)
lagged <- function(var, lag) clim %>% transmute(ISO_A0, gadm_name, t = t + lag, !!var := .data[[var]])
base <- cases %>% mutate(t = year * 12 + month - 1, season = interaction(country, month)) %>%
  inner_join(clim %>% distinct(ISO_A0, gadm_name, population), by = c("ISO_A0", "gadm_name")) %>%
  filter(population > 0, t >= 2000 * 12 + 6) %>% mutate(off = log(population / 1e5))

seasonal_only <- deviance(glm(dengue_total ~ season + offset(off), poisson, base))
fits <- bind_rows(lapply(0:6, function(lt) bind_rows(lapply(0:6, function(lp) {
  d <- base %>% inner_join(lagged("T_mean_C", lt), by = c("ISO_A0", "gadm_name", "t")) %>%
    inner_join(lagged("P_total_mm_month", lp), by = c("ISO_A0", "gadm_name", "t")) %>%
    rename(Tc = T_mean_C, P = P_total_mm_month)
  f <- glm(dengue_total ~ Tc + P + I(Tc^2) + I(P^2) + season + offset(off), poisson, d)
  b <- coef(f)
  tibble(lag_T = lt, lag_P = lp, n = nrow(d), a1 = b[["Tc"]], a2 = b[["P"]], a3 = b[["I(Tc^2)"]], a4 = b[["I(P^2)"]],
         T_opt = -a1 / (2 * a3), P_opt = -a2 / (2 * a4),
         extra_explained = 1 - deviance(f) / seasonal_only)       # beyond the seasonal cycle alone
}))))
write_csv(fits, file.path(out, "lag_pair_fits_deseasonalised.csv"))

show <- function(col, digits) {
  cat("\n", col, "(rows: temperature lag, columns: rainfall lag)\n")
  print(as.data.frame(fits %>% transmute(lag_T, lag_P = paste0("P", lag_P), v = round(.data[[col]], digits)) %>%
                        pivot_wider(names_from = lag_P, values_from = v)), row.names = FALSE)
}
show("extra_explained", 4)
fits <- fits %>% mutate(T_shape = ifelse(a3 < 0, sprintf("peak %.0f", T_opt), "no peak"),
                        P_shape = ifelse(a4 < 0, sprintf("peak %.0f", P_opt), "no peak"))
cat("\nTemperature response by temperature lag (rain lag 1):\n"); print(as.data.frame(fits %>% filter(lag_P == 1) %>% select(lag_T, a1, a3, T_shape)), row.names = FALSE, digits = 3)
cat("\nRainfall response by rainfall lag (temperature lag 1):\n"); print(as.data.frame(fits %>% filter(lag_T == 1) %>% select(lag_P, a2, a4, P_shape)), row.names = FALSE, digits = 3)
