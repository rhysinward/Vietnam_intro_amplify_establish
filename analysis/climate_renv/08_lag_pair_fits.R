#!/usr/bin/env Rscript
# Step 8. Lag-pair sensitivity for the calibration.
#
# Temperature and rainfall can act on different stages of the mosquito and
# virus life cycle, so they need not share a lag. The primary Poisson model is
# re-fitted with temperature lagged 1-6 months and rainfall lagged 1-6 months
# independently (36 pairings), all on the same province-months so the fits are
# comparable.

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr) })

out   <- path.expand("~/Chapter_1_Vietnam/renv_pipeline/results")
cases <- read_csv(file.path(out, "calibration_cases.csv"), show_col_types = FALSE)
clim  <- read_csv(file.path(out, "calibration_climate.csv"), show_col_types = FALSE) %>% mutate(t = year * 12 + month - 1)

lagged <- function(var, lag) clim %>% transmute(ISO_A0, gadm_name, t = t + lag, !!var := .data[[var]])
base <- cases %>% mutate(t = year * 12 + month - 1) %>%
  inner_join(clim %>% distinct(ISO_A0, gadm_name, population), by = c("ISO_A0", "gadm_name")) %>%
  filter(population > 0, t >= 2000 * 12 + 6)                      # every lag up to 6 months is available

fits <- bind_rows(lapply(1:6, function(lt) bind_rows(lapply(1:6, function(lp) {
  d <- base %>% inner_join(lagged("T_mean_C", lt), by = c("ISO_A0", "gadm_name", "t")) %>%
    inner_join(lagged("P_total_mm_month", lp), by = c("ISO_A0", "gadm_name", "t")) %>%
    rename(Tc = T_mean_C, P = P_total_mm_month)
  f <- glm(dengue_total ~ Tc + P + I(Tc^2) + I(P^2) + country + offset(log(population / 1e5)), poisson, d)
  b <- coef(f); fe <- b[grepl("^country", names(b))]
  tibble(lag_T = lt, lag_P = lp, n = nrow(d), a1 = b[["Tc"]], a2 = b[["P"]], a3 = b[["I(Tc^2)"]], a4 = b[["I(P^2)"]],
         T_opt = -a1 / (2 * a3), P_opt = -a2 / (2 * a4), kappa = exp(b[["(Intercept)"]] + mean(c(0, fe))),
         deviance = deviance(f), deviance_explained = 1 - deviance(f) / f$null.deviance)
})))) %>%
  mutate(delta_deviance = deviance - min(deviance),
         # usable if both responses have an interior optimum inside the observed climate range
         usable = a3 < 0 & a4 < 0 & T_opt > 15 & T_opt < 35 & P_opt > 0 & P_opt < 1500)
write_csv(fits, file.path(out, "lag_pair_fits.csv"))

show <- function(col, digits) {
  cat("\n", col, "(rows: temperature lag, columns: rainfall lag)\n")
  print(as.data.frame(fits %>% transmute(lag_T, lag_P = paste0("P", lag_P), v = round(.data[[col]], digits)) %>%
                        pivot_wider(names_from = lag_P, values_from = v)), row.names = FALSE)
}
show("T_opt", 1); show("P_opt", 0); show("deviance_explained", 3)
cat("\nusable pairings:", sum(fits$usable), "of", nrow(fits), "\n")

# ---- leave-one-country-out prediction ----------------------------------------
# Fit on six countries, then ask how much of the held-out country's deviance the
# climate response explains once that country is given its own intercept.
loco <- bind_rows(lapply(1:6, function(lt) bind_rows(lapply(1:6, function(lp) {
  d <- base %>% inner_join(lagged("T_mean_C", lt), by = c("ISO_A0", "gadm_name", "t")) %>%
    inner_join(lagged("P_total_mm_month", lp), by = c("ISO_A0", "gadm_name", "t")) %>%
    rename(Tc = T_mean_C, P = P_total_mm_month) %>% mutate(off = log(population / 1e5))
  bind_rows(lapply(unique(d$country), function(cc) {
    b <- coef(glm(dengue_total ~ Tc + P + I(Tc^2) + I(P^2) + country + offset(off), poisson, filter(d, country != cc)))
    h <- filter(d, country == cc) %>% mutate(eta = b[["Tc"]] * Tc + b[["P"]] * P + b[["I(Tc^2)"]] * Tc^2 + b[["I(P^2)"]] * P^2)
    tibble(lag_T = lt, lag_P = lp, country = cc,
           dev = deviance(glm(dengue_total ~ 1 + offset(off + eta), poisson, h)),
           dev_null = deviance(glm(dengue_total ~ 1 + offset(off), poisson, h)))
  }))
}))))
write_csv(loco, file.path(out, "lag_pair_leave_one_country_out.csv"))
loco_sum <- loco %>% group_by(lag_T, lag_P) %>%
  summarise(held_out_explained = 1 - sum(dev) / sum(dev_null),
            countries_improved = sum(dev < dev_null), .groups = "drop")
fits <- fits %>% left_join(loco_sum, by = c("lag_T", "lag_P")); write_csv(fits, file.path(out, "lag_pair_fits.csv"))
show("held_out_explained", 3); show("countries_improved", 0)
