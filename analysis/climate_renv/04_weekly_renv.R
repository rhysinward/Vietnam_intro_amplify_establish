#!/usr/bin/env Rscript
# Step 4. Weekly regional R_env for the renewal model.
#
# Each week takes the suitability of the month it starts in, and R_env is the
# average of suitability over the following five weeks weighted by the dengue
# generation interval (gamma, mean 16 days, SD 5 days).

suppressPackageStartupMessages({ library(dplyr); library(readr) })

pipe <- path.expand("~/Chapter_1_Vietnam/renv_pipeline")
out  <- file.path(pipe, "model_input"); dir.create(out, showWarnings = FALSE)
suit <- read_csv(file.path(pipe, "results/regional_monthly_suitability.csv"), show_col_types = FALSE)
weeks <- read_csv(file.path(pipe, "week_calendar.csv"), show_col_types = FALSE) %>%
  mutate(d = pmax(date, as.Date("2000-01-01")),              # the first week starts in December 1999
         cal_year = as.integer(format(d, "%Y")), cal_month = as.integer(format(d, "%m"))) %>% select(-d)

shape <- (16 / 5)^2; rate <- 16 / 5^2
w <- sapply(1:5, function(n) integrate(function(t) pgamma(t + 7, shape, rate) - pgamma(t, shape, rate),
                                       7 * (n - 1), 7 * n)$value / 7)
w <- w / sum(w)
forward <- function(s) sapply(seq_along(s), function(t) {
  i <- (t + 1):(t + 5); k <- i <= length(s)
  if (any(k)) sum(s[i[k]] * w[k]) / sum(w[k]) else s[t]
})

weekly <- suit %>% inner_join(weeks, by = c("year" = "cal_year", "month" = "cal_month"),
                            suffix = c("_m", ""), relationship = "many-to-many") %>%
  arrange(lag_months, region, date) %>% group_by(lag_months, region) %>%
  mutate(pop = forward(suitability), area = forward(suitability_area_weighted)) %>% ungroup()

save_as <- function(d, col, file)
  write_csv(d %>% transmute(region, date, week_renv = .data[[col]], year, doy, week), file.path(out, file))
for (l in -1:3)
  save_as(filter(weekly, lag_months == l), "pop", sprintf("regional_weekly_renv_lag%s.csv", sub("-", "m", l)))
save_as(filter(weekly, lag_months == 1), "area", "regional_weekly_renv_lag1_area_weighted.csv")

print(as.data.frame(weekly %>% group_by(lag_months, region) %>%
  summarise(mean = round(mean(pop), 2), min = round(min(pop), 2), max = round(max(pop), 2), .groups = "drop")), row.names = FALSE)
