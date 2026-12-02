#!/usr/bin/env Rscript
# Step 13. Weekly R_env inputs for the renewal model, from the daily-based
# suitability (step 12): the average of suitability over the following five
# weeks weighted by the dengue generation interval (gamma, mean 16 d, SD 5 d).
# Weeks before the first complete climate window take the first available value.

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr) })

pipe <- path.expand("~/Chapter_1_Vietnam/renv_pipeline")
tag  <- commandArgs(trailingOnly = TRUE); tag <- if (length(tag)) tag[1] else ""       # suffix from step 11
out  <- file.path(pipe, paste0("model_input_daily", tag)); dir.create(out, showWarnings = FALSE)
weeks <- read_csv(file.path(pipe, "week_calendar.csv"), show_col_types = FALSE)
suit  <- read_csv(file.path(pipe, paste0("results/regional_weekly_suitability_daily", tag, ".csv")), show_col_types = FALSE)

shape <- (16 / 5)^2; rate <- 16 / 5^2
w <- sapply(1:5, function(n) integrate(function(t) pgamma(t + 7, shape, rate) - pgamma(t, shape, rate),
                                       7 * (n - 1), 7 * n)$value / 7)
w <- w / sum(w)
forward <- function(s) sapply(seq_along(s), function(t) {
  i <- (t + 1):(t + 5); k <- i <= length(s)
  if (any(k)) sum(s[i[k]] * w[k]) / sum(w[k]) else s[t]
})

weekly <- suit %>% inner_join(weeks, by = "date") %>% arrange(region, date) %>% group_by(region) %>%
  fill(suitability, suitability_area_weighted, .direction = "downup") %>%
  mutate(pop = forward(suitability), area = forward(suitability_area_weighted)) %>% ungroup()

save_as <- function(col, file)
  write_csv(weekly %>% transmute(region, date, week_renv = .data[[col]], year, doy, week), file.path(out, file))
save_as("pop", "regional_weekly_renv_population_weighted.csv")
save_as("area", "regional_weekly_renv.csv")

print(as.data.frame(weekly %>% group_by(region) %>%
  summarise(mean = round(mean(pop), 2), min = round(min(pop), 2), max = round(max(pop), 2),
            weeks_filled = sum(is.na(suit$suitability[suit$region == first(region)])))), row.names = FALSE)
