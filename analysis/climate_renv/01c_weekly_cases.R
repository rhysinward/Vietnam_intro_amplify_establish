#!/usr/bin/env Rscript
# Step 1c. National weekly case series, observed weeks only.
#
# OpenDengue has weekly national counts for Cambodia, Malaysia, Singapore and
# Vietnam. Weeks that were never reported are simply absent from the file, so
# nothing is interpolated: a week is used only if it has a reported count.
# Vietnam has no weekly reports from 29 Dec 2019 to 24 Dec 2022 and patchy
# reporting afterwards, so only its continuous 2016-2019 run is kept.

suppressPackageStartupMessages({ library(dplyr); library(readr) })

root <- path.expand("~/Chapter_1_Vietnam")
out  <- file.path(root, "renv_pipeline", "results"); dir.create(out, showWarnings = FALSE)

weekly <- list.files(file.path(root, "perkins_model/data"), "filtered_data", full.names = TRUE) %>%
  lapply(read_csv, show_col_types = FALSE, guess_max = 1e5) %>% bind_rows() %>%
  filter(T_res == "Week", S_res == "Admin0", ISO_A0 %in% c("KHM", "MYS", "SGP", "VNM"), !is.na(dengue_total)) %>%
  transmute(country = adm_0_name, ISO_A0, week_start = as.Date(calendar_start_date),
            week_end = as.Date(calendar_end_date), cases = dengue_total,
            case_definition = case_definition_standardised) %>%
  filter(!(ISO_A0 == "VNM" & week_start >= as.Date("2019-12-29"))) %>%
  arrange(ISO_A0, week_start) %>%
  group_by(ISO_A0) %>%
  mutate(run = cumsum(c(TRUE, diff(week_start) > 7))) %>%        # a new run starts after any missing week
  ungroup()

write_csv(weekly, file.path(out, "weekly_cases_observed.csv"))
print(as.data.frame(weekly %>% group_by(country) %>%
  summarise(weeks = n(), first = min(week_start), last = max(week_end), runs = n_distinct(run),
            longest_run_weeks = max(table(run)), cases = sum(cases))), row.names = FALSE)
