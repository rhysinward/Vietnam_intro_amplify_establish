#!/usr/bin/env Rscript
# Step 2. Fit the environmental-suitability model.
#
# Poisson GLM of province-month dengue counts on linear and quadratic
# temperature and rainfall, country fixed effects and a population offset
# (per 100,000). Primary fit uses climate lagged one month; lags -1 to 3 and a
# log-linear form are fitted alongside for the supplement.

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr); library(stringi); library(stringr) })

root <- path.expand("~/Chapter_1_Vietnam")
out  <- file.path(root, "renv_pipeline", "results"); dir.create(out, showWarnings = FALSE)
primary_lag <- 1

clim <- read_csv(file.path(root, "renv_pipeline/data/admin1_climate_monthly.csv"), show_col_types = FALSE)
# OpenDengue reports Singapore as one unit; GADM splits it into five regions
clim <- bind_rows(
  filter(clim, ISO_A0 != "SGP"),
  clim %>% filter(ISO_A0 == "SGP") %>% group_by(ISO_A0, year, month) %>%
    summarise(T_mean_C = mean(T_mean_C), P_total_mm_month = mean(P_total_mm_month),
              population = sum(population), gadm_name = "Singapore", .groups = "drop"))
od <- list.files(file.path(root, "perkins_model/data"), "filtered_data", full.names = TRUE) %>%
  lapply(read_csv, show_col_types = FALSE, guess_max = 1e5) %>% bind_rows() %>%
  filter(S_res == "Admin1", T_res == "Month", !is.na(adm_1_name), !is.na(dengue_total)) %>%
  transmute(country = adm_0_name, ISO_A0, adm_1_name, year = Year,
            month = as.integer(format(as.Date(calendar_start_date), "%m")), dengue_total)

# ---- match OpenDengue province names to GADM ---------------------------------
# GADM 4.1 writes some names without spaces ("KiênGiang"), so compare letters only
norm <- function(x) str_remove_all(str_remove(str_to_lower(stri_trans_general(x, "Any-Latin; Latin-ASCII")),
                                              " (city|province)$"), "[^a-z0-9]")
gadm <- clim %>% distinct(ISO_A0, gadm_name) %>% mutate(gadm_norm = norm(gadm_name))
fix <- tribble(~ISO_A0, ~od_norm, ~gadm_norm,
  "VNM", "hochiminh", "ho chi minh", "VNM", "ha tay", "ha noi",
  "THA", "bangkok", "bangkok metropolis", "THA", "chainat", "chai nat", "THA", "chonburi", "chon buri",
  "THA", "singburi", "sing buri", "THA", "trad", "trat",
  "IDN", "di yogyakarta", "yogyakarta", "IDN", "d.i yogya", "yogyakarta", "IDN", "daerah istimewa yogyakarta", "yogyakarta",
  "IDN", "dki jakarta", "jakarta raya", "IDN", "kepulauan bangka belitung", "bangka belitung", "IDN", "babel", "bangka belitung",
  "IDN", "nangroe aceh darussalam", "aceh", "IDN", "papua barat daya", "papua barat",
  "KHM", "phnom penh", "phnum penh", "KHM", "kampong thom", "kampong thum", "KHM", "kratie", "kracheh",
  "KHM", "otdar meanchey", "otar meanchey", "KHM", "pursat", "pouthisat", "KHM", "ratanak kiri", "rotanokiri",
  "MYS", "wilayah persekutuan kuala lumpur", "kuala lumpur",
  "SGP", "central singapore", "singapore") %>%      # the counts are national totals
  mutate(od_norm = norm(od_norm), gadm_norm = norm(gadm_norm))
match_one <- function(iso, nm) {
  g <- gadm[gadm$ISO_A0 == iso, ]
  f <- fix$gadm_norm[fix$ISO_A0 == iso & fix$od_norm == nm]
  for (cand in list(g$gadm_name[g$gadm_norm %in% f], g$gadm_name[g$gadm_norm == nm],
                    g$gadm_name[startsWith(g$gadm_norm, nm) | startsWith(nm, g$gadm_norm)],
                    g$gadm_name[g$gadm_norm %in% agrep(nm, g$gadm_norm, max.distance = 0.15, value = TRUE)]))
    if (length(cand) == 1) return(cand)
  NA_character_
}
key <- od %>% distinct(ISO_A0, adm_1_name) %>% mutate(gadm_name = mapply(match_one, ISO_A0, norm(adm_1_name)))
write_csv(key, file.path(out, "province_name_matches.csv"))
cat(sprintf("Provinces matched: %d of %d\n", sum(!is.na(key$gadm_name)), nrow(key)))

cases <- od %>% inner_join(filter(key, !is.na(gadm_name)), by = c("ISO_A0", "adm_1_name")) %>%
  group_by(country, ISO_A0, gadm_name, year, month) %>% summarise(dengue_total = sum(dengue_total), .groups = "drop")

# saved for the lag-pair sensitivity (step 8)
write_csv(cases, file.path(out, "calibration_cases.csv")); write_csv(clim, file.path(out, "calibration_climate.csv"))

# ---- fit ---------------------------------------------------------------------
panel <- function(lag) {            # cases in month t against climate in month t - lag
  cl <- clim %>% mutate(t = year * 12 + month - 1 + lag, year = t %/% 12, month = t %% 12 + 1) %>% select(-t)
  cases %>% inner_join(cl, by = c("ISO_A0", "gadm_name", "year", "month")) %>% filter(population > 0) %>%
    rename(Tc = T_mean_C, P = P_total_mm_month) %>% mutate(pop100k = population / 1e5)
}
summarise_fit <- function(fit, model, lag, n) {
  b <- coef(fit); fe <- b[grepl("^country", names(b))]
  tibble(model = model, lag_months = lag, n = n, a1 = b[["Tc"]], a2 = b[["P"]], a3 = b[["I(Tc^2)"]], a4 = b[["I(P^2)"]],
         T_opt = -a1 / (2 * a3), P_opt = -a2 / (2 * a4),
         kappa = exp(b[["(Intercept)"]] + mean(c(0, fe))),      # reference country counts as zero
         peak = kappa * exp(a1 * T_opt + a2 * P_opt + a3 * T_opt^2 + a4 * P_opt^2))
}
fits <- bind_rows(lapply(-1:3, function(lag) {
  d <- panel(lag)
  bind_rows(
    summarise_fit(glm(dengue_total ~ Tc + P + I(Tc^2) + I(P^2) + country + offset(log(pop100k)), poisson, d),
                  "poisson", lag, nrow(d)),
    summarise_fit(lm(log(dengue_total / pop100k + 0.01) ~ Tc + P + I(Tc^2) + I(P^2) + country, d),
                  "log_linear", lag, nrow(d)))
}))
write_csv(fits, file.path(out, "calibration_fits_by_lag.csv"))
print(as.data.frame(fits %>% mutate(across(c(a1, a2, a3, a4, kappa), ~signif(.x, 4)), across(c(T_opt, P_opt, peak), ~round(.x, 2)))),
      row.names = FALSE)

primary <- fits %>% filter(model == "poisson", lag_months == primary_lag)
stopifnot(primary$a3 < 0, primary$a4 < 0)                       # an interior optimum in both
write_csv(primary, file.path(out, "calibration_coefficients.csv"))

d <- panel(primary_lag)
cat("\nPanel used for the primary fit:\n")
print(as.data.frame(d %>% group_by(country) %>% summarise(provinces = n_distinct(gadm_name), months = n(),
        first = min(year), last = max(year), cases = sum(dengue_total))), row.names = FALSE)
