## =============================================================================
## 03_importation_index.R — Step 4.
## Importation index M_ijgt = P_ijt * V_igt (directed flow x source infectious
## prevalence of lineage g), plus row-normalised and route-standardised versions
## and frequency-driven uncertainty. Writes the master derived table.
## =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr) })
source("/Users/rhysinward/Documents/Chapter_1_Vietnam/analysis_ch1_importation_index/config/config.R")

flows <- read_csv(file.path(DIR$derived, "regional_flows_month.csv"), show_col_types = FALSE) %>%
  filter(!within_region, month >= PARAM$index_month_min, month <= PARAM$index_month_max)
ab  <- read_csv(file.path(DIR$derived, "source_abundance_region_lineage_month.csv"), show_col_types = FALSE)
inc <- read_csv(file.path(DIR$derived, "regional_incidence_month.csv"), show_col_types = FALSE)
lf  <- read_csv(file.path(DIR$derived, "lineage_frequency_region_month.csv"), show_col_types = FALSE) %>%
  select(region, month, n_total)

## join source (origin) abundance to each directed route-month
idx <- flows %>%
  left_join(ab, by = c("origin_region" = "region", "month" = "month"),
            relationship = "many-to-many") %>%
  left_join(inc %>% select(region, month, cases, population), by = c("origin_region"="region","month"="month")) %>%
  left_join(lf %>% rename(genomic_sampling_source = n_total),
            by = c("origin_region"="region","month"="month")) %>%
  left_join(lf %>% rename(genomic_sampling_destination = n_total),
            by = c("destination_region"="region","month"="month")) %>%
  mutate(
    year = as.integer(substr(month,1,4)),
    infectious_prevalence_proxy = source_prevalence_gi,               # V_igt
    importation_index          = total_passengers * source_prevalence_gi,      # M = P * V (primary)
    importation_index_nonstop  = nonstop_passengers * source_prevalence_gi,    # nonstop sensitivity
    importation_index_simpleV  = total_passengers * source_abundance,          # immediate-incidence V
    imp_lo = total_passengers * (source_abundance_lo * (inc_kernel/pmax(incidence_pc,1e-12))),
    imp_hi = total_passengers * (source_abundance_hi * (inc_kernel/pmax(incidence_pc,1e-12))))

## row-normalised (per source i, lineage g, month t, across destinations k) + route-standardised
idx <- idx %>%
  group_by(origin_region, lineage, month) %>%
  mutate(importation_index_normalised = importation_index / pmax(sum(importation_index, na.rm=TRUE), 1e-300)) %>%
  group_by(origin_region, destination_region, lineage) %>%
  mutate(importation_index_route_std = importation_index /
           pmax(median(importation_index[importation_index>0], na.rm=TRUE), 1e-300)) %>%
  ungroup()

master <- idx %>% transmute(
  year, month,
  source_region = origin_region, destination_region, lineage,
  total_passengers, nonstop_passengers,
  source_cases = cases, source_population = population, source_incidence = incidence_pc,
  lineage_frequency, lineage_frequency_n,
  infectious_prevalence_proxy,
  importation_index, importation_index_normalised,
  importation_index_nonstop, importation_index_simpleV, importation_index_route_std,
  importation_index_lo = imp_lo, importation_index_hi = imp_hi,
  genomic_sampling_source = coalesce(genomic_sampling_source, 0L),
  genomic_sampling_destination = coalesce(genomic_sampling_destination, 0L)) %>%
  arrange(lineage, source_region, destination_region, month)
write_csv(master, file.path(DIR$derived, "importation_index_region_lineage_month.csv"))

cat("== Step 4 importation index ==\n")
cat("Rows:", nrow(master), " (", n_distinct(paste(master$source_region, master$destination_region)),
    "routes x", n_distinct(master$lineage), "lineages x", n_distinct(master$month), "months )\n")
cat("\nCumulative importation pressure by route x lineage (index window):\n")
print(master %>% group_by(lineage, source_region, destination_region) %>%
        summarise(cum_M = sum(importation_index, na.rm=TRUE), .groups="drop") %>%
        mutate(route = paste0(PARAM$region_short[source_region], "->",
                              PARAM$region_short[destination_region])) %>%
        select(lineage, route, cum_M) %>%
        pivot_wider(names_from=lineage, values_from=cum_M) %>%
        arrange(desc(`2II` + `2V`)) %>% as.data.frame(), digits = 3)
