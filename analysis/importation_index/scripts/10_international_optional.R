## =============================================================================
## 10_international_optional.R — OPTIONAL supplementary assessment.
## International passenger connectivity INTO Vietnam vs inferred international
## introduction sources. Connectivity only: external lineage frequencies and
## incidence are unavailable, so NO lineage-specific international importation
## estimates are created (per analysis plan). Writes a connectivity concordance.
## =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(sf); library(stringr)
})
source("/Users/rhysinward/Documents/Chapter_1_Vietnam/analysis_ch1_importation_index/config/config.R")
sf::sf_use_s2(FALSE)

## inbound international flights: foreign origin -> VN destination airport ------
ft <- read_csv(IN$flights_to, show_col_types = FALSE, progress = FALSE)
names(ft)[1] <- sub("^﻿", "", names(ft)[1])
amap <- read_csv(file.path(DIR$derived, "airport_region_mapping.csv"), show_col_types = FALSE)
lut <- setNames(amap$region, amap$iata)
inbound <- ft %>%
  mutate(dest_region = lut[destinationIataCode], origin_country = originCountryName) %>%
  filter(dest_region %in% PARAM$regions) %>%
  group_by(origin_country, dest_region) %>%
  summarise(total_passengers = sum(totalPassengerVolume, na.rm = TRUE), .groups = "drop")
write_csv(inbound, file.path(DIR$derived, "international_inbound_connectivity.csv"))

## inferred international introduction sources into each VN region (across trees) --
li <- function(p, g) read_tsv(p, show_col_types = FALSE, progress = FALSE) %>%
  filter(tree == 0, target_location %in% PARAM$regions, !str_detect(source, "Vietnam")) %>%
  transmute(genotype = g, source_country = source, dest_region = target_location)
intro_intl <- bind_rows(li(IN$intro_2II, "2II"), li(IN$intro_2V, "2V")) %>%
  count(source_country, dest_region, name = "n_intros_across_trees")

## harmonise names (phylo uses some province-level Chinese sources) -> country ----
cn_prov <- c("Guangdong","Guangxi","Yunnan","Hainan","Fujian","Zhejiang")
inbound2 <- inbound %>% mutate(src = ifelse(origin_country %in% c("China","Hong Kong"), "China", origin_country))
intro2 <- intro_intl %>% mutate(src = ifelse(source_country %in% cn_prov, "China", source_country)) %>%
  group_by(src, dest_region) %>% summarise(n_intros = sum(n_intros_across_trees), .groups="drop")

conc <- intro2 %>% inner_join(inbound2 %>% group_by(src, dest_region) %>%
                                summarise(total_passengers=sum(total_passengers), .groups="drop"),
                              by = c("src","dest_region"))
rho <- if (nrow(conc) >= 4) suppressWarnings(cor(conc$total_passengers, conc$n_intros, method="spearman")) else NA
write_csv(conc, file.path(DIR$tables, "table_international_connectivity_concordance.csv"))

cat("== Optional international connectivity ==\n")
cat("Inbound connectivity available for", n_distinct(inbound$origin_country), "foreign origins.\n")
cat(sprintf("Spearman rho (inbound passengers vs inferred international introductions, %d matched source x region cells) = %s\n",
            nrow(conc), ifelse(is.na(rho), "NA (too few)", sprintf("%.2f", rho))))
cat("Top inbound international origins into Southern Vietnam (passengers):\n")
print(inbound %>% filter(dest_region=="Southern_Vietnam") %>% arrange(desc(total_passengers)) %>%
        head(6) %>% as.data.frame(), row.names=FALSE)
cat("\nNOTE: connectivity only; no lineage-specific international importation index is computed",
    "(external lineage frequencies + incidence unavailable).\n")
