## =============================================================================
## 01_mobility.R — Step 1: map airports to Chapter 1 regions (point-in-polygon on
## the phylogeographic region geojson) and aggregate monthly directed regional
## passenger flows (total + nonstop). Writes:
##   derived_data/airport_region_mapping.csv
##   derived_data/regional_flows_month.csv         (directed i->j, i!=j, monthly)
##   derived_data/regional_flows_cumulative.csv    (route totals over index window)
## =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(sf); library(stringr)
})
source("/Users/rhysinward/Documents/Chapter_1_Vietnam/analysis_ch1_importation_index/config/config.R")
sf::sf_use_s2(FALSE)

fw <- read_csv(IN$flights_within, show_col_types = FALSE, progress = FALSE)
names(fw)[1] <- sub("^﻿", "", names(fw)[1])
regions <- st_read(IN$geojson_regions, quiet = TRUE) %>% st_make_valid()

## ---- airport catalogue (unique airports with coordinates) -------------------
airports <- bind_rows(
  fw %>% transmute(iata = originIataCode, name = originLocationName,
                   lon = originLocationLongitude, lat = originLocationLatitude),
  fw %>% transmute(iata = destinationIataCode, name = destinationLocationName,
                   lon = destinationLocationLongitude, lat = destinationLocationLatitude)
) %>% distinct(iata, .keep_all = TRUE) %>% arrange(iata)

pts <- st_as_sf(airports, coords = c("lon", "lat"), crs = 4326, remove = FALSE)
joined <- st_join(pts, regions["location"], join = st_within)
amap <- joined %>% st_drop_geometry() %>%
  transmute(iata, airport = name, lon, lat,
            region = as.character(location),
            in_study_region = region %in% PARAM$regions,
            assignment = case_when(
              is.na(region) ~ "UNASSIGNED (no polygon)",
              !region %in% PARAM$regions ~ paste0("outside VN study regions (", region, ")"),
              TRUE ~ "assigned"))
write_csv(amap, file.path(DIR$derived, "airport_region_mapping.csv"))
unassigned <- amap %>% filter(is.na(region))
if (nrow(unassigned))
  message("NOTE: ", nrow(unassigned), " airport(s) fell outside all polygons: ",
          paste(unassigned$iata, collapse = ", "), " (flagged, not discarded).")
message("Airport->region: ", sum(amap$in_study_region), "/", nrow(amap),
        " airports map to N/C/S Vietnam.")

## ---- attach regions to flows + aggregate to directed regional flows ----------
lut <- setNames(amap$region, amap$iata)
flows <- fw %>%
  mutate(origin_region = lut[originIataCode],
         destination_region = lut[destinationIataCode],
         month = aggregationMonth) %>%
  filter(origin_region %in% PARAM$regions, destination_region %in% PARAM$regions)

## directed regional flows P_ijt (both i==j and i!=j retained; index uses i!=j)
regional_flows <- flows %>%
  group_by(origin_region, destination_region, month) %>%
  summarise(total_passengers   = sum(totalPassengerVolume,   na.rm = TRUE),
            nonstop_passengers  = sum(nonstopPassengerVolume, na.rm = TRUE),
            n_airport_pairs = n(), .groups = "drop") %>%
  mutate(year = as.integer(substr(month, 1, 4)),
         mon  = as.integer(substr(month, 6, 7)),
         within_region = origin_region == destination_region) %>%
  arrange(origin_region, destination_region, month)
write_csv(regional_flows, file.path(DIR$derived, "regional_flows_month.csv"))

## ---- cumulative route flows over the index window (directional asymmetry) -----
cum <- regional_flows %>%
  filter(!within_region, month >= PARAM$index_month_min, month <= PARAM$index_month_max) %>%
  group_by(origin_region, destination_region) %>%
  summarise(total_passengers = sum(total_passengers),
            nonstop_passengers = sum(nonstop_passengers), .groups = "drop") %>%
  mutate(route = paste0(PARAM$region_short[origin_region], "->",
                        PARAM$region_short[destination_region]))
## reciprocity: compare i->j vs j->i
recip <- cum %>%
  mutate(pair = paste(pmin(origin_region, destination_region),
                      pmax(origin_region, destination_region))) %>%
  group_by(pair) %>% mutate(reciprocal_ratio = total_passengers / rev(total_passengers)) %>% ungroup()
write_csv(recip %>% select(route, origin_region, destination_region,
                           total_passengers, nonstop_passengers, reciprocal_ratio),
          file.path(DIR$derived, "regional_flows_cumulative.csv"))

cat("\n== Step 1 mobility ==\n")
cat("Directed regional route totals over", PARAM$index_month_min, "..", PARAM$index_month_max,
    "(total passengers):\n")
print(cum %>% arrange(desc(total_passengers)) %>%
        transmute(route, total_passengers = round(total_passengers)) %>% as.data.frame())
cat(sprintf("\nnonstop/total share overall = %.3f\n",
            sum(cum$nonstop_passengers)/sum(cum$total_passengers)))
