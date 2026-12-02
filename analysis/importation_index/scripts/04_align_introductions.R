## =============================================================================
## 04_align_introductions.R — Step 5.
## Map inferred introductions to source/dest region, lineage, month, establishment
## and amplification (via lineage_uid join to sim_full), WITHOUT altering the
## phylogenetic dates/classifications. Produces:
##   derived_data/introductions_route_lineage_month.csv  (expected counts / tree)
##   derived_data/introductions_aligned.csv              (per-intro, within-VN, +index)
## =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr); library(stringr) })
source("/Users/rhysinward/Documents/Chapter_1_Vietnam/analysis_ch1_importation_index/config/config.R")

dec_to_month <- function(x) {
  y <- floor(x); m <- pmin(12L, floor((x - y) * 12) + 1L); sprintf("%04d-%02d", y, m)
}
load_intro <- function(path, geno) {
  read_tsv(path, show_col_types = FALSE, progress = FALSE) %>%
    transmute(posterior_sample, tree, lineage, genotype = geno,
              source_region = source, destination_region = target_location,
              tmrca, ntaxa, first_seen, last_seen,
              intro_month = dec_to_month(tmrca),
              lineage_uid = paste(geno, posterior_sample, tree, lineage, sep = "_"))
}
intro <- bind_rows(load_intro(IN$intro_2II, "2II"), load_intro(IN$intro_2V, "2V"))
n_trees <- n_distinct(intro$posterior_sample)

## ---- within-VN introductions only (source & dest are VN study regions) ------
wvn <- intro %>% filter(source_region %in% PARAM$regions,
                        destination_region %in% PARAM$regions,
                        source_region != destination_region)

## ---- expected introduction counts per route x lineage x month (mean / tree) --
counts <- wvn %>% count(source_region, destination_region, genotype, intro_month, name = "n_intro") %>%
  mutate(expected_intro_per_tree = n_intro / n_trees) %>%
  filter(intro_month >= PARAM$index_month_min, intro_month <= PARAM$index_month_max)
## complete the route x lineage x month grid (0 where no introductions)
routes <- wvn %>% distinct(source_region, destination_region)
months_seq <- format(seq(as.Date(paste0(PARAM$index_month_min,"-01")),
                         as.Date(paste0(PARAM$index_month_max,"-01")), by="month"), "%Y-%m")
full_grid <- expand_grid(routes, genotype = PARAM$genotypes, intro_month = months_seq)
counts <- full_grid %>% left_join(counts, by = c("source_region","destination_region","genotype","intro_month")) %>%
  mutate(n_intro = coalesce(n_intro, 0L), expected_intro_per_tree = coalesce(expected_intro_per_tree, 0))
write_csv(counts, file.path(DIR$derived, "introductions_route_lineage_month.csv"))

## ---- per-introduction outcomes via lineage_uid join to sim_full -------------
## The intro files hold multiple inferred events per lineage (re-introduction /
## alternative source paths); establishment is a per-LINEAGE renewal outcome, so
## the establishment table is deduplicated to one row per lineage_uid (primary =
## earliest-tmrca event, whose source->dest route defines its importation index).
sim <- readRDS(IN$sim_full)$sim_full %>%
  distinct(lineage_uid, .keep_all = TRUE) %>%
  transmute(lineage_uid, p_estab, amp_cond_log10, mean_persistence, ntaxa_obs,
            established = as.integer(mean_persistence >= PARAM$estab_min_weeks & p_estab > 0.5))
renv <- read_csv(IN$renv, show_col_types = FALSE) %>%
  group_by(region, year) %>% summarise(renv_year = mean(week_renv, na.rm = TRUE), .groups = "drop")

master_idx <- read_csv(file.path(DIR$derived, "importation_index_region_lineage_month.csv"),
                       show_col_types = FALSE) %>%
  select(source_region, destination_region, lineage, month,
         importation_index, importation_index_normalised, importation_index_nonstop,
         infectious_prevalence_proxy, total_passengers)
## destination importation pressure = total lineage-g pressure arriving into region j
dest_press <- master_idx %>% group_by(destination_region, lineage, month) %>%
  summarise(dest_importation_pressure = sum(importation_index, na.rm=TRUE), .groups="drop")

## aligned = ALL introductions INTO a VN region (dst in study regions), deduped to
## one row per lineage_uid; within_vn flags source-in-VN; route index for within-VN,
## destination importation pressure for all. Renewal + sampled establishment + amp.
into_vn <- intro %>% filter(destination_region %in% PARAM$regions,
                            intro_month >= PARAM$index_month_min, intro_month <= PARAM$index_month_max)
aligned <- into_vn %>%
  group_by(lineage_uid) %>% slice_min(tmrca, n = 1, with_ties = FALSE) %>% ungroup() %>%
  mutate(within_vn = source_region %in% PARAM$regions,
         year = as.integer(substr(intro_month,1,4)),
         sampled_established = as.integer(ntaxa >= 2)) %>%
  left_join(sim, by = "lineage_uid") %>%
  left_join(renv, by = c("destination_region"="region","year"="year")) %>%
  left_join(master_idx, by = c("source_region","destination_region",
                               "genotype"="lineage","intro_month"="month")) %>%
  left_join(dest_press, by = c("destination_region","genotype"="lineage","intro_month"="month"))
write_csv(aligned, file.path(DIR$derived, "introductions_aligned.csv"))

cat("== Step 5 align introductions ==\n")
cat("n posterior trees:", n_trees, "\n")
cat("Within-VN introductions in", PARAM$index_month_min, "..", PARAM$index_month_max,
    ":", nrow(aligned), "intro-rows across trees (", n_distinct(aligned$lineage_uid), "unique ).\n")
cat("With renewal establishment outcome joined:", sum(!is.na(aligned$p_estab)), "\n")
cat("With importation index joined:", sum(!is.na(aligned$importation_index)), "\n\n")
cat("Expected within-VN introductions per tree, by route x lineage (index window):\n")
print(counts %>% group_by(source_region, destination_region, genotype) %>%
        summarise(exp_intros = sum(expected_intro_per_tree), .groups="drop") %>%
        mutate(route = paste0(PARAM$region_short[source_region],"->",PARAM$region_short[destination_region])) %>%
        select(route, genotype, exp_intros) %>%
        pivot_wider(names_from=genotype, values_from=exp_intros) %>% as.data.frame(), digits=3)
