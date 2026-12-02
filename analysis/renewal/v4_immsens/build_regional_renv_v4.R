#!/usr/bin/env Rscript
# ==============================================================================
# DENV-2 Vietnam renewal — v4 REGIONAL R_env REBUILD (audit Task 6)
#
# Primary aggregation (replaces bounding-box + cosine-area):
#   * EXACT regional polygons: GADM admin-1 provinces dissolved into
#     Northern / Central / Southern Vietnam using the genomic-metadata
#     classification (28 / 16 / 19 provinces; see code/fig_vietnam_map.R).
#   * POPULATION-WEIGHTED aggregation using the WorldPop-style raster
#     Asia_PPP_2020_adj_v2.tif (summed to the 0.25 deg R_env grid).
#   * LAND/OCEAN masking via the NetCDF land_mask (and population ~0 over sea).
#   * Weekly aggregation, output in the exact schema the renewal engine reads
#     (region, date, week_renv, year, doy, week).
#
# The existing bounding-box + cosine-area file is retained verbatim as the
# area-weighted SENSITIVITY. Outputs:
#   model_input/regional_weekly_renv_population_weighted.csv  (new PRIMARY input)
#   r_env_v4/regional_weekly_renv_population_weighted.csv
#   r_env_v4/regional_weekly_renv_area_weighted.csv           (= existing file)
#   r_env_v4/renv_aggregation_comparison.csv
#   r_env_v4/renv_monthly_climatology_comparison.pdf
#   r_env_v4/renv_input_manifest.yaml
# ==============================================================================

suppressPackageStartupMessages({
  library(terra); library(sf); library(dplyr); library(tidyr); library(readr)
  library(ggplot2); library(yaml); library(digest)
})
# GADM admin-1 polygons contain minor topology defects (self-intersections) that
# trip s2's strict spherical checks; use planar geometry + make-valid to dissolve.
sf::sf_use_s2(FALSE)

ROOT   <- "/Users/rhysinward/Documents/Chapter_1_Vietnam"
RROOT  <- file.path(ROOT, "data_for_renweal")
NC     <- file.path(RROOT, "vietnam_r0_environmental_v3.nc")
POP    <- file.path(ROOT, "snakemake_workflow/workflow/climate_data/Asia_PPP_2020_adj_v2.tif")
GADM   <- "/Users/rhysinward/Documents/grapevne_modules/Beast_Vietnam/visulisation/gadm41_VNM_1.json"
AREA_CSV <- file.path(RROOT, "model_input", "regional_weekly_renv.csv")  # existing (bbox+cos)
OUT    <- file.path(RROOT, "r_env_v4"); dir.create(OUT, showWarnings = FALSE)

## province -> region classification (from code/fig_vietnam_map.R) --------------
northern <- c("HàNội","HảiPhòng","HảiDương","HưngYên","BắcNinh","VĩnhPhúc","BắcGiang",
  "PhúThọ","TháiNguyên","TháiBình","NamĐịnh","NinhBình","HàNam","HàGiang","CaoBằng",
  "LạngSơn","BắcKạn","TuyênQuang","LàoCai","YênBái","ĐiệnBiên","LaiChâu","SơnLa",
  "HoàBình","QuảngNinh","ThanhHóa","NghệAn","HàTĩnh")
central <- c("QuảngBình","QuảngTrị","ThừaThiênHuế","ĐàNẵng","QuảngNam","QuảngNgãi",
  "BìnhĐịnh","PhúYên","KhánhHòa","NinhThuận","BìnhThuận","KonTum","GiaLai","ĐắkLắk",
  "ĐắkNông","LâmĐồng")
southern <- c("HồChíMinh","BìnhDương","BìnhPhước","ĐồngNai","BàRịa-VũngTàu","TâyNinh",
  "LongAn","TiềnGiang","BếnTre","TràVinh","VĩnhLong","ĐồngTháp","AnGiang","KiênGiang",
  "CầnThơ","HậuGiang","SócTrăng","BạcLiêu","CàMau")
region_provs <- list(Northern_Vietnam = northern, Central_Vietnam = central,
                     Southern_Vietnam = southern)

## ---- read grids --------------------------------------------------------------
cat("Reading R_env + land_mask ...\n")
renv <- rast(NC, subds = "R_env"); lm <- rast(NC, subds = "land_mask")
templ <- renv[[1]]; ncell_g <- ncell(templ)
vals <- values(renv)                                   # [ncell x 1353]
lm_v <- as.vector(values(lm)); lm_v[is.na(lm_v)] <- 0  # 1=land
cat(sprintf("  R_env: %d cells x %d weeks; land cells=%d\n",
            nrow(vals), ncol(vals), sum(lm_v > 0)))

cat("Reading GADM + assigning regions ...\n")
g <- st_read(GADM, quiet = TRUE)
g <- st_make_valid(g)
stopifnot(all(unlist(region_provs) %in% g$NAME_1))     # every province matches
reg_polys <- lapply(region_provs, function(p)
  vect(st_make_valid(st_union(st_make_valid(g[g$NAME_1 %in% p, ])))))

cat("Reading WorldPop + summing to 0.25deg grid ...\n")
pop <- rast(POP); popvn <- crop(pop, ext(templ))
pop025 <- resample(popvn, templ, method = "sum")
pop_v <- as.vector(values(pop025)); pop_v[is.na(pop_v)] <- 0

## coverage fraction of each region on the R_env grid
cov_by_region <- lapply(reg_polys, function(pv) {
  cv <- as.vector(values(rasterize(pv, templ, cover = TRUE))); cv[is.na(cv)] <- 0; cv
})
names(cov_by_region) <- names(region_provs)

## ---- week -> date mapping from the existing (area-weighted) file -------------
area_df <- read_csv(AREA_CSV, show_col_types = FALSE)
date_seq <- area_df %>% distinct(date, year, doy, week) %>% arrange(date)
stopifnot(nrow(date_seq) == ncol(vals))                # 1353 weeks line up
cat(sprintf("  week->date map: %d weeks (%s .. %s)\n",
            nrow(date_seq), min(date_seq$date), max(date_seq$date)))

## ---- population-weighted weekly means per region ----------------------------
valid_week_num <- function(w) colSums(vals * w, na.rm = TRUE)
valid_week_den <- function(w) colSums((!is.na(vals)) * w)
pop_weighted <- lapply(names(region_provs), function(rg) {
  w <- pop_v * cov_by_region[[rg]] * lm_v            # population x coverage x land
  mean_w <- valid_week_num(w) / pmax(valid_week_den(w), .Machine$double.eps)
  tibble(region = rg, date = date_seq$date, week_renv = as.numeric(mean_w),
         year = date_seq$year, doy = date_seq$doy, week = date_seq$week)
}) %>% bind_rows()

## area/coverage-weighted (cos-lat) on the SAME polygons — validation sanity chk
lat_v <- yFromCell(templ, seq_len(ncell_g)); coslat <- cos(lat_v * pi / 180)
poly_area_weighted <- lapply(names(region_provs), function(rg) {
  w <- coslat * cov_by_region[[rg]] * lm_v
  as.numeric(valid_week_num(w) / pmax(valid_week_den(w), .Machine$double.eps))
})
names(poly_area_weighted) <- names(region_provs)

## ---- write primary + sensitivity files --------------------------------------
write_csv(pop_weighted, file.path(OUT, "regional_weekly_renv_population_weighted.csv"))
write_csv(pop_weighted, file.path(RROOT, "model_input",
                                  "regional_weekly_renv_population_weighted.csv"))
file.copy(AREA_CSV, file.path(OUT, "regional_weekly_renv_area_weighted.csv"), overwrite = TRUE)

## ---- comparison table (per region x week) -----------------------------------
comparison <- area_df %>% select(region, date, year, doy, week, week_renv_area = week_renv) %>%
  left_join(pop_weighted %>% select(region, date, week_renv_pop = week_renv),
            by = c("region", "date")) %>%
  mutate(diff_pop_minus_area = week_renv_pop - week_renv_area)
write_csv(comparison, file.path(OUT, "renv_aggregation_comparison.csv"))

## validation: my polygon-area-weighted vs the existing bbox-area-weighted
val <- lapply(names(region_provs), function(rg) {
  a <- area_df$week_renv[area_df$region == rg]
  b <- poly_area_weighted[[rg]]
  tibble(region = rg, cor = cor(a, b), mean_abs_diff = mean(abs(a - b)),
         mean_area = mean(a), mean_polyarea = mean(b))
}) %>% bind_rows()
cat("\nValidation (existing bbox-area vs my polygon-area weighting of the same .nc):\n")
print(val %>% mutate(across(where(is.numeric), ~round(.x, 3))))
cat("\nPopulation- vs area-weighted mean R_env by region:\n")
print(comparison %>% group_by(region) %>%
        summarise(mean_pop = mean(week_renv_pop), mean_area = mean(week_renv_area),
                  .groups = "drop") %>% mutate(across(where(is.numeric), ~round(.x, 3))))

## ---- monthly climatology comparison plot ------------------------------------
clim <- comparison %>%
  mutate(month = as.integer(format(as.Date(date), "%m"))) %>%
  group_by(region, month) %>%
  summarise(pop = mean(week_renv_pop), area = mean(week_renv_area), .groups = "drop") %>%
  pivot_longer(c(pop, area), names_to = "method", values_to = "renv") %>%
  mutate(region = sub("_Vietnam", "", region),
         method = recode(method, pop = "population-weighted", area = "area-weighted (bbox)"))
p <- ggplot(clim, aes(month, renv, colour = method)) +
  geom_line(linewidth = 1) + geom_point(size = 1.5) +
  facet_wrap(~ factor(region, levels = c("Northern","Central","Southern"))) +
  scale_x_continuous(breaks = c(1,4,7,10)) +
  labs(x = "month", y = expression(R[env]), colour = NULL,
       title = "Monthly R_env climatology: population- vs area-weighted aggregation") +
  theme_minimal(base_size = 12) + theme(legend.position = "bottom")
ggsave(file.path(OUT, "renv_monthly_climatology_comparison.pdf"), p, width = 10, height = 4.2)

## ---- input manifest ---------------------------------------------------------
md5 <- function(f) if (file.exists(f)) digest(file = f, algo = "md5") else NA
manifest <- list(
  generated_by = "v4/build_regional_renv_v4.R",
  primary_method = "population-weighted over exact province polygons, land-masked",
  sensitivity_method = "bounding-box + cosine-latitude area-weighted (existing)",
  inputs = list(
    r_env_netcdf = list(path = NC, md5 = md5(NC),
                        grid = "0.25deg, 69x41, CRS84", weeks = ncol(vals)),
    worldpop_raster = list(path = POP, md5 = md5(POP),
                           note = "Asia_PPP_2020_adj_v2, summed to 0.25deg"),
    gadm_admin1 = list(path = GADM, md5 = md5(GADM), provinces = nrow(g)),
    existing_area_weighted = list(path = AREA_CSV, md5 = md5(AREA_CSV))),
  region_province_counts = lapply(region_provs, length),
  outputs = list(
    population_weighted = file.path(OUT, "regional_weekly_renv_population_weighted.csv"),
    area_weighted = file.path(OUT, "regional_weekly_renv_area_weighted.csv"),
    comparison = file.path(OUT, "renv_aggregation_comparison.csv"),
    primary_model_input = file.path(RROOT, "model_input",
                                    "regional_weekly_renv_population_weighted.csv")),
  validation_polyarea_vs_bbox = as.list(setNames(round(val$cor, 4), val$region)))
write_yaml(manifest, file.path(OUT, "renv_input_manifest.yaml"))

cat(sprintf("\nDONE R_env rebuild. Primary population-weighted file:\n  %s\n",
            file.path(RROOT, "model_input", "regional_weekly_renv_population_weighted.csv")))
