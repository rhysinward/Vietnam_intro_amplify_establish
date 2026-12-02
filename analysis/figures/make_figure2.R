## !! SUPERSEDED 2026-12-02 — DO NOT RUN !!
## This builds Figure 2 from the OLD May/June 2026 BEAST outputs (1,000 posterior
## trees, 20-predictor combined GLM logs) and writes the SAME Figure2.pdf/png paths
## as the current figure, so running it silently reverts the rebuild.
## The live script is make_figure2_newbeast.R. Kept for reference and diffing.
stop("make_figure2.R is superseded: use make_figure2_newbeast.R (see FIGURE2_NEWBEAST_CHANGES_2026-12-02.md)")

## Figure 2 — Phylogeographic pathways of DENV-2 genotypes
##   A. DENV-2II movement map (with data-driven top-source summary)
##   B. DENV-2V  movement map (with data-driven top-source summary)
##   C. Posterior introductions per year, 2II vs 2V (KEY PANEL — enlarged,
##      directly beneath the maps; carries the central paradox).  Previously
##      Panel D in earlier drafts.
##   D. GLM predictor effects comparing 2II vs 2V (previously Panel C).
##
## Data inputs (under figure_2_data unless noted):
##   posterior_introductions_2II.tsv
##   posterior_introductions_2V.tsv
##   combined_asia.geojson                    (Asia + Chinese provinces + VN regions)
##   data_glm_logs/lineage_2V_glm_dta_rep3.xml                 (predictor names; 20-var model)
##   data_glm_logs/lineage_2II_glm_dta_combined.location.glm.log (2II posterior log, combined)
##   data_glm_logs/lineage_2V_glm_dta_combined.location.glm.log  (2V posterior log, combined)
## Output:
##   Figure2.pdf / Figure2.png  in this dir

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(ggpubr)
  library(stringr); library(scales); library(patchwork); library(jsonlite)
  library(lubridate)
})

ROOT  <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_plots"
F2DIR <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/figure_2_data"
GLMDIR <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_glm_logs"
LOG2V  <- file.path(GLMDIR, "lineage_2V_glm_dta_combined.location.glm.log")
LOG2II <- file.path(GLMDIR, "lineage_2II_glm_dta_combined.location.glm.log")
setwd(ROOT)

FONT <- "sans"

## ----- Theme ----------------------------------------------------------------
source("_theme_nc.R")
base_theme <- nc_theme()

## ============================================================================
## Load geojson → polygon table + per-location centroids
## ============================================================================
gj <- fromJSON(file.path(F2DIR, "combined_asia.geojson"), simplifyVector = FALSE)

poly_to_df <- function(poly, fid, gid, loc) {
  if (!length(poly)) return(NULL)
  outer <- poly[[1]]                     # outer ring only
  if (length(outer) < 3) return(NULL)
  mat <- do.call(rbind, lapply(outer, function(pt) c(pt[[1]], pt[[2]])))
  data.frame(x = mat[, 1], y = mat[, 2],
             group = sprintf("%d.%d", fid, gid),
             location = if (is.null(loc)) NA_character_ else loc,
             stringsAsFactors = FALSE)
}
feat_to_df <- function(feat, fid, name_keys = c("location","NAME","NAME_LONG","name")) {
  p <- feat$properties
  loc <- NA_character_
  for (k in name_keys) if (!is.null(p[[k]])) { loc <- p[[k]]; break }
  geom <- feat$geometry
  if (is.null(geom)) return(NULL)
  if (geom$type == "Polygon") {
    poly_to_df(geom$coordinates, fid, 1L, loc)
  } else if (geom$type == "MultiPolygon") {
    do.call(rbind, lapply(seq_along(geom$coordinates),
                          function(j) poly_to_df(geom$coordinates[[j]], fid, j, loc)))
  }
}
asia_poly <- bind_rows(lapply(seq_along(gj$features),
                              function(i) feat_to_df(gj$features[[i]], i)))

# Anchor each location at its capital / major city rather than a polygon
# centroid — gives much cleaner arrow endpoints (e.g. Bangkok rather than the
# geographic middle of Thailand).
loc_centroids <- tibble::tribble(
  ~location,           ~lon,    ~lat,
  # SE Asia / South Asia
  "Cambodia",          104.92,  11.55,   # Phnom Penh
  "India",              77.21,  28.61,   # New Delhi
  "Indonesia",         106.85,  -6.21,   # Jakarta
  "Laos",              102.60,  17.97,   # Vientiane
  "Malaysia",          101.69,   3.14,   # Kuala Lumpur
  "Myanmar",            96.20,  16.87,   # Yangon (main city)
  "Philippines",       120.98,  14.60,   # Manila
  "Singapore",         103.82,   1.35,
  "Taiwan",            121.57,  25.03,   # Taipei
  "Thailand",          100.50,  13.75,   # Bangkok
  # Chinese provinces
  "Fujian",            119.30,  26.07,   # Fuzhou
  "Guangdong",         113.27,  23.13,   # Guangzhou
  "Guangxi",           108.32,  22.82,   # Nanning
  "Guizhou",           106.63,  26.65,   # Guiyang
  "Hainan",            110.20,  20.04,   # Haikou
  "Henan",             113.62,  34.75,   # Zhengzhou
  "Hubei",             114.30,  30.59,   # Wuhan
  "Hunan",             112.94,  28.23,   # Changsha
  "Jiangxi",           115.86,  28.68,   # Nanchang
  "Shandong",          117.00,  36.65,   # Jinan
  "Shanghai",          121.47,  31.23,
  "Sichuan",           104.07,  30.66,   # Chengdu
  "Yunnan",            102.72,  25.04,   # Kunming
  "Zhejiang",          120.15,  30.27,   # Hangzhou
  # Vietnam regions — anchor at the principal city of each region
  "Northern_Vietnam",  105.85,  21.03,   # Hanoi
  "Central_Vietnam",   108.21,  16.05,   # Da Nang
  "Southern_Vietnam",  106.70,  10.78    # Ho Chi Minh City
)

# Add a coarser global country backdrop from Natural Earth (downloaded once)
NE_PATH <- "/tmp/ne_50m_admin_0_countries.geojson"
if (!file.exists(NE_PATH)) {
  download.file(
    "https://raw.githubusercontent.com/nvkelso/natural-earth-vector/master/geojson/ne_50m_admin_0_countries.geojson",
    NE_PATH, quiet = TRUE)
}
ne <- fromJSON(NE_PATH, simplifyVector = FALSE)
ne_poly <- bind_rows(lapply(seq_along(ne$features),
                            function(i) feat_to_df(ne$features[[i]], i)))

## ============================================================================
## Helper: decimal year → Date, build aggregated movement table
## ============================================================================
decimal2Date <- function(x) {
  y <- floor(x); frac <- x - y
  leap <- (y %% 4 == 0 & y %% 100 != 0) | (y %% 400 == 0)
  diy <- ifelse(leap, 366, 365)
  as.Date(paste0(y, "-01-01")) + round(frac * diy)
}

load_introductions <- function(path) {
  d <- read.delim(path, stringsAsFactors = FALSE) %>%
    filter(!is.na(source), source != "NA (at-root)",
           source != target_location,
           !is.na(tmrca), tmrca > 1900)         # drop sentinel zeros
  n_post <- length(unique(d$posterior_sample))
  d %>%
    group_by(source, target_location) %>%
    summarise(n_introductions  = n() / n_post,           # mean per posterior tree
              tmrca_decimal    = median(tmrca, na.rm = TRUE),   # posterior median TMRCA
              .groups = "drop") %>%
    filter(n_introductions >= 0.05) %>%      # drop singletons / extreme noise
    mutate(tmrca_date = decimal2Date(tmrca_decimal),
           tmrca_year = floor(tmrca_decimal)) %>%
    left_join(loc_centroids, by = c("source"        = "location")) %>%
    rename(o_lon = lon, o_lat = lat) %>%
    left_join(loc_centroids, by = c("target_location" = "location")) %>%
    rename(d_lon = lon, d_lat = lat) %>%
    filter(!is.na(o_lon), !is.na(d_lon))
}

intro_2II <- load_introductions(file.path(F2DIR, "posterior_introductions_2II.tsv"))
intro_2V  <- load_introductions(file.path(F2DIR, "posterior_introductions_2V.tsv"))

## Locations used in each genotype (for highlighting)
locs_2II <- unique(c(intro_2II$source, intro_2II$target_location))
locs_2V  <- unique(c(intro_2V$source,  intro_2V$target_location))

# Vietnam-region fill colours from Figure 1 (region palette).
vn_fill  <- c("Northern_Vietnam" = tint(REGION_PAL[["Northern Vietnam"]], 0.55),
              "Central_Vietnam"  = tint(REGION_PAL[["Central Vietnam"]], 0.55),
              "Southern_Vietnam" = tint(REGION_PAL[["Southern Vietnam"]], 0.55))

## ============================================================================
## Map builder
## ============================================================================
year_range <- range(c(intro_2II$tmrca_year, intro_2V$tmrca_year))
size_range <- range(c(intro_2II$n_introductions, intro_2V$n_introductions))

# Bin TMRCA into discrete classes — easier to read than a continuous scale
# and the four bins map cleanly onto the chapter's timeline.
tmrca_bins <- c(-Inf, 2010, 2015, 2020, Inf)
tmrca_labs <- c("<2010", "2010–2014", "2015–2019", "2020–2024")
tmrca_pal  <- c("<2010"      = tint(TSUI[["slate"]], 0.82),   # oldest, lightest
                "2010–2014"  = tint(TSUI[["slate"]], 0.58),
                "2015–2019"  = tint(TSUI[["slate"]], 0.30),
                "2020–2024"  = "#161B21")               # most recent, darkest
intro_2II <- intro_2II %>%
  mutate(tmrca_bin = cut(tmrca_year, breaks = tmrca_bins,
                         labels = tmrca_labs, right = FALSE))
intro_2V <- intro_2V %>%
  mutate(tmrca_bin = cut(tmrca_year, breaks = tmrca_bins,
                         labels = tmrca_labs, right = FALSE))

# Per-location node totals (inbound + outbound mean introductions per posterior
# tree) — used for the node point size on each map.
location_totals <- function(intro_df) {
  inn <- intro_df %>% group_by(location = target_location) %>%
    summarise(n_in  = sum(n_introductions), .groups = "drop")
  out <- intro_df %>% group_by(location = source) %>%
    summarise(n_out = sum(n_introductions), .groups = "drop")
  full_join(inn, out, by = "location") %>%
    mutate(n_in = tidyr::replace_na(n_in, 0),
           n_out = tidyr::replace_na(n_out, 0),
           n_total = n_in + n_out) %>%
    left_join(loc_centroids, by = "location") %>%
    filter(!is.na(lon))
}
nodes_2II <- location_totals(intro_2II)
nodes_2V  <- location_totals(intro_2V)
node_size_range <- range(c(nodes_2II$n_total, nodes_2V$n_total))


# Map extent: cropped to the routes in use. The India route enters from the
# left frame edge (say so in the caption).
MAP_XLIM <- c(88, 128)
MAP_YLIM <- c(-9, 38)

build_map <- function(intro_df, nodes_df, title_lab, focal_locs) {
  hi_poly <- asia_poly %>% filter(location %in% focal_locs)
  hi_poly_vn    <- hi_poly %>% filter(location %in% names(vn_fill))
  hi_poly_other <- hi_poly %>% filter(!location %in% names(vn_fill))

  ggplot() +
    # World backdrop — warm cream that matches the tonal world of the
    # Vietnam region pastels (Northern blue, Central green, Southern
    # orange), rather than a neutral grey that fights with them.
    geom_polygon(data = ne_poly,
                 aes(x = x, y = y, group = group),
                 fill = "grey93", colour = "white", linewidth = 0.15) +
    # Asia regions used in this genotype's flows — slightly darker
    # warm beige so they read as "in scope" without competing with VN.
    geom_polygon(data = hi_poly_other,
                 aes(x = x, y = y, group = group),
                 fill = "grey84", colour = "white", linewidth = 0.15) +
    # Vietnam regions tinted with the Figure 1 region palette
    geom_polygon(data = hi_poly_vn,
                 aes(x = x, y = y, group = group, fill = location),
                 colour = "white", linewidth = 0.15, show.legend = FALSE) +
    # Movement curves: thin, transparent, coloured by binned TMRCA
    geom_curve(
      data = intro_df,
      aes(x = o_lon, y = o_lat, xend = d_lon, yend = d_lat,
          colour = tmrca_bin, linewidth = n_introductions),
      curvature = -0.22,
      arrow = arrow(length = unit(0.12, "cm"), type = "closed"),
      alpha = 0.85, lineend = "round"
    ) +
    # Node markers — size = TOTAL (inbound + outbound) mean introductions
    geom_point(data = nodes_df,
               aes(x = lon, y = lat, size = n_total),
               shape = 21, fill = "white", colour = "grey25",
               stroke = 0.35, alpha = 0.95) +
    scale_fill_manual(values = vn_fill, guide = "none") +
    scale_colour_manual(
      values = tmrca_pal, drop = FALSE,
      name   = "TMRCA",
      guide  = guide_legend(override.aes = list(linewidth = 1.5,
                                                alpha = 1))
    ) +
    scale_linewidth_continuous(
      range  = c(0.25, 1.6), limits = size_range,
      name   = "Route width = mean introductions\nper posterior tree",
      breaks = scales::pretty_breaks(n = 4)
    ) +
    scale_size_continuous(
      range  = c(0.6, 4.5), limits = node_size_range,
      name   = "Node size = total introductions\nper location (inbound + outbound)",
      breaks = scales::pretty_breaks(n = 4)
    ) +
    # Direct labels for the key regions on the map
    geom_text(data = tibble::tribble(
                ~lab,        ~x,    ~y,
                "China",    112,   30,
                "Thailand", 100.5, 16.5,
                "Vietnam",  108,    8.2,
                "Indonesia",112,  -7.0),
              aes(x = x, y = y, label = lab),
              inherit.aes = FALSE,
              family = FONT, size = pt6, colour = "black") +
    coord_quickmap(xlim = MAP_XLIM, ylim = MAP_YLIM, expand = FALSE) +
    labs(title = NULL) +
    theme_void(base_family = FONT, base_size = 9) +
    theme(plot.title = element_text(face = "bold", size = 10.5, hjust = 0,
                                    margin = margin(b = 1)),
          plot.background = element_rect(fill = "white", colour = NA),
          plot.margin = margin(t = 1, r = 2, b = 1, l = 2),
          legend.title = element_text(face = "bold", size = NC_LEGEND_SIZE),
          legend.text  = element_text(size = NC_LEGEND_SIZE),
          legend.key.size = unit(8, "pt"),
          legend.spacing.x = unit(8, "pt"),
          legend.position = "bottom",
          legend.box      = "horizontal",
          legend.box.spacing = unit(0, "pt"))
}

map_guides <- guides(
  colour    = guide_legend(order = 1, title.position = "top",
                           title.hjust = 0.5, nrow = 1,
                           override.aes = list(linewidth = 1.6,
                                               alpha = 1)),
  linewidth = guide_legend(order = 2, title.position = "top",
                           title.hjust = 0.5, nrow = 1,
                           override.aes = list(colour = "grey30",
                                               alpha = 0.85)),
  size      = guide_legend(order = 3, title.position = "top",
                           title.hjust = 0.5, nrow = 1,
                           override.aes = list(fill = "white",
                                               colour = "grey25"))
)
pA <- build_map(intro_2II, nodes_2II, "DENV-2II", locs_2II) + map_guides
pB <- build_map(intro_2V,  nodes_2V,  "DENV-2V",  locs_2V)  + map_guides

## ============================================================================
## Movement-matrix insets — small supporting summary in each map's lower-left.
##   * fill = proportional source contribution WITHIN each VN destination column
##     (column sums ~1), so the matrix reads as relative source mix per region;
##   * text = posterior mean Markov-jump introductions per tree (the same
##     quantity that drives route width), shown only when >= 0.1 to cut clutter;
##   * top ~8 sources per panel by total mean introductions (negligible dropped).
## The map + routes stay the headline (absolute movement intensity); this is a
## compact relative-contribution reference.
## ============================================================================
region_short <- c(Northern_Vietnam = "N",
                  Central_Vietnam  = "C",
                  Southern_Vietnam = "S")
src_label <- function(x) sub(" Vietnam", " VN", gsub("_", " ", x))

build_move_matrix <- function(intro_df, hi_col, sources) {
  agg <- expand.grid(source = sources,
                     target_location = names(region_short),
                     stringsAsFactors = FALSE) %>%
    left_join(intro_df %>% group_by(source, target_location) %>%
                summarise(mean_introductions = sum(n_introductions),
                          .groups = "drop"),
              by = c("source", "target_location"))
  # keep the top-n sources per panel (by total mean introductions)
  top_sources <- sources   # shared column set and order for both genotypes
  d <- agg %>% filter(source %in% top_sources) %>%
    # proportion within each destination column over the SHOWN sources, so each
    # VN-region column sums to 1.
    group_by(target_location) %>%
    mutate(prop_to_region = mean_introductions /
             sum(mean_introductions, na.rm = TRUE)) %>%
    ungroup() %>%
    mutate(source = factor(source, levels = top_sources),
           target = factor(region_short[target_location],
                           levels = unname(region_short)),
           absent = is.na(mean_introductions),
           lbl = ifelse(absent, ABSENT,
                        ifelse(mean_introductions >= 0.1,
                               sprintf("%.1f", mean_introductions), "<0.1")))
  ggplot(d, aes(target, source, fill = prop_to_region)) +
    geom_tile(colour = "white", linewidth = 0.3) +
    geom_text(aes(label = lbl, colour = absent), size = pt5) +
    scale_colour_manual(values = c("FALSE" = "black", "TRUE" = COUNT_COLOUR), guide = "none") +
    scale_fill_gradient(low = "white", high = hi_col, na.value = "grey93",
                        limits = c(0, 1), guide = "none") +
    scale_x_discrete(position = "top", expand = c(0, 0)) +
    scale_y_discrete(labels = src_label, expand = c(0, 0)) +
    labs(title = NULL) +   # described in the caption, not inside the graphic
    theme_minimal(base_family = FONT) +
    theme(panel.grid = element_blank(),
          plot.background = element_rect(fill = "white", colour = "grey70",
                                         linewidth = 0.4),
          plot.title    = element_text(face = "bold", size = 9, hjust = 0,
                                       lineheight = 0.9,
                                       colour = "grey15", margin = margin(b = 0)),
          plot.subtitle = element_text(size = 7, hjust = 0, colour = "grey45",
                                       margin = margin(b = 1)),
          axis.text.x = element_text(size = NC_TICK_SIZE, colour = "black"),
          axis.text.y = element_text(size = NC_TICK_SIZE, colour = "black"),
          axis.title  = element_blank(),
          legend.position = "none",
          plot.margin = margin(0, 0, 0, 0))
}
# One column set for both matrices: the ten largest sources by total mean
# introductions into Vietnam across the two genotypes, largest first.
shared_sources <- bind_rows(intro_2II, intro_2V) %>%
  filter(target_location %in% names(region_short)) %>%
  group_by(source) %>%
  summarise(total = sum(n_introductions), .groups = "drop") %>%
  slice_max(total, n = 10, with_ties = FALSE) %>%
  arrange(total) %>% pull(source)
matA <- build_move_matrix(intro_2II, unname(GENO_PAL[["DENV-2II"]]), shared_sources)
matB <- build_move_matrix(intro_2V,  unname(GENO_PAL[["DENV-2V"]]), shared_sources)

## Strip form of the matrix, placed UNDER its map instead of inset on it:
## sources run left to right (largest first), destination regions are the rows.
as_matrix_strip <- function(p) {
  p + coord_flip() +
    scale_x_discrete(limits = rev(unname(region_short)),
                     labels = c(N = "Northern", C = "Central", S = "Southern"),
                     expand = c(0, 0)) +
    scale_y_discrete(limits = rev,
                     labels = src_label,
                     expand = c(0, 0)) +
    theme(plot.background = element_rect(fill = "white", colour = NA),
          # angled, one line each: eight source names do not fit side by side
          axis.text.x = element_text(size = NC_TICK_SIZE, colour = "black",
                                     angle = 40, hjust = 1, vjust = 1),
          plot.margin = margin(2, 8, 2, 8))
}
stripA <- suppressMessages(as_matrix_strip(matA))
stripB <- suppressMessages(as_matrix_strip(matB))

## ============================================================================
## Panel C — GLM predictor effects
## ============================================================================
## rep3 design-matrix order (20 predictors): sample_size re-added at 11-12,
## aridity shifted to 13-14.  Position-based mapping — keep in lockstep with the
## XML designMatrix and the location.coefficientsTimesIndicators{k} columns.
predictor_order <- c(
  "origin_min_temp","destination_min_temp",
  "origin_max_precip","destination_max_precip",
  "origin_min_precip","destination_min_precip",
  "origin_population","destination_population",
  "origin_pop_density","destination_pop_density",
  "origin_sample_size","destination_sample_size",
  "origin_aridity","destination_aridity",
  "origin_evi","destination_evi",
  "origin_proportion_below_1700","destination_proportion_below_1700",
  "log_distance","border_adjacency"
)
display_label <- c(
  origin_min_temp = "Origin Min Temp",
  destination_min_temp = "Dest Min Temp",
  origin_max_precip = "Origin Max Precip",
  destination_max_precip = "Dest Max Precip",
  origin_min_precip = "Origin Min Precip",
  destination_min_precip = "Dest Min Precip",
  origin_population = "Origin Population",
  destination_population = "Dest Population",
  origin_pop_density = "Origin Pop Density",
  destination_pop_density = "Dest Pop Density",
  origin_sample_size = "Origin Sample Size",
  destination_sample_size = "Dest Sample Size",
  origin_aridity = "Origin Aridity",
  destination_aridity = "Dest Aridity",
  origin_evi = "Origin EVI",
  destination_evi = "Dest EVI",
  origin_proportion_below_1700 = "Origin Elev <1700",
  destination_proportion_below_1700 = "Dest Elev <1700",
  log_distance = "Log Distance",
  border_adjacency = "Border Adjacency"
)
category <- c(
  origin_min_temp = "Temperature", destination_min_temp = "Temperature",
  origin_max_precip = "Precipitation", destination_max_precip = "Precipitation",
  origin_min_precip = "Precipitation", destination_min_precip = "Precipitation",
  origin_population = "Demographic", destination_population = "Demographic",
  origin_pop_density = "Demographic", destination_pop_density = "Demographic",
  origin_sample_size = "Sampling", destination_sample_size = "Sampling",
  origin_aridity = "Climate", destination_aridity = "Climate",
  origin_evi = "Geography", destination_evi = "Geography",
  origin_proportion_below_1700 = "Geography", destination_proportion_below_1700 = "Geography",
  log_distance = "Connectivity", border_adjacency = "Connectivity"
)
## Category factor order = facet order top-to-bottom (must match plot_order
## grouping).  Sampling (sample_size) is a nuisance/sampling-intensity control,
## kept visually distinct from the demographic drivers.  Hex values are only
## used for the level ordering here (points are coloured by genotype).
cat_cols <- c(
  "Connectivity"  = "#2A8C7C",
  "Demographic"   = "#7B4F8B",
  "Sampling"      = "#8C8C8C",
  "Climate"       = "#3F7CAC",
  "Temperature"   = "#B23A48",
  "Precipitation" = "#E8A04B",
  "Geography"     = "#79CDB6"
)

# Show all 20 VIF-retained predictors in the main figure (sample_size + aridity).
keep_predictors <- predictor_order
# Display order top-to-bottom in the forest plot (categories grouped).
## Display order: Origin/Destination of each variable as adjacent rows so the
## reader can scan O vs D at a glance.  Category blocks here MUST follow the
## same top-to-bottom order as names(cat_cols) for the facet strips to align.
plot_order <- c(
  # Connectivity
  "border_adjacency","log_distance",
  # Demographic
  "origin_population", "destination_population",
  "origin_pop_density","destination_pop_density",
  # Sampling (nuisance control)
  "origin_sample_size","destination_sample_size",
  # Climate (aridity)
  "origin_aridity",    "destination_aridity",
  # Temperature
  "origin_min_temp",   "destination_min_temp",
  # Precipitation
  "origin_min_precip", "destination_min_precip",
  "origin_max_precip", "destination_max_precip",
  # Geography (EVI + elevation)
  "origin_evi",        "destination_evi",
  "origin_proportion_below_1700","destination_proportion_below_1700"
)

## Following the v4 GLM audit, we report the posterior INCLUSION PROBABILITY and
## the CONDITIONAL COEFFICIENT DISTRIBUTION (the effect size among sampled states
## where the predictor is included) SEPARATELY, rather than relying only on the
## coefficient x inclusion product (CTI).  The parser returns BOTH a per-predictor
## inclusion summary and the raw conditional-coefficient posterior draws (for the
## violin distributions).  burnin_frac = 0: the combined logs are already
## burnt-in by the pipeline (LogCombiner).
parse_glm_log <- function(path, geno, burnin_frac = 0) {
  d <- read.delim(path, comment.char = "#", check.names = FALSE)
  n <- nrow(d); d <- d[seq(floor(n * burnin_frac) + 1, n), , drop = FALSE]
  summ <- vector("list", length(predictor_order))
  draw <- vector("list", length(predictor_order))
  for (k in seq_along(predictor_order)) {
    pname <- predictor_order[k]
    coef  <- d[[paste0("location.coefficients", k)]]
    ind   <- d[[paste0("location.coefIndicators", k)]] == 1
    summ[[k]] <- data.frame(predictor = pname, incl_prob = mean(ind),
                            cond_coef = if (any(ind)) mean(coef[ind]) else NA_real_)
    draw[[k]] <- data.frame(predictor = pname, coef = coef[ind])   # conditional draws
  }
  list(summary = transform(bind_rows(summ), Genotype = geno),
       draws   = transform(bind_rows(draw), Genotype = geno))
}

g2II <- parse_glm_log(LOG2II, "DENV-2II")
g2V  <- parse_glm_log(LOG2V,  "DENV-2V")

geno_pal <- GENO_PAL    # sourced from _theme_nc.R

## Attach display label / category / genotype factors (shared by both sub-panels).
add_glm_factors <- function(df) df %>%
  filter(predictor %in% keep_predictors) %>%
  mutate(label    = factor(display_label[as.character(predictor)],
                           levels = display_label[rev(plot_order)]),
         category = factor(category[as.character(predictor)], levels = names(cat_cols)),
         Genotype = factor(Genotype, levels = c("DENV-2II", "DENV-2V")))

glm_summary <- add_glm_factors(bind_rows(g2II$summary, g2V$summary)) %>%
  mutate(is_strong = incl_prob >= 0.5)
glm_draws   <- add_glm_factors(bind_rows(g2II$draws,   g2V$draws)) %>%
  left_join(glm_summary %>% select(predictor, Genotype, is_strong),
            by = c("predictor", "Genotype"))
# Alternating pale row bands so a label can be followed across both sub-panels.
glm_rows <- glm_summary %>% distinct(category, label) %>%
  group_by(category) %>% mutate(idx = rank(as.integer(label))) %>% ungroup() %>%
  filter(idx %% 2 == 1)
glm_bands <- geom_rect(data = glm_rows,
                       aes(xmin = -Inf, xmax = Inf, ymin = idx - 0.5, ymax = idx + 0.5),
                       inherit.aes = FALSE, fill = "grey95", colour = NA)
# posterior median of the conditional coefficient, marked inside each violin
glm_median  <- glm_draws %>%
  group_by(category, label, Genotype, is_strong) %>%
  summarise(med = median(coef), .groups = "drop")

## ----- GLM Panel D: inclusion probability + conditional-coefficient violins --
## Two sub-panels sharing the same category-grouped predictor rows: (left)
## posterior inclusion probability; (right) the full posterior distribution of
## the coefficient GIVEN inclusion, drawn as violins (2II vs 2V), with the
## posterior median marked.  Categories are separated by a faceted row-strip.
glm_common <- list(
  facet_grid(category ~ ., scales = "free_y", space = "free_y", switch = "y"),
  scale_colour_manual(values = geno_pal, guide = "none"),
  scale_fill_manual(values = geno_pal, guide = "none"),
  scale_y_discrete(),
  base_theme,
  theme(strip.placement = "outside", strip.background = element_blank(),
        panel.spacing.y = unit(5, "pt"),
        panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        panel.grid.major.x = element_line(colour = "grey95", linewidth = 0.25),
        axis.ticks.y = element_blank(),
        axis.text.x = element_text(size = NC_TICK_SIZE, colour = "black"),
        axis.title.x = element_text(size = NC_AXIS_SIZE, margin = margin(t = 6)),
        legend.position = "top", legend.justification = "right",
        legend.direction = "horizontal", legend.background = element_blank(),
        legend.key = element_blank(),
        legend.text = element_text(size = NC_LEGEND_SIZE),
        legend.margin = margin(0, 0, -2, 0),
        plot.title = element_text(face = "bold", size = 9, margin = margin(b = 4))))

dodge <- position_dodge(width = 0.7)

pGLM_incl <- ggplot(glm_summary, aes(incl_prob, label, colour = Genotype)) +
  glm_bands +
  geom_vline(xintercept = 0.5, linetype = 3, colour = "grey60") +
  geom_point(aes(fill = Genotype, alpha = is_strong, group = Genotype), shape = 21, size = 2.4,
             stroke = NC_POINT_STROKE, colour = "grey15", position = dodge) +
  scale_alpha_manual(values = c("TRUE" = 1, "FALSE" = 0.35), breaks = c("TRUE", "FALSE"),
                     labels = c("inclusion probability \u2265 0.5", "< 0.5"), name = NULL,
                     guide = guide_legend(override.aes = list(fill = "grey30"))) +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1),
                     expand = expansion(mult = c(0.03, 0.05))) +
  labs(x = "Posterior inclusion probability", y = NULL) +
  glm_common +
  theme(strip.text.y.left = element_text(angle = 0, face = "bold", size = NC_LEGEND_SIZE,
                                         hjust = 1, colour = "black", margin = margin(r = 6)),
        axis.text.y = element_text(size = NC_TICK_SIZE, hjust = 1, colour = "black"))

pGLM_coef <- ggplot(glm_draws, aes(coef, label, fill = Genotype, colour = Genotype)) +
  glm_bands +
  geom_vline(xintercept = 0, colour = "grey25", linewidth = 0.45) +
  geom_violin(aes(alpha = is_strong, group = interaction(label, Genotype)),
              orientation = "y", scale = "width", width = 0.9,
              linewidth = 0.25, position = dodge) +
  geom_point(data = glm_median, aes(med, label, alpha = is_strong, group = Genotype),
             position = dodge, shape = 21, size = 1.3, stroke = NC_POINT_STROKE,
             colour = "grey15", show.legend = FALSE) +
  # predictors with inclusion probability below 0.5 are faded, as in the left panel
  scale_alpha_manual(values = c("TRUE" = 0.6, "FALSE" = 0.15), guide = "none") +
  scale_x_continuous(labels = lab_num, expand = expansion(mult = c(0.06, 0.06))) +
  labs(x = "Conditional coefficient (if included)", y = NULL) +
  glm_common +
  theme(strip.text.y.left = element_blank(), axis.text.y = element_blank())

pC <- pGLM_incl + pGLM_coef +
  patchwork::plot_layout(widths = c(1, 1.05), guides = "collect") &
  theme(legend.position = "top", legend.justification = "left",
        legend.margin = margin(0, 0, -2, 0))   # key: solid vs pale points; genotype key sits on panel C

## ============================================================================
## Panel D — Posterior introductions per year, DENV-2II vs DENV-2V
##           (moved from Figure 1; no crossover annotation)
## ============================================================================
region_map_lookup <- c(
  Southern_Vietnam = "Southern Vietnam",
  Central_Vietnam  = "Central Vietnam",
  Northern_Vietnam = "Northern Vietnam"
)

load_intros_yr <- function(path, label) {
  read.delim(path, stringsAsFactors = FALSE) %>%
    dplyr::filter(!is.na(tmrca), tmrca > 1900,
                  target_location %in% names(region_map_lookup)) %>%
    dplyr::transmute(posterior_sample,
                     Genotype = label,
                     year = floor(tmrca))
}
intro_yr <- bind_rows(
  load_intros_yr(file.path(F2DIR, "posterior_introductions_2II.tsv"),
                 "DENV-2II"),
  load_intros_yr(file.path(F2DIR, "posterior_introductions_2V.tsv"),
                 "DENV-2V")
)
yr_range <- seq(2000, 2024)
per_tree_yr <- intro_yr %>%
  count(Genotype, posterior_sample, year, name = "n") %>%
  tidyr::complete(Genotype, posterior_sample, year = yr_range,
                  fill = list(n = 0))
post_yr <- per_tree_yr %>%
  group_by(Genotype, year) %>%
  summarise(mean_n = mean(n),
            lo95   = quantile(n, 0.025),
            hi95   = quantile(n, 0.975),
            .groups = "drop") %>%
  mutate(Genotype = factor(Genotype, levels = names(geno_pal)))

pD <- ggplot(post_yr, aes(x = year, colour = Genotype, fill = Genotype)) +
  geom_ribbon(aes(ymin = lo95, ymax = hi95),
              alpha = 0.12, linewidth = 0.2) +   # pale fill, thin outline in the genotype colour
  geom_line(aes(y = mean_n), linewidth = 0.6) +
  scale_colour_manual(values = geno_pal, name = NULL) +
  scale_fill_manual(values   = geno_pal, guide = "none") +
  scale_x_continuous(limits = c(2000, 2024),
                     breaks = seq(2000, 2024, by = 4),
                     expand = expansion(mult = c(0.01, 0.02))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Year",
       y = "Introductions per year") +
  base_theme +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5),
        legend.position = "top",
        legend.justification = "left",
        legend.margin = margin(0, 0, -2, 0))

## ----- Compose --------------------------------------------------------------
## 180 mm wide.  Rows, top to bottom:
##   1  A (2II map)                 |  B (2V map)
##   2  source matrix for A         |  source matrix for B   (strips, off the maps)
##   3  shared map key
##   4  C (introductions per year)  |  D (GLM predictors)
## Chord diagrams stay in the supplement (FigureS_chord.{pdf,png}).
suppressPackageStartupMessages(library(cowplot))

F2_MAP_H   <- 3.00    # row heights in inches; adjust here only
F2_STRIP_H <- 1.05
F2_KEY_H   <- 0.40
F2_BOT_H   <- 3.10
F2_HEIGHT  <- F2_MAP_H + F2_STRIP_H + F2_KEY_H + F2_BOT_H     # 7.3 in = 185 mm

# Maps rendered as independent PNGs at exactly the cell aspect, so filling the
# cell adds no distortion.  No inset: the matrix now sits in the strip below.
make_map_png <- function(map_base, file, w = 6.7,
                         h = 6.7 * F2_MAP_H / (NC_FIG_WIDTH / 2)) {
  p <- map_base +
    theme(legend.position = "none", plot.margin = margin(2, 2, 2, 2))
  ggsave(file, p, width = w, height = h, dpi = 320, bg = "white")
  file
}
make_map_png(pA, "fig2_mapA.png")
make_map_png(pB, "fig2_mapB.png")

# Native-cowplot image panel (wrap_elements renders blank inside plot_grid).
img_panel <- function(path, lab, col)
  cowplot::ggdraw() +
  cowplot::draw_grob(grid::rasterGrob(png::readPNG(path), interpolate = TRUE,
                                      width  = grid::unit(1, "npc"),
                                      height = grid::unit(1, "npc"))) +
  # genotype name beside the panel letter, in the genotype colour
  cowplot::draw_label(lab, x = 0.075, y = 0.985, hjust = 0, vjust = 1,
                      size = NC_LEGEND_SIZE, fontface = "bold", colour = col,
                      fontfamily = NC_FONT)

# One shared map legend (TMRCA / route width / node size), extracted once.
map_legend <- cowplot::get_legend(
  pA + map_guides + theme(legend.position = "bottom",
                          legend.box.margin = margin(0, 0, 0, 0)))

tag_args <- list(label_size = NC_TAG_SIZE, label_fontface = "bold",
                 label_colour = "black")
maps_row  <- do.call(cowplot::plot_grid,
                     c(list(img_panel("fig2_mapA.png", "DENV-2II", GENO_PAL[["DENV-2II"]]),
                            img_panel("fig2_mapB.png", "DENV-2V", GENO_PAL[["DENV-2V"]]),
                            ncol = 2, labels = c("A", "B")), tag_args))
strip_row <- cowplot::plot_grid(stripA, stripB, ncol = 2, align = "h", axis = "tb")

# intros/yr (object pD) is Panel C; the GLM pair (object pC) is Panel D, beside it.
bottom_row <- do.call(cowplot::plot_grid,
                      c(list(pD, pC, ncol = 2, rel_widths = c(1, 1.9),
                             labels = c("C", "D")), tag_args))

fig <- cowplot::plot_grid(maps_row, strip_row, map_legend, bottom_row,
                          ncol = 1,
                          rel_heights = c(F2_MAP_H, F2_STRIP_H, F2_KEY_H, F2_BOT_H))

ggsave("Figure2.pdf", fig, width = NC_FIG_WIDTH, height = F2_HEIGHT,
       device = cairo_pdf, bg = "white")
ggsave("Figure2.png", fig, width = NC_FIG_WIDTH, height = F2_HEIGHT,
       dpi = 400, bg = "white")
cat("Saved Figure2.pdf / Figure2.png (+ fig2_mapA.png / fig2_mapB.png)\n")
