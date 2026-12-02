## Figure 2 — Phylogeographic pathways of DENV-2 genotypes
##   A. DENV-2II movement map
##   B. DENV-2V  movement map
##   C. GLM predictor effects comparing 2II vs 2V
##
## Data inputs (under figure_2_data unless noted):
##   posterior_introductions_2II.tsv
##   posterior_introductions_2V.tsv
##   combined_asia.geojson                    (Asia + Chinese provinces + VN regions)
##   lineage_2II_glm_dta.xml                  (predictor names)
##   lineage_2II_glm_dta.location.glm (2).log (2II posterior log)
##   ~/Downloads/lineage_2V_glm_dta.location.glm (1).log (2V posterior log)
## Output:
##   Figure2.pdf / Figure2.png  in this dir

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(ggpubr)
  library(stringr); library(scales); library(patchwork); library(jsonlite)
})

ROOT  <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_plots"
F2DIR <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/figure_2_data"
LOG2V <- "/Users/rhysinward/Downloads/lineage_2V_glm_dta.location.glm (1).log"
LOG2II <- file.path(F2DIR, "lineage_2II_glm_dta.location.glm (2).log")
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
vn_fill  <- c("Northern_Vietnam" = "#CFE3F1",
              "Central_Vietnam"  = "#D8EFDD",
              "Southern_Vietnam" = "#FDE0BD")

## ============================================================================
## Map builder
## ============================================================================
year_range <- range(c(intro_2II$tmrca_year, intro_2V$tmrca_year))
size_range <- range(c(intro_2II$n_introductions, intro_2V$n_introductions))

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

build_map <- function(intro_df, nodes_df, title_lab, focal_locs) {
  hi_poly <- asia_poly %>% filter(location %in% focal_locs)
  hi_poly_vn    <- hi_poly %>% filter(location %in% names(vn_fill))
  hi_poly_other <- hi_poly %>% filter(!location %in% names(vn_fill))

  ggplot() +
    # World backdrop (medium-light grey so India / Indonesia / Philippines
    # stay visible at print size)
    geom_polygon(data = ne_poly,
                 aes(x = x, y = y, group = group),
                 fill = "#D8D8D8", colour = "white", linewidth = 0.15) +
    # Asia regions used in this genotype's flows (slight emphasis)
    geom_polygon(data = hi_poly_other,
                 aes(x = x, y = y, group = group),
                 fill = "#C5C5C5", colour = "white", linewidth = 0.15) +
    # Vietnam regions tinted with the Figure 1 region palette
    geom_polygon(data = hi_poly_vn,
                 aes(x = x, y = y, group = group, fill = location),
                 colour = "white", linewidth = 0.15, show.legend = FALSE) +
    # Movement curves: thin, transparent
    geom_curve(
      data = intro_df,
      aes(x = o_lon, y = o_lat, xend = d_lon, yend = d_lat,
          colour = tmrca_year, linewidth = n_introductions),
      curvature = -0.22,
      arrow = arrow(length = unit(0.12, "cm"), type = "closed"),
      alpha = 0.65, lineend = "round"
    ) +
    # Node markers — size = TOTAL (inbound + outbound) mean introductions
    geom_point(data = nodes_df,
               aes(x = lon, y = lat, size = n_total),
               shape = 21, fill = "white", colour = "grey25",
               stroke = 0.35, alpha = 0.95) +
    scale_fill_manual(values = vn_fill, guide = "none") +
    scale_colour_gradientn(
      colours = c("#3B4992", "#73A4D1", "#F1E2A8", "#F2934A", "#B43A3F"),
      limits = year_range,
      name   = "TMRCA (year)",
      breaks = scales::pretty_breaks(n = 4)
    ) +
    scale_linewidth_continuous(
      range  = c(0.18, 1.5), limits = size_range,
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
                "China",    110,   35,
                "Thailand", 100.5, 16.5,
                "Vietnam",  108,    8.2,
                "India",     78,   24,
                "Indonesia",112,  -7.0),
              aes(x = x, y = y, label = lab),
              inherit.aes = FALSE,
              family = FONT, size = 2.9, fontface = "italic",
              colour = "grey25") +
    coord_quickmap(xlim = c(72, 132), ylim = c(-12, 45), expand = FALSE) +
    labs(title = title_lab) +
    theme_void(base_family = FONT, base_size = 9) +
    theme(plot.title = element_text(face = "bold", size = 10.5, hjust = 0,
                                    margin = margin(b = 1)),
          plot.background = element_rect(fill = "white", colour = NA),
          plot.margin = margin(t = 1, r = 2, b = 1, l = 2),
          legend.title = element_text(face = "bold", size = 7),
          legend.text  = element_text(size = 6.5),
          legend.key.size = unit(7, "pt"),
          legend.spacing.x = unit(6, "pt"),
          legend.position = "bottom",
          legend.box      = "horizontal",
          legend.box.spacing = unit(0, "pt"))
}

map_guides <- guides(
  colour    = guide_colourbar(barwidth = 7, barheight = 0.35,
                              order = 1, title.position = "top",
                              title.hjust = 0.5),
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
## Panel C — GLM predictor effects
## ============================================================================
predictor_order <- c(
  "origin_min_temp","destination_min_temp",
  "origin_max_precip","destination_max_precip",
  "origin_min_precip","destination_min_precip",
  "origin_population","destination_population",
  "origin_pop_density","destination_pop_density",
  "origin_sample_size","destination_sample_size",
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
  origin_sample_size = "Demographic", destination_sample_size = "Demographic",
  origin_evi = "Geography", destination_evi = "Geography",
  origin_proportion_below_1700 = "Geography", destination_proportion_below_1700 = "Geography",
  log_distance = "Connectivity", border_adjacency = "Connectivity"
)
cat_cols <- c(
  "Connectivity"  = "#2A8C7C",
  "Geography"     = "#79CDB6",
  "Demographic"   = "#7B4F8B",
  "Temperature"   = "#B23A48",
  "Precipitation" = "#E8A04B"
)

# Trim down to the biologically meaningful predictors for the main figure.
# Drop EVI, elevation, and pop-density (low support / largely supplementary).
keep_predictors <- c(
  # Connectivity
  "border_adjacency","log_distance",
  # Demographic
  "origin_sample_size","destination_sample_size",
  "origin_population","destination_population",
  # Climate (Temp)
  "origin_min_temp","destination_min_temp",
  # Precipitation
  "origin_min_precip","destination_min_precip",
  "origin_max_precip","destination_max_precip"
)
# Display order top-to-bottom in the forest plot (categories grouped).
## Display order: Origin/Destination of each variable as adjacent rows so the
## reader can scan O vs D at a glance.
plot_order <- c(
  "border_adjacency","log_distance",
  "origin_sample_size","destination_sample_size",
  "origin_population", "destination_population",
  "origin_min_temp",   "destination_min_temp",
  "origin_min_precip", "destination_min_precip",
  "origin_max_precip", "destination_max_precip"
)

parse_glm_log <- function(path, burnin_frac = 0.10) {
  d <- read.delim(path, comment.char = "#", check.names = FALSE)
  n <- nrow(d); keep <- seq(floor(n * burnin_frac) + 1, n)
  d <- d[keep, , drop = FALSE]
  out <- lapply(seq_along(predictor_order), function(k) {
    pname <- predictor_order[k]
    cti   <- d[[paste0("location.coefficientsTimesIndicators", k)]]
    ind   <- d[[paste0("location.coefIndicators", k)]]
    data.frame(
      predictor = pname,
      mean_cti  = mean(cti),
      lo        = quantile(cti, 0.025),
      hi        = quantile(cti, 0.975),
      incl_prob = mean(ind > 0.5),
      row.names = NULL
    )
  })
  bind_rows(out)
}

glm_2II <- parse_glm_log(LOG2II) %>% mutate(Genotype = "DENV-2II")
glm_2V  <- parse_glm_log(LOG2V)  %>% mutate(Genotype = "DENV-2V")
glm_df  <- bind_rows(glm_2II, glm_2V) %>%
  filter(predictor %in% keep_predictors) %>%
  mutate(predictor = factor(predictor, levels = rev(plot_order)),       # rev = top-down on y
         label     = factor(display_label[as.character(predictor)],
                            levels = display_label[rev(plot_order)]),
         category  = factor(category[as.character(predictor)],
                            levels = names(cat_cols)),
         Genotype  = factor(Genotype, levels = c("DENV-2II", "DENV-2V")),
         is_strong = incl_prob >= 0.5)

# Genotype palette — two soft pastels in the same world as Figure 1's focal
# pair, but pushed further apart in hue so they are unambiguous on Panel C.
geno_pal <- c("DENV-2II" = "#B95E78",   # deeper rose / mauve
              "DENV-2V"  = "#B89BC4")   # pastel mauve / lavender

## ----- Forest plot: 2II vs 2V per predictor, grouped by category ------------
##
## Each row = one predictor; two points (2II + 2V) with 95% credible whiskers.
## Filled point  = strong support (posterior inclusion ≥ 0.5);
## hollow point  = weak/no support.  Categories are separated by a faceted
## row-strip rather than coloured backgrounds.

# Manual vertical offset per genotype so that whiskers and points always
# align exactly (avoids the discrepancy between position_dodge orientations).
geno_offset <- c("DENV-2II" = +0.18, "DENV-2V" = -0.18)
glm_df <- glm_df %>%
  mutate(y_num   = as.integer(label),
         y_pos   = y_num + geno_offset[as.character(Genotype)])

pC <- ggplot(glm_df, aes(x = mean_cti, y = y_pos,
                         colour = Genotype, group = Genotype)) +
  # Zero line — darker than gridlines, the only emphasised reference
  geom_vline(xintercept = 0, colour = "grey25", linewidth = 0.45) +
  # 95% credible intervals (perfectly aligned with the dots)
  geom_segment(aes(x = lo, xend = hi, y = y_pos, yend = y_pos,
                   alpha = is_strong),
               linewidth = 0.6, lineend = "round") +
  # Weak-support points: hollow circles
  geom_point(data = . %>% filter(!is_strong),
             shape = 21, fill = "white", size = 2.4, stroke = 0.5) +
  # Strong-support points: filled with genotype colour
  geom_point(data = . %>% filter(is_strong),
             aes(fill = Genotype),
             shape = 21, size = 3.0, stroke = 0.55, colour = "grey15") +
  scale_y_continuous(breaks = seq_along(plot_order),
                     labels = display_label[rev(plot_order)],
                     expand = expansion(add = 0.5)) +
  facet_grid(category ~ ., scales = "free_y", space = "free_y",
             switch = "y") +
  scale_colour_manual(values = geno_pal, name = NULL,
                      labels = c("DENV-2II", "DENV-2V")) +
  scale_fill_manual(values   = geno_pal, guide = "none") +
  scale_alpha_manual(values  = c(`TRUE` = 0.95, `FALSE` = 0.40),
                     guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0.08, 0.08))) +
  labs(x = "Coefficient × posterior inclusion probability",
       y = NULL,
       title = "Phylogeographic dispersal predictors",
       subtitle = "Filled = inclusion p ≥ 0.5      Hollow = inclusion p < 0.5") +
  base_theme +
  theme(# Bolder category headings on the left so the row groups read clearly
        strip.placement = "outside",
        strip.background = element_blank(),
        strip.text.y.left = element_text(angle = 0, face = "bold",
                                         size = 9, hjust = 1, vjust = 0.5,
                                         colour = "grey15",
                                         margin = margin(r = 8)),
        plot.subtitle = element_text(hjust = 0, size = 9, colour = "grey25",
                                     margin = margin(b = 2)),
        # Generous between-category spacing
        panel.spacing.y = unit(10, "pt"),
        # Predictor labels
        axis.text.y = element_text(size = 9.5, hjust = 1, colour = "grey15"),
        axis.text.x = element_text(size = 9, colour = "grey25"),
        axis.title.x = element_text(size = 9.5, margin = margin(t = 6)),
        # Minimal gridlines — only a faint vertical guide
        panel.grid.major.y = element_blank(),
        panel.grid.major.x = element_line(colour = "grey95", linewidth = 0.25),
        panel.grid.minor   = element_blank(),
        axis.ticks.y = element_blank(),
        # Genotype legend at top-right
        legend.position  = "top",
        legend.justification = "right",
        legend.direction = "horizontal",
        legend.background = element_blank(),
        legend.key = element_blank(),
        legend.text = element_text(size = 8.5, face = "bold"),
        legend.margin = margin(0, 0, -2, 0),
        plot.title = element_text(face = "bold", size = 11,
                                  margin = margin(b = 4)))

## ----- Compose --------------------------------------------------------------
## Use cowplot::plot_grid for the maps row so it can be axis-aligned with
## the forest plot below.  We align by left+right edges so the visible plot
## panels of A/B and C share the same horizontal extent.
suppressPackageStartupMessages(library(cowplot))

top <- pA + pB + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

aligned <- cowplot::align_plots(top, pC, align = "v", axis = "lr")

fig <- cowplot::plot_grid(aligned[[1]], aligned[[2]],
                          ncol = 1, rel_heights = c(1.55, 1),
                          labels = c("A", "C"),
                          label_size = 12,
                          label_fontface = "bold",
                          label_colour = "grey10")
# Add B tag manually since cowplot only labels one item per plot in plot_grid
fig <- ggdraw(fig) +
  draw_label("B", x = 0.51, y = 0.985,
             fontface = "bold", colour = "grey10", size = 12,
             hjust = 0)

ggsave("Figure2.pdf", fig, width = NC_FIG_WIDTH, height = 10.5,
       device = cairo_pdf, bg = "white")
ggsave("Figure2.png", fig, width = NC_FIG_WIDTH, height = 10.5,
       dpi = 400, bg = "white")
cat("Saved Figure2.pdf / Figure2.png\n")
