## Figure 1 — Vietnam DENV paper
##  A. Stacked yearly sequence counts by region (N / C / S)
##  B. Stacked proportional yearly genotype composition
##  C. Vietnam map (regional structure + per-region n)
##  D. Regional R_env seasonal climatology (monthly mean + IQR ribbon)
##
## The chord diagram of posterior introductions lives in make_figureS_chord.R
## as a supplementary figure (2II and 2V side-by-side).

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(ggpubr)
  library(stringr); library(lubridate); library(scales); library(patchwork)
  library(jsonlite); library(RColorBrewer)
})
has_showtext <- FALSE   # showtext rescaled text differently in the PNG and PDF; use the device fonts

ROOT <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_plots"
setwd(ROOT)

## ---- Palette ----------------------------------------------------------------
## All palettes sourced from _theme_nc.R so the genotype and region colours
## are identical across Figs 1–4 and the supplementary chord.
source("_theme_nc.R")
region_cols  <- REGION_PAL
region_fill  <- REGION_PASTEL
region_order <- REGION_ORDER
geno_cols <- GENO9_PAL            # house palette, defined in _theme_nc.R
geno_order <- names(geno_cols)

region_map_lookup <- c(
  Southern_Vietnam = "Southern Vietnam",
  Central_Vietnam  = "Central Vietnam",
  Northern_Vietnam = "Northern Vietnam"
)

## ---- Sequence metadata ------------------------------------------------------
SEQ_DIR <- "/Users/rhysinward/Documents/multilayer_analysis_vietnam"
load_serotype <- function(s) {
  fp <- file.path(SEQ_DIR,
                  sprintf("Unaligned_Dengue_%d_infoTbl_with_genotype.csv", s))
  if (!file.exists(fp)) return(NULL)
  d <- read.csv(fp, stringsAsFactors = FALSE)
  d <- d %>% filter(Country == "Viet_Nam")
  if (nrow(d) == 0) return(NULL)
  d$Serotype_num <- s
  d
}
seq_df <- bind_rows(lapply(1:4, load_serotype)) %>%
  mutate(
    Date   = suppressWarnings(as.Date(Date)),
    Year   = year(Date),
    Region = region_map_lookup[State],
    Geno_label = paste0("DENV-", Serotype_num, ": ", Genotype)
  ) %>%
  filter(!is.na(Date), !is.na(Region))

year_min <- min(seq_df$Year); year_max <- max(seq_df$Year)

## ---- Common theme -----------------------------------------------------------
FONT <- if (has_showtext) "Arial" else NC_FONT
## Type is at print size, the same as every other figure (see _theme_nc.R).
AXIS_TITLE_SIZE   <- NC_AXIS_SIZE
AXIS_TEXT_SIZE    <- NC_TICK_SIZE
LEGEND_TEXT_SIZE  <- NC_LEGEND_SIZE
LEGEND_TITLE_SIZE <- NC_LEGEND_SIZE
base_theme <- nc_theme() +
  theme(axis.title   = element_text(size = AXIS_TITLE_SIZE),
        axis.text    = element_text(size = AXIS_TEXT_SIZE),
        legend.text  = element_text(size = LEGEND_TEXT_SIZE),
        legend.title = element_text(size = LEGEND_TITLE_SIZE))

## ============================================================================
## Panel A — yearly sequence counts, stacked by region
## ============================================================================
years <- year_min:year_max
cA <- seq_df %>%
  count(Year, Region) %>%
  complete(Year = years, Region = region_order, fill = list(n = 0)) %>%
  mutate(Region = factor(Region, levels = region_order))

x_breaks <- years[years %% 6 == 0]   # every 6 years — fits the larger tick text
x_lims   <- c(year_min - 0.6, year_max + 0.6)

pA <- ggplot(cA, aes(x = Year, y = n, fill = Region)) +
  geom_col_house(width = 0.85) +
  scale_x_continuous(breaks = x_breaks, limits = x_lims,
                     expand = c(0, 0)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_fill_manual(values = region_cols, name = NULL,
                    labels = function(x) sub(" Vietnam", "", x)) +
  labs(x = "Year", y = "Number of sequences", title = NULL) +
  base_theme +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5, size = AXIS_TEXT_SIZE),
        legend.position = "none",   # regions are named on the map (panel C)
        legend.title = element_blank(),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(0, 0, 0, -4))

## ============================================================================
## Panel B — yearly proportional genotype composition (single stacked bar)
##   Proportion is computed across all genotypes within a year (i.e. shows
##   serotype-wide composition over time).  Palette comes from GENO9_PAL so
##   DENV-2: 2II / 2V match the focal genotype colours used everywhere else.
## ============================================================================
cB <- seq_df %>%
  filter(Geno_label %in% geno_order) %>%
  count(Year, Geno_label, name = "count") %>%
  complete(Year = years, Geno_label = geno_order, fill = list(count = 0)) %>%
  group_by(Year) %>%
  mutate(total = sum(count),
         p = ifelse(total == 0, 0, count / total)) %>%
  ungroup() %>%
  mutate(Geno_label = factor(Geno_label, levels = GENO9_STACK))

# Yearly denominators, printed above each bar. They come from the same
# `total` column the proportions are computed from; en dash where no
# sequences exist.
nB <- cB %>% distinct(Year, total) %>% mutate(lab = format_count(total))
SPARSE_ALPHA <- 0.3      # years with fewer than N_GATE sequences
stopifnot(nrow(nB) == length(years))

pB <- ggplot(cB, aes(x = Year, y = p, fill = Geno_label)) +
  # Years with fewer than N_GATE sequences are drawn faint, so the composition
  # is visible but reads as unreliable; the grey n above each bar says why.
  geom_col_house(data = function(d) dplyr::filter(d, total >= N_GATE),
                 position = "stack", width = 0.85) +
  geom_col(data = function(d) dplyr::filter(d, total < N_GATE),
           position = "stack", width = 0.85, alpha = SPARSE_ALPHA,
           colour = BAR_OUTLINE, linewidth = 0.2) +
  geom_text(data = nB, aes(x = Year, y = 1.045, label = lab),
            inherit.aes = FALSE, size = COUNT_SIZE, colour = COUNT_COLOUR) +
  scale_x_continuous(breaks = x_breaks, limits = x_lims,
                     expand = c(0, 0)) +
  scale_y_continuous(labels = percent_format(accuracy = 1),
                     limits = c(0, 1.09), breaks = seq(0, 1, 0.25),
                     expand = c(0, 0)) +
  scale_fill_manual(values = geno_cols, breaks = GENO9_ORDER, name = "Genotype") +
  labs(x = "Year", y = "Proportion of sequences", title = NULL) +
  base_theme +
  guides(fill = guide_legend(ncol = 1, title.position = "top",
                             title.hjust = 0)) +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5, size = AXIS_TEXT_SIZE),
        legend.position = "right",
        legend.title = element_text(face = "bold", size = LEGEND_TITLE_SIZE),
        legend.text  = element_text(size = LEGEND_TEXT_SIZE),
        legend.key.size = unit(8, "pt"),
        legend.spacing.y = unit(0, "pt"))

## ============================================================================
## Panel C — Vietnam map (parsed from GeoJSON via jsonlite)
## ============================================================================
VN_ADM1_PATH <- "/tmp/vn_adm1.geojson"
if (!file.exists(VN_ADM1_PATH) || file.size(VN_ADM1_PATH) < 10000) {
  # The geoBoundaries raw GitHub URLs are LFS pointers; the API gives the
  # actual CDN download URL.
  api <- fromJSON("https://www.geoboundaries.org/api/current/gbOpen/VNM/ADM1/",
                  simplifyVector = TRUE)
  download.file(api$gjDownloadURL, VN_ADM1_PATH, quiet = TRUE,
                mode = "wb")
}
gj <- fromJSON(VN_ADM1_PATH, simplifyVector = FALSE)

feat_to_df <- function(feat, fid) {
  name <- str_trim(feat$properties$shapeName)
  geom <- feat$geometry
  type <- geom$type
  polys <- if (type == "Polygon") list(geom$coordinates) else geom$coordinates
  out <- list()
  for (pi in seq_along(polys)) {
    outer <- polys[[pi]][[1]]   # outer ring
    mat <- do.call(rbind, lapply(outer, function(pt) c(pt[[1]], pt[[2]])))
    out[[pi]] <- data.frame(
      x = mat[, 1], y = mat[, 2],
      group = paste(fid, pi, sep = "."),
      province = name,
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, out)
}
poly_df <- bind_rows(lapply(seq_along(gj$features),
                            function(i) feat_to_df(gj$features[[i]], i)))

north <- c("Hà Nội","Hải Phòng","Bắc Giang","Bắc Kạn","Bắc Ninh","Cao Bằng",
           "Điện Biên","Hà Giang","Hà Nam","Hải Dương","Hòa Bình","Hưng Yên",
           "Lai Châu","Lạng Sơn","Lào Cai","Nam Định","Ninh Bình","Phú Thọ",
           "Quảng Ninh","Sơn La","Thái Bình","Thái Nguyên","Tuyên Quang",
           "Vĩnh Phúc","Yên Bái")
central <- c("Thanh Hóa","Nghệ An","Hà Tĩnh","Quảng Bình","Quảng Trị",
             "Thừa Thiên Huế","Đà Nẵng","Quảng Nam","Quảng Ngãi","Bình Định",
             "Phú Yên","Khánh Hòa","Ninh Thuận","Bình Thuận","Kon Tum",
             "Gia Lai","Đắk Lắk","Đắk Nông","Lâm Đồng")
south <- c("Ho Chi Minh","Bà Rịa–Vũng Tàu","Bình Dương","Bình Phước","Đồng Nai",
           "Tây Ninh","An Giang","Bạc Liêu","Bến Tre","Cà Mau","Cần Thơ",
           "Đồng Tháp","Hậu Giang","Kiên Giang","Long An","Sóc Trăng",
           "Tiền Giang","Trà Vinh","Vĩnh Long")

poly_df$Region <- NA_character_
poly_df$Region[poly_df$province %in% north]   <- "Northern Vietnam"
poly_df$Region[poly_df$province %in% central] <- "Central Vietnam"
poly_df$Region[poly_df$province %in% south]   <- "Southern Vietnam"
# Drop Côn Đảo and any unmatched offshore islands for a tighter, cleaner bbox.
poly_df <- poly_df %>% filter(!is.na(Region))
poly_df$Region <- factor(poly_df$Region, levels = region_order)

counts_by_region <- seq_df %>% count(Region)
# Region centroids (mean of polygon coords per region)
region_centroids <- poly_df %>%
  group_by(Region) %>%
  summarise(cx = mean(x), cy = mean(y), .groups = "drop")

# Manual label anchors (deg lon/lat) for crisp typography on the right side
label_df <- tibble::tribble(
  ~Region,              ~lx,    ~ly,    ~ax,    ~ay,
  "Northern Vietnam",  108.6,  22.5,  104.5,  22.0,
  "Central Vietnam",   112.0,  16.0,  107.5,  16.0,
  "Southern Vietnam",  110.0,  10.0,  106.0,  10.5
) %>%
  left_join(counts_by_region, by = "Region") %>%
  mutate(lab = sprintf("%s\nn = %s", sub(" Vietnam$", "", Region),
                       formatC(n, big.mark = ",")),
         Region = factor(Region, levels = region_order))

bbox_x <- range(poly_df$x); bbox_y <- range(poly_df$y)

# In-region label positions: tight per-region centroid + manual offsets so
# the labels sit cleanly inside each Vietnam region's outline.
in_region_labels <- tibble::tibble(
  Region = factor(region_order, levels = region_order),
  cx     = c(108.4, 109.8, 107.6),      # in the sea, just east of each region
  cy     = c(21.2,  14.8,   9.4)
) %>%
  left_join(counts_by_region, by = "Region") %>%
  mutate(lab = sub(" Vietnam$", "", Region), n_lab = paste("n =", format_count(n)))

region_dark <- REGION_PAL

pC <- ggplot() +
  geom_polygon(data = poly_df,
               aes(x = x, y = y, group = group, fill = Region, colour = Region),
               linewidth = 0.1) +   # province borders merged into the region fill
  # In-region typographic labels — dark, bold, region-coded
  geom_text(data = in_region_labels,
            aes(x = cx, y = cy, label = lab),
            colour = "black", size = pt6, fontface = "bold", hjust = 0) +
  geom_text(data = in_region_labels, aes(x = cx, y = cy - 0.55, label = n_lab),
            size = COUNT_SIZE, colour = COUNT_COLOUR, hjust = 0) +
  scale_fill_manual(values = REGION_PAL, guide = "none") +
  scale_colour_manual(values = region_dark, guide = "none") +
  coord_fixed(xlim = c(bbox_x[1] - 0.1, 112.4),           # room for the labels in the sea
              ylim = c(bbox_y[1] - 0.1, bbox_y[2] + 0.1),
              expand = FALSE) +
  labs(title = NULL) +
  theme_void(base_family = "sans", base_size = AXIS_TEXT_SIZE) +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        plot.margin = margin(0, 0, 0, 0))

# Tiny scale bar (~200 km ≈ 1.8° at this latitude)
sb_km <- 200; sb_deg <- sb_km / 111
sb_x  <- 112.2 - sb_deg               # open sea at the bottom right, inside the map extent
sb_y  <- bbox_y[1] + 0.4
pC <- pC +
  annotate("segment", x = sb_x, xend = sb_x + sb_deg,
           y = sb_y, yend = sb_y, colour = "black", linewidth = 0.5) +
  annotate("text", x = sb_x + sb_deg / 2, y = sb_y + 0.55,
           label = paste0(sb_km, " km"), size = COUNT_SIZE, colour = "grey30")

## ============================================================================
## Panel D — Seasonal climatology of R_env by region
##   x = month-of-year (Jan–Dec)
##   line = mean across all years, ribbon = interannual IQR
## ============================================================================
## POPULATION-WEIGHTED R_env — the primary renewal-model input (exact province
## polygons + WorldPop weighting), so the suitability climatology shown here
## matches the R_env used by the renewal model and the other figures.
RENV_PATH <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/renv_pipeline/model_input_daily/regional_weekly_renv_population_weighted.csv"
renv <- read.csv(RENV_PATH, stringsAsFactors = FALSE) %>%
  mutate(date   = as.Date(date),
         Region = region_map_lookup[region],
         mon    = month(date)) %>%
  filter(year >= year_min, year <= year_max, !is.na(Region))

# Per-region monthly climatology across all years
renv_clim <- renv %>%
  group_by(Region, mon) %>%
  summarise(mean_r = mean(week_renv, na.rm = TRUE),
            q25    = quantile(week_renv, 0.25, na.rm = TRUE),
            q75    = quantile(week_renv, 0.75, na.rm = TRUE),
            lo     = min(week_renv, na.rm = TRUE),
            hi     = max(week_renv, na.rm = TRUE),
            .groups = "drop") %>%
  mutate(Region = factor(Region, levels = region_order))

month_abbr <- c("Jan","Feb","Mar","Apr","May","Jun",
                "Jul","Aug","Sep","Oct","Nov","Dec")

pD <- ggplot(renv_clim, aes(x = mon, colour = Region, fill = Region)) +
  # Keep only the IQR ribbon (min–max band dropped for a cleaner seasonal read).
  geom_ribbon(aes(ymin = q25, ymax = q75),
              alpha = 0.18, colour = NA) +
  geom_line(aes(y = mean_r), linewidth = 0.8) +
  scale_x_continuous(breaks = c(1, 4, 7, 10),
                     labels = month_abbr[c(1, 4, 7, 10)],
                     expand = expansion(mult = c(0.01, 0.01))) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.05))) +
  scale_colour_manual(values = region_cols, name = NULL,
                      labels = function(x) sub(" Vietnam", "", x)) +
  scale_fill_manual(values = region_cols, guide = "none") +
  labs(x = "Month",
       y = expression("Environmental suitability,"~R[env]),
       title = NULL) +
  base_theme +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5, size = AXIS_TEXT_SIZE),
        legend.position = "none",   # regions are named on the map (panel C)
        legend.title = element_blank(),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(0, 0, 0, -4))

## ---- Compose ---------------------------------------------------------------
## 2×2 layout.  Top row: counts (A) | within-serotype composition (B).
## Bottom row: enlarged map (C) | R_env (D) — map must be large enough that
## region boundaries and n labels are easy to read.
top    <- (pA | pB) + plot_layout(widths = c(1, 1.3))
bottom <- (pC | pD) + plot_layout(widths = c(1.1, 1.45))
fig    <- top / bottom +
  plot_layout(heights = c(1.0, 1.5)) +
  plot_annotation(tag_levels = NC_TAG_LEVELS) & nc_tag_theme()

ggsave("Figure1.pdf", fig, width = NC_FIG_WIDTH, height = 6.2,
       device = cairo_pdf, bg = "white")
ggsave("Figure1.png", fig, width = NC_FIG_WIDTH, height = 6.2,
       units = "in", dpi = 300, bg = "white")
cat("Saved Figure1.pdf / Figure1.png\n")

