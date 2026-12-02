## Shared Nature Communications-style theme + palette for all main figures.
## Source this from each make_figureX.R.

suppressPackageStartupMessages({ library(ggplot2); library(ggpubr) })
source("house_style.R")       # theme_house(), Tsui colours, geom_col_house(), format_count(), save_fig()

NC_FONT <- "sans"          # Helvetica-equivalent on macOS; switch to "Arial"
                           # if showtext is available
## Sizes are TRUE PRINT POINTS: figures render at the final 180 mm width (see
## NC_FIG_WIDTH below), so what you see is what prints.
## Scale: tag 8 bold > axis title 7 bold > ticks / legend / strip 6 > counts 5.
## CHECK these against the current Nature Communications artwork guide before
## submission; they are the only numbers to change if the guide differs.
NC_TAG_SIZE    <- 8     # panel letters A, B, C (bold)
NC_TITLE_SIZE  <- 7
NC_AXIS_SIZE   <- 7     # axis titles (bold)
NC_TICK_SIZE   <- 6     # axis tick labels
NC_LEGEND_SIZE <- 6     # legend title + text, facet strips
NC_COUNT_SIZE  <- 5     # grey denominators / n labels (floor for any text)
NC_TAG_LEVELS  <- "A"

# Point sizes expressed in ggplot's mm units, for geom_text().
pt5 <- 5 / .pt
pt6 <- 6 / .pt
pt7 <- 7 / .pt
pt8 <- 8 / .pt

# Review round 2: shared constants and label helpers.
NC_POINT_STROKE <- 0.25                 # outline of filled markers
N_GATE          <- 10                   # years with fewer sequences are not drawn as proportions
lab_pct <- scales::label_percent(accuracy = 1, style_negative = "minus")   # true minus on axes
lab_num <- scales::label_number(style_negative = "minus")
minus   <- function(x) gsub("-", "\u2212", x, fixed = TRUE)                # true minus in text labels
COUNT_SIZE <- pt5        # overrides the report-scale value in house_style.R

# Colours come from the house style (Tsui palette, house_style.R).
tint <- function(col, w) rgb(t(col2rgb(col) * (1 - w) + 255 * w), maxColorValue = 255)   # mix with white

# DENV-2 focal pair: the invading genotype takes the highlight red, the
# incumbent the accent teal. They also differ in shape, so the distinction
# never rests on hue alone.
GENO_PAL <- c("DENV-2II" = HIGHLIGHT, "DENV-2V" = ACCENT)
GENO_SHAPE <- c("DENV-2II" = 21, "DENV-2V" = 21)          # circles throughout; colour carries genotype
GENO_GREY <- c("DENV-2II" = "#4A4A4A", "DENV-2V" = "#9A9A9A")

# Region palette, the same in every figure: north to south, dark to light.
# All three are Tsui colours and stay clear of the red / teal genotype pair
# (the earlier navy sat too close to DENV-2V teal).
REGION_PAL <- c("Northern Vietnam" = TSUI[["charcoal"]],
                "Central Vietnam"  = TSUI[["ochre"]],
                "Southern Vietnam" = TSUI[["gold"]])
region_short <- function(x) sub("[ _]Vietnam$", "", x)
REGION_PASTEL <- setNames(tint(REGION_PAL, 0.72), names(REGION_PAL))
REGION_ORDER <- names(REGION_PAL)

# Underscore-keyed lookups for files that label regions Southern_Vietnam etc.
REGION_PAL_US <- setNames(REGION_PAL, gsub(" ", "_", names(REGION_PAL)))

# Genotype palette for Figure 1B: one anchor colour per serotype; the most
# abundant genotype takes the anchor and the second a 50% tint. DENV-2 is the
# exception: 2II and 2V keep the focal GENO_PAL hues used in every figure.
GENO9_PAL <- c(
  "DENV-1: 1I"         = TSUI[["slate"]],
  "DENV-1: 1IV"        = tint(TSUI[["slate"]], 0.45),
  "DENV-1: unassigned" = "grey92",
  "DENV-2: 2II"        = unname(GENO_PAL[["DENV-2II"]]),
  "DENV-2: 2V"         = unname(GENO_PAL[["DENV-2V"]]),
  "DENV-3: 3II"        = TSUI[["plum"]],
  "DENV-3: 3I"         = tint(TSUI[["plum"]], 0.4),
  "DENV-4: 4I"         = TSUI[["orange"]],
  "DENV-4: 4II"        = tint(TSUI[["orange"]], 0.5)
)
GENO9_ORDER <- names(GENO9_PAL)                  # legend order
# Stacking order (ggplot draws the first level on top): DENV-2 sits on the
# baseline so the 2II rise reads from zero.
GENO9_STACK <- rev(c("DENV-2: 2II", "DENV-2: 2V",
                     setdiff(GENO9_ORDER, c("DENV-2: 2II", "DENV-2: 2V"))))

# Two-tone neutral for decompositions, so component colours never reuse a
# genotype or region colour.
COMPONENT_DARK  <- TSUI[["slate"]]
COMPONENT_LIGHT <- tint(TSUI[["slate"]], 0.6)

# Canonical figure width — render at the FINAL Nature Comms full width (180 mm)
# so on-screen point sizes equal printed point sizes (no journal downscale).
NC_FIG_WIDTH <- 180 / 25.4        # = 7.087 in

## House style (house_style.R): boxed panel, no gridlines, black 0.4 pt border and
## ticks, black text, bold left-aligned strips, bold legend titles, no titles
## inside graphics. Type is at print size (see the scale above) because these
## figures are drawn at the final 180 mm width; the house base of 11 pt is for
## single-panel report figures.
nc_theme <- function(base_size = NC_TICK_SIZE) {
  theme_bw(base_size = base_size, base_family = NC_FONT) + theme_house(base_size) +
    theme(
      plot.background   = element_rect(fill = "white", colour = NA),
      axis.title        = element_text(size = NC_AXIS_SIZE, face = "plain"),
      axis.text         = element_text(size = NC_TICK_SIZE),
      legend.key.size   = unit(8, "pt"),
      axis.text.x       = element_text(vjust = 0.5),
      axis.title.x      = element_text(vjust = 0),
      axis.title.y      = element_text(vjust = 1),
      legend.title      = element_text(face = "bold", size = NC_LEGEND_SIZE),
      legend.text       = element_text(size = NC_LEGEND_SIZE),
      legend.margin     = margin(0, 0, 0, 0),
      legend.box.spacing = unit(4, "pt"),
      strip.text        = element_text(face = "bold", size = NC_LEGEND_SIZE, hjust = 0),
      plot.margin       = margin(4, 6, 4, 6)
    )
}

nc_tag_theme <- function() {
  theme(plot.tag = element_text(face = "bold",
                                size  = NC_TAG_SIZE,
                                colour = "black",
                                hjust = 0))
}
