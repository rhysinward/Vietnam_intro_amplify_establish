# House style, built on Joe Tsui's plotting code (github.com/joetsui1994/Omicron-BA.1-invasion-dynamics)
# House rules on top: no titles in graphics, grey count numerals, en-dash for absence, Other and Unknown grey

library(ggplot2)
library(lubridate)

# 1. Text ------------------------------------------------------------------

FONT         <- "sans"
COUNT_SIZE   <- 2.6
COUNT_COLOUR <- "grey45"
ABSENT       <- "–"

update_geom_defaults("text", list(family = FONT))
update_geom_defaults("label", list(family = FONT))

# 2. Tsui colours ----------------------------------------------------------

TSUI <- c(charcoal = "#484848", red = "#D43F3A", teal = "#1B7883", orange = "#E6824C", yellow = "#F8C55D",
          navy = "#0C4C5F", plum = "#6F444B", slate = "#3E4855", ochre = "#947A47", gold = "#EAB059",
          black = "#403E3E", rust = "#C26A1D", darkred = "#9E1915", grey = "#A6A6A6")

TSUI_MANY <- c("#484848", "#D43F3A", "#0C4C5F", "#E6824C", "#EAB059", "#947A47", "#893E45", "#335059",  # his 28-colour list
               "#D6854C", "#60444F", "#F1B95A", "#313030", "#B38936", "#963B40", "#CD7348", "#CFA654",
               "#1C8A99", "#6E424C", "#C29D51", "#7C4149", "#BA513F", "#384E5B", "#1B7883", "#9E8149",
               "#524551", "#B6944E", "#4B4652", "#F0B154")

RAMP_SEQUENTIAL <- c("#FFFFFF", "#BF9A4E", "#3D2D0D")  # rates on maps
RAMP_ORDERED    <- c("#0C4C5F", "#DE801B", "#FADC46")  # ordered groups and time
RAMP_DIVERGING  <- c("#E6824C", "#FFFFFF", "#1B7883")  # above and below a midpoint

ordered_colours <- function(n, ramp = RAMP_ORDERED) colorRampPalette(ramp)(n)

OTHER_COLOUR   <- TSUI[["grey"]]
UNKNOWN_COLOUR <- "gray80"

# 3. Marks -----------------------------------------------------------------

BAR_FILL     <- TSUI[["slate"]]
BAR_OUTLINE  <- TSUI[["charcoal"]]
BAR_ALPHA    <- 0.9
HIGHLIGHT    <- TSUI[["red"]]
ACCENT       <- TSUI[["teal"]]
REFERENCE    <- "#B50000"   # dashed reference lines
STRIPE_FILL  <- "gray80"
STRIPE_ALPHA <- 0.35

MAP_RAMP            <- colorRampPalette(RAMP_SEQUENTIAL)(6)[-1]
MAP_BASE            <- "#EDEDED"
MAP_BORDER          <- TSUI[["charcoal"]]
INSUFFICIENT_COLOUR <- "whitesmoke"

# 4. Group palettes --------------------------------------------------------

AGE_GROUPS  <- c("0–17", "18–44", "45–64", "65–74", "75–84", "85+")
AGE_COLOURS <- setNames(c(ordered_colours(6), UNKNOWN_COLOUR), c(AGE_GROUPS, "Unknown"))
IMD_COLOURS <- setNames(c(rev(colorRampPalette(RAMP_SEQUENTIAL)(6)[-1]), UNKNOWN_COLOUR), c(1:5, "Unknown"))
SEX_COLOURS <- c(Male = "#1B7883", Female = "#E6824C", Unknown = UNKNOWN_COLOUR)

ETHNIC_COLOURS <- c(White = "#484848", Asian = "#1B7883", Black = "#E6824C", Mixed = "#6F444B",
                    Other = OTHER_COLOUR, Unknown = UNKNOWN_COLOUR)

REGIONS <- c("North East", "North West", "Yorkshire and The Humber", "East Midlands", "West Midlands",
             "East of England", "London", "South East", "South West")
REGION_COLOURS <- setNames(c(TSUI_MANY[1:9], UNKNOWN_COLOUR), c(REGIONS, "Unknown"))

SITE_COLOURS <- c(Abdomen = "#947A47", Cardiac = "#D43F3A", CNS = "#1B7883", Musculoskeletal = "#6F444B",
                  Respiratory = "#E6824C", `Circulatory system` = "#403E3E", `Multiple sites` = "#F8C55D",
                  Unknown = UNKNOWN_COLOUR)

PERIOD_COLOURS    <- c(`Before 2020` = "#403E3E", `2020–2021` = "#E6824C", `2022–2024` = "#1B7883")
MORTALITY_COLOURS <- c(`7-day` = "#E6824C", `30-day` = "#D43F3A", `1-year` = "#403E3E")
HOTSPOT_COLOURS   <- c(`Hot spot (99%)` = "#9E1915", `Hot spot (95%)` = "#E6824C", `Not significant` = MAP_BASE,
                       `Cold spot (95%)` = "#1B7883", `Cold spot (99%)` = "#0C4C5F")

SPECIES_COLOURS <- c(`S. intermedius` = "#1B7883", `S. anginosus` = "#E6824C", `S. constellatus` = "#6F444B",
                     `Not identified to species` = OTHER_COLOUR)
IDENTIFICATION_COLOURS <- c(`S. intermedius` = "#1B7883", `S. anginosus` = "#E6824C", `S. constellatus` = "#6F444B",
                            `Milleri group, not speciated` = OTHER_COLOUR, `Group F streptococcus, not speciated` = UNKNOWN_COLOUR)
LAB_GROUPS <- c("Always identified to species", "Not identifying to species at the start", "Other laboratories")
LAB_GROUP_COLOURS     <- setNames(c("#1B7883", "#E6824C", OTHER_COLOUR), LAB_GROUPS)
ANTIMICROBIAL_COLOURS <- c(Penicillin = "#484848", Clindamycin = "#1B7883", Erythromycin = "#E6824C", Tetracycline = "#F8C55D")

# 5. Theme -----------------------------------------------------------------

theme_house <- function(base_size = 11) {
  theme(
    text              = element_text(family = FONT, colour = "black"),
    panel.background  = element_blank(),
    panel.grid        = element_blank(),
    panel.border      = element_rect(colour = "black", linewidth = 0.4, fill = NA),
    axis.ticks        = element_line(colour = "black", linewidth = 0.4),
    axis.ticks.length = unit(0.12, "cm"),
    axis.text         = element_text(size = base_size, colour = "black"),
    axis.text.x       = element_text(vjust = -0.8),
    axis.title        = element_text(size = base_size + 2),
    axis.title.x      = element_text(vjust = -1),
    axis.title.y      = element_text(vjust = 2),
    strip.background  = element_blank(),
    strip.text        = element_text(face = "bold", size = base_size, hjust = 0),
    legend.key        = element_blank(),
    legend.background = element_blank(),
    legend.title      = element_text(face = "bold", size = base_size),
    legend.text       = element_text(size = base_size - 1),
    legend.key.size   = unit(0.4, "cm"),
    plot.tag          = element_text(face = "bold", size = base_size + 3),
    plot.title        = element_blank(),
    plot.subtitle     = element_blank(),
    plot.caption      = element_blank(),
    plot.margin       = unit(c(0.5, 1, 0.3, 0.5), "cm")
  )
}

theme_map <- function(base_size = 11) {
  theme_void(base_size = base_size, base_family = FONT) +
    theme(legend.title = element_text(face = "bold", size = base_size), legend.text = element_text(size = base_size - 1),
          plot.tag = element_text(face = "bold", size = base_size + 3))
}

# 6. Helpers ---------------------------------------------------------------

geom_col_house  <- function(...) geom_col(..., alpha = BAR_ALPHA, colour = BAR_OUTLINE, linewidth = 0.2)
geom_count_text <- function(..., vjust = -0.4) geom_text(..., size = COUNT_SIZE, colour = COUNT_COLOUR, vjust = vjust)
geom_stripes    <- function(data) geom_rect(data = data, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
                                            fill = STRIPE_FILL, alpha = STRIPE_ALPHA, inherit.aes = FALSE)
geom_reference  <- function(...) geom_vline(..., colour = REFERENCE, linewidth = 0.7, linetype = "dashed")

stripes <- function(from, to, unit = "year") {
  starts <- seq(floor_date(from, unit), to, by = unit)
  data.frame(xmin = starts, xmax = starts + period(1, unit))[c(TRUE, FALSE), ]
}

format_count <- function(n) ifelse(is.na(n) | n == 0, ABSENT, format(n, big.mark = ",", trim = TRUE))

save_fig <- function(p, path, width, height) {
  ggsave(paste0(path, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(path, ".png"), p, width = width, height = height, dpi = 300)
}
