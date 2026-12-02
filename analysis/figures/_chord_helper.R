## Chord-diagram helper for DENV posterior introductions.
## Sourced from make_figure1.R and make_figure2.R.
##
## render_chord_png(intro_df, out_png, title = NULL)
##   intro_df : data frame from posterior_introductions_*.tsv
##              (cols: source, target_location, posterior_sample, tmrca, ...).
##              Multiple genotypes may be combined.
##   out_png  : where to write the chord image
##   title    : optional title drawn above the chord
## Returns the (absolute) path to the rendered PNG.

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(circlize); library(RColorBrewer)
  library(grid); library(png)
})

# Pretty names for the Vietnam regions (chord sectors)
.vn_pretty <- c(Northern_Vietnam = "N. Vietnam",
                Central_Vietnam  = "C. Vietnam",
                Southern_Vietnam = "S. Vietnam")

# Region colours match Figure 1's region palette
# Region colours from the house palette (_theme_nc.R), same as the main figures.
.vn_cols <- c("N. Vietnam" = unname(REGION_PAL[["Northern Vietnam"]]),
              "C. Vietnam" = unname(REGION_PAL[["Central Vietnam"]]),
              "S. Vietnam" = unname(REGION_PAL[["Southern Vietnam"]]))

# Build the flow table: mean introductions per posterior tree, source → target.
#   external_only = TRUE drops within-Vietnam region-to-region flows, so the
#   chord shows only international introductions into Vietnam.
build_flow_table <- function(intro_df, min_flow = 0.05,
                             external_only = TRUE) {
  d <- intro_df %>%
    dplyr::filter(!is.na(source), source != "NA (at-root)",
                  source != target_location,
                  !is.na(tmrca), tmrca > 1900)
  if (external_only) {
    d <- dplyr::filter(d, !(source %in% names(.vn_pretty)))
  }
  n_post <- length(unique(d$posterior_sample))
  if (n_post == 0) return(NULL)
  d %>%
    dplyr::group_by(source, target_location) %>%
    dplyr::summarise(n = dplyr::n() / n_post, .groups = "drop") %>%
    dplyr::filter(n >= min_flow) %>%
    dplyr::mutate(target = .vn_pretty[target_location]) %>%
    dplyr::filter(!is.na(target)) %>%
    dplyr::transmute(from = source, to = target, value = n)
}

# Render one chord to PNG and return its path.
render_chord_png <- function(intro_df,
                             out_png,
                             title    = NULL,
                             subtitle = NULL,
                             width_px  = 1800,
                             height_px = 1800,
                             res       = 240,
                             min_flow  = 0.05,
                             canvas_lim = 1.50,
                             external_only = TRUE,
                             top_n_sources = 8) {
  flow <- build_flow_table(intro_df, min_flow = min_flow,
                           external_only = external_only)
  if (is.null(flow) || nrow(flow) == 0) {
    warning("No flows after filtering; skipping chord render.")
    return(NULL)
  }

  # Sources sorted by total outflow (descending) → readable arc order.  Beyond
  # the top-N, sources are folded into a single "Other sources" sector so the
  # rim isn't crowded with overlapping micro-labels.
  src_totals <- flow %>%
    dplyr::group_by(from) %>%
    dplyr::summarise(tot = sum(value), .groups = "drop") %>%
    dplyr::arrange(dplyr::desc(tot))
  keep_src <- head(src_totals$from, top_n_sources)
  flow_lab <- flow %>%
    dplyr::mutate(from = ifelse(from %in% keep_src, from, "Other sources"))
  flow <- flow_lab %>%
    dplyr::group_by(from, to) %>%
    dplyr::summarise(value = sum(value), .groups = "drop")
  src_order <- c(keep_src,
                 if ("Other sources" %in% flow$from) "Other sources" else character())

  # Targets always: North, Central, South (top → bottom of right arc).
  tgt_order <- c("N. Vietnam", "C. Vietnam", "S. Vietnam")
  tgt_order <- tgt_order[tgt_order %in% unique(flow$to)]

  # Place VN regions on the RIGHT half, sources on the LEFT half.
  sector_order <- c(tgt_order, src_order)

  # Colours
  n_src <- length(src_order)
  src_pal <- if (n_src <= 12) {
    RColorBrewer::brewer.pal(max(3, min(12, n_src)), "Set3")[seq_len(n_src)]
  } else {
    grDevices::colorRampPalette(
      RColorBrewer::brewer.pal(12, "Set3"))(n_src)
  }
  names(src_pal) <- src_order
  if ("Other sources" %in% names(src_pal)) src_pal[["Other sources"]] <- OTHER_COLOUR
  grid_col <- c(.vn_cols[tgt_order], src_pal)
  link_col <- src_pal[as.character(flow$from)]

  grDevices::png(out_png, width = width_px, height = height_px, res = res,
                 bg = "white")
  on.exit(grDevices::dev.off(), add = TRUE)

  top_margin <- if (is.null(title)) 0.2 else if (is.null(subtitle)) 2.0 else 3.2
  par(mar = c(0.2, 0.2, top_margin, 0.2), family = "sans")
  circos.clear()
  circos.par(gap.after    = c(rep(2.5, length(tgt_order) - 1), 22,
                              rep(2.5, length(src_order) - 1), 22),
             track.margin = c(0.02, 0),
             start.degree = 90,
             canvas.xlim  = c(-canvas_lim, canvas_lim),
             canvas.ylim  = c(-canvas_lim, canvas_lim))

  chordDiagram(
    flow,
    order             = sector_order,
    grid.col          = grid_col,
    col               = link_col,
    transparency      = 0.40,
    directional       = 1,
    direction.type    = c("arrows", "diffHeight"),
    link.arr.type     = "big.arrow",
    link.arr.length   = 0.09,
    link.sort         = TRUE,
    link.decreasing   = TRUE,
    annotationTrack   = "grid",
    # Vietnam region sectors get a thicker rim so they read as dominant.
    annotationTrackHeight = c(0.045, 0.04),
    preAllocateTracks = list(track.height = mm_h(7))
  )

  circos.trackPlotRegion(
    track.index = 1,
    panel.fun = function(x, y) {
      sect <- CELL_META$sector.index
      is_vn <- sect %in% tgt_order
      circos.text(
        CELL_META$xcenter,
        CELL_META$ylim[2] + mm_h(2.4),
        labels     = sect,
        facing     = "clockwise",
        niceFacing = TRUE,
        adj        = c(0, 0.5),
        cex        = if (is_vn) 1.10 else 0.78,
        font       = if (is_vn) 2 else 1,
        col        = if (is_vn) "grey5" else "grey25"
      )
    },
    bg.border = NA
  )
  circos.clear()

  if (!is.null(title)) {
    title(main = title, line = if (is.null(subtitle)) 0.4 else 1.2,
          cex.main = 1.25, col.main = "grey10",
          font.main = 2, family = "sans")
    if (!is.null(subtitle)) {
      mtext(subtitle, side = 3, line = 0.1, cex = 0.78, col = "grey30",
            family = "sans")
    }
  }

  invisible(normalizePath(out_png, mustWork = FALSE))
}

# Wrap a rendered PNG into a patchwork-compatible panel.
chord_panel <- function(png_path) {
  if (is.null(png_path) || !file.exists(png_path)) {
    return(patchwork::plot_spacer())
  }
  img <- png::readPNG(png_path)
  patchwork::wrap_elements(full = grid::rasterGrob(img, interpolate = TRUE))
}
