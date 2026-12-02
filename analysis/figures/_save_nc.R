## Shared output helper for the post-2026-12-02 rebuilds.
## cairo is broken in this R install (R_X11.so / libXrender missing): cairo_pdf()
## OPENS a device, writes nothing and does NOT error, and the default PNG device
## transliterates the en-dash and the true minus to ASCII. ragg and quartz both
## render correctly and need no X11. Remove this once XQuartz is reinstalled.
save_nc <- function(p, base, w, h, dpi = 400) {
  if (requireNamespace("ragg", quietly = TRUE)) {
    ragg::agg_png(paste0(base, ".png"), width = w, height = h, units = "in",
                  res = dpi, background = "white"); print(p); grDevices::dev.off()
  } else ggplot2::ggsave(paste0(base, ".png"), p, width = w, height = h, dpi = dpi, bg = "white")
  pdfp <- paste0(base, ".pdf"); if (file.exists(pdfp)) unlink(pdfp)
  wrote <- function() file.exists(pdfp) && file.size(pdfp) > 1000
  try({ grDevices::cairo_pdf(pdfp, width = w, height = h, bg = "white")
        print(p); grDevices::dev.off() }, silent = TRUE)
  if (!wrote()) {
    if (file.exists(pdfp)) unlink(pdfp)
    while (!is.null(grDevices::dev.list())) grDevices::dev.off()
    if (capabilities("aqua")) {
      grDevices::quartz(file = pdfp, type = "pdf", width = w, height = h, bg = "white")
      print(p); grDevices::dev.off()
    }
  }
  cat(sprintf("  %s -> png=%s pdf=%s\n", base, file.exists(paste0(base, ".png")), wrote()))
  invisible(wrote())
}
