## ============================================================================
## Figure 2, Panel D (GLM predictor effects) — REBUILT from the NEW GLM-DTA runs
## ============================================================================
## Supersedes the aridity-era 18/20-predictor panel. What changed:
##   * predictor set is now 16: origin/destination pop_density and aridity were
##     dropped, origin/destination sample_size added. Slot order is read from the
##     NEW XML designMatrix, so the position-based mapping stays in lockstep.
##   * reads the three per-replicate location.glm.log files directly. There is no
##     combined log for these runs: no snakemake rule combines .location.glm.log,
##     and the combine rules that do exist rewrite their multi-GB inputs in place
##     and target the wrong (original-prior) run set, so they were not run.
##   * burn-in is applied here, by STATE (> 1e6 of 1e7), not as a fraction. That
##     is the same cut as the audited predictor report, so the two agree by
##     construction rather than by coincidence.
##   * run set = beast_priorfix, i.e. usesPriorOnSum="false" (the main analysis).
## No title/subtitle/caption anywhere: house style keeps prose in the caption file.
## ============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(ggpubr)
  library(patchwork); library(scales)
})

ROOT   <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_plots"
NEWDIR <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_glm_logs_newbeast_2026-12-02"
setwd(ROOT)
source("_theme_nc.R")
base_theme <- nc_theme()

BURNIN_STATE <- 1e6          # of chainLength 1e7  == the 10% the report uses
REPS         <- 1:3

## ---- predictor order: read from the NEW XML designMatrix, not hard-coded ----
read_design_order <- function(xml) {
  ln  <- readLines(xml, warn = FALSE)
  i0  <- grep("<designMatrix", ln)[1]
  i1  <- grep("</designMatrix>", ln)[1]
  ids <- regmatches(ln[i0:i1], gregexpr('id="location\\.[^"]*_matrix"', ln[i0:i1]))
  ids <- sub('^id="location\\.', "", sub('_matrix"$', "", unlist(ids)))
  ids
}
order_2II <- read_design_order(file.path(NEWDIR, "lineage_2II_glm_dta_rep1.xml"))
order_2V  <- read_design_order(file.path(NEWDIR, "lineage_2V_glm_dta_rep1.xml"))
stopifnot(identical(order_2II, order_2V), length(order_2II) == 16L)
predictor_order <- order_2II
cat("Predictor order from XML (", length(predictor_order), "):\n", sep = "")
print(data.frame(slot = seq_along(predictor_order), predictor = predictor_order))

display_label <- c(
  origin_min_temp = "Origin Min Temp",            destination_min_temp = "Dest Min Temp",
  origin_max_precip = "Origin Max Precip",        destination_max_precip = "Dest Max Precip",
  origin_min_precip = "Origin Min Precip",        destination_min_precip = "Dest Min Precip",
  origin_population = "Origin Population",        destination_population = "Dest Population",
  origin_sample_size = "Origin Sample Size",      destination_sample_size = "Dest Sample Size",
  origin_evi = "Origin EVI",                      destination_evi = "Dest EVI",
  origin_proportion_below_1700 = "Origin Elev <1700",
  destination_proportion_below_1700 = "Dest Elev <1700",
  log_distance = "Log Distance",                  border_adjacency = "Border Adjacency")

category <- c(
  origin_min_temp = "Temperature", destination_min_temp = "Temperature",
  origin_max_precip = "Precipitation", destination_max_precip = "Precipitation",
  origin_min_precip = "Precipitation", destination_min_precip = "Precipitation",
  origin_population = "Demographic", destination_population = "Demographic",
  origin_sample_size = "Sampling", destination_sample_size = "Sampling",
  origin_evi = "Geography", destination_evi = "Geography",
  origin_proportion_below_1700 = "Geography", destination_proportion_below_1700 = "Geography",
  log_distance = "Connectivity", border_adjacency = "Connectivity")

## Climate (aridity) is gone from this model, so its strip is dropped rather than
## left empty - an empty facet would imply a predictor that was never offered.
cat_cols <- c("Connectivity" = "#2A8C7C", "Demographic" = "#7B4F8B",
              "Sampling" = "#8C8C8C", "Temperature" = "#B23A48",
              "Precipitation" = "#E8A04B", "Geography" = "#79CDB6")

plot_order <- c(
  "border_adjacency","log_distance",
  "origin_population","destination_population",
  "origin_sample_size","destination_sample_size",
  "origin_min_temp","destination_min_temp",
  "origin_min_precip","destination_min_precip",
  "origin_max_precip","destination_max_precip",
  "origin_evi","destination_evi",
  "origin_proportion_below_1700","destination_proportion_below_1700")
stopifnot(setequal(plot_order, predictor_order))
stopifnot(identical(sort(unique(category[plot_order])), sort(names(cat_cols))))

## ---- parse: three replicates, burn-in by state, then pooled ----------------
parse_rep <- function(path) {
  d <- read.delim(path, comment.char = "#", check.names = FALSE)
  stopifnot("state" %in% names(d))
  n0 <- nrow(d)
  d  <- d[d$state > BURNIN_STATE, , drop = FALSE]
  attr(d, "kept") <- c(n0, nrow(d))
  d
}
collect_genotype <- function(geno) {
  files <- file.path(NEWDIR, sprintf("lineage_%s_glm_dta_rep%d.location.glm.log", geno, REPS))
  stopifnot(all(file.exists(files)))
  per <- lapply(files, parse_rep)
  for (i in seq_along(per))
    cat(sprintf("  %s rep%d: %d samples -> %d after burn-in (state > %.0e)\n",
                geno, REPS[i], attr(per[[i]], "kept")[1], attr(per[[i]], "kept")[2], BURNIN_STATE))
  summ <- list(); draw <- list()
  for (k in seq_along(predictor_order)) {
    pname <- predictor_order[k]
    coef <- unlist(lapply(per, function(d) d[[paste0("location.coefficients",   k)]]), use.names = FALSE)
    ind  <- unlist(lapply(per, function(d) d[[paste0("location.coefIndicators", k)]]), use.names = FALSE) == 1
    # per-replicate PP as well, so a replicate that dissents cannot hide in the pool
    pp_rep <- vapply(per, function(d) mean(d[[paste0("location.coefIndicators", k)]] == 1), numeric(1))
    summ[[k]] <- data.frame(predictor = pname, incl_prob = mean(ind),
                            pp_rep1 = pp_rep[1], pp_rep2 = pp_rep[2], pp_rep3 = pp_rep[3],
                            n_draws = sum(ind),
                            cond_coef = if (any(ind)) mean(coef[ind]) else NA_real_,
                            cond_med  = if (any(ind)) median(coef[ind]) else NA_real_)
    draw[[k]] <- data.frame(predictor = pname, coef = coef[ind])
  }
  list(summary = transform(bind_rows(summ), Genotype = geno),
       draws   = transform(bind_rows(draw), Genotype = geno),
       n_pooled = sum(vapply(per, nrow, integer(1))))
}
cat("\nParsing replicates:\n")
g2II <- collect_genotype("2II"); g2V <- collect_genotype("2V")
cat(sprintf("Pooled draws: 2II %d, 2V %d\n", g2II$n_pooled, g2V$n_pooled))

geno_pal <- GENO_PAL
relabel  <- function(g) factor(ifelse(g == "2II", "DENV-2II", "DENV-2V"),
                               levels = c("DENV-2II", "DENV-2V"))
add_glm_factors <- function(df) df %>%
  mutate(label    = factor(display_label[as.character(predictor)],
                           levels = display_label[rev(plot_order)]),
         category = factor(category[as.character(predictor)], levels = names(cat_cols)),
         Genotype = relabel(Genotype))

glm_summary <- add_glm_factors(bind_rows(g2II$summary, g2V$summary)) %>%
  mutate(is_strong = incl_prob >= 0.5)
glm_draws <- add_glm_factors(bind_rows(g2II$draws, g2V$draws)) %>%
  left_join(glm_summary %>% select(predictor, Genotype, is_strong),
            by = c("predictor", "Genotype"))

## A violin drawn from a handful of draws is a picture of noise, so excluded
## predictors get their points only. 20 is the same floor the report used.
MIN_VIOLIN <- 20L
draw_counts <- glm_draws %>% count(predictor, Genotype, name = "nd")
glm_draws   <- glm_draws %>% left_join(draw_counts, by = c("predictor", "Genotype"))
glm_violin  <- glm_draws %>% filter(nd >= MIN_VIOLIN)

glm_rows <- glm_summary %>% distinct(category, label) %>%
  group_by(category) %>% mutate(idx = rank(as.integer(label))) %>% ungroup() %>%
  filter(idx %% 2 == 1)
glm_bands <- geom_rect(data = glm_rows,
                       aes(xmin = -Inf, xmax = Inf, ymin = idx - 0.5, ymax = idx + 0.5),
                       inherit.aes = FALSE, fill = "grey95", colour = NA)
glm_median <- glm_violin %>% group_by(category, label, Genotype, is_strong) %>%
  summarise(med = median(coef), .groups = "drop")

glm_common <- list(
  facet_grid(category ~ ., scales = "free_y", space = "free_y", switch = "y"),
  scale_colour_manual(values = geno_pal, guide = "none"),
  scale_fill_manual(values = geno_pal, guide = "none"),
  scale_y_discrete(), base_theme,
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
        legend.margin = margin(0, 0, -2, 0)))
dodge <- position_dodge(width = 0.7)

pGLM_incl <- ggplot(glm_summary, aes(incl_prob, label, colour = Genotype)) +
  glm_bands +
  geom_vline(xintercept = 0.5, linetype = 3, colour = "grey60") +
  geom_point(aes(fill = Genotype, alpha = is_strong, group = Genotype), shape = 21,
             size = 2.4, stroke = NC_POINT_STROKE, colour = "grey15", position = dodge) +
  scale_alpha_manual(values = c("TRUE" = 1, "FALSE" = 0.35), breaks = c("TRUE", "FALSE"),
                     labels = c("inclusion probability ≥ 0.5", "< 0.5"), name = NULL,
                     guide = guide_legend(override.aes = list(fill = "grey30"))) +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1),
                     expand = expansion(mult = c(0.03, 0.05))) +
  labs(x = "Posterior inclusion probability", y = NULL) +
  glm_common +
  theme(strip.text.y.left = element_text(angle = 0, face = "bold", size = NC_LEGEND_SIZE,
                                         hjust = 1, colour = "black", margin = margin(r = 6)),
        axis.text.y = element_text(size = NC_TICK_SIZE, hjust = 1, colour = "black"))

pGLM_coef <- ggplot(glm_violin, aes(coef, label, fill = Genotype, colour = Genotype)) +
  glm_bands +
  geom_vline(xintercept = 0, colour = "grey25", linewidth = 0.45) +
  geom_violin(aes(alpha = is_strong, group = interaction(label, Genotype)),
              orientation = "y", scale = "width", width = 0.9,
              linewidth = 0.25, position = dodge) +
  geom_point(data = glm_median, aes(med, label, alpha = is_strong, group = Genotype),
             position = dodge, shape = 21, size = 1.3, stroke = NC_POINT_STROKE,
             colour = "grey15", show.legend = FALSE) +
  scale_alpha_manual(values = c("TRUE" = 0.6, "FALSE" = 0.15), guide = "none") +
  scale_x_continuous(labels = lab_num, expand = expansion(mult = c(0.06, 0.06))) +
  labs(x = "Conditional coefficient (if included)", y = NULL) +
  glm_common +
  theme(strip.text.y.left = element_blank(), axis.text.y = element_blank())

pGLM <- pGLM_incl + pGLM_coef +
  patchwork::plot_layout(widths = c(1, 1.05), guides = "collect") &
  theme(legend.position = "top", legend.justification = "left",
        legend.margin = margin(0, 0, -2, 0))

## house style: assert no prose reached a graphic
for (nm in c("pGLM_incl", "pGLM_coef")) {
  p <- get(nm)
  if (!is.null(p$labels$title) || !is.null(p$labels$subtitle) || !is.null(p$labels$caption))
    stop("House style violation - prose inside graphic: ", nm)
}

saveRDS(pGLM, "fig2_panelD_glm_newbeast.rds")
write.csv(glm_summary %>% select(-label) %>% arrange(Genotype, desc(incl_prob)),
          "Figure2_panelD_glm_newbeast_sourcedata.csv", row.names = FALSE)

## cairo is broken in this R install (R_X11.so / libXrender missing), so
## ggsave(device = cairo_pdf) writes NOTHING and the default PNG device
## transliterates the true minus and >= to ASCII. ragg and quartz both render
## the unicode correctly and need no X11, so use those and say which was used.
save_panel <- function(p, base, w, h, dpi = 400) {
  if (requireNamespace("ragg", quietly = TRUE)) {
    ragg::agg_png(paste0(base, ".png"), width = w, height = h, units = "in",
                  res = dpi, background = "white")
    print(p); grDevices::dev.off(); cat("PNG via ragg::agg_png\n")
  } else {
    ggsave(paste0(base, ".png"), p, width = w, height = h, dpi = dpi, bg = "white")
    cat("PNG via default device (unicode may be transliterated)\n")
  }
  ## cairo_pdf() OPENS without error here and then writes nothing, so trusting
  ## the absence of an error is not enough - check the file actually appeared.
  pdf_path <- paste0(base, ".pdf")
  if (file.exists(pdf_path)) unlink(pdf_path)
  wrote <- function() file.exists(pdf_path) && file.size(pdf_path) > 1000
  try({ grDevices::cairo_pdf(pdf_path, width = w, height = h, bg = "white")
        print(p); grDevices::dev.off() }, silent = TRUE)
  if (wrote()) { cat("PDF via cairo_pdf\n") } else {
    if (file.exists(pdf_path)) unlink(pdf_path)
    while (!is.null(grDevices::dev.list())) grDevices::dev.off()
    if (capabilities("aqua")) {
      grDevices::quartz(file = pdf_path, type = "pdf", width = w, height = h, bg = "white")
      print(p); grDevices::dev.off()
    }
    if (wrote()) cat("PDF via quartz (cairo unavailable)\n")
  }
  ok <- wrote()
  if (!ok) warning("no vector device available: ", pdf_path, " not written")
  invisible(ok)
}
save_panel(pGLM, "fig2_panelD_glm_newbeast", w = 4.3, h = 3.3)

cat("\n================ VERIFICATION against the audited report ================\n")
chk <- glm_summary %>%
  filter(predictor %in% c("log_distance", "border_adjacency")) %>%
  select(Genotype, predictor, incl_prob, pp_rep1, pp_rep2, pp_rep3, n_draws, cond_coef, cond_med) %>%
  arrange(Genotype, predictor)
print(as.data.frame(chk), row.names = FALSE, digits = 4)
cat("\nExpected from corrected_FINAL.txt:\n")
cat("  2II log_distance     PP 1.0000 x3, pooled cond_beta -0.69\n")
cat("  2II border_adjacency PP 0.0122 / 0.0211 / 0.0156, pooled 0.0163\n")
cat("  2V  border_adjacency PP 1.0000 x3, pooled cond_beta +2.50\n")
cat("  2V  log_distance     PP 0.0100 / 0.0056 / 0.0067, pooled 0.0074\n")
cat("\nSaved: fig2_panelD_glm_newbeast.{png,pdf,rds} + sourcedata CSV\n")
