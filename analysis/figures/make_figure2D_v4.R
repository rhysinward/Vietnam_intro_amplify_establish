#!/usr/bin/env Rscript
# ==============================================================================
# DENV-2 Vietnam — v4 GLM (phylogeographic DTA) reconciliation + Figure 2D
# (audit Task 7).  USER DECISION: 20-predictor model (sample_size retained).
#
# Source of truth for predictor NAMES + ORDER: the GLM XML design matrix
# (<parameter id="location.<name>_matrix"> entries, in order).  The predictor
# vector is parsed from the XML, NOT hard-coded.  The only 20-predictor XML on
# disk is 2V rep3; there is no 20-predictor 2II XML, so 2II inherits the (shared)
# predictor order from that XML — flagged in the manifest and verified against
# the 20-column 2II log.
#
# Per genotype: recombine the per-replicate .location.glm.log chains with a
# per-chain burn-in, compute convergence diagnostics (ESS, per-chain means,
# Gelman-Rubin, final states) for every coefficient / indicator / CTI and for
# likelihood / clock.rate / number-of-included-predictors, then draw Figure 2D
# showing POSTERIOR INCLUSION PROBABILITY and CONDITIONAL COEFFICIENT SEPARATELY.
#
# Outputs (to figure_2_data_v4/):
#   glm_predictor_manifest_{2II,2V}.csv
#   glm_convergence_{2II,2V}.csv
#   glm_combined_final_{2II,2V}.log
#   Figure2D_final.pdf
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(ggplot2)
  library(patchwork); library(coda)
})

GLMDIR <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_glm_logs"
XML_2V <- file.path(GLMDIR, "lineage_2V_glm_dta_rep3.xml")   # only 20-pred XML
OUT    <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/figure_2_data_v4"
dir.create(OUT, showWarnings = FALSE)
BURNIN <- 0.10   # per-chain burn-in fraction

## replicate chains available on disk (2II lacks rep2)
CHAINS <- list(
  `2II` = file.path(GLMDIR, c("lineage_2II_glm_dta_rep1.location.glm.log",
                              "lineage_2II_glm_dta_rep3.location.glm.log")),
  `2V`  = file.path(GLMDIR, c("lineage_2V_glm_dta_rep1.location.glm.log",
                              "lineage_2V_glm_dta_rep2.location.glm.log",
                              "lineage_2V_glm_dta_rep3.location.glm.log")))
MAIN <- list(  # combined main logs (likelihood/prior/clock.rate)
  `2II` = "/Users/rhysinward/Documents/Chapter_1_Vietnam/lineage_2II_glm_dta_combined.log",
  `2V`  = "/Users/rhysinward/Documents/Chapter_1_Vietnam/lineage_2V_glm_dta_combined.log")

## ---- parse predictor names + order from the XML design matrix ----------------
parse_predictors <- function(xml_path) {
  x <- readLines(xml_path, warn = FALSE)
  i0 <- grep('<designMatrix id="location.designMatrix">', x)
  i1 <- grep('</designMatrix>', x)
  blk <- x[i0[1]:i1[1]]
  ids <- regmatches(blk, regexpr('id="location\\.[^"]+_matrix"', blk))
  nm  <- sub('_matrix"$', '', sub('^id="location\\.', '', ids))
  nm
}
predictors <- parse_predictors(XML_2V)
stopifnot(length(predictors) == 20)
cat("Parsed", length(predictors), "predictors from XML:\n"); print(predictors)

category_of <- function(base) dplyr::case_when(
  base %in% c("min_temp","max_precip","min_precip") ~ "Climate",
  base %in% c("aridity","evi","proportion_below_1700") ~ "Environment",
  base %in% c("population","pop_density") ~ "Demography",
  base == "sample_size" ~ "Sampling",
  base %in% c("log_distance","border_adjacency") ~ "Geography",
  TRUE ~ "Other")
predictor_tbl <- tibble(idx = seq_along(predictors), predictor = predictors) %>%
  mutate(origin_dest = case_when(grepl("^origin_", predictor) ~ "origin",
                                 grepl("^destination_", predictor) ~ "destination",
                                 TRUE ~ "pairwise"),
         base = sub("^origin_|^destination_", "", predictor),
         category = category_of(base))

## ---- read one chain (post per-chain burn-in) --------------------------------
read_chain <- function(path, burnin = BURNIN) {
  d <- read.delim(path, comment.char = "#", check.names = FALSE)
  n <- nrow(d); d[seq(floor(n * burnin) + 1, n), , drop = FALSE]
}

## ---- per-genotype pipeline ---------------------------------------------------
process_geno <- function(g) {
  chains <- lapply(CHAINS[[g]], read_chain)
  names(chains) <- paste0("chain", seq_along(chains))
  ci <- function(d, k) d[[paste0("location.coefIndicators", k)]]
  co <- function(d, k) d[[paste0("location.coefficients", k)]]
  ct <- function(d, k) d[[paste0("location.coefficientsTimesIndicators", k)]]
  nincl <- function(d) rowSums(sapply(1:20, function(k) ci(d, k)))

  ## recombined post-burnin log -> write glm_combined_final
  combined <- bind_rows(lapply(seq_along(chains), function(j)
    cbind(chain = j, chains[[j]])))
  write.table(combined, file.path(OUT, sprintf("glm_combined_final_%s.log", g)),
              sep = "\t", quote = FALSE, row.names = FALSE)

  ## convergence per quantity
  gr <- function(mats) tryCatch({
    if (length(mats) < 2) return(NA_real_)
    L <- min(vapply(mats, length, integer(1)))       # equal-length chains for G-R
    mats <- lapply(mats, function(m) m[seq_len(L)])
    if (any(vapply(mats, function(m) sd(m) == 0, logical(1)))) return(NA_real_)
    gelman.diag(as.mcmc.list(lapply(mats, mcmc)), autoburnin = FALSE,
                multivariate = FALSE)$psrf[1]
  }, error = function(e) NA_real_)
  per_quantity <- function(getter, label) {
    vecs <- lapply(chains, getter)
    combv <- unlist(vecs)
    tibble(quantity = label,
           n_chains = length(vecs),
           mean_combined = mean(combv),
           ess_combined = if (sd(combv) == 0) NA_real_ else as.numeric(effectiveSize(mcmc(combv))),
           rhat = gr(vecs),
           chain_means = paste(sprintf("%.4g", vapply(vecs, mean, numeric(1))), collapse = ";"),
           chain_final_state = paste(vapply(chains, function(d) max(d$state), numeric(1)),
                                     collapse = ";"))
  }
  conv <- bind_rows(
    bind_rows(lapply(1:20, function(k) per_quantity(function(d) co(d, k),
              paste0("coef__", predictors[k])))),
    bind_rows(lapply(1:20, function(k) per_quantity(function(d) ci(d, k),
              paste0("indicator__", predictors[k])))),
    bind_rows(lapply(1:20, function(k) per_quantity(function(d) ct(d, k),
              paste0("CTI__", predictors[k])))),
    per_quantity(function(d) nincl(d), "n_included_predictors"))

  ## likelihood / prior / clock.rate from the combined main log (ESS + mean)
  main <- tryCatch(read.delim(MAIN[[g]], comment.char = "#", check.names = FALSE),
                   error = function(e) NULL)
  if (!is.null(main)) {
    nb <- floor(nrow(main) * BURNIN)
    main <- main[seq(nb + 1, nrow(main)), , drop = FALSE]
    for (col in c("likelihood", "prior", "location.clock.rate")) {
      if (col %in% names(main))
        conv <- bind_rows(conv, tibble(quantity = paste0("main__", col),
          n_chains = 1L, mean_combined = mean(main[[col]]),
          ess_combined = as.numeric(effectiveSize(mcmc(main[[col]]))),
          rhat = NA_real_, chain_means = sprintf("%.4g", mean(main[[col]])),
          chain_final_state = as.character(max(main[[col]]))))
    }
  }
  conv <- conv %>% mutate(genotype = g, .before = 1)
  write_csv(conv, file.path(OUT, sprintf("glm_convergence_%s.csv", g)))

  ## Figure-2D quantities: inclusion prob + conditional coefficient (SEPARATE)
  fig <- bind_rows(lapply(1:20, function(k) {
    co_k <- unlist(lapply(chains, function(d) co(d, k)))
    ci_k <- unlist(lapply(chains, function(d) ci(d, k)))
    ct_k <- unlist(lapply(chains, function(d) ct(d, k)))
    incl <- ci_k == 1
    tibble(predictor = predictors[k],
           incl_prob = mean(incl),
           cond_coef = if (any(incl)) mean(co_k[incl]) else NA_real_,
           cond_coef_lo = if (any(incl)) quantile(co_k[incl], 0.025) else NA_real_,
           cond_coef_hi = if (any(incl)) quantile(co_k[incl], 0.975) else NA_real_,
           cti_mean = mean(ct_k))   # secondary summary
  })) %>% left_join(predictor_tbl, by = "predictor") %>% mutate(genotype = g)

  ## predictor manifest
  man <- predictor_tbl %>%
    mutate(genotype = g,
           source_xml = ifelse(g == "2V", basename(XML_2V),
                               paste0(basename(XML_2V), " (inherited; no 20-pred 2II XML on disk)")),
           n_chains = length(chains),
           log_files = paste(basename(CHAINS[[g]]), collapse = ";"))
  write_csv(man, file.path(OUT, sprintf("glm_predictor_manifest_%s.csv", g)))

  list(conv = conv, fig = fig, n_chains = length(chains),
       max_rhat = if (all(is.na(conv$rhat))) NA_real_ else max(conv$rhat, na.rm = TRUE),
       min_ess = if (all(is.na(conv$ess_combined))) NA_real_ else min(conv$ess_combined, na.rm = TRUE),
       median_ess = median(conv$ess_combined, na.rm = TRUE))
}

res <- lapply(c("2II", "2V"), process_geno); names(res) <- c("2II", "2V")
for (g in c("2II","2V"))
  cat(sprintf("%s: %d chains | max Rhat=%.3f | min ESS=%.0f | median ESS=%.0f\n",
              g, res[[g]]$n_chains, res[[g]]$max_rhat, res[[g]]$min_ess, res[[g]]$median_ess))

## ---- Figure 2D: inclusion probability + conditional coefficient -------------
figdf <- bind_rows(res$`2II`$fig, res$`2V`$fig) %>%
  mutate(geno = recode(genotype, `2II` = "DENV-2II", `2V` = "DENV-2V"),
         predictor = factor(predictor, levels = rev(predictors)))
cat_order <- c("Climate","Environment","Demography","Sampling","Geography")
figdf <- figdf %>% mutate(category = factor(category, levels = cat_order))

pA <- ggplot(figdf, aes(incl_prob, predictor, colour = geno)) +
  geom_vline(xintercept = 0.5, linetype = 3, colour = "grey60") +
  geom_point(size = 2, position = position_dodge(width = 0.5)) +
  facet_grid(category ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_x_continuous(limits = c(0, 1)) +
  scale_colour_manual(values = c("DENV-2II" = "#377eb8", "DENV-2V" = "#e41a1c")) +
  labs(x = "Posterior inclusion probability", y = NULL, colour = NULL,
       title = "a  Support") +
  theme_minimal(base_size = 10) +
  theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0),
        legend.position = "top", panel.grid.minor = element_blank())

pB <- ggplot(figdf, aes(cond_coef, predictor, colour = geno)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
  geom_errorbarh(aes(xmin = cond_coef_lo, xmax = cond_coef_hi),
                 height = 0, position = position_dodge(width = 0.5)) +
  geom_point(size = 2, position = position_dodge(width = 0.5)) +
  facet_grid(category ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_colour_manual(values = c("DENV-2II" = "#377eb8", "DENV-2V" = "#e41a1c")) +
  labs(x = "Conditional coefficient (given inclusion)", y = NULL, colour = NULL,
       title = "b  Effect size | included") +
  theme_minimal(base_size = 10) +
  theme(strip.placement = "outside", strip.text.y.left = element_blank(),
        axis.text.y = element_blank(), legend.position = "top",
        panel.grid.minor = element_blank())

ggsave(file.path(OUT, "Figure2D_final.pdf"), pA | pB, width = 11, height = 7)
cat("\nDONE GLM/Figure 2D. Outputs in", OUT, "\n")
