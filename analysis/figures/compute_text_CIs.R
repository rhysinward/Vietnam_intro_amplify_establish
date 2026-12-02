## Credible intervals for the two results paragraphs.
##  (1) Figure 2A,B source proportions  -> per-tree proportion across 1000 trees
##  (2) Figure 3B establishment-vs-null -> reproduce make_figure3.R Panel D
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(stringr)
})
F2DIR <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/figure_2_data"

fmtpct <- function(x) sprintf("%.0f%%", 100 * x)
ci_line <- function(lab, point, med, lo, hi, ntree, ntot) {
  cat(sprintf("  %-46s point %s | per-tree median %s  95%% CrI [%s, %s]  (%d/%d trees informative)\n",
              lab, fmtpct(point), fmtpct(med), fmtpct(lo), fmtpct(hi), ntree, ntot))
}

## ===========================================================================
## (1) FIGURE 2 SOURCE PROPORTIONS
##     Same source filters as make_figure2.R::load_introductions.
## ===========================================================================
load_src <- function(path, label) {
  read.delim(path, stringsAsFactors = FALSE) %>%
    filter(!is.na(source), source != "NA (at-root)",
           source != target_location, !is.na(tmrca), tmrca > 1900) %>%
    transmute(Genotype = label, posterior_sample, source, target_location)
}
src <- bind_rows(
  load_src(file.path(F2DIR, "posterior_introductions_2II.tsv"), "DENV-2II"),
  load_src(file.path(F2DIR, "posterior_introductions_2V.tsv"),  "DENV-2V"))

VN <- c("Southern_Vietnam", "Central_Vietnam", "Northern_Vietnam")
ntot_trees <- n_distinct(src$posterior_sample)

## Generic: proportion of introductions into `target` whose source is in
## `src_set` (a character vector), optionally restricted to one genotype.
## Pooled point estimate + per-tree distribution across posterior trees.
prop_into <- function(df, target, src_set, geno = NULL) {
  d <- df %>% filter(target_location == target)
  if (!is.null(geno)) d <- d %>% filter(Genotype == geno)
  # pooled point estimate (all trees together)
  point <- mean(d$source %in% src_set)
  # per-tree proportion
  per_tree <- d %>%
    group_by(posterior_sample) %>%
    summarise(p = mean(source %in% src_set), n = n(), .groups = "drop")
  list(point = point,
       med = median(per_tree$p), lo = quantile(per_tree$p, 0.025),
       hi = quantile(per_tree$p, 0.975), ntree = nrow(per_tree))
}

emit <- function(lab, target, src_set, geno = NULL) {
  r <- prop_into(src, target, src_set, geno)
  ci_line(lab, r$point, r$med, r$lo, r$hi, r$ntree, ntot_trees)
}

cat("\n================ PARAGRAPH 1 — Figure 2A,B source proportions ===========\n")
cat("(pooled across genotypes unless a genotype is named)\n")
cat("-- Into CENTRAL Vietnam --\n")
emit("Southern VN -> Central (text: 83%)", "Central_Vietnam", "Southern_Vietnam")
cat("-- Into NORTHERN Vietnam --\n")
emit("within-Vietnam -> Northern (text: 76%)", "Northern_Vietnam", c("Southern_Vietnam","Central_Vietnam"))
emit("Central VN -> Northern (text: 40%)",  "Northern_Vietnam", "Central_Vietnam")
emit("Southern VN -> Northern (text: 37%)", "Northern_Vietnam", "Southern_Vietnam")
cat("-- Into SOUTHERN Vietnam, DENV-2V --\n")
emit("Central VN -> Southern, 2V (text: 56%)", "Southern_Vietnam", "Central_Vietnam", "DENV-2V")
emit("Thailand -> Southern, 2V (text: 25%)",   "Southern_Vietnam", "Thailand",        "DENV-2V")
cat("-- Into SOUTHERN Vietnam, DENV-2II --\n")
emit("Cambodia -> Southern, 2II (text: 27%)",  "Southern_Vietnam", "Cambodia",  "DENV-2II")
emit("Indonesia -> Southern, 2II (text: 26%)", "Southern_Vietnam", "Indonesia", "DENV-2II")
emit("Singapore -> Southern, 2II (text: 13%)", "Southern_Vietnam", "Singapore", "DENV-2II")

## ===========================================================================
## (2) FIGURE 3B — establishment relative to null (verbatim Panel D logic)
## ===========================================================================
cat("\n================ PARAGRAPH 2 — Figure 3B establishment vs null ==========\n")
region_order <- c("Northern Vietnam", "Central Vietnam", "Southern Vietnam")
region_map_lookup <- c(Southern_Vietnam = "Southern Vietnam",
                       Central_Vietnam  = "Central Vietnam",
                       Northern_Vietnam = "Northern Vietnam")
load_introductions <- function(path, label) {
  read.delim(path, stringsAsFactors = FALSE) %>%
    filter(!is.na(tmrca), tmrca > 1900,
           !is.na(first_seen), first_seen > 1900,
           !is.na(last_seen),  last_seen  > 1900,
           last_seen >= first_seen, ntaxa >= 1,
           target_location %in% names(region_map_lookup)) %>%
    transmute(posterior_sample, Genotype = label,
              Region = factor(region_map_lookup[target_location], levels = region_order),
              persistence_wk = pmax(last_seen - first_seen, 0) * 52, ntaxa)
}
intro <- bind_rows(
  load_introductions(file.path(F2DIR, "posterior_introductions_2II.tsv"), "DENV-2II"),
  load_introductions(file.path(F2DIR, "posterior_introductions_2V.tsv"),  "DENV-2V")) %>%
  mutate(Genotype = factor(Genotype, levels = c("DENV-2II","DENV-2V")))

min_cumul <- 2; min_weeks <- 3
intro <- intro %>% mutate(established = ntaxa >= min_cumul & persistence_wk >= min_weeks)
per_tree_obs <- intro %>% group_by(Genotype, Region, posterior_sample) %>%
  summarise(p_obs = mean(established), .groups = "drop")

set.seed(1); B <- 25
intro_lite <- intro %>% transmute(posterior_sample, Genotype, Region, established)
null_rows <- intro_lite %>% group_split(posterior_sample, Region) %>%
  map_dfr(function(d) {
    if (nrow(d) < 2 || length(unique(d$Genotype)) < 2) return(NULL)
    map_dfr(seq_len(B), function(b) {
      d %>% mutate(Genotype = sample(Genotype)) %>%
        group_by(Genotype) %>% summarise(p_null = mean(established), .groups = "drop") %>%
        mutate(posterior_sample = d$posterior_sample[1], Region = d$Region[1])
    })
  })
per_tree_null <- null_rows %>% group_by(Genotype, Region, posterior_sample) %>%
  summarise(p_null_tree = mean(p_null), .groups = "drop")
delta_tree <- per_tree_obs %>%
  inner_join(per_tree_null, by = c("Genotype","Region","posterior_sample")) %>%
  mutate(delta = p_obs - p_null_tree)
panelD <- delta_tree %>% group_by(Genotype, Region) %>%
  summarise(mean_delta = mean(delta),
            lo95 = quantile(delta, 0.025), hi95 = quantile(delta, 0.975),
            lo50 = quantile(delta, 0.25),  hi50 = quantile(delta, 0.75),
            n_trees = n(), .groups = "drop") %>%
  arrange(Genotype, Region)

panelD %>%
  mutate(`Δ (mean)` = fmtpct(mean_delta),
         `95% CrI`  = sprintf("[%s, %s]", fmtpct(lo95), fmtpct(hi95)),
         `50% CrI`  = sprintf("[%s, %s]", fmtpct(lo50), fmtpct(hi50))) %>%
  select(Genotype, Region, `Δ (mean)`, `95% CrI`, `50% CrI`, n_trees) %>%
  as.data.frame() %>% print(row.names = FALSE)
