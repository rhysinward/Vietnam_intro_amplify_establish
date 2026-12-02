#!/usr/bin/env Rscript
# Climate-lag sensitivity inputs: regional weekly R_env with the climate ->
# suitability lag set to -1, 0, 1, 2 and 3 months (1 = primary).
#
# Suitability is monthly and R_env is its 5-week forward generation-interval
# average, so the regional monthly suitability can be recovered exactly from
# the primary regional R_env by least squares. Lag L is that monthly series
# shifted by L - 1 months and put back through the same forward kernel.
# Coefficients stay fixed at their primary (lag 1) values.

suppressPackageStartupMessages({ library(dplyr); library(readr) })

rr  <- "/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal"
out <- file.path(rr, "v4_lagsens", "model_input"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
primary <- read_csv(file.path(rr, "model_input", "regional_weekly_renv_population_weighted.csv"),
                    show_col_types = FALSE) %>% arrange(region, date)

# 5-week forward kernel, dengue generation interval (mean 16 d, SD 5 d)
shape <- (16 / 5)^2; rate <- 16 / 5^2
w <- sapply(1:5, function(n) integrate(function(t) pgamma(t + 7, shape, rate) - pgamma(t, shape, rate),
                                       7 * (n - 1), 7 * n)$value / 7)
w <- w / sum(w)

dates <- sort(unique(primary$date)); n <- length(dates)
month <- format(dates, "%Y-%m"); m_idx <- match(month, unique(month)); n_m <- max(m_idx)

# K maps monthly suitability to weekly R_env: R_env[t] = sum_k w[k] * s[month of week t + k]
K <- matrix(0, n, n_m)
for (t in 1:(n - 1)) {
  i <- (t + 1):(t + 5); k <- i <= n
  for (j in which(k)) K[t, m_idx[i[j]]] <- K[t, m_idx[i[j]]] + w[j] / sum(w[k])
}
used <- colSums(K) > 0                       # the first month is never looked at by the kernel

res <- lapply(split(primary, primary$region), function(d) {
  s <- rep(NA_real_, n_m)
  s[used] <- qr.solve(K[, used], d$week_renv)
  s[!used] <- s[which(used)[1]]
  cat(sprintf("%-18s recovered monthly suitability, max residual %.1e\n", d$region[1],
              max(abs(K[, used] %*% s[used] - d$week_renv))))
  bind_rows(lapply(-1:3, function(lag) {
    j <- pmin(pmax(seq_len(n_m) - (lag - 1), 1), n_m)
    mutate(d, week_renv = as.vector(K %*% s[j]), lag = lag)
  }))
}) %>% bind_rows()

print(res %>% group_by(lag, region) %>% summarise(mean_renv = round(mean(week_renv), 3), .groups = "drop") %>%
        tidyr::pivot_wider(names_from = region, values_from = mean_renv))

for (l in -1:3)
  write_csv(res %>% filter(lag == l) %>% select(-lag),
            file.path(out, sprintf("regional_weekly_renv_lag%s.csv", sub("-", "m", l))))
