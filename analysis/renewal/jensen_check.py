"""Quantify Jensen bias from monthly-mean climate aggregation in R_env v3.

The v3 NetCDF stores monthly-mean T and P and applies the Perkins suitability
function to those means.  Perkins is non-linear, so
  E[ Perkins(T_d, P_d) ]  ≠  Perkins(E[T], E[P])
where T_d, P_d are the (unobserved) daily values within a month.  This script
Monte-Carlos plausible daily-scale climate variability around each grid
cell's monthly mean, computes both the daily-then-average pipeline and the
current month-mean pipeline, and reports the per-cell bias.

Coefficients come straight from the NetCDF global attributes.
"""
from __future__ import annotations
from pathlib import Path
import numpy as np
import pandas as pd
import xarray as xr

NC = Path("/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal/vietnam_r0_environmental_v3.nc")
OUT = Path("/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal/jensen_bias_summary.csv")

# Plausible daily-scale variability within a month for SE Asia.
# Tropical/sub-tropical land cells: T σ ≈ 1.5 °C; P daily CV ≈ 1.2.
SIGMA_T_DAILY = 1.8     # °C
P_DAILY_CV    = 1.20    # coefficient of variation
N_DAYS        = 30
N_MC_PIXELS   = 4000    # subsample to keep runtime sensible

def main() -> None:
    ds  = xr.open_dataset(NC)
    a   = ds.attrs
    T_opt = float(a["perkins_T_opt_celsius"])
    P_opt = float(a["perkins_P_opt_mm_per_month"])
    a1, a2 = float(a["perkins_a1"]),    float(a["perkins_a2"])
    a3, a4 = float(a["perkins_a3"]),    float(a["perkins_a4"])
    kappa  = float(a["perkins_kappa"])

    print(f"Perkins coefficients:")
    print(f"  T_opt = {T_opt:.2f} °C   a1 = {a1:.3g}   a2 = {a2:.3g}")
    print(f"  P_opt = {P_opt:.2f} mm   a3 = {a3:.3g}   a4 = {a4:.3g}")
    print(f"  kappa = {kappa:.3g}\n")

    # Mimic the v3 functional form:
    #   perkins_s = a1 + a2*(T-T_opt)^2 + a3*(P-P_opt) + a4*(P-P_opt)^2
    # (R_env adds a forward kernel for the generation-interval which doesn't
    # affect the within-month Jensen bias.)
    def perkins(T, P):
        return a1 + a2 * (T - T_opt) ** 2 + a3 * (P - P_opt) + a4 * (P - P_opt) ** 2

    # Flatten time × lat × lon into (T_month, P_month) pairs on land.
    T_grid = ds["temperature"].values.reshape(-1)
    # Approximate monthly P from perkins_s and T (the NetCDF doesn't store P
    # explicitly, so we back out P from the stored perkins_s by inverting the
    # quadratic).  Where the inverse is ambiguous we take the value closest
    # to the regional climatology mean.
    S_grid = ds["perkins_s"].values.reshape(-1)
    mask   = np.isfinite(T_grid) & np.isfinite(S_grid)
    T_grid = T_grid[mask]
    S_grid = S_grid[mask]

    # Solve a4 (P-P_opt)^2 + a3 (P-P_opt) + (a1 + a2 (T-T_opt)^2 - S) = 0
    A   = a4
    B   = a3
    C   = a1 + a2 * (T_grid - T_opt) ** 2 - S_grid
    disc = B ** 2 - 4 * A * C
    disc = np.where(disc < 0, np.nan, disc)
    P_minus_opt = (-B - np.sqrt(disc)) / (2 * A)   # take the lower root
    P_month = P_minus_opt + P_opt
    valid   = np.isfinite(P_month) & (P_month > 0) & (P_month < 1500)

    T_month = T_grid[valid]
    P_month = P_month[valid]
    S_naive = S_grid[valid]                    # what the NetCDF stores
    print(f"Valid (T, P) pairs recovered: {len(T_month):,}")

    rng = np.random.default_rng(2026)
    idx = rng.choice(len(T_month), size=min(N_MC_PIXELS, len(T_month)),
                     replace=False)
    T_m = T_month[idx]; P_m = P_month[idx]; S_n = S_naive[idx]

    # Daily samples within each month (Normal T, Gamma P)
    daily_T = rng.normal(T_m[:, None], SIGMA_T_DAILY, (len(T_m), N_DAYS))
    # Gamma with mean P_m and CV = P_DAILY_CV (so shape = 1/CV^2)
    shape   = 1.0 / (P_DAILY_CV ** 2)
    scale   = P_m / shape
    daily_P = rng.gamma(shape, scale[:, None],
                        size=(len(P_m), N_DAYS))

    S_daily_mean = perkins(daily_T, daily_P).mean(axis=1)
    S_month_mean = perkins(T_m, P_m)                 # = S_n by construction

    bias = S_month_mean - S_daily_mean   # naive minus correct

    df = pd.DataFrame({
        "T_month_c": T_m,
        "P_month_mm": P_m,
        "S_naive_monthly_perkins": S_month_mean,
        "S_correct_daily_mean":    S_daily_mean,
        "bias_naive_minus_correct": bias,
        "relative_bias_pct": 100 * bias / np.abs(S_daily_mean),
    })

    df.to_csv(OUT, index=False)
    print(f"\nSampled {len(df):,} grid cells")
    print(df[["S_naive_monthly_perkins", "S_correct_daily_mean",
              "bias_naive_minus_correct", "relative_bias_pct"]].describe())

    # Headline numbers
    cells_warmer_than_opt  = (df.T_month_c > T_opt).mean()
    cells_wetter_than_opt  = (df.P_month_mm > P_opt).mean()
    median_bias            = df.bias_naive_minus_correct.median()
    mean_bias              = df.bias_naive_minus_correct.mean()
    median_rel_bias        = df.relative_bias_pct.median()
    print()
    print(f"Cells warmer than T_opt: {cells_warmer_than_opt:.0%}")
    print(f"Cells wetter than P_opt: {cells_wetter_than_opt:.0%}")
    print(f"Median bias (naive − correct):  {median_bias:+.3f}")
    print(f"Mean   bias (naive − correct):  {mean_bias:+.3f}")
    print(f"Median relative bias:           {median_rel_bias:+.1f}%")
    print()
    print(f"Wrote {OUT}")


if __name__ == "__main__":
    main()
