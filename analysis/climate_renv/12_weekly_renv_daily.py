#!/usr/bin/env python3
# Step 12. Weekly regional suitability for Vietnam from daily climate.
#
# For each week and grid cell, temperature is the mean and rainfall the total
# (per 30 days) over the 28 days ending lag weeks before the week starts, using
# the lags and coefficients from step 11. Suitability is then averaged over
# each region weighted by population, with an area-weighted version alongside.
# Unlike the monthly version, suitability changes every week.
#
# Usage: python3 -I 12_weekly_renv_daily.py [suffix]   (suffix as written by step 11, e.g. _T4_P4)
import csv, datetime, os, sys
import numpy as np

pipe = os.path.expanduser("~/Chapter_1_Vietnam/renv_pipeline")
tag = sys.argv[1] if len(sys.argv) > 1 else ""
d = np.load(os.path.join(pipe, "data/daily_series.npz"))
T, P = d["vietnam_T"].astype("float64"), d["vietnam_P"].astype("float64")
day0 = datetime.date.fromisoformat(str(d["dates"][0]))
co = next(csv.DictReader(open(os.path.join(pipe, "results/calibration_coefficients_daily%s.csv" % tag))))
a1, a2, a3, a4, kappa = (float(co[k]) for k in ["a1", "a2", "a3", "a4", "kappa"])
lag_T, lag_P = int(float(co["lag_T_weeks"])), int(float(co["lag_P_weeks"]))

# region weights live on the full 289 x 249 climate grid; pick out the Vietnam cells
w = np.load(os.path.join(pipe, "data/vietnam_region_weights.npz"))
ix = np.rint((d["vietnam_lon"] - 70.0) / 0.25).astype(int); iy = np.rint((50.0 - d["vietnam_lat"]) / 0.25).astype(int)
cells = (iy[:, None] * 289 + ix[None, :]).ravel()
regions = ["Northern_Vietnam", "Central_Vietnam", "Southern_Vietnam"]


def window(x, end, f):
    """f over the 28 days ending at index end (exclusive); NaN if the window is not fully inside the data."""
    return f(x[end - 28:end], axis=0) if end - 28 >= 0 and end <= len(x) else np.full(x.shape[1:], np.nan)


weeks = [r["date"] for r in csv.DictReader(open(os.path.join(pipe, "week_calendar.csv")))]
with open(os.path.join(pipe, "results/regional_weekly_suitability_daily%s.csv" % tag), "w", newline="") as fh:
    wr = csv.writer(fh); wr.writerow(["region", "date", "suitability", "suitability_area_weighted"])
    for wk in weeks:
        i = (datetime.date.fromisoformat(wk) - day0).days
        Tw = window(T, i - 7 * lag_T, np.mean); Pw = window(P, i - 7 * lag_P, np.sum) * 30 / 28
        s = np.minimum(kappa * np.exp(a1 * Tw + a2 * Pw + a3 * Tw**2 + a4 * Pw**2), 20).ravel()
        ok = np.isfinite(s)                                   # sea cells have no rainfall
        for r in regions:
            vals = []
            for kind in ["_pop", "_area"]:
                wt = w[r + kind][cells]
                vals.append(float(s[ok] @ wt[ok] / wt[ok].sum()) if ok.any() and wt[ok].sum() > 0 else float("nan"))
            wr.writerow([r, wk, "" if np.isnan(vals[0]) else round(vals[0], 6), "" if np.isnan(vals[1]) else round(vals[1], 6)])
