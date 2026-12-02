#!/usr/bin/env python3
# Step 0b. Download ERA5 daily mean 2 m temperature for the calibration region,
# 2000-2025, one file per month. Daily rainfall comes from CHIRPS, which is
# already on the server; add "total_precipitation": "daily_sum" below to fetch
# ERA5 rainfall as well (it doubles a download that already takes many hours).
# Days run midnight to midnight at UTC+7. Finished months are skipped, so the
# script can simply be re-run after an interruption.
#
# Needs a Climate Data Store key in ~/.cdsapirc.
import calendar, os, sys
from concurrent.futures import ThreadPoolExecutor
import cdsapi

out = os.path.expanduser("~/Chapter_1_Vietnam/renv_pipeline/data/era5_daily")
os.makedirs(out, exist_ok=True)
variables = {"2m_temperature": "daily_mean"}


def fetch(job):
    variable, year, month = job
    target = os.path.join(out, f"{variable}_{year}_{month:02d}.nc")
    if os.path.exists(target):
        return
    try:
        cdsapi.Client(quiet=True, progress=False).retrieve("derived-era5-single-levels-daily-statistics", {
            "product_type": "reanalysis",
            "variable": [variable],
            "year": str(year),
            "month": [f"{month:02d}"],
            "day": [f"{d:02d}" for d in range(1, calendar.monthrange(year, month)[1] + 1)],
            "daily_statistic": variables[variable],
            "time_zone": "utc+07:00",
            "frequency": "1_hourly",
            "area": [50, 70, -12, 142],          # north, west, south, east
        }, target + ".part")
        os.rename(target + ".part", target)
        print("saved", os.path.basename(target), flush=True)
    except Exception as e:
        print("FAILED", variable, year, month, str(e)[:200], flush=True)


jobs = [(v, y, m) for y in range(2000, 2026) for m in range(1, 13) for v in variables]
with ThreadPoolExecutor(max_workers=int(sys.argv[1]) if len(sys.argv) > 1 else 4) as pool:
    list(pool.map(fetch, jobs))
