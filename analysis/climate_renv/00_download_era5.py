#!/usr/bin/env python3
# Step 0. Download ERA5 monthly means for the calibration region, 2000-2025.
#
# The pipeline only ever uses monthly mean temperature and monthly total
# rainfall, so the monthly-means product gives exactly what is needed: the
# mean over every hour of the month (a true mean, not a single daily reading).
# Rainfall arrives as a mean daily total in metres; step 1 converts it to
# mm per month.
#
# Needs a Climate Data Store key in ~/.cdsapirc and the ERA5 licence accepted
# on that account.
import os
import cdsapi

out = os.path.expanduser("~/Chapter_1_Vietnam/renv_pipeline/data/era5")
os.makedirs(out, exist_ok=True)
client = cdsapi.Client()

for variable in ["2m_temperature", "total_precipitation"]:
    target = os.path.join(out, f"era5_monthly_{variable}.nc")
    if os.path.exists(target):
        continue
    client.retrieve("reanalysis-era5-single-levels-monthly-means", {
        "product_type": ["monthly_averaged_reanalysis"],
        "variable": [variable],
        "year": [str(y) for y in range(2000, 2026)],
        "month": [f"{m:02d}" for m in range(1, 13)],
        "time": ["00:00"],
        "area": [50, 70, -12, 142],          # north, west, south, east: the seven countries
        "data_format": "netcdf",
        "download_format": "unarchived",
    }, target)
    print("saved", target)
