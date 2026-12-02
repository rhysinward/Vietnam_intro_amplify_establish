"""Convert the gridded `vietnam_r0_environmental_v3.nc` to the
`regional_weekly_renv.csv` schema that `multilayer_renewal_simple.R` expects.

Output columns: region, date, week_renv, year, doy, week
"""
from __future__ import annotations
from pathlib import Path
import xarray as xr
import numpy as np
import pandas as pd

ROOT = Path("/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal")
NC   = ROOT / "vietnam_r0_environmental_v3.nc"
OUT  = ROOT / "regional_weekly_renv.csv"

# Region bounding boxes (approximations matching the three-region split
# used throughout the chapter).
REGIONS = {
    "Northern_Vietnam": dict(lat=(18.5, 24.0), lon=(101.0, 109.0)),
    "Central_Vietnam":  dict(lat=(11.0, 18.5), lon=(105.0, 111.0)),
    "Southern_Vietnam": dict(lat= (7.0, 11.0), lon=(103.5, 110.5)),
}


def main() -> None:
    ds = xr.open_dataset(NC)
    # Use land mask so we don't average ocean grid cells
    land = ds["land_mask"].fillna(0).astype(bool)

    out_rows = []
    for region, bbox in REGIONS.items():
        lo_lat, hi_lat = bbox["lat"]
        lo_lon, hi_lon = bbox["lon"]
        sub = ds.where(
            (ds.lat >= lo_lat) & (ds.lat <= hi_lat) &
            (ds.lon >= lo_lon) & (ds.lon <= hi_lon) &
            land,
            drop=True,
        )
        # Area-mean (cosine-weighted) R_env per weekly slice
        weights = np.cos(np.deg2rad(sub.lat))
        weekly = sub["R_env"].weighted(weights).mean(dim=("lat", "lon"))
        df = weekly.to_dataframe().reset_index()
        df = df.rename(columns={"R_env": "week_renv", "time": "date"})
        df["region"] = region
        df["date"]   = pd.to_datetime(df["date"]).dt.date.astype(str)
        df["year"]   = pd.to_datetime(df["date"]).dt.year
        df["doy"]    = pd.to_datetime(df["date"]).dt.dayofyear
        df["week"]   = pd.to_datetime(df["date"]).dt.isocalendar().week.astype(int)
        out_rows.append(df[["region", "date", "week_renv", "year", "doy", "week"]])

    out = pd.concat(out_rows, ignore_index=True)
    # Fill NA week_renv (no land cells inside bbox) with the regional mean —
    # rare; defensive.
    out["week_renv"] = (
        out.groupby("region")["week_renv"].transform(lambda s: s.fillna(s.mean()))
    )
    out.to_csv(OUT, index=False)

    summary = out.groupby("region")["week_renv"].agg(["mean", "min", "max", "count"])
    print(f"Wrote {len(out):,} rows → {OUT}")
    print(summary)


if __name__ == "__main__":
    main()
