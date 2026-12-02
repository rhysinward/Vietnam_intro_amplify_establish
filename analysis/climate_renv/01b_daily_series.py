#!/usr/bin/env python3
# Step 1b. Daily climate series, 2000-2025.
#
# Temperature: ERA5 daily mean 2 m temperature (deg C), from step 0b.
# Rainfall:    CHIRPS daily total (mm), averaged onto the ERA5 grid.
# Three sets of series are written to data/daily_series.npz:
#   province_*  area mean for every GADM level-1 unit in the seven countries
#   country_*   population-weighted mean for each country (for national case series)
#   vietnam_*   the grid cells covering Vietnam (for R_env)
# Months not yet downloaded are left as NaN, so this can be run before the
# download has finished.
#
# Run with the system python (python3 -I), which has GDAL.
import calendar, csv, datetime, os
import numpy as np
from osgeo import gdal, ogr, osr
gdal.UseExceptions()

root = os.path.expanduser("~/Chapter_1_Vietnam")
pipe = os.path.join(root, "renv_pipeline")
era  = os.path.join(pipe, "data/era5_daily/2m_temperature_%d_%02d.nc")
chirps = os.path.expanduser("~/climate/chirps/chirps-v2.0.%d.days_p25.nc")
gadm = os.path.join(root, "perkins_model/gadm/gadm41_%s_1.json")
pop_file = os.path.expanduser("~/climate/worldpop/global_ppp_2022_1km_UNadj.tif")
isos = ["KHM", "CHN", "IDN", "MYS", "SGP", "THA", "VNM"]
W, N, NX, NY = 70.0, 50.0, 289, 249                 # ERA5 nodes: 70..142 E, 50..-12 N, 0.25 degree
lon = W + 0.25 * np.arange(NX); lat = N - 0.25 * np.arange(NY)
days = [datetime.date(2000, 1, 1) + datetime.timedelta(d) for d in range((datetime.date(2025, 12, 31) - datetime.date(2000, 1, 1)).days + 1)]


def rasterise(path, x0, y1, nx, ny, res):
    """Province index (1..n, 0 = none) on a north-up grid, plus the province names."""
    ds = ogr.Open(path); lyr = ds.GetLayer()
    names = [f.GetField("NAME_1") for f in lyr]; lyr.ResetReading()
    sr = osr.SpatialReference(); sr.ImportFromEPSG(4326)
    mem = ogr.GetDriverByName("Memory").CreateDataSource("m")
    tmp = mem.CreateLayer("p", sr, ogr.wkbMultiPolygon); tmp.CreateField(ogr.FieldDefn("id", ogr.OFTInteger))
    for i, f in enumerate(lyr):
        g = ogr.Feature(tmp.GetLayerDefn()); g.SetGeometry(f.GetGeometryRef().Clone()); g.SetField("id", i + 1)
        tmp.CreateFeature(g)
    r = gdal.GetDriverByName("MEM").Create("", nx, ny, 1, gdal.GDT_Int16)
    r.SetGeoTransform((x0, res, 0, y1, 0, -res)); r.SetProjection(sr.ExportToWkt())
    gdal.RasterizeLayer(r, [1], tmp, options=["ATTRIBUTE=id", "ALL_TOUCHED=TRUE"])
    return r.ReadAsArray(), names


# ---- weights: rows are provinces or countries, columns are climate cells -----
FINE = 0.05
fx = np.arange(W - 0.125 + FINE / 2, W - 0.125 + NX * 0.25, FINE); fy = np.arange(N + 0.125 - FINE / 2, N + 0.125 - NY * 0.25, -FINE)
cx = np.floor((fx - (W - 0.125)) / 0.25).astype(int); cy = np.floor(((N + 0.125) - fy) / 0.25).astype(int)
units, area_w, country_w = [], [], []
pds = gdal.Open(pop_file); pg = pds.GetGeoTransform()
for iso in isos:
    idx, names = rasterise(gadm % iso, W - 0.125, N + 0.125, len(fx), len(fy), FINE)
    for i, nm in enumerate(names):
        yy, xx = np.nonzero(idx == i + 1)
        if len(yy):
            units.append((iso, nm)); area_w.append(np.bincount(cy[yy] * NX + cx[xx], minlength=NX * NY).astype("float32"))
    src = ogr.Open(gadm % iso); x0, x1, y0, y1 = src.GetLayer().GetExtent()   # keep src alive while reading
    px = int((x0 - pg[0]) / pg[1]) - 1; py = int((y1 - pg[3]) / pg[5]) - 1
    w = int((x1 - x0) / pg[1]) + 3; h = int((y0 - y1) / pg[5]) + 3
    inside, _ = rasterise(gadm % iso, pg[0] + px * pg[1], pg[3] + py * pg[5], w, h, pg[1])
    p = pds.GetRasterBand(1).ReadAsArray(px, py, w, h).astype("float64"); p[~np.isfinite(p) | (p < 0) | (inside == 0)] = 0
    xs = pg[0] + (px + np.arange(w) + 0.5) * pg[1]; ys = pg[3] + (py + np.arange(h) + 0.5) * pg[5]
    cell = np.rint((N - ys) / 0.25).astype(int)[:, None] * NX + np.rint((xs - W) / 0.25).astype(int)[None, :]
    ok = (cell >= 0) & (cell < NX * NY) & (p > 0)
    country_w.append(np.bincount(cell[ok], weights=p[ok], minlength=NX * NY).astype("float32"))
    print(iso, len(names), "provinces", flush=True)
area_w = np.array(area_w); country_w = np.array(country_w)
vx = np.nonzero((lon >= 101) & (lon <= 111))[0]; vy = np.nonzero((lat >= 7) & (lat <= 24))[0]


def weighted(grid, wts):
    """Weighted mean of a flattened grid for each row of weights, ignoring missing cells."""
    ok = np.isfinite(grid); g = np.where(ok, grid, 0)
    den = wts @ ok.astype("float32")
    return np.where(den > 0, (wts @ g) / np.maximum(den, 1e-9), np.nan)


out = {k: np.full((len(days), n), np.nan, "float32") for k, n in
       [("province_T", len(units)), ("province_P", len(units)), ("country_T", len(isos)), ("country_P", len(isos))]}
out["vietnam_T"] = np.full((len(days), len(vy), len(vx)), np.nan, "float32"); out["vietnam_P"] = out["vietnam_T"].copy()

d0 = datetime.date(2000, 1, 1)
for y in range(2000, 2026):
    first = (datetime.date(y, 1, 1) - d0).days
    # rainfall: each ERA5 node takes the mean of the four CHIRPS cells around it
    if os.path.exists(chirps % y):
        cs = gdal.Open(chirps % y); g = cs.GetGeoTransform(); up = g[5] < 0
        x = int(round((W - 0.25 - g[0]) / g[1])); n_x = NX + 1
        top = min(N + 0.25, 50.0); n_y = int(round((top - (-12 - 0.25)) / 0.25))
        yo = int(round((top - g[3]) / g[5])) if up else int(round(((-12 - 0.25) - g[3]) / g[5]))
        for b in range(1, cs.RasterCount + 1):
            a = cs.GetRasterBand(b).ReadAsArray(x, yo, n_x, n_y).astype("float32")
            if not up: a = a[::-1]
            a[~np.isfinite(a) | (a < -100)] = np.nan
            full = np.full((NY + 1, n_x), np.nan, "float32"); full[NY + 1 - n_y:] = a      # rows north of 50 N stay missing
            with np.errstate(invalid="ignore"), __import__("warnings").catch_warnings():
                __import__("warnings").simplefilter("ignore")
                P = np.nanmean(np.stack([full[:-1, :-1], full[1:, :-1], full[:-1, 1:], full[1:, 1:]]), 0)
            i = first + b - 1
            out["province_P"][i] = weighted(P.ravel(), area_w); out["country_P"][i] = weighted(P.ravel(), country_w)
            out["vietnam_P"][i] = P[np.ix_(vy, vx)]
    # temperature
    for m in range(1, 13):
        if not os.path.exists(era % (y, m)): continue
        T = gdal.Open(era % (y, m)).ReadAsArray().astype("float32") - 273.15
        start = (datetime.date(y, m, 1) - d0).days
        for k in range(min(len(T), calendar.monthrange(y, m)[1])):
            out["province_T"][start + k] = weighted(T[k].ravel(), area_w); out["country_T"][start + k] = weighted(T[k].ravel(), country_w)
            out["vietnam_T"][start + k] = T[k][np.ix_(vy, vx)]
    print(y, "days with temperature:", int(np.isfinite(out["country_T"][first:first + 366, 0]).sum()), flush=True)

np.savez_compressed(os.path.join(pipe, "data/daily_series.npz"), dates=np.array([d.isoformat() for d in days]),
                    unit_iso=np.array([u[0] for u in units]), unit_name=np.array([u[1] for u in units]),
                    countries=np.array(isos), vietnam_lon=lon[vx], vietnam_lat=lat[vy], **out)

# the same series as long tables for the R steps
for level, names in [("country", [(i, i) for i in isos]), ("province", units)]:
    with open(os.path.join(pipe, "data/daily_%s.csv" % level), "w", newline="") as fh:
        wr = csv.writer(fh); wr.writerow(["date", "ISO_A0", "unit", "T_mean_C", "P_mm"])
        T, P = out[level + "_T"], out[level + "_P"]
        for j, (iso, nm) in enumerate(names):
            for i, d in enumerate(days):
                if np.isfinite(T[i, j]) or np.isfinite(P[i, j]):
                    wr.writerow([d.isoformat(), iso, nm, "" if np.isnan(T[i, j]) else round(float(T[i, j]), 3),
                                 "" if np.isnan(P[i, j]) else round(float(P[i, j]), 3)])
