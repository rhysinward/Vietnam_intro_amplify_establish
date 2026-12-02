#!/usr/bin/env python3
# Step 1. Province-month climate and population for the calibration.
#
# Temperature: ERA5 monthly mean 2 m temperature (deg C).
# Rainfall:    ERA5 monthly mean daily total (m) x 1000 x days in month = mm per month.
# Population:  WorldPop 2022 1 km, summed per province.
# Province values are area means over a 0.05 degree rasterisation of the GADM
# 4.1 level-1 polygons. Also saves the monthly grids for step 3.
#
# Run with the system python (python3 -I), which has GDAL.
import calendar, csv, os
import numpy as np
from osgeo import gdal, ogr, osr
gdal.UseExceptions()

root = os.path.expanduser("~/Chapter_1_Vietnam")
era  = os.path.join(root, "renv_pipeline/data/era5/era5_monthly_%s.nc")
gadm = os.path.join(root, "perkins_model/gadm/gadm41_%s_1.json")
pop_file = os.path.expanduser("~/climate/worldpop/global_ppp_2022_1km_UNadj.tif")
out  = os.path.join(root, "renv_pipeline/data")
isos = ["KHM", "CHN", "IDN", "MYS", "SGP", "THA", "VNM"]
FINE = 0.05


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


# ---- monthly grids -----------------------------------------------------------
t_ds = gdal.Open(era % "2m_temperature"); p_ds = gdal.Open(era % "total_precipitation")
gt = t_ds.GetGeoTransform(); nx, ny, nt = t_ds.RasterXSize, t_ds.RasterYSize, t_ds.RasterCount
lon = gt[0] + gt[1] * (np.arange(nx) + 0.5); lat = gt[3] + gt[5] * (np.arange(ny) + 0.5)
months = [(2000 + i // 12, i % 12 + 1) for i in range(nt)]
days = np.array([calendar.monthrange(y, m)[1] for y, m in months])[:, None, None]
T = t_ds.ReadAsArray().astype("float64") - 273.15                # deg C
P = p_ds.ReadAsArray().astype("float64") * 1000 * days           # mm per month
keep = np.isfinite(T).all(axis=(1, 2)) & np.isfinite(P).all(axis=(1, 2))
print("grid %d x %d, months with data: %d of %d (last %d-%02d)" % ((nx, ny, keep.sum(), nt) + months[np.nonzero(keep)[0][-1]]))
np.savez_compressed(os.path.join(out, "era5_monthly_grids.npz"), T=T.astype("float32"), P=P.astype("float32"),
                    lon=lon, lat=lat, year=[m[0] for m in months], month=[m[1] for m in months], keep=keep)

# ---- which climate cell each fine cell falls in ------------------------------
W, N = gt[0], gt[3]
fx = np.arange(W + FINE / 2, W + nx * 0.25, FINE); fy = np.arange(N - FINE / 2, N - ny * 0.25, -FINE)
cx = np.floor((fx - W) / 0.25).astype(int); cy = np.floor((N - fy) / 0.25).astype(int)
cells = {}
for iso in isos:
    idx, names = rasterise(gadm % iso, W, N, len(fx), len(fy), FINE)
    for i, nm in enumerate(names):
        yy, xx = np.nonzero(idx == i + 1)
        if len(yy): cells[(iso, nm)] = (cy[yy], cx[xx])

# ---- population --------------------------------------------------------------
pds = gdal.Open(pop_file); pg = pds.GetGeoTransform(); pop = {}
for iso in isos:
    src = ogr.Open(gadm % iso); x0, x1, y0, y1 = src.GetLayer().GetExtent()   # keep src alive while reading
    px = int((x0 - pg[0]) / pg[1]) - 1; py = int((y1 - pg[3]) / pg[5]) - 1
    w = int((x1 - x0) / pg[1]) + 3; h = int((y0 - y1) / pg[5]) + 3
    idx, names = rasterise(gadm % iso, pg[0] + px * pg[1], pg[3] + py * pg[5], w, h, pg[1])
    a = pds.GetRasterBand(1).ReadAsArray(px, py, w, h).astype("float64"); a[~np.isfinite(a) | (a < 0)] = 0
    tot = np.bincount(idx.ravel(), weights=a.ravel(), minlength=len(names) + 1)
    for i, nm in enumerate(names): pop[(iso, nm)] = tot[i + 1]
    print("%s  %3d provinces  population %.1f million" % (iso, len(names), tot[1:].sum() / 1e6))

# ---- province-month table ----------------------------------------------------
with open(os.path.join(out, "admin1_climate_monthly.csv"), "w", newline="") as fh:
    wr = csv.writer(fh); wr.writerow(["ISO_A0", "gadm_name", "year", "month", "T_mean_C", "P_total_mm_month", "population"])
    for i, (y, m) in enumerate(months):
        if not keep[i]: continue
        for (iso, nm), (iy, ix) in cells.items():
            wr.writerow([iso, nm, y, m, round(float(T[i][iy, ix].mean()), 4), round(float(P[i][iy, ix].mean()), 3), round(pop[(iso, nm)])])

# ---- scale check: annual means for a few lowland provinces -------------------
full = [i for i in range(0, nt - 11, 12) if keep[i:i + 12].all()]
print("\nScale check (annual mean temperature deg C, annual rainfall mm):")
for key in [("THA", "BangkokMetropolis"), ("VNM", "HồChíMinh"), ("VNM", "HàNội"), ("KHM", "PhnomPenh"), ("IDN", "JakartaRaya")]:
    if key in cells:
        iy, ix = cells[key]
        print("  %-20s T %.1f   rain %.0f" % (key[1], np.mean([T[i:i + 12][:, iy, ix].mean() for i in full]),
                                             np.mean([P[i:i + 12][:, iy, ix].mean(axis=1).sum() for i in full])))
