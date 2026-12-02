#!/usr/bin/env python3
# Step 3. Monthly environmental suitability for Northern, Central and Southern Vietnam.
#
# Suitability is evaluated in each 0.25 degree cell from the fitted coefficients,
# then averaged over each region weighted by the people living in the cell
# (WorldPop 2022, 1 km, inside the region's provinces). An area-weighted mean is
# written alongside as a sensitivity. Climate lags of -1 to 3 months use the
# same coefficients with the climate shifted.
#
# Run with the system python (python3 -I), which has GDAL.
import csv, os
import numpy as np
from osgeo import gdal, ogr, osr
gdal.UseExceptions()

root = os.path.expanduser("~/Chapter_1_Vietnam")
pipe = os.path.join(root, "renv_pipeline")
g = np.load(os.path.join(pipe, "data/era5_monthly_grids.npz"))
T, P, lon, lat, keep = g["T"].astype("float64"), g["P"].astype("float64"), g["lon"], g["lat"], g["keep"]
co = next(csv.DictReader(open(os.path.join(pipe, "results/calibration_coefficients.csv"))))
a1, a2, a3, a4, kappa = (float(co[k]) for k in ["a1", "a2", "a3", "a4", "kappa"])
region_of = {r["province"]: r["region"] for r in csv.DictReader(open(os.path.join(pipe, "vietnam_regions.csv"), encoding="utf8"))}
regions = ["Northern_Vietnam", "Central_Vietnam", "Southern_Vietnam"]

# ---- region index on the WorldPop grid ---------------------------------------
src = ogr.Open(os.path.join(root, "perkins_model/gadm/gadm41_VNM_1.json")); lyr = src.GetLayer()
missing = set(region_of) - {f.GetField("NAME_1") for f in lyr}; lyr.ResetReading()
assert not missing, missing
sr = osr.SpatialReference(); sr.ImportFromEPSG(4326)
mem = ogr.GetDriverByName("Memory").CreateDataSource("m")
tmp = mem.CreateLayer("p", sr, ogr.wkbMultiPolygon); tmp.CreateField(ogr.FieldDefn("id", ogr.OFTInteger))
for f in lyr:
    out = ogr.Feature(tmp.GetLayerDefn()); out.SetGeometry(f.GetGeometryRef().Clone())
    out.SetField("id", regions.index(region_of[f.GetField("NAME_1")]) + 1); tmp.CreateFeature(out)
pds = gdal.Open(os.path.expanduser("~/climate/worldpop/global_ppp_2022_1km_UNadj.tif")); pg = pds.GetGeoTransform()
x0, x1, y0, y1 = lyr.GetExtent()
px = int((x0 - pg[0]) / pg[1]) - 1; py = int((y1 - pg[3]) / pg[5]) - 1
w = int((x1 - x0) / pg[1]) + 3; h = int((y0 - y1) / pg[5]) + 3
r = gdal.GetDriverByName("MEM").Create("", w, h, 1, gdal.GDT_Byte)
r.SetGeoTransform((pg[0] + px * pg[1], pg[1], 0, pg[3] + py * pg[5], 0, pg[5])); r.SetProjection(sr.ExportToWkt())
gdal.RasterizeLayer(r, [1], tmp, options=["ATTRIBUTE=id"])
reg = r.ReadAsArray()
pop = pds.GetRasterBand(1).ReadAsArray(px, py, w, h).astype("float64"); pop[~np.isfinite(pop) | (pop < 0)] = 0

# climate cell holding each 1 km cell
xs = pg[0] + (px + np.arange(w) + 0.5) * pg[1]; ys = pg[3] + (py + np.arange(h) + 0.5) * pg[5]
ix = np.rint((xs - lon[0]) / 0.25).astype(int); iy = np.rint((lat[0] - ys) / 0.25).astype(int)
cell = iy[:, None] * len(lon) + ix[None, :]
weights = {}
for k, name in enumerate(regions):
    m = reg == k + 1
    weights[name] = (np.bincount(cell[m], weights=pop[m], minlength=T[0].size),      # people
                     np.bincount(cell[m], minlength=T[0].size).astype("float64"))    # area
    print("%-17s %.1f million people, %d cells" % (name, weights[name][0].sum() / 1e6, (weights[name][1] > 0).sum()))

np.savez_compressed(os.path.join(pipe, "data/vietnam_region_weights.npz"),
                    **{n + "_pop": weights[n][0] for n in regions}, **{n + "_area": weights[n][1] for n in regions})

# ---- suitability by cell, month and lag --------------------------------------
suit = np.minimum(kappa * np.exp(a1 * T + a2 * P + a3 * T**2 + a4 * P**2), 20).reshape(len(T), -1)
last = np.nonzero(keep)[0][-1]
with open(os.path.join(pipe, "results/regional_monthly_suitability.csv"), "w", newline="") as fh:
    wr = csv.writer(fh); wr.writerow(["region", "year", "month", "lag_months", "suitability", "suitability_area_weighted"])
    for lag in range(-1, 4):
        for i in range(len(T)):
            j = min(max(i - lag, 0), last)                 # climate month used; clamped at the ends
            for name in regions:
                wp, wa = weights[name]
                wr.writerow([name, int(g["year"][i]), int(g["month"][i]), lag,
                             round(float(suit[j] @ wp / wp.sum()), 6), round(float(suit[j] @ wa / wa.sum()), 6)])
print("peak suitability anywhere in Vietnam cells: %.2f" % max(suit[:, (weights[n][1] > 0)].max() for n in regions))
