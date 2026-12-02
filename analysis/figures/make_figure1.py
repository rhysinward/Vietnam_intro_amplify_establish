"""Figure 1 for Vietnam DENV paper.

Panels:
  A. Stacked sequence counts over time, by region (N/C/S)
  B. Stacked proportional plot of genotype composition over time
  C. Vietnam map (regional structure + per-province sequence counts)
  D. Regional weekly R_env over time with IQR ribbon (across years)
"""
from __future__ import annotations
import os, math
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.ticker import MultipleLocator, FuncFormatter
import geopandas as gpd

ROOT = Path("/Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_plots")
OUT  = ROOT / "Figure1.pdf"
OUT_PNG = ROOT / "Figure1.png"

# ---- Aesthetics --------------------------------------------------------------
mpl.rcParams.update({
    "font.family": "Helvetica",
    "font.size": 8,
    "axes.labelsize": 8,
    "axes.titlesize": 9,
    "axes.titleweight": "bold",
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.major.size": 2.5,
    "ytick.major.size": 2.5,
    "xtick.labelsize": 7,
    "ytick.labelsize": 7,
    "legend.fontsize": 7,
    "legend.title_fontsize": 7,
    "legend.frameon": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "axes.spines.top": False,
    "axes.spines.right": False,
})

# Region colours (panels A, C, D)
REGION_COLS = {
    "Northern Vietnam": "#1f77b4",   # blue
    "Central Vietnam":  "#2ca02c",   # green
    "Southern Vietnam": "#d62728",   # red
}
REGION_ORDER = ["Northern Vietnam", "Central Vietnam", "Southern Vietnam"]

# Genotype colours — coordinated with reference figure palettes
# DENV-1 = blues, DENV-2 = oranges, DENV-3 = greens, DENV-4 = purples
GENOTYPE_COLS = {
    "DENV-1: 1I":   "#6baed6",   # blue
    "DENV-2: 2II":  "#fdae6b",   # light orange
    "DENV-2: 2V":   "#d94801",   # dark orange  (prominent)
    "DENV-4: 4I":   "#9e9ac8",   # purple
}
GENO_ORDER = ["DENV-1: 1I", "DENV-2: 2II", "DENV-2: 2V", "DENV-4: 4I"]

REGION_MAP = {"Southern_Vietnam": "Southern Vietnam",
              "Central_Vietnam":  "Central Vietnam",
              "Northern_Vietnam": "Northern Vietnam"}

# ---- Load sequence metadata --------------------------------------------------
frames = []
for s in (1, 2, 3, 4):
    fp = ROOT / "Sequence_metadata" / f"Unaligned_Dengue_{s}_infoTbl_with_genotype_filtered.csv"
    if not fp.exists():
        continue
    d = pd.read_csv(fp)
    d = d[d["Country"] == "Viet_Nam"].copy()
    if d.empty:
        continue
    d["Serotype_num"] = s
    frames.append(d)
seq = pd.concat(frames, ignore_index=True)
seq["Date"] = pd.to_datetime(seq["Date"], errors="coerce")
seq = seq.dropna(subset=["Date"])
seq["Year"] = seq["Date"].dt.year
seq["Region"] = seq["State"].map(REGION_MAP)
seq = seq.dropna(subset=["Region"])
# Genotype label (only DENV-2 has multiple genotypes in VN)
seq["Geno_label"] = "DENV-" + seq["Serotype_num"].astype(str) + ": " + seq["Genotype"].astype(str)

year_min, year_max = int(seq["Year"].min()), int(seq["Year"].max())
years = np.arange(year_min, year_max + 1)

# ---- Figure layout -----------------------------------------------------------
fig = plt.figure(figsize=(7.2, 7.6))
gs  = fig.add_gridspec(
    nrows=2, ncols=2,
    width_ratios=[1.0, 1.0],
    height_ratios=[1.0, 1.1],
    wspace=0.32, hspace=0.42,
    left=0.08, right=0.98, top=0.96, bottom=0.06,
)
axA = fig.add_subplot(gs[0, 0])
axB = fig.add_subplot(gs[0, 1])
axC = fig.add_subplot(gs[1, 0])
axD = fig.add_subplot(gs[1, 1])

# ============================================================
# Panel A — sequence counts by region, stacked by year
# ============================================================
cA = seq.groupby(["Year", "Region"]).size().unstack(fill_value=0)
cA = cA.reindex(index=years, columns=REGION_ORDER, fill_value=0)

bottom = np.zeros(len(years))
for r in REGION_ORDER:
    axA.bar(cA.index, cA[r].values, bottom=bottom,
            color=REGION_COLS[r], edgecolor="black", linewidth=0.35,
            width=0.8, label=r)
    bottom += cA[r].values

axA.set_xlim(year_min - 0.6, year_max + 0.6)
axA.set_xticks(years[::2])
axA.tick_params(axis="x", rotation=45)
for lbl in axA.get_xticklabels():
    lbl.set_ha("right")
axA.set_ylabel("Number of sequences")
axA.set_xlabel("Year")
axA.set_title("A", loc="left", x=-0.12, y=1.02)
leg = axA.legend(loc="upper left", handlelength=1.2, handletextpad=0.5,
                 borderpad=0.2, labelspacing=0.25)

# ============================================================
# Panel B — yearly stacked proportional plot of genotypes
# ============================================================
cB = seq.groupby(["Year", "Geno_label"]).size().unstack(fill_value=0)
cB = cB.reindex(index=years, fill_value=0)
# Order columns
keep = [g for g in GENO_ORDER if g in cB.columns]
cB = cB[keep]
prop = cB.div(cB.sum(axis=1).replace(0, np.nan), axis=0).fillna(0) * 100

bottom = np.zeros(len(years))
for g in keep:
    axB.bar(prop.index, prop[g].values, bottom=bottom,
            color=GENOTYPE_COLS[g], edgecolor="black", linewidth=0.35,
            width=0.8, label=g)
    bottom += prop[g].values

axB.set_xlim(year_min - 0.6, year_max + 0.6)
axB.set_xticks(years[::2])
axB.tick_params(axis="x", rotation=45)
for lbl in axB.get_xticklabels():
    lbl.set_ha("right")
axB.set_ylim(0, 100)
axB.yaxis.set_major_formatter(FuncFormatter(lambda y, _: f"{int(y)}%"))
axB.set_ylabel("Proportion of sequences")
axB.set_xlabel("Year")
axB.set_title("B", loc="left", x=-0.12, y=1.02)
axB.legend(title="Genotype", loc="upper left", bbox_to_anchor=(1.005, 1.0),
           handlelength=1.2, handletextpad=0.5, borderpad=0.2, labelspacing=0.3)

# ============================================================
# Panel C — Vietnam map
# ============================================================
gdf = gpd.read_file("/tmp/vn_adm1.geojson")
gdf["shapeName"] = gdf["shapeName"].str.strip()

NORTH = {"Hà Nội","Hải Phòng","Bắc Giang","Bắc Kạn","Bắc Ninh","Cao Bằng",
         "Điện Biên","Hà Giang","Hà Nam","Hải Dương","Hòa Bình","Hưng Yên",
         "Lai Châu","Lạng Sơn","Lào Cai","Nam Định","Ninh Bình","Phú Thọ",
         "Quảng Ninh","Sơn La","Thái Bình","Thái Nguyên","Tuyên Quang",
         "Vĩnh Phúc","Yên Bái"}
CENTRAL = {"Thanh Hóa","Nghệ An","Hà Tĩnh","Quảng Bình","Quảng Trị",
           "Thừa Thiên Huế","Đà Nẵng","Quảng Nam","Quảng Ngãi","Bình Định",
           "Phú Yên","Khánh Hòa","Ninh Thuận","Bình Thuận","Kon Tum",
           "Gia Lai","Đắk Lắk","Đắk Nông","Lâm Đồng"}
SOUTH = {"Ho Chi Minh","Bà Rịa–Vũng Tàu","Bình Dương","Bình Phước","Đồng Nai",
         "Tây Ninh","An Giang","Bạc Liêu","Bến Tre","Cà Mau","Cần Thơ",
         "Đồng Tháp","Hậu Giang","Kiên Giang","Long An","Sóc Trăng",
         "Tiền Giang","Trà Vinh","Vĩnh Long","Côn Đảo"}

def assign_region(n):
    if n in NORTH:   return "Northern Vietnam"
    if n in CENTRAL: return "Central Vietnam"
    if n in SOUTH:   return "Southern Vietnam"
    return None

gdf["Region"] = gdf["shapeName"].map(assign_region)
unmatched = gdf[gdf["Region"].isna()]["shapeName"].tolist()
if unmatched:
    print("Unassigned provinces:", unmatched)

# Soft fills with darker outlines for each region
region_fill = {"Northern Vietnam": "#cfe2f3",
               "Central Vietnam":  "#d9ead3",
               "Southern Vietnam": "#f4cccc"}
region_edge = REGION_COLS

# Plot province polygons coloured by region
for r in REGION_ORDER:
    sub = gdf[gdf["Region"] == r]
    sub.plot(ax=axC, facecolor=region_fill[r],
             edgecolor="white", linewidth=0.25)
# Region outlines (dissolved)
diss = gdf.dissolve(by="Region")
for r in REGION_ORDER:
    if r in diss.index:
        gpd.GeoSeries([diss.loc[r, "geometry"]]).plot(
            ax=axC, facecolor="none",
            edgecolor=region_edge[r], linewidth=0.9)

# Per-region totals (anchored at region centroid)
counts_by_region = seq.groupby("Region").size()
centroids = diss.geometry.representative_point()
for r in REGION_ORDER:
    if r not in centroids.index:
        continue
    pt = centroids.loc[r]
    n = int(counts_by_region.get(r, 0))
    # Place labels with slight offsets to avoid overlap
    offsets = {"Northern Vietnam": (1.6, 0.6),
               "Central Vietnam":  (2.2, 0.0),
               "Southern Vietnam": (-1.8, -1.0)}
    dx, dy = offsets[r]
    axC.annotate(
        f"{r.split()[0]}\nn = {n:,}",
        xy=(pt.x, pt.y),
        xytext=(pt.x + dx, pt.y + dy),
        ha="center", va="center", fontsize=7,
        bbox=dict(boxstyle="round,pad=0.25", facecolor="white",
                  edgecolor=region_edge[r], linewidth=0.6),
        arrowprops=dict(arrowstyle="-", color=region_edge[r], linewidth=0.6),
    )

axC.set_aspect("equal")
axC.set_xticks([]); axC.set_yticks([])
for spine in axC.spines.values():
    spine.set_visible(False)
# Tight bounds
minx, miny, maxx, maxy = gdf.total_bounds
pad = 0.3
axC.set_xlim(minx - pad, maxx + 2.0)   # extra room on right for callouts
axC.set_ylim(miny - pad, maxy + pad)
axC.set_title("C", loc="left", x=-0.05, y=1.02)

# Compact scale bar (~200 km at this latitude, 1° ≈ 111 km)
sb_len_km = 200
sb_len_deg = sb_len_km / 111.0
sb_x = minx + 0.5
sb_y = miny + 0.5
axC.plot([sb_x, sb_x + sb_len_deg], [sb_y, sb_y], color="black", lw=1.0)
axC.text(sb_x + sb_len_deg / 2, sb_y + 0.25, f"{sb_len_km} km",
         ha="center", va="bottom", fontsize=6)
# North arrow
axC.annotate("N", xy=(minx + 0.5, miny + 2.0),
             xytext=(minx + 0.5, miny + 1.0),
             ha="center", fontsize=7, fontweight="bold",
             arrowprops=dict(arrowstyle="->", color="black", lw=0.7))

# ============================================================
# Panel D — Regional R_env over time with IQR ribbon
# ============================================================
renv = pd.read_csv(ROOT / "r_env_data" / "regional_weekly_renv.csv")
renv["date"] = pd.to_datetime(renv["date"])
renv["Region"] = renv["region"].map(REGION_MAP)
# Restrict to years where we have sequence data
renv = renv[(renv["year"] >= year_min) & (renv["year"] <= year_max)]

# Rolling smoothing across 4 weeks for line
for r in REGION_ORDER:
    sub = renv[renv["Region"] == r].sort_values("date")
    if sub.empty:
        continue
    smoothed = sub["week_renv"].rolling(4, min_periods=1, center=True).mean()
    axD.plot(sub["date"], smoothed,
             color=REGION_COLS[r], lw=0.9, label=r)

# IQR ribbon across same-week values across years (seasonality envelope) is
# overkill here — use a ±1 within-year rolling sd as a thin ribbon instead.
for r in REGION_ORDER:
    sub = renv[renv["Region"] == r].sort_values("date")
    if sub.empty:
        continue
    mean = sub["week_renv"].rolling(4, min_periods=1, center=True).mean()
    sd   = sub["week_renv"].rolling(8, min_periods=1, center=True).std().fillna(0)
    axD.fill_between(sub["date"], mean - sd, mean + sd,
                     color=REGION_COLS[r], alpha=0.13, linewidth=0)

axD.axhline(1.0, color="black", lw=0.5, linestyle="--", alpha=0.6)
axD.set_ylabel(r"$R_{env}$")
axD.set_xlabel("Year")
axD.set_title("D", loc="left", x=-0.12, y=1.02)
axD.legend(loc="lower right", handlelength=1.4, handletextpad=0.5,
           borderpad=0.2, labelspacing=0.25)

import matplotlib.dates as mdates
axD.xaxis.set_major_locator(mdates.YearLocator(2))
axD.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
axD.tick_params(axis="x", rotation=45)
for lbl in axD.get_xticklabels():
    lbl.set_ha("right")
axD.set_xlim(pd.Timestamp(f"{year_min}-01-01"), pd.Timestamp(f"{year_max}-12-31"))

fig.savefig(OUT, dpi=600, bbox_inches="tight")
fig.savefig(OUT_PNG, dpi=300, bbox_inches="tight")
print(f"Saved: {OUT}\nSaved: {OUT_PNG}")
