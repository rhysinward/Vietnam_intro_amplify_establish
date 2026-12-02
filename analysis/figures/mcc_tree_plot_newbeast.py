"""Publication-quality MCC tree plots, baltic aesthetic.

Dudas/Tsui/Hill-style: sparse, high-contrast between focal Vietnam clades
and the background tree, almost no chart furniture, tips as punctuation
rather than decoration.
"""
from __future__ import annotations
from pathlib import Path
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import baltic as bt

ROOT  = Path("/Users/rhysinward/Documents/Chapter_1_Vietnam")
F2DIR = ROOT / "figure_2_data_newbeast"
OUT   = ROOT / "data_for_plots"

# Muted, slightly desaturated palette (Tsui DENV-1 / Hill CHIKV style)
REGION_COL = {                       # canonical REGION_PAL (matches Figs 1–4)
    "Northern_Vietnam": "#80B1D3",
    "Central_Vietnam":  "#8DD3A7",
    "Southern_Vietnam": "#FDB462",
}
VN = set(REGION_COL)
BACKDROP_COL = "#D8D8D8"
INTRO_COL    = "#1A1A2E"

# Font + spine settings
mpl.rcParams.update({
    "font.family": ["Helvetica Neue", "Helvetica",
                    "Source Sans 3", "DejaVu Sans"],
    "font.size":   8.5,
    "font.weight": 400,
    "axes.linewidth": 0.5,
    "axes.edgecolor": "#5A5A5A",
    "xtick.major.width": 0.5,
    "xtick.color": "#3A3A3A",
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
})

GENO_TREES = {
    "DENV-2II": F2DIR / "lineage_2II_glm_dta_MCC.tree",
    "DENV-2V":  F2DIR / "lineage_2V_glm_dta_MCC.tree",
}


def loc(o):
    return o.traits.get("location") if hasattr(o, "traits") else None


def draw_tree(ax, tree, *, x_min=None, x_max=2025, label):
    # x_min=None → use the tree's root TMRCA (with a small left buffer),
    # so the panel shows ancestral lineages all the way back to coalescence.
    if x_min is None:
        root_t = min(k.absoluteTime for k in tree.Objects)
        x_min = int(root_t) - 1
    tree.sortBranches(descending=True)
    tree.drawTree()

    # ---- backdrop: every branch in pale, low-alpha grey -------------------
    tree.plotTree(ax, x_attr=lambda k: k.absoluteTime,
                  width=0.35, colour=BACKDROP_COL, zorder=1,
                  alpha=0.55)
    # No tip dots on the backdrop — keeps the panel quiet

    # ---- focal Vietnam-clade branches -------------------------------------
    # A branch (parent → child) is "within Vietnam" only when BOTH endpoints
    # are in the same VN region.  The introducing edge (parent non-VN,
    # child VN) is left as backdrop grey so the lineage's pre-introduction
    # path is honest about being outside Vietnam.
    for k in tree.Objects:
        l = loc(k)
        parent = k.parent
        if parent is None:
            continue
        ploc = loc(parent)
        within_vn = (l in VN) and (ploc == l)
        # Horizontal branch
        if within_vn:
            col = REGION_COL[l]
            ax.plot([parent.absoluteTime, k.absoluteTime],
                    [k.y, k.y],
                    color=col, linewidth=1.6,
                    solid_capstyle="round", zorder=5)
        # Vertical comb — only saturated when the PARENT is itself in a
        # VN region (i.e. the comb represents a within-VN bifurcation)
        if ploc in VN:
            col = REGION_COL[ploc]
            ax.plot([parent.absoluteTime, parent.absoluteTime],
                    [parent.y, k.y],
                    color=col, linewidth=1.2,
                    zorder=4, solid_capstyle="round")

    # ---- tips: small with thin white stroke -------------------------------
    for k in tree.Objects:
        if not k.is_leaf():
            continue
        l = loc(k)
        if l not in VN:
            continue
        ax.scatter(k.absoluteTime, k.y, s=15,
                   c=REGION_COL[l], linewidths=0.4,
                   edgecolors="white", zorder=6)

    # ---- introduction nodes: short vertical tick on the branch -----------
    intro_x, intro_y = [], []
    for k in tree.Objects:
        if k.is_leaf() or k.parent is None:
            continue
        if loc(k) in VN and loc(k.parent) not in VN:
            intro_x.append(k.absoluteTime)
            intro_y.append(k.y)
    if intro_x:
        ax.scatter(intro_x, intro_y, marker="|", s=42,
                   c=INTRO_COL, linewidths=0.9,
                   alpha=0.85, zorder=8)

    # ---- axes / chrome ----------------------------------------------------
    n_leaves = sum(1 for k in tree.Objects if k.is_leaf())
    ax.set_xlim(x_min, x_max)
    ax.set_ylim(-3, n_leaves + 3)
    ax.set_yticks([])

    # Thin vertical gridlines at decade ticks if the span is large, else
    # 5-year ticks.  Snap the lowest tick to the next multiple below x_min.
    span = x_max - x_min
    step = 10 if span > 30 else 5
    first_tick = int(x_min) - (int(x_min) % step)
    ticks = list(range(first_tick, int(x_max) + 1, step))
    for x in ticks:
        ax.axvline(x, color="#EEEEEE", lw=0.5, zorder=0)
    ax.set_xticks(ticks)
    ax.set_xlabel("Year", fontsize=8.5, color="#3A3A3A",
                  labelpad=2, weight=400)
    ax.tick_params(axis="x", colors="#3A3A3A", labelsize=7.5,
                   length=2.5, pad=2)

    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    ax.spines["bottom"].set_color("#9A9A9A")
    ax.spines["bottom"].set_linewidth(0.5)

    # In-image text removed per "no captions on figures" rule.  Patchwork's
    # A/B tag identifies which tree is which; the genotype assignment lives
    # in the supplement legend.
    _ = label  # parameter kept for API stability


def render_single(label: str, path: Path, out_stem: str):
    """Render one tree as its own square-ish panel — used by Figure 3."""
    fig, ax = plt.subplots(figsize=(5.4, 4.6))
    fig.subplots_adjust(left=0.03, right=0.99, top=0.95, bottom=0.12)
    _load = getattr(bt, "loadNexus", None) or getattr(bt, "load_nexus")
    tree = _load(str(path))
    tree.traverse_tree()
    tree.setAbsoluteTime(max(k.absoluteTime for k in tree.Objects
                             if k.is_leaf()))
    draw_tree(ax, tree, x_min=None, x_max=2025, label=label)
    fig.savefig(OUT / f"{out_stem}.pdf", bbox_inches="tight", pad_inches=0.05)
    fig.savefig(OUT / f"{out_stem}.png", dpi=500,
                bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)


def main():
    # Standalone single-tree PNGs (used as Panels A & B in Figure 3)
    render_single("DENV-2II", F2DIR / "lineage_2II_glm_dta_MCC.tree",
                  "mcc_tree_2II")
    render_single("DENV-2V",  F2DIR / "lineage_2V_glm_dta_MCC.tree",
                  "mcc_tree_2V")

    # Combined preview PDF (kept around for inspection)
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 5.2),
                             gridspec_kw=dict(wspace=0.10,
                                              left=0.03, right=0.99,
                                              top=0.92, bottom=0.10))

    for ax, (label, path) in zip(axes, GENO_TREES.items()):
        _load = getattr(bt, "loadNexus", None) or getattr(bt, "load_nexus")
        tree = _load(str(path))
        tree.traverse_tree()
        tree.setAbsoluteTime(max(k.absoluteTime for k in tree.Objects
                                 if k.is_leaf()))
        draw_tree(ax, tree, x_min=None, x_max=2025, label=label)

    # Compact shared legend at the top (no "Outside Vietnam" — that
    # would promise a glyph we don't actually draw on the trees).
    legend = [
        Line2D([0], [0], marker="o", color="none",
               markerfacecolor=REGION_COL["Northern_Vietnam"],
               markeredgecolor="white", markeredgewidth=0.4,
               markersize=6, label="Northern Vietnam"),
        Line2D([0], [0], marker="o", color="none",
               markerfacecolor=REGION_COL["Central_Vietnam"],
               markeredgecolor="white", markeredgewidth=0.4,
               markersize=6, label="Central Vietnam"),
        Line2D([0], [0], marker="o", color="none",
               markerfacecolor=REGION_COL["Southern_Vietnam"],
               markeredgecolor="white", markeredgewidth=0.4,
               markersize=6, label="Southern Vietnam"),
        Line2D([0], [0], marker="|", color=INTRO_COL,
               markersize=9, markeredgewidth=0.9, linestyle="none",
               label="Introduction into Vietnam"),
    ]
    fig.legend(handles=legend, ncol=4, frameon=False,
               loc="upper center", bbox_to_anchor=(0.5, 0.98),
               fontsize=8, handletextpad=0.4, columnspacing=2.0)

    fig.savefig(OUT / "mcc_trees_combined.pdf", bbox_inches="tight",
                pad_inches=0.05)
    fig.savefig(OUT / "mcc_trees_combined.png", dpi=400,
                bbox_inches="tight", pad_inches=0.05)
    print(f"Saved: {OUT / 'mcc_trees_combined.pdf'}")


if __name__ == "__main__":
    main()
