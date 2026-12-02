"""Derive Vietnam-bound introduction events from BEAST MCC trees.

Walks each edge of the MCC.  When the parent's most-probable location
(`location`) is NOT a Vietnam region and the child's `location` IS one of
{Southern_Vietnam, Central_Vietnam, Northern_Vietnam}, that edge is recorded
as one inferred introduction event.  Per event we record:

  Genotype     "DENV-2II" / "DENV-2V"
  source       parent location
  target       child location  (Vietnam region)
  tmrca        child-node calendar year (decimal)
  first_seen   earliest tip date among the subtree's Vietnamese descendants
  last_seen    latest   tip date among the subtree's Vietnamese descendants
  ntaxa        # Vietnamese tips below the child node (in the same region)
  persistence_yr  = last_seen - first_seen
  persistence_wk  = 52 * persistence_yr

Writes:
  data_for_plots/mcc_introductions.csv
"""
from __future__ import annotations
import re
import csv
from pathlib import Path
import dendropy

ROOT = Path("/Users/rhysinward/Documents/Chapter_1_Vietnam")
F2DIR = ROOT / "figure_2_data_newbeast"
OUT   = ROOT / "data_for_plots" / "mcc_introductions.csv"

VN_REGIONS = {"Southern_Vietnam", "Central_Vietnam", "Northern_Vietnam"}

GENOTYPE_TREES = {
    "DENV-2II": F2DIR / "lineage_2II_glm_dta_MCC.tree",
    "DENV-2V":  F2DIR / "lineage_2V_glm_dta_MCC.tree",
}

# Tip label pattern:
#   GenBank|Country|State|City|Serotype|YYYY-MM-DD|decimal_year
TIP_DATE_RE = re.compile(r"\|([\d.]+)$")


def tip_decimal_date(label: str) -> float | None:
    m = TIP_DATE_RE.search(label)
    if m:
        try:
            return float(m.group(1))
        except ValueError:
            return None
    return None


def best_location(annotations) -> str | None:
    """Return the most-probable discrete location annotation on a node."""
    # BEAST writes `location="<state>"` (best state) plus a posterior set
    val = annotations.get_value("location")
    return val


def main() -> None:
    rows: list[dict] = []

    for genotype, tree_path in GENOTYPE_TREES.items():
        print(f"[{genotype}] reading {tree_path.name} ...")
        ds = dendropy.DataSet.get(
            path=str(tree_path), schema="nexus",
            extract_comment_metadata=True, preserve_underscores=True,
        )
        tns = ds.taxon_namespaces[0]
        tree = ds.tree_lists[0][0]

        # Most-recent tip date (decimal) = calendar reference for the tree
        tip_dates = [tip_decimal_date(t.taxon.label)
                     for t in tree.leaf_node_iter()]
        tip_dates = [d for d in tip_dates if d is not None]
        if not tip_dates:
            raise RuntimeError(f"No tip dates parsed in {tree_path.name}")
        most_recent = max(tip_dates)
        vn_dates = [tip_decimal_date(t.taxon.label)
                    for t in tree.leaf_node_iter()
                    if best_location(t.annotations) in VN_REGIONS]
        vn_dates = [d for d in vn_dates if d is not None]
        most_recent_vn = max(vn_dates) if vn_dates else most_recent
        print(f"  most-recent tip = {most_recent:.4f} | most-recent VIETNAM tip = {most_recent_vn:.4f} (n={len(vn_dates)})")

        # Cache: for every node, precompute the subtree's tip dates & locations
        # so per-introduction summaries are O(N) overall.
        subtree_tips: dict[int, list[tuple[float, str]]] = {}

        for node in tree.postorder_node_iter():
            if node.is_leaf():
                date = tip_decimal_date(node.taxon.label)
                loc  = best_location(node.annotations) if node.annotations else None
                subtree_tips[id(node)] = [(date, loc)] if date is not None else []
            else:
                acc: list[tuple[float, str]] = []
                for ch in node.child_node_iter():
                    acc.extend(subtree_tips[id(ch)])
                subtree_tips[id(node)] = acc

        # Use the BEAST `height` annotation (age before the most-recent tip)
        # rather than dendropy's `distance_from_tip()`, which doesn't behave
        # correctly on heterochronous time-trees.
        def node_height(n):
            if n.annotations is None:
                return None
            # TreeAnnotator v10.6 writes `height_mean` (with --heights mean) where
            # v1.x wrote a plain `height`. Without this fallback every node returns
            # None and the walk silently yields ZERO introductions.
            for key in ("height", "height_mean", "height_median"):
                v = n.annotations.get_value(key)
                if v is not None:
                    try:
                        return float(v)
                    except (TypeError, ValueError):
                        continue
            return None

        for node in tree.preorder_node_iter():
            parent = node.parent_node
            if parent is None:
                continue
            child_loc  = best_location(node.annotations)
            parent_loc = best_location(parent.annotations)
            if not child_loc or not parent_loc:
                continue
            if child_loc not in VN_REGIONS:
                continue
            if parent_loc in VN_REGIONS and parent_loc == child_loc:
                continue  # within-region branch — not an introduction
            child_height = node_height(node)
            if child_height is None:
                continue
            tmrca = most_recent - child_height

            # Vietnamese descendants in the same region
            tips = [(d, l) for (d, l) in subtree_tips[id(node)]
                    if d is not None and l == child_loc]
            if not tips:
                continue
            first_seen = min(d for d, _ in tips)
            last_seen  = max(d for d, _ in tips)
            ntaxa = len(tips)

            rows.append({
                "Genotype":   genotype,
                "most_recent_tip": round(most_recent, 6),
                "most_recent_vn_tip": round(most_recent_vn, 6),
                "source":     parent_loc,
                "target":     child_loc,
                "tmrca":      round(tmrca, 6),
                "first_seen": round(first_seen, 6),
                "last_seen":  round(last_seen, 6),
                "ntaxa":      ntaxa,
                "persistence_yr": round(max(last_seen - first_seen, 0.0), 6),
                "persistence_wk": round(52.0 * max(last_seen - first_seen, 0.0), 4),
            })

        print(f"  {sum(r['Genotype'] == genotype for r in rows)} introductions")

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"\nWrote {len(rows)} introduction events → {OUT}")


if __name__ == "__main__":
    main()
