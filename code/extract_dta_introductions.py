#!/usr/bin/env python
"""
Extract introduction lineages from BEAST DTA posterior trees.

Adapts the baltic-based state change extraction to:
1. Process multiple posterior trees (not just MCC)
2. Count descendant tips (lineage size) per introduction
3. Output per-posterior-sample results for uncertainty quantification

Authors: Rhys Inward (adapted from Rasmussen/Wilkinson script)
"""

import baltic as bt
import pandas as pd
import numpy as np
import os
import re
import sys
from optparse import OptionParser


def count_descendants(node):
    """Count the number of descendant tips from a node."""
    if node.branchType == 'leaf':
        return 1
    tips = 0
    stack = [node]
    while stack:
        current = stack.pop()
        if current.branchType == 'leaf':
            tips += 1
        else:
            stack.extend(current.children)
    return tips


def count_local_descendants(node, trait, location):
    """
    Count descendant tips that share the same location as the introduction node.
    This gives the 'local lineage size' — how many tips resulted from this
    introduction before the lineage migrated away.
    """
    if node.branchType == 'leaf':
        node_loc = node.traits.get(trait, node.traits.get(trait.lower(), 'UNKNOWN'))
        return 1 if node_loc == location else 0

    local_tips = 0
    stack = [node]
    while stack:
        current = stack.pop()
        if current.branchType == 'leaf':
            node_loc = current.traits.get(trait, current.traits.get(trait.lower(), 'UNKNOWN'))
            if node_loc == location:
                local_tips += 1
        else:
            stack.extend(current.children)
    return local_tips


def extract_introductions(tree, trait, absolute_time):
    tree.traverse_tree()  # compute heights from branch lengths
    tree.setAbsoluteTime(absolute_time)

    events = []

    for k in tree.Objects:
        # Get trait for current node
        if trait in k.traits:
            node_trait = k.traits[trait]
        elif trait.lower() in k.traits:
            node_trait = k.traits[trait.lower()]
        else:
            node_trait = 'UNKNOWN'

        # Get trait for parent
        if k.parent and k.parent.traits:
            if trait in k.parent.traits:
                parent_trait = k.parent.traits[trait]
            elif trait.lower() in k.parent.traits:
                parent_trait = k.parent.traits[trait.lower()]
            else:
                parent_trait = 'UNKNOWN'
        else:
            parent_trait = 'UNKNOWN'

        # State change = introduction
        if node_trait != parent_trait:
            n_descendants = count_descendants(k)
            n_local = count_local_descendants(k, trait, node_trait)

            events.append({
                'event_time': k.absoluteTime,
                'node_height': k.height if hasattr(k, 'height') else None,
                'from_location': parent_trait,
                'to_location': node_trait,
                'lineage_size': n_descendants,
                'local_lineage_size': n_local,
                'is_tip': k.branchType == 'leaf'
            })

    return events


def load_trees_from_nexus(tree_file, burnin_frac=0.1, n_samples=100):
    """
    Load posterior trees from a BEAST NEXUS .trees file.
    Applies burnin and subsamples evenly.
    
    Returns list of (tree_index, baltic_tree) tuples.
    """
    print(f"  Reading trees from: {os.path.basename(tree_file)}")

    # Read all tree strings from the NEXUS file
    # baltic can read individual Newick strings, so we parse the NEXUS ourselves
    with open(tree_file, 'r') as f:
        lines = f.readlines()

    # Find tree lines
    tree_lines = []
    for line in lines:
        stripped = line.strip()
        if stripped.lower().startswith('tree '):
            tree_lines.append(stripped)

    n_total = len(tree_lines)
    print(f"    Found {n_total} trees")

    # Apply burnin
    burnin_n = int(np.ceil(n_total * burnin_frac))
    post_burnin = tree_lines[burnin_n:]
    print(f"    After burnin: {len(post_burnin)} trees")

    # Subsample evenly
    if len(post_burnin) > n_samples:
        indices = np.round(np.linspace(0, len(post_burnin) - 1, n_samples)).astype(int)
        sampled = [(i, post_burnin[idx]) for i, idx in enumerate(indices)]
    else:
        sampled = list(enumerate(post_burnin))

    print(f"    Processing {len(sampled)} sampled trees...")

    # Parse translate block for tip name mapping
    translate_map = parse_translate_block(lines)

    # Parse each tree
    trees = []
    for sample_idx, tree_line in sampled:
        # Extract Newick string from "tree STATE_X = [&R] (...)"
        paren_idx = tree_line.index('(')
        newick = tree_line[paren_idx:]

        try:
            tree = bt.make_tree(newick, verbose=False)
            
            # Apply translate block mapping if needed
            if translate_map:
                for leaf in tree.getExternal():
                    if leaf.name in translate_map:
                        leaf.name = translate_map[leaf.name]
            
            trees.append((sample_idx, tree))
        except Exception as e:
            if sample_idx < 3:
                print(f"      Warning: Failed to parse tree {sample_idx}: {e}")
            continue

    print(f"    Successfully parsed {len(trees)} trees")
    return trees


def parse_translate_block(lines):
    """Parse the NEXUS translate block to map tip numbers to names."""
    translate_map = {}
    in_translate = False

    for line in lines:
        stripped = line.strip()
        if stripped.lower().startswith('translate'):
            in_translate = True
            # Remove the 'translate' keyword
            stripped = re.sub(r'^translate\s*', '', stripped, flags=re.IGNORECASE)

        if in_translate:
            # Parse "number 'name'," pairs
            # Handle both quoted and unquoted names
            pairs = re.findall(r"(\d+)\s+'?([^',;]+)'?\s*[,;]?", stripped)
            for num, name in pairs:
                translate_map[num] = name.strip("'\" ")

            if ';' in stripped:
                in_translate = False

    if translate_map:
        print(f"    Parsed translate block: {len(translate_map)} taxa")
    return translate_map


def main():
    usage = "Usage: %prog [options]"
    parser = OptionParser(usage=usage)

    parser.add_option("-i", "--input", dest="tree_file",
                      help="Input .trees file from BEAST DTA")
    parser.add_option("-m", "--metadata", dest="metadata_file",
                      help="Metadata CSV with 'date' column for absolute time")
    parser.add_option("-o", "--output", dest="out_file", default="dta_introductions.csv",
                      help="Output CSV file [default: %default]")
    parser.add_option("-t", "--trait", dest="trait", default="location.states",
                      help="Trait name for location [default: %default]")
    parser.add_option("-b", "--burnin", dest="burnin", type="float", default=0.1,
                      help="Burnin fraction [default: %default]")
    parser.add_option("-n", "--nsamples", dest="n_samples", type="int", default=100,
                      help="Number of posterior trees to sample [default: %default]")
    parser.add_option("-g", "--genotype", dest="genotype", default="unknown",
                      help="Genotype label for output [default: %default]")

    (options, args) = parser.parse_args()

    if not options.tree_file:
        parser.error("Input tree file is required (-i)")
    if not options.metadata_file:
        parser.error("Metadata file is required (-m)")

    # Get absolute time from metadata
    metadata_df = pd.read_csv(options.metadata_file)
    if 'date' in metadata_df.columns:
        absolute_time = metadata_df['date'].max()
    elif 'decimal_date' in metadata_df.columns:
        absolute_time = metadata_df['decimal_date'].max()
    elif 'num_date' in metadata_df.columns:
        absolute_time = metadata_df['num_date'].max()
    else:
        # Try any column with 'date' in the name
        date_cols = [c for c in metadata_df.columns if 'date' in c.lower()]
        if date_cols:
            absolute_time = pd.to_numeric(metadata_df[date_cols[0]], errors='coerce').max()
        else:
            raise ValueError(f"No date column found. Columns: {list(metadata_df.columns)}")

    print(f"  Absolute time (MRSD): {absolute_time:.4f}")

    # Load posterior trees
    trees = load_trees_from_nexus(
        options.tree_file,
        burnin_frac=options.burnin,
        n_samples=options.n_samples
    )

    # Extract introductions from each posterior tree
    all_events = []

    for sample_idx, tree in trees:
        if (sample_idx + 1) % 25 == 0:
            print(f"      Tree {sample_idx + 1} / {len(trees)}")

        events = extract_introductions(tree, options.trait, absolute_time)

        for ev in events:
            ev['posterior_sample'] = sample_idx
            ev['genotype'] = options.genotype

        all_events.extend(events)

    print(f"    Total introduction events: {len(all_events)}")

    # Save
    df = pd.DataFrame(all_events)
    df.to_csv(options.out_file, index=False)
    print(f"  Output written to: {options.out_file}")

    # Quick summary
    if len(df) > 0:
        print(f"\n  Summary:")
        print(f"    Unique to_locations: {sorted(df['to_location'].unique())}")
        print(f"    Events per posterior sample: {df.groupby('posterior_sample').size().median():.0f} (median)")
        print(f"    Median lineage size: {df['lineage_size'].median():.0f}")
        print(f"    Median local lineage size: {df['local_lineage_size'].median():.0f}")


if __name__ == "__main__":
    main()
