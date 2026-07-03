"""
DTA XML Parser for BEAST Discrete Trait Analysis with Empirical Tree Distribution

Generates BEAST XML with:
- Empirical tree distribution (samples over posterior trees)
- Asymmetric CTMC with BSSVS for discrete trait (location)
- Markov jumps with complete history logging
- Location assignment: State-level for Vietnam and China, Country-level elsewhere

The trees_file (combined .trees from LogCombiner) is referenced by BEAST at runtime
via the empiricalTreeDistributionModel fileName attribute. The path in the XML
must be correct relative to where BEAST is executed.

Usage:
    python xml_parser_dta.py \
        -t lineage_1I_combined.trees \
        -m filtered_infoTbl_pruned.csv \
        -o lineage_1I_dta \
        -p template_dta.j2 \
        -c 10000000 \
        -l 1000 \
        --seed 12345 \
        -f output.xml
"""

import re
import sys
import csv
import random
import os
import argparse
from collections import OrderedDict
from jinja2 import Environment, FileSystemLoader


# ============================================================================
# Countries where we use state/province level instead of country level
# ============================================================================
STATE_LEVEL_COUNTRIES = {"Vietnam", "Viet Nam", "Viet_Nam", "China"}


def normalize_country(country):
    """Normalize country name for comparison."""
    return country.replace("_", " ").strip()


def get_location(row):
    """
    Determine location for a taxon based on country.
    
    For Vietnam and China: use State column (sub-national level)
    For all other countries: use Country column
    """
    country = row.get("Country", "").strip()
    state = row.get("State", "").strip()
    
    country_normalized = normalize_country(country)
    
    if country_normalized in STATE_LEVEL_COUNTRIES:
        if state and state != "NA" and state != "":
            location = state
        else:
            location = country
    else:
        location = country
    
    # Replace spaces with underscores for BEAST compatibility
    location = location.replace(" ", "_")
    
    return location


def load_metadata(metadata_path):
    """
    Load metadata CSV and build a lookup dict: taxon_name -> location.
    """
    location_map = {}
    
    with open(metadata_path, 'r') as f:
        reader = csv.DictReader(f)
        for row in reader:
            name = row.get("name", "").strip()
            if not name:
                continue
            location = get_location(row)
            location_map[name] = location
    
    return location_map

def parse_trees_file_taxa(trees_path):
    """
    Parse taxa from a BEAST/LogCombiner .trees file (NEXUS format).
    
    Returns list of taxon ID strings extracted from the Translate block
    or Taxlabels block.
    """
    with open(trees_path, 'r') as f:
        # Read enough to get the taxa - don't read entire huge file
        header_lines = []
        for line in f:
            header_lines.append(line)
            # Stop after we've seen the first tree line
            if line.strip().startswith("tree ") or line.strip().startswith("Tree "):
                break
            # Safety: don't read more than 100k lines of header
            if len(header_lines) > 100000:
                break
    
    header_text = "".join(header_lines)
    
    # Try to parse from Translate block first (most common in .trees files)
    translate_match = re.search(r'Translate\s+(.+?);', header_text, re.DOTALL | re.IGNORECASE)
    if translate_match:
        translate_text = translate_match.group(1)
        taxlabels = []
        for line in translate_text.strip().split('\n'):
            line = line.strip().rstrip(',')
            if not line:
                continue
            parts = line.split(None, 1)
            if len(parts) == 2:
                taxlabels.append(parts[1].strip().strip("'\""))
        
        if taxlabels:
            print(f"  Parsed {len(taxlabels)} taxa from Translate block.")
            return taxlabels
    
    # Fallback: try Taxlabels block
    taxa_block = re.search(r'Begin\s+taxa;(.+?)End;', header_text, re.DOTALL | re.IGNORECASE)
    if taxa_block:
        taxa_text = taxa_block.group(1)
        taxlabels_match = re.search(r'Taxlabels\s+(.+?);', taxa_text, re.DOTALL | re.IGNORECASE)
        if taxlabels_match:
            taxlabels_text = taxlabels_match.group(1)
            taxlabels = [label.strip().strip("'\"") for label in taxlabels_text.strip().split() if label.strip()]
            print(f"  Parsed {len(taxlabels)} taxa from Taxlabels block.")
            return taxlabels
    
    raise ValueError("Could not parse taxa from trees file. No Translate or Taxlabels block found.")


def build_taxa_with_locations(taxlabels, location_map):
    """
    Build taxa list with dates and locations.
    """
    taxa = []
    locations_set = set()
    missing_locations = []
    
    for taxon_id in taxlabels:
        # Extract date from taxon ID (last pipe-delimited field)
        parts = taxon_id.split('|')
        if len(parts) < 7:
            raise ValueError(f"Taxon '{taxon_id}' does not have enough fields (expected >=7, got {len(parts)}).")
        date_value = parts[-1]
        
        # Look up location
        if taxon_id in location_map:
            location = location_map[taxon_id]
        else:
            missing_locations.append(taxon_id)
            # Fallback: extract country from taxon ID
            location = parts[1].replace(" ", "_") if len(parts) > 1 else "Unknown"
        
        locations_set.add(location)
        taxa.append({
            'id': taxon_id,
            'date': date_value,
            'location': location
        })
    
    if missing_locations:
        print(f"WARNING: {len(missing_locations)} taxa not found in metadata, used taxon ID fallback.")
        for m in missing_locations[:10]:
            print(f"  - {m}")
        if len(missing_locations) > 10:
            print(f"  ... and {len(missing_locations) - 10} more")
    
    # Sort locations alphabetically for consistent ordering
    locations = sorted(locations_set)
    
    return taxa, locations


def build_count_matrix(n_locations):
    """
    Build the Markov jumps count matrix string.
    N x N matrix: diagonal = 0.0, off-diagonal = 1.0, flattened row-wise.
    """
    values = []
    for i in range(n_locations):
        for j in range(n_locations):
            if i == j:
                values.append("0.0")
            else:
                values.append("1.0")
    return " ".join(values)


def render_template(template_path, output_path, context):
    """Render the Jinja2 template with the provided context."""
    env = Environment(
        loader=FileSystemLoader(searchpath=os.path.dirname(template_path)),
        trim_blocks=True,
        lstrip_blocks=True
    )
    
    template_name = os.path.basename(template_path)
    template = env.get_template(template_name)
    rendered_xml = template.render(context)
    
    with open(output_path, 'w') as f:
        f.write(rendered_xml)
    
    print(f"DTA XML written to '{output_path}'.")


def main():
    parser = argparse.ArgumentParser(
        description='Generate BEAST DTA XML with empirical tree distribution.'
    )
    parser.add_argument('-t', '--trees', required=True,
                        help='Path to combined .trees file from LogCombiner.')
    parser.add_argument('-m', '--metadata', required=True,
                        help='Path to the metadata CSV with Country and State columns.')
    parser.add_argument('-o', '--output_stem', required=True,
                        help='Output stem for generated files (used in log/tree filenames).')
    parser.add_argument('-p', '--template', default='template_dta.j2',
                        help='Path to the Jinja2 DTA XML template.')
    parser.add_argument('-c', '--chain_length', type=int, default=10000000,
                        help='Chain length for MCMC (default: 10000000).')
    parser.add_argument('-l', '--log_every', type=int, default=None,
                        help='Logging frequency. Default: chain_length/10000.')
    parser.add_argument('-f', '--filled_xml', default=None,
                        help='Path for the output XML. Default: {output_stem}.xml')
    parser.add_argument('-s', '--seed', type=int, default=None,
                        help='Random seed for MCMC. Default: random.')
    parser.add_argument('--trees_file_in_xml', default=None,
                        help='Path to trees file as it should appear in the XML '
                             '(relative to BEAST working directory). '
                             'Default: same as --trees.')
    parser.add_argument('--state_level_countries', nargs='*', default=None,
                        help='Countries to use state-level resolution (default: Vietnam China).')
    
    args = parser.parse_args()
    
    # Override state-level countries if provided
    global STATE_LEVEL_COUNTRIES
    if args.state_level_countries is not None:
        STATE_LEVEL_COUNTRIES = set(args.state_level_countries)
        print(f"State-level countries: {STATE_LEVEL_COUNTRIES}")
    
    # --- Validate inputs ---
    if not os.path.exists(args.trees):
        print(f"Error: Trees file '{args.trees}' not found.")
        sys.exit(1)
    if not os.path.exists(args.metadata):
        print(f"Error: Metadata file '{args.metadata}' not found.")
        sys.exit(1)
    
    # --- Determine trees file path for XML ---
    # This is the path BEAST will use at runtime to find the trees file.
    # If running BEAST from the same directory, this can be relative.
    trees_file_in_xml = args.trees_file_in_xml if args.trees_file_in_xml else args.trees
    
    # --- Load metadata ---
    print(f"Loading metadata from '{args.metadata}'...")
    location_map = load_metadata(args.metadata)
    print(f"  Loaded locations for {len(location_map)} taxa.")
    
    # --- Parse taxa from trees file ---
    print(f"Parsing taxa from trees file '{args.trees}'...")
    taxlabels = parse_trees_file_taxa(args.trees)
    ntax = len(taxlabels)
    
    # --- Build taxa with locations ---
    taxa, locations = build_taxa_with_locations(taxlabels, location_map)
    n_locations = len(locations)
    n_rates = n_locations * (n_locations - 1)  # Asymmetric: K*(K-1) rates
    
    print(f"\n--- Location Summary ---")
    print(f"  Number of discrete locations: {n_locations}")
    print(f"  Number of asymmetric rates: {n_rates}")
    print(f"  Locations:")
    for loc in locations:
        count = sum(1 for t in taxa if t['location'] == loc)
        print(f"    {loc}: {count} taxa")
    
    # --- Build count matrix for Markov jumps ---
    location_count_matrix = build_count_matrix(n_locations)
    
    # --- Poisson prior mean = K-1 (expected number of non-zero rates) ---
    poisson_prior_mean = float(n_locations - 1)
    
    # --- MCMC parameters ---
    chain_length = args.chain_length
    log_every = args.log_every if args.log_every else chain_length // 10000
    checkpoint_every = chain_length // 10
    checkpoint_final = chain_length // 10
    seed = args.seed if args.seed is not None else random.randint(1, 999999999)
    ntax_div_100 = "{0:.6f}".format(ntax / 100.0)
    
    # --- Output path ---
    filled_xml = args.filled_xml if args.filled_xml else f"{args.output_stem}.xml"
    
    # --- Print summary ---
    print(f"\n--- MCMC Settings ---")
    print(f"  Chain length: {chain_length}")
    print(f"  Log every: {log_every}")
    print(f"  Expected samples: {chain_length // log_every}")
    print(f"  Seed: {seed}")
    print(f"  Poisson prior mean: {poisson_prior_mean}")
    print(f"  Trees file (in XML): {trees_file_in_xml}")
    print(f"  Output stem: {args.output_stem}")
    print(f"  Output XML: {filled_xml}")
    
    # --- Build template context ---
    context = {
        'ntax': ntax,
        'taxa': taxa,
        'trees_file': trees_file_in_xml,
        'locations': locations,
        'n_locations': n_locations,
        'n_rates': n_rates,
        'location_count_matrix': location_count_matrix,
        'poisson_prior_mean': poisson_prior_mean,
        'output_stem': args.output_stem,
        'ntax_div_100': ntax_div_100,
        'chain_length': chain_length,
        'log_every': log_every,
        'checkpoint_every': checkpoint_every,
        'checkpoint_final': checkpoint_final,
        'seed': seed
    }
    
    # --- Render template ---
    try:
        render_template(args.template, filled_xml, context)
    except Exception as e:
        print(f"Error rendering template: {e}")
        sys.exit(1)
    
    print(f"\nDone! Generated DTA XML with {n_locations} locations, "
          f"Markov jumps, and empirical tree distribution ({ntax} taxa, "
          f"{trees_file_in_xml}).")


if __name__ == "__main__":
    main()
