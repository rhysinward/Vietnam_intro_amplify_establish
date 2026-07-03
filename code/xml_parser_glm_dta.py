"""
GLM-DTA XML Parser for BEAST Phylogeographic GLM with Empirical Tree Distribution

Generates BEAST XML with:
- Empirical tree distribution (samples over posterior trees)
- GLM substitution model with BSSVS for predictor selection
- Design matrix from VIF-filtered standardised predictor matrices
- Markov jumps with complete history logging

Reads predictor matrices from the glm_predictors directory produced by
process_glm_predictors.R, filters to VIF-retained predictors, flattens
to BEAST's asymmetric rate ordering, and builds the XML.

IMPORTANT — sampling-effort controls:
    Sample size (origin + destination) is a CONTROL for sampling
    heterogeneity, not a candidate predictor. It must be included in the
    design matrix regardless of the VIF report. The VIF screening is
    computed globally without metadata (see process_glm_predictors.R /
    Snakefile rule process_glm_predictors_global), so `log_sample_size`
    never enters the VIF report and would otherwise be silently dropped.
    It is therefore listed in ALWAYS_INCLUDE_LOCATION and exempted from
    the VIF gate, exactly like the pairwise predictors (distance, border).

Usage:
    python xml_parser_glm_dta.py \
        -t lineage_2II_combined.trees \
        -m filtered_infoTbl_pruned.csv \
        -d results/beast/2II/glm_predictors \
        -o lineage_2II_glm_dta \
        -p template_glm_dta.j2 \
        -c 100000000 \
        -l 10000 \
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
# Constants
# ============================================================================

STATE_LEVEL_COUNTRIES = {"Vietnam", "Viet Nam", "Viet_Nam", "China"}

# Mapping from VIF predictor names to matrix file stems
# Each location-level predictor produces origin + destination matrices
LOCATION_PREDICTOR_MAP = {
    'mean_temp':             ('origin_mean_temp_matrix',     'destination_mean_temp_matrix'),
    'avg_yearly_max_temp':   ('origin_max_temp_matrix',      'destination_max_temp_matrix'),
    'avg_yearly_min_temp':   ('origin_min_temp_matrix',      'destination_min_temp_matrix'),
    'mean_precip':           ('origin_mean_precip_matrix',   'destination_mean_precip_matrix'),
    'avg_yearly_max_precip': ('origin_max_precip_matrix',    'destination_max_precip_matrix'),
    'avg_yearly_min_precip': ('origin_min_precip_matrix',    'destination_min_precip_matrix'),
    'log_population':        ('origin_population_matrix',    'destination_population_matrix'),
    'log_pop_density':       ('origin_pop_density_matrix',   'destination_pop_density_matrix'),
    'log_sample_size':       ('origin_sample_size_matrix',   'destination_sample_size_matrix'),
    'aridity':               ('origin_aridity_matrix',       'destination_aridity_matrix'),
    'ndvi':                  ('origin_ndvi_matrix',          'destination_ndvi_matrix'),
    'evi':                   ('origin_evi_matrix',           'destination_evi_matrix'),
    'hfp':                   ('origin_hfp_matrix',           'destination_hfp_matrix'),
    'mean_elevation':        ('origin_elevation_matrix',     'destination_elevation_matrix'),
    'proportion_below_1700': ('origin_proportion_below_1700_matrix', 'destination_proportion_below_1700_matrix'),
}

# Pairwise predictors (always included, not subject to VIF)
PAIRWISE_PREDICTOR_MAP = {
    'log_distance':      'log_distance_matrix',
    'border_adjacency':  'border_adjacency_matrix',
}

# Location-level predictors that are sampling-effort CONTROLS and must
# ALWAYS be included, regardless of the VIF report (never VIF-screened).
# Sample size is computed per-genotype in subset_glm_predictors.R and never
# enters the (metadata-free) global VIF, so without this exemption it would
# be silently dropped from the design matrix.
ALWAYS_INCLUDE_LOCATION = {'log_sample_size'}


# ============================================================================
# Helper functions (reused from xml_parser_dta.py)
# ============================================================================

def normalize_country(country):
    return country.replace("_", " ").strip()


def get_location(row):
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

    return location.replace(" ", "_")


def load_metadata(metadata_path):
    location_map = {}
    with open(metadata_path, 'r') as f:
        reader = csv.DictReader(f)
        for row in reader:
            name = row.get("name", "").strip()
            if not name:
                continue
            location_map[name] = get_location(row)
    return location_map


def parse_trees_file_taxa(trees_path):
    with open(trees_path, 'r') as f:
        header_lines = []
        for line in f:
            header_lines.append(line)
            if line.strip().startswith("tree ") or line.strip().startswith("Tree "):
                break
            if len(header_lines) > 100000:
                break

    header_text = "".join(header_lines)

    # Try Translate block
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

    # Fallback: Taxlabels block
    taxa_block = re.search(r'Begin\s+taxa;(.+?)End;', header_text, re.DOTALL | re.IGNORECASE)
    if taxa_block:
        taxa_text = taxa_block.group(1)
        taxlabels_match = re.search(r'Taxlabels\s+(.+?);', taxa_text, re.DOTALL | re.IGNORECASE)
        if taxlabels_match:
            taxlabels = [l.strip().strip("'\"") for l in taxlabels_match.group(1).strip().split() if l.strip()]
            print(f"  Parsed {len(taxlabels)} taxa from Taxlabels block.")
            return taxlabels

    raise ValueError("Could not parse taxa from trees file.")


def build_taxa_with_locations(taxlabels, location_map):
    taxa = []
    locations_set = set()
    missing = []

    for taxon_id in taxlabels:
        parts = taxon_id.split('|')
        if len(parts) < 7:
            raise ValueError(f"Taxon '{taxon_id}' has {len(parts)} fields (expected >=7).")
        date_value = parts[-1]

        if taxon_id in location_map:
            location = location_map[taxon_id]
        else:
            missing.append(taxon_id)
            location = parts[1].replace(" ", "_") if len(parts) > 1 else "Unknown"

        locations_set.add(location)
        taxa.append({'id': taxon_id, 'date': date_value, 'location': location})

    if missing:
        print(f"WARNING: {len(missing)} taxa not in metadata, used fallback.")
        for m in missing[:5]:
            print(f"  - {m}")

    locations = sorted(locations_set)
    return taxa, locations


def build_count_matrix(n_locations):
    values = []
    for i in range(n_locations):
        for j in range(n_locations):
            values.append("0.0" if i == j else "1.0")
    return " ".join(values)


# ============================================================================
# GLM-specific functions
# ============================================================================

def load_matrix_csv(filepath, locations):
    """
    Load a CSV matrix file and return as nested list ordered by locations.

    The CSV has row names in the first column and column names in the header.
    Reorders rows and columns to match the provided locations list.
    """
    # Read CSV
    with open(filepath, 'r') as f:
        reader = csv.reader(f)
        header = next(reader)
        col_names = header[1:]  # Skip first column (row names)

        data = {}
        for row in reader:
            row_name = row[0].strip().strip('"')
            values = [float(v) for v in row[1:]]
            data[row_name] = dict(zip(col_names, values))

    # Build matrix in correct location order
    n = len(locations)
    matrix = [[0.0] * n for _ in range(n)]

    for i, loc_i in enumerate(locations):
        for j, loc_j in enumerate(locations):
            # Try with and without quotes in column names
            loc_j_clean = loc_j.strip().strip('"')
            if loc_i in data and loc_j_clean in data[loc_i]:
                matrix[i][j] = data[loc_i][loc_j_clean]
            elif loc_i in data:
                # Try matching with different quote patterns
                matched = False
                for key in data[loc_i]:
                    if key.strip().strip('"') == loc_j_clean:
                        matrix[i][j] = data[loc_i][key]
                        matched = True
                        break
                if not matched:
                    print(f"  WARNING: Missing value for ({loc_i}, {loc_j}) in {filepath}")
                    matrix[i][j] = 0.0
            else:
                print(f"  WARNING: Row '{loc_i}' not found in {filepath}")
                matrix[i][j] = 0.0

    return matrix


def flatten_matrix_to_beast_order(matrix, n_locations):
    """
    Flatten a K×K matrix to BEAST's asymmetric rate ordering.

    BEAST ordering for K*(K-1) rates:
      Upper triangle (row-major): (0,1), (0,2), ..., (1,2), (1,3), ... (K-2,K-1)
      Lower triangle (column-major): (1,0), (2,0), (3,0), ..., (2,1), (3,1), ... (K-1,K-2)
    """
    values = []

    # Upper triangle: row-major, i < j
    for i in range(n_locations):
        for j in range(i + 1, n_locations):
            values.append(matrix[i][j])

    # Lower triangle: column-major, i > j
    for j in range(n_locations):
        for i in range(j + 1, n_locations):
            values.append(matrix[i][j])

    return values


def load_vif_report(predictor_dir):
    """Load VIF report and return set of retained predictor names.

    Note: sampling-effort controls in ALWAYS_INCLUDE_LOCATION are not
    expected to appear here (they are not VIF-screened) and are added to
    the design matrix downstream regardless of this report.
    """
    vif_path = os.path.join(predictor_dir, "vif_report.csv")
    retained = set()
    dropped = set()

    if not os.path.exists(vif_path):
        print(f"  WARNING: VIF report not found at {vif_path}")
        print(f"  Will include all available predictors.")
        return None, None

    with open(vif_path, 'r') as f:
        reader = csv.DictReader(f)
        for row in reader:
            name = row['predictor'].strip().strip('"')
            status = row['status'].strip().strip('"')
            if status == 'retained':
                retained.add(name)
            else:
                dropped.add(name)

    return retained, dropped


def build_predictors(predictor_dir, locations, retained_predictors=None):
    """
    Build the list of GLM predictors from standardised matrix files.

    Returns list of dicts: {id, name, values_str, type, vif_name, forced}

    Predictor inclusion rules:
      - Location-level predictors in ALWAYS_INCLUDE_LOCATION (sample size)
        are ALWAYS included, regardless of the VIF report — they are
        sampling-effort controls, not collinearity-screened candidates.
      - Other location-level predictors are included only if retained by VIF
        (or if retained_predictors is None, i.e. include-all mode).
      - Pairwise predictors (distance, border adjacency) are always included.
    """
    n_locations = len(locations)
    n_rates = n_locations * (n_locations - 1)
    std_dir = os.path.join(predictor_dir, "standardised")
    predictors = []

    if not os.path.exists(std_dir):
        print(f"  ERROR: Standardised directory not found: {std_dir}")
        sys.exit(1)

    # Location-level predictors (origin + destination)
    for vif_name, (origin_stem, dest_stem) in LOCATION_PREDICTOR_MAP.items():
        is_forced = vif_name in ALWAYS_INCLUDE_LOCATION

        # Skip if not retained by VIF — unless it is a forced control.
        if (retained_predictors is not None
                and vif_name not in retained_predictors
                and not is_forced):
            continue

        origin_file = os.path.join(std_dir, f"{origin_stem}_standardised.csv")
        dest_file = os.path.join(std_dir, f"{dest_stem}_standardised.csv")

        missing = [p for p in (origin_file, dest_file) if not os.path.exists(p)]
        if missing:
            if is_forced:
                # A forced control must never disappear silently — this is
                # exactly the failure mode (sample size absent from the GLM)
                # that this exemption exists to prevent.
                bar = "!" * 64
                print(f"  {bar}")
                print(f"  WARNING: forced control '{vif_name}' is missing matrix files")
                for p in missing:
                    print(f"    missing: {p}")
                print(f"  --> '{vif_name}' will be ABSENT from the GLM design matrix.")
                print(f"      Check that subset_glm_predictors.R built and standardised")
                print(f"      the sample-size matrices for this genotype.")
                print(f"  {bar}")
            else:
                for p in missing:
                    print(f"  Skipping {vif_name}: {p} not found")
            continue

        if is_forced:
            print(f"  Including forced control (not VIF-screened): {vif_name}")

        # Load and flatten origin matrix
        origin_mat = load_matrix_csv(origin_file, locations)
        origin_values = flatten_matrix_to_beast_order(origin_mat, n_locations)
        assert len(origin_values) == n_rates, \
            f"Origin {vif_name}: expected {n_rates} values, got {len(origin_values)}"

        origin_id = f"location.{origin_stem}"
        origin_values_str = " ".join(f"{v:.6f}" for v in origin_values)
        predictors.append({
            'id': origin_id,
            'name': f"origin_{vif_name}",
            'values_str': origin_values_str,
            'type': 'origin',
            'vif_name': vif_name,
            'forced': is_forced
        })

        # Load and flatten destination matrix
        dest_mat = load_matrix_csv(dest_file, locations)
        dest_values = flatten_matrix_to_beast_order(dest_mat, n_locations)
        assert len(dest_values) == n_rates, \
            f"Destination {vif_name}: expected {n_rates} values, got {len(dest_values)}"

        dest_id = f"location.{dest_stem}"
        dest_values_str = " ".join(f"{v:.6f}" for v in dest_values)
        predictors.append({
            'id': dest_id,
            'name': f"destination_{vif_name}",
            'values_str': dest_values_str,
            'type': 'destination',
            'vif_name': vif_name,
            'forced': is_forced
        })

    # Pairwise predictors (always included)
    # Binary predictors (border_adjacency) use raw 0/1 values, not standardised
    BINARY_PAIRWISE = {'border_adjacency'}

    for pw_name, pw_stem in PAIRWISE_PREDICTOR_MAP.items():
        if pw_name in BINARY_PAIRWISE:
            # Use raw matrix for binary predictors
            pw_file = os.path.join(predictor_dir, f"{pw_stem}.csv")
        else:
            pw_file = os.path.join(std_dir, f"{pw_stem}_standardised.csv")

        if not os.path.exists(pw_file):
            print(f"  Skipping pairwise {pw_name}: {pw_file} not found")
            continue

        pw_mat = load_matrix_csv(pw_file, locations)
        pw_values = flatten_matrix_to_beast_order(pw_mat, n_locations)
        assert len(pw_values) == n_rates, \
            f"Pairwise {pw_name}: expected {n_rates} values, got {len(pw_values)}"

        pw_id = f"location.{pw_stem}"
        if pw_name in BINARY_PAIRWISE:
            pw_values_str = " ".join(f"{int(v)}" for v in pw_values)
        else:
            pw_values_str = " ".join(f"{v:.6f}" for v in pw_values)
        predictors.append({
            'id': pw_id,
            'name': pw_name,
            'values_str': pw_values_str,
            'type': 'pairwise',
            'vif_name': pw_name,
            'forced': True
        })

    return predictors


# ============================================================================
# Template rendering
# ============================================================================

def render_template(template_path, output_path, context):
    env = Environment(
        loader=FileSystemLoader(searchpath=os.path.dirname(template_path)),
        trim_blocks=True,
        lstrip_blocks=True
    )
    template = env.get_template(os.path.basename(template_path))
    rendered_xml = template.render(context)

    with open(output_path, 'w') as f:
        f.write(rendered_xml)

    print(f"GLM-DTA XML written to '{output_path}'.")


# ============================================================================
# Main
# ============================================================================

def main():
    parser = argparse.ArgumentParser(
        description='Generate BEAST GLM-DTA XML with empirical tree distribution and BSSVS.'
    )
    parser.add_argument('-t', '--trees', required=True,
                        help='Path to combined .trees file from LogCombiner.')
    parser.add_argument('-m', '--metadata', required=True,
                        help='Path to metadata CSV with Country and State columns.')
    parser.add_argument('-d', '--predictor_dir', required=True,
                        help='Directory containing GLM predictor matrices and VIF report.')
    parser.add_argument('-o', '--output_stem', required=True,
                        help='Output stem for generated files.')
    parser.add_argument('-p', '--template', default='template_glm_dta.j2',
                        help='Path to Jinja2 GLM-DTA template.')
    parser.add_argument('-c', '--chain_length', type=int, default=100000000,
                        help='MCMC chain length [default: 100000000].')
    parser.add_argument('-l', '--log_every', type=int, default=10000,
                        help='Logging frequency [default: 10000].')
    parser.add_argument('-f', '--filled_xml', default=None,
                        help='Output XML path. Default: {output_stem}.xml')
    parser.add_argument('-s', '--seed', type=int, default=None,
                        help='Random seed. Default: random.')
    parser.add_argument('--trees_file_in_xml', default=None,
                        help='Trees file path as it appears in XML (relative to BEAST workdir).')
    parser.add_argument('--include_all_predictors', action='store_true', default=False,
                        help='Include all predictors ignoring VIF report.')

    args = parser.parse_args()

    # --- Validate inputs ---
    for path, name in [(args.trees, "Trees"), (args.metadata, "Metadata"),
                        (args.predictor_dir, "Predictor directory")]:
        if not os.path.exists(path):
            print(f"Error: {name} '{path}' not found.")
            sys.exit(1)

    trees_file_in_xml = args.trees_file_in_xml if args.trees_file_in_xml else args.trees
    seed = args.seed if args.seed is not None else random.randint(1, 999999999)
    filled_xml = args.filled_xml if args.filled_xml else f"{args.output_stem}.xml"

    # --- Load metadata ---
    print(f"Loading metadata from '{args.metadata}'...")
    location_map = load_metadata(args.metadata)
    print(f"  Loaded locations for {len(location_map)} taxa.")

    # --- Parse taxa ---
    print(f"Parsing taxa from '{args.trees}'...")
    taxlabels = parse_trees_file_taxa(args.trees)
    ntax = len(taxlabels)

    # --- Build taxa with locations ---
    taxa, locations = build_taxa_with_locations(taxlabels, location_map)
    n_locations = len(locations)
    n_rates = n_locations * (n_locations - 1)

    print(f"\n--- Location Summary ---")
    print(f"  Locations: {n_locations}")
    print(f"  Asymmetric rates: {n_rates}")
    for loc in locations:
        count = sum(1 for t in taxa if t['location'] == loc)
        print(f"    {loc}: {count} taxa")

    # --- Load VIF report ---
    print(f"\n--- Loading GLM predictors from '{args.predictor_dir}' ---")
    print(f"  Forced controls (always included, never VIF-screened): "
          f"{sorted(ALWAYS_INCLUDE_LOCATION)} + {sorted(PAIRWISE_PREDICTOR_MAP)}")
    retained, dropped = load_vif_report(args.predictor_dir)

    if args.include_all_predictors or retained is None:
        print("  Including ALL available predictors.")
        retained_set = None
    else:
        print(f"  VIF retained: {sorted(retained)}")
        if dropped:
            print(f"  VIF dropped: {sorted(dropped)}")
        # Surface clearly that the forced controls are included on top of the
        # VIF-retained set (they are intentionally not in the VIF report).
        forced_not_in_report = sorted(ALWAYS_INCLUDE_LOCATION - retained)
        if forced_not_in_report:
            print(f"  Forced controls added on top of VIF-retained set: "
                  f"{forced_not_in_report}")
        retained_set = retained

    # --- Verify location consistency ---
    locations_file = os.path.join(args.predictor_dir, "locations.txt")
    if os.path.exists(locations_file):
        with open(locations_file) as f:
            predictor_locations = sorted([l.strip() for l in f.readlines() if l.strip()])

        if predictor_locations != locations:
            print(f"\n  WARNING: Location mismatch between trees and predictor matrices!")
            print(f"    Trees locations ({len(locations)}): {locations}")
            print(f"    Predictor locations ({len(predictor_locations)}): {predictor_locations}")
            extra_in_trees = set(locations) - set(predictor_locations)
            extra_in_preds = set(predictor_locations) - set(locations)
            if extra_in_trees:
                print(f"    In trees but not predictors: {extra_in_trees}")
            if extra_in_preds:
                print(f"    In predictors but not trees: {extra_in_preds}")
            print(f"    Using intersection of both sets.")
            locations = sorted(set(locations) & set(predictor_locations))
            n_locations = len(locations)
            n_rates = n_locations * (n_locations - 1)
            # Filter taxa
            taxa = [t for t in taxa if t['location'] in locations]

    # --- Build predictors ---
    predictors = build_predictors(args.predictor_dir, locations, retained_set)
    n_predictors = len(predictors)

    if n_predictors == 0:
        print("ERROR: No predictors loaded. Check predictor directory and VIF report.")
        sys.exit(1)

    # --- Sanity check: sample size MUST be present ---
    # If the sample-size control is missing here, the GLM is no longer
    # controlling for sampling heterogeneity (contra the Methods). Make this
    # impossible to miss in the run log.
    sample_size_names = {f"origin_{n}" for n in ALWAYS_INCLUDE_LOCATION} | \
                        {f"destination_{n}" for n in ALWAYS_INCLUDE_LOCATION}
    present_controls = {p['name'] for p in predictors if p['name'] in sample_size_names}
    missing_controls = sorted(sample_size_names - present_controls)
    if missing_controls:
        bar = "!" * 64
        print(f"\n{bar}")
        print(f"WARNING: expected sampling-effort control(s) absent from design: "
              f"{missing_controls}")
        print(f"The GLM will NOT control for sampling heterogeneity. Investigate "
              f"before running BEAST.")
        print(f"{bar}")

    print(f"\n--- GLM Design Matrix ---")
    print(f"  Total predictors: {n_predictors}")
    print(f"  Rate vector length: {n_rates}")
    for p in predictors:
        tag = 'control' if p.get('forced') else p['type']
        print(f"    [{tag:12s}] {p['name']}")

    # --- Count matrix for Markov jumps ---
    location_count_matrix = build_count_matrix(n_locations)

    # --- BSSVS binomial prior proportion ---
    # p = 1 - 0.5^(1/n_predictors) gives 50% prior mass on zero predictors
    import math
    bssvs_proportion = 1.0 - math.pow(0.5, 1.0 / n_predictors)

    # --- MCMC parameters ---
    chain_length = args.chain_length
    log_every = args.log_every
    checkpoint_every = chain_length // 10
    ntax_div_100 = f"{ntax / 100.0:.6f}"

    print(f"\n--- MCMC Settings ---")
    print(f"  Chain length: {chain_length:,}")
    print(f"  Log every: {log_every:,}")
    print(f"  Expected samples: {chain_length // log_every:,}")
    print(f"  Seed: {seed}")
    print(f"  BSSVS binomial proportion: {bssvs_proportion:.15f}")
    print(f"  Trees file (in XML): {trees_file_in_xml}")
    print(f"  Output: {filled_xml}")

    # --- Build template context ---
    context = {
        'ntax': ntax,
        'taxa': taxa,
        'trees_file': trees_file_in_xml,
        'locations': locations,
        'n_locations': n_locations,
        'n_rates': n_rates,
        'predictors': predictors,
        'n_predictors': n_predictors,
        'location_count_matrix': location_count_matrix,
        'bssvs_proportion': f"{bssvs_proportion:.15f}",
        'output_stem': args.output_stem,
        'ntax_div_100': ntax_div_100,
        'chain_length': chain_length,
        'log_every': log_every,
        'checkpoint_every': checkpoint_every,
        'seed': seed
    }

    # --- Render ---
    try:
        render_template(args.template, filled_xml, context)
    except Exception as e:
        print(f"Error rendering template: {e}")
        import traceback
        traceback.print_exc()
        sys.exit(1)

    print(f"\nDone! GLM-DTA XML with {n_predictors} predictors, "
          f"{n_locations} locations, empirical trees ({ntax} taxa).")


if __name__ == "__main__":
    main()
