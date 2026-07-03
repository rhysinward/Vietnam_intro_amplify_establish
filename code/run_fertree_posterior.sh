#!/usr/bin/env bash
# =========================================================
# run_fertree_posterior.sh
# =========================================================
# Runs fertree across all trees in a .location.history.trees
# file (BEAST DTA posterior). Can extract all transitions or
# filter to specific destination locations (e.g. Vietnam regions).
#
# IMPORTANT:
#   --trait-key must match the BEAST annotation key exactly
#   (e.g. "location.states" for .location.history.trees files)
#
# Usage:
#   bash run_fertree_posterior.sh \
#     --trees <.location.history.trees> \
#     --metadata <infoTbl.csv> \
#     --trait-key <BEAST trait key> \
#     --output <output.tsv> \
#     [--targets A,B,C] \
#     [--spatial-scale region] \
#     [--burnin 0.1] [--thin 200] \
#     [--fertree-bin /path/to/fertree] [--cores 4]
# =========================================================

set -euo pipefail

BURNIN=0.1
THIN=0
FERTREE_BIN="fertree"
SPATIAL_SCALE="region"      # informational only
TRAIT_KEY=""
TARGETS_CSV=""              # empty = no filtering (extract all)
NCORES=1

while [[ $# -gt 0 ]]; do
  case $1 in
    --trees)         TREES_FILE="$2"; shift 2 ;;
    --metadata)      METADATA="$2"; shift 2 ;;
    --trait-key)     TRAIT_KEY="$2"; shift 2 ;;
    --targets)       TARGETS_CSV="$2"; shift 2 ;;
    --spatial-scale) SPATIAL_SCALE="$2"; shift 2 ;;   # only for logging
    --output)        OUTPUT="$2"; shift 2 ;;
    --burnin)        BURNIN="$2"; shift 2 ;;
    --thin)          THIN="$2"; shift 2 ;;
    --fertree-bin)   FERTREE_BIN="$2"; shift 2 ;;
    --cores)         NCORES="$2"; shift 2 ;;
    *) echo "Unknown option: $1" >&2; exit 1 ;;
  esac
done

for var in TREES_FILE METADATA OUTPUT TRAIT_KEY; do
  if [[ -z "${!var:-}" ]]; then
    echo "ERROR: --$(echo "$var" | tr '[:upper:]' '[:lower:]' | tr '_' '-') is required" >&2
    exit 1
  fi
done

echo "[$(date +%H:%M:%S)] Starting fertree posterior extraction"
echo "  Trees file: ${TREES_FILE}"
echo "  Spatial scale (label): ${SPATIAL_SCALE}"
echo "  Trait key (fertree -k): ${TRAIT_KEY}"
if [[ -n "${TARGETS_CSV}" ]]; then
  echo "  Targets (-t): ${TARGETS_CSV}"
else
  echo "  Targets (-t): none (extracting all transitions)"
fi
echo "  Burnin: ${BURNIN}, Thin to: ${THIN} (0 = all)"
echo "  Cores: ${NCORES}"

# ---- Get origin time from metadata ----
ORIGIN_TIME=$(python3 - <<PYEOF
import csv
dates = []
with open("${METADATA}") as f:
    for row in csv.DictReader(f):
        try:
            dates.append(float(row["date"]))
        except (ValueError, KeyError, TypeError):
            pass
if not dates:
    raise SystemExit("No valid numeric 'date' values found in metadata")
print(f"{max(dates):.6f}")
PYEOF
)
echo "  Origin time: ${ORIGIN_TIME}"

# ---- Temp dir ----
TMPDIR=$(mktemp -d)
trap 'rm -rf "${TMPDIR}"' EXIT

# ---- Step 1: Split NEXUS into individual trees ----
echo "[$(date +%H:%M:%S)] Parsing NEXUS file..."

export TREES_FILE TMPDIR BURNIN THIN

python3 << 'PYEOF'
import os, math

trees_file = os.environ["TREES_FILE"]
tmpdir = os.environ["TMPDIR"]
burnin_frac = float(os.environ["BURNIN"])
thin_to = int(os.environ["THIN"])

print(f"  Reading: {trees_file}")

# --- Extract translate block ---
translate_block = ""
in_translate = False
translate_lines = []

with open(trees_file) as f:
    for line in f:
        stripped = line.strip().lower()
        if stripped.startswith("translate"):
            in_translate = True
            translate_lines.append(line.rstrip())
            if ";" in line:
                in_translate = False
            continue
        if in_translate:
            translate_lines.append(line.rstrip())
            if ";" in line:
                in_translate = False

if translate_lines:
    translate_block = "\n".join(translate_lines)
    print(f"  Translate block: {len(translate_lines)} lines")

# --- Extract tree lines ---
tree_strings = []
with open(trees_file) as f:
    for line in f:
        if line.strip().lower().startswith("tree "):
            eq_pos = line.find("= ")
            if eq_pos >= 0:
                tree_str = line[eq_pos + 2:].strip()
                tree_strings.append(tree_str)

n_total = len(tree_strings)
print(f"  Total trees: {n_total}")

if n_total == 0:
    open(os.path.join(tmpdir, "manifest.txt"), "w").close()
    print("  ERROR: No trees found!")
    raise SystemExit(0)

# Burnin
n_burnin = int(math.ceil(n_total * burnin_frac))
post_burnin = tree_strings[n_burnin:]
print(f"  After burnin ({burnin_frac*100:.0f}%): {len(post_burnin)}")

# Thin
if thin_to > 0 and thin_to < len(post_burnin):
    step = len(post_burnin) / thin_to
    sampled = [post_burnin[int(i * step)] for i in range(thin_to)]
    print(f"  Thinned to: {len(sampled)}")
else:
    sampled = post_burnin

# Write individual NEXUS files
with open(os.path.join(tmpdir, "manifest.txt"), "w") as manifest:
    for i, tree_str in enumerate(sampled, start=1):
        path = os.path.join(tmpdir, f"tree_{i:04d}.nexus")
        with open(path, "w") as f:
            f.write("#NEXUS\n\nBegin trees;\n")
            if translate_block:
                f.write(f"    {translate_block}\n")
            f.write(f"    tree STATE_{i} = {tree_str}\n")
            f.write("End;\n")
        manifest.write(path + "\n")

print(f"  Wrote {len(sampled)} tree files")
PYEOF

N_TREES=$(wc -l < "${TMPDIR}/manifest.txt")
echo "[$(date +%H:%M:%S)] Running fertree on ${N_TREES} trees..."

if [[ "${N_TREES}" -eq 0 ]]; then
  echo "  No trees after parsing/burnin; writing placeholder"
  printf "posterior_sample\ttmrca\tlineage_size\tfrom\tto\ttaxa\n" > "${OUTPUT}"
  exit 0
fi

# ---- Optional preflight on first tree (helps catch trait-key issues quickly) ----
FIRST_TREE=$(head -n 1 "${TMPDIR}/manifest.txt")
echo "[$(date +%H:%M:%S)] Preflight fertree check on first tree..."

if [[ -n "${TARGETS_CSV}" ]]; then
  PREVIEW_TARGET="${TARGETS_CSV%%,*}"
  "${FERTREE_BIN}" transmission-lineages \
    -k "${TRAIT_KEY}" \
    -t "${PREVIEW_TARGET}" \
    -o "${ORIGIN_TIME}" \
    -i "${FIRST_TREE}" \
    --taxa -n > "${TMPDIR}/preflight.tsv" 2> "${TMPDIR}/preflight.err" || true
  echo "  Preflight target: ${PREVIEW_TARGET}"
else
  "${FERTREE_BIN}" transmission-lineages \
    -k "${TRAIT_KEY}" \
    -o "${ORIGIN_TIME}" \
    -i "${FIRST_TREE}" \
    --taxa -n > "${TMPDIR}/preflight.tsv" 2> "${TMPDIR}/preflight.err" || true
fi

if [[ -s "${TMPDIR}/preflight.tsv" ]]; then
  echo "  Preflight OK (first few lines):"
  head -n 3 "${TMPDIR}/preflight.tsv" | sed 's/^/    /'
else
  echo "  Preflight returned no rows."
  if [[ -s "${TMPDIR}/preflight.err" ]]; then
    echo "  Preflight stderr:"
    tail -n 20 "${TMPDIR}/preflight.err" | sed 's/^/    /'
  fi
  echo "  (If this persists, check --trait-key; your trees likely use 'location.states')"
fi

# ---- Step 2: Run fertree on each tree ----
run_single_tree() {
  local tree_file="$1"
  local sample_idx="$2"
  local outfile="${TMPDIR}/result_${sample_idx}.tsv"
  local errfile="${TMPDIR}/fertree_${sample_idx}.err"
  local header_written=false

  : > "${outfile}"
  : > "${errfile}"

  # If no targets provided, extract all transitions (target_location = NA)
  if [[ -z "${TARGETS_CSV:-}" ]]; then
    local rawout="${TMPDIR}/raw_${sample_idx}.tsv"
    "${FERTREE_BIN}" transmission-lineages \
      -k "${TRAIT_KEY}" \
      -o "${ORIGIN_TIME}" \
      -i "${tree_file}" \
      --taxa -n > "${rawout}" 2> "${errfile}" || true

    if [[ -s "${rawout}" ]] && [[ $(wc -l < "${rawout}") -gt 1 ]]; then
      awk 'BEGIN{FS=OFS="\t"} NR==1{print "target_location",$0; next} {print "NA",$0}' "${rawout}" > "${outfile}"
      echo "${outfile}"
    fi
    rm -f "${rawout}"
    return 0
  fi

  # Filter to each requested target and combine, while adding target_location column
  IFS=',' read -r -a TARGETS <<< "${TARGETS_CSV}"
  for LOC in "${TARGETS[@]}"; do
    LOC="${LOC#"${LOC%%[![:space:]]*}"}"
    LOC="${LOC%"${LOC##*[![:space:]]}"}"
    [[ -z "${LOC}" ]] && continue

    local safe_loc
    safe_loc=$(echo "${LOC}" | tr ' /' '__')
    local tmpout="${TMPDIR}/tmp_${sample_idx}_${safe_loc}.tsv"

    "${FERTREE_BIN}" transmission-lineages \
      -k "${TRAIT_KEY}" \
      -t "${LOC}" \
      -o "${ORIGIN_TIME}" \
      -i "${tree_file}" \
      --taxa -n > "${tmpout}" 2>> "${errfile}" || true

    if [[ -s "${tmpout}" ]] && [[ $(wc -l < "${tmpout}") -gt 1 ]]; then
      if [[ "${header_written}" == false ]]; then
        # write header once, prepend target_location
        awk -v loc="${LOC}" 'BEGIN{FS=OFS="\t"} NR==1{print "target_location",$0; next} {print loc,$0}' "${tmpout}" > "${outfile}"
        header_written=true
      else
        # append rows only, prepend target_location
        awk -v loc="${LOC}" 'BEGIN{FS=OFS="\t"} NR>1{print loc,$0}' "${tmpout}" >> "${outfile}"
      fi
    fi

    rm -f "${tmpout}"
  done

  if [[ -s "${outfile}" ]] && [[ $(wc -l < "${outfile}") -gt 1 ]]; then
    echo "${outfile}"
  fi
}

export -f run_single_tree
export FERTREE_BIN TRAIT_KEY TARGETS_CSV ORIGIN_TIME TMPDIR

if [[ ${NCORES} -gt 1 ]] && command -v parallel &>/dev/null; then
  echo "  Using GNU parallel with ${NCORES} cores"
  parallel --jobs "${NCORES}" --progress \
    "run_single_tree {} {#}" :::: "${TMPDIR}/manifest.txt" > "${TMPDIR}/completed.txt"
else
  echo "  Running sequentially..."
  : > "${TMPDIR}/completed.txt"
  SAMPLE_IDX=0
  while IFS= read -r tree_file; do
    SAMPLE_IDX=$((SAMPLE_IDX + 1))
    if (( SAMPLE_IDX % 50 == 0 )) || (( SAMPLE_IDX == N_TREES )); then
      echo "  [$(date +%H:%M:%S)] Tree ${SAMPLE_IDX}/${N_TREES}"
    fi
    result=$(run_single_tree "${tree_file}" "${SAMPLE_IDX}")
    [[ -n "${result}" ]] && echo "${result}" >> "${TMPDIR}/completed.txt"
  done < "${TMPDIR}/manifest.txt"
fi

# ---- Step 3: Combine with posterior_sample column ----
echo "[$(date +%H:%M:%S)] Combining results..."

export OUTPUT TMPDIR

python3 << 'PYEOF'
import os, csv, re

tmpdir = os.environ["TMPDIR"]
output = os.environ["OUTPUT"]

completed_path = os.path.join(tmpdir, "completed.txt")
result_files = []
if os.path.exists(completed_path):
    with open(completed_path) as f:
        result_files = [x.strip() for x in f if x.strip() and os.path.exists(x.strip())]

print(f"  Non-empty result files: {len(result_files)}")

header = None
for rf in result_files:
    if os.path.getsize(rf) > 0:
        with open(rf) as f:
            first_line = f.readline().strip()
            if first_line:
                header = first_line.split("\t")
                break

if header is None:
    print("  WARNING: All result files empty — writing placeholder")
    with open(output, "w") as f:
        f.write("posterior_sample\ttarget_location\ttree\tlineage\tntaxa\ttmrca\tptmrca\tsource\tfirst_seen\tlast_seen\ttaxa\n")
    raise SystemExit(0)

n_rows = 0
with open(output, "w", newline="") as outf:
    writer = csv.writer(outf, delimiter="\t")
    writer.writerow(["posterior_sample"] + header)

    for rf in sorted(result_files):
        m = re.search(r"result_(\d+)", os.path.basename(rf))
        sample_idx = int(m.group(1)) if m else None
        with open(rf) as f:
            reader = csv.reader(f, delimiter="\t")
            file_header = next(reader, None)
            if file_header is None:
                continue
            for row in reader:
                writer.writerow([sample_idx] + row)
                n_rows += 1

print(f"  Total events: {n_rows}")
print(f"  Output: {output}")
PYEOF

echo "[$(date +%H:%M:%S)] Done!"
wc -l "${OUTPUT}" | awk '{print "  Total rows: " $1-1}'