# Dengue Phylogenomic & Phylogeographic Pipeline

Snakemake workflow accompanying **Chapter 1 (Vietnam dengue)**. It takes dengue
sequence data from acquisition through to phylodynamic inference:

1. Data acquisition from GenBank and GISAID
2. Cleaning, filtering, and quality control
3. Serotype and genotype classification (Nextclade)
4. Alignment and gene / whole-genome region extraction
5. Subsampling and ML phylogenetic inference (IQ-TREE)
6. Iterative time-calibration (TreeTime / Augur) and outlier removal
7. Phylogeographic analysis (mugration) and Auspice export
8. Transmission-lineage extraction (Fertree)
9. BEAST phylodynamic and (GLM-)DTA analysis

## Repository layout

```
workflow/
├── Snakefile                     # main workflow (all rules)
├── config/
│   ├── config_dengue.yaml        # pipeline parameters — EDIT before running
│   └── *.yaml                    # conda environment definitions
├── code/                         # R / Python scripts called by rules
├── reference_genomes/            # reference_{serotype}.fasta (+ .gb, see below)
├── genemap/                      # genemap_{serotype}.gff
├── dengue-lineages-workflow/     # Nextclade datasets per serotype
└── data/                         # input data (NOT committed — see below)
```

## Requirements

- [Snakemake](https://snakemake.readthedocs.io/) (`snakemake --use-conda`)
- Conda / Mamba
- IQ-TREE, TreeTime, Augur/Nextstrain, Nextclade
- BEAST (thorney BEAST), BEAGLE, Fertree — for the phylodynamic stages

## Setup

### 1. Input data (not distributed with this repo)

The `data/` directory is intentionally **not** committed:

- **GISAID data cannot be redistributed** under the GISAID Terms of Use.
  Download `merged_gisaid_arbo_*.fasta` / `.tsv` yourself and place them in
  `data/`, matching the filenames in `config/config_dengue.yaml`.
- The geocoded metadata tables `data/all_sequences_vietnam.csv` and
  `data/all_sequences_china.csv` are committed with **GenBank records only**.
  The corresponding GISAID (`EPI_ISL`) rows are kept locally in
  `data/all_sequences_{vietnam,china}_gisaid.csv` (git-ignored). To reproduce
  the full analysis, append those rows to the GenBank tables locally, e.g.:
  `tail -n +2 data/all_sequences_vietnam_gisaid.csv >> data/all_sequences_vietnam.csv`
- GenBank data is acquired automatically by the `acquire_genbank_data` rule.
- `data/number_of_sequences.csv` — subsampling location table referenced by
  `config_dengue.yaml` (`subsampling.location_file`). Provide this file.

### 2. Configure `config/config_dengue.yaml`

Machine-specific paths in the `beast:` and `fertree:` sections are set to
`/path/to/...` placeholders. **Edit these to your own paths** before running
the BEAST stages:

- `beast.beast_jar`, `beast.logcombiner_jar`, `beast.treeannotator_jar`
- `beast.beagle_lib`, `beast.template`
- `fertree.fertree_bin`

### 3. Files you may need to add

Large external inputs are **not** committed (git-ignored) and must be supplied
locally before running the relevant rules:

| Needed by | External input |
|-----------|----------------|
| GISAID stages | `data/merged_gisaid_arbo_*.fasta` / `.tsv` (from gisaid.org) |
| GLM predictor processing (`process_glm_predictors_global`) | `climate_data/` rasters + geojson (~1.7 GB: WorldPop, MODIS NDVI/EVI, aridity, HFP, precipitation) |

All conda environments referenced by the workflow are provided in `config/`
(`alignment`, `beast`, `iqtree`, `treetime`, `python`, `python_env_beast`,
`ncbi_datasets_env`, `nextstrain_all`, `r_env`, `r_env_glm`, `r_env_maps`,
`rust`).

## Running

```bash
# Dry run to check the DAG resolves
snakemake -n --use-conda

# Full run (adjust cores)
snakemake --use-conda --cores 8
```

Targets for the main stages are defined by the aggregate rules near the top of
the `Snakefile` (`rule all`, `run_all_beast`, `run_all_dta`,
`run_glm_dta_complete`, etc.).

## Notes

- `code/` contains ~50 scripts; 21 are wired into the `Snakefile`. A few
  standalone/interactive scripts (`explore_nc.py`,
  `get_dta_traits_and_fasta_for_beast.R`, `plot.trees.R`) still contain
  hard-coded personal paths and are not part of the automated workflow.
