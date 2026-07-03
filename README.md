# Introduction, establishment, and amplification processes shape dengue virus genotype replacement in Vietnam

Phylodynamic and renewal-based analyses decomposing the replacement of the DENV-2 Asian-I genotype (DENV-2V) by the Cosmopolitan genotype (DENV-2II) in Vietnam into three stages: **introduction**, **establishment**, and **amplification**.

---

## Overview

Using densely sampled genomic data, dengue surveillance, environmental suitability, and phylogeographic inference from Vietnam and Southeast Asia (2000–2025), we ask *why* DENV-2II displaced DENV-2V. We decompose lineage success into introduction (human-movement driven), establishment, and amplification (driven by vector presence, environmental suitability, host susceptibility, and intrinsic transmissibility).

**Key findings**

- DENV-2V was introduced **more** frequently than DENV-2II throughout the study period, so replacement was not driven by introduction pressure.
- DENV-2II nonetheless **established** transmission chains more readily (establishment log-odds ratio 2.44, 95% CI 0.92–3.77) and **amplified** to larger lineages once established (pooled amplification ratio 3.27, 95% CI 1.96–4.73).
- Environmental timing did not explain the advantage: in northern Vietnam DENV-2II was introduced under *less* favourable seasonal conditions yet still established more often.
- The residual advantage is consistent with a genotype- or susceptibility-associated process rather than differential seeding or environmental suitability.

---

## Repository structure

```
.
├── Snakefile                     # main Snakemake workflow (all rules)
├── config/
│   ├── config_dengue.yaml        # pipeline parameters — EDIT before running
│   ├── auspice_config.json       # Auspice export config
│   └── *.yaml                    # per-rule conda environment definitions
├── code/                         # R / Python scripts called by the rules
├── reference_genomes/            # reference_{serotype}.fasta / .gb (+ rooting / sylvatic refs)
├── genemap/                      # genemap_{serotype}.gff gene annotations
├── dengue-lineages-workflow/     # Nextclade datasets per serotype (genotype calling)
└── data/                         # input metadata (GenBank tables committed; see Data availability)
```

Large or restricted inputs (GISAID sequences, climate rasters, the `.snakemake`
cache, and all generated `results/`) are **not** tracked — see
[Running the analysis](#running-the-analysis).

---

## Data availability

All genomic data are available on **GenBank**. Accession numbers for every sequence used are listed in this repository. Sequences and metadata for DENV-1 to DENV-4 from Southern and Southeast Asia were downloaded for the collection window **2000-01-01 to 2025-12-31** (accessed 2026-01-04).

The geocoded metadata tables `data/all_sequences_vietnam.csv` and
`data/all_sequences_china.csv` are committed with **GenBank records only**. Any
GISAID (`EPI_ISL`) records used locally are kept in separate, git-ignored files
(`data/all_sequences_{vietnam,china}_gisaid.csv`) and are not redistributed
here, per the GISAID Terms of Use.

Supporting data are drawn from open-access sources:

- **Dengue surveillance** — OpenDengue (Clarke *et al.* 2024), monthly admin-1 case counts.
- **Climate** — ERA5 reanalysis (0.25°), temperature and precipitation; Global Aridity Index & PET Database v3.
- **Demography** — WorldPop (2020) population and density.
- **Habitat / physical geography** — MODIS EVI/NDVI, elevation, Human Footprint Index.

---

## Running the analysis

The pipeline is orchestrated with **Snakemake**. From the repository root:

```bash
nohup env CONDA_SUBDIR=linux-64 snakemake --use-conda --cores 50 [target] --rerun-incomplete > run.log 2>&1 &
```

Do a dry run first to confirm the DAG resolves: `snakemake -n --use-conda`.

### Requirements

- [Snakemake](https://snakemake.readthedocs.io/) with Conda/Mamba (`--use-conda` builds the per-rule environments in `config/`)
- Core tools pulled in by those environments: IQ-TREE, TreeTime, Augur/Nextstrain, Nextclade
- For the phylodynamic stages: (thorney) BEAST + BEAGLE, and Fertree (Rust) — see below

### Setup

1. **External inputs** (git-ignored — supply locally):

   | Needed by | External input |
   |-----------|----------------|
   | GISAID stages | `data/merged_gisaid_arbo_*.fasta` / `.tsv` (from gisaid.org) |
   | Subsampling | `data/number_of_sequences.csv` (location table; `subsampling.location_file`) |
   | GLM predictors (`process_glm_predictors_global`) | `climate_data/` rasters + geojson (~1.7 GB: WorldPop, MODIS NDVI/EVI, aridity, HFP, precipitation) |

   GenBank sequence data is downloaded automatically by the `acquire_genbank_data` rule. To reproduce the full metadata locally, append the GISAID rows back onto the GenBank tables, e.g.:
   ```bash
   tail -n +2 data/all_sequences_vietnam_gisaid.csv >> data/all_sequences_vietnam.csv
   ```

2. **Machine-specific paths** in `config/config_dengue.yaml` are set to `/path/to/...` placeholders — edit before running the BEAST stages: `beast.beast_jar`, `beast.logcombiner_jar`, `beast.treeannotator_jar`, `beast.beagle_lib`, `beast.template`, and `fertree.fertree_bin`.

### Pipeline stages

Run end-to-end, or target a stage via its aggregate rule (`[target]` above):

1. **Data acquisition** — GenBank (`acquire_genbank_data`) and GISAID intake
2. **Cleaning & QC** — filtering, host/date filters, deduplication
3. **Classification** — serotype split and Nextclade genotype assignment
4. **Alignment** — per-serotype alignment; E-gene and whole-genome extraction
5. **Subsampling & ML trees** — even subsampling then IQ-TREE (`rule all`)
6. **Time calibration** — iterative TreeTime/Augur refinement with outlier removal
7. **Phylogeography** — mugration (country/state/continent) and Auspice export
8. **Transmission lineages** — Fertree extraction (`run_all_fertree_posterior`)
9. **BEAST phylodynamics** — per-genotype runs + post-processing (`run_all_beast`, `process_all_beast`)
10. **DTA / GLM-DTA** — discrete trait & GLM phylogeography (`run_all_dta`, `run_glm_dta_complete`)

---

## Key outputs

- Reconstructed south-to-north dispersal structure and source attribution (Figure 2, Supplementary Figure 2).
- Genotype-specific dispersal predictors (Figure 2D).
- Establishment vs permutation null, per-introduction expansion, and introduction timing (Figure 3).
- Renewal-model establishment/amplification decomposition (Figure 4).
- Robustness figures: MCC trees, posterior-tree contrast, establishment-definition sensitivity, temporal robustness, differential-sampling sensitivity (Supplementary Figures 3–10).

---

## Contact

Rhys P.D. Inward — Department of Biology & Pandemic Sciences Institute, University of Oxford.

Please open an issue for questions about reproducing the analyses.
