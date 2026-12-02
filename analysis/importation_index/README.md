# analysis_ch1_importation_index

A **mobility-informed importation index** for DENV-2 lineages that externally
triangulates the Chapter 1 phylogeographic introductions using observed monthly
within-Vietnam passenger movements.

**Question:** does human mobility (passenger connectivity × source lineage abundance)
reproduce *where and when* DENV-2 lineages arrived — while leaving *their subsequent
establishment and amplification* unexplained?

This analysis is **self-contained and non-destructive**: every script reads canonical
Chapter 1 inputs (flights, region polygons, incidence, inferred introductions, renewal
outcomes) and writes **only** inside this folder. It does not alter or overwrite any
phylogenetic, renewal-equation, figure or manuscript output, and it never uses the
passenger data to redefine the phylogenetic introductions.

## Run

```bash
Rscript run_all.R      # runs 00_input_audit → 10_international_optional in order
```

`00_input_audit.R` stops with a clear error if any essential input is missing (no
invented columns, no outdated substitutes). Configuration (all input paths, the
2018–2021 index window, smoothing and kernel parameters) lives in `config/config.R`.

## Pipeline

| step | script | output |
|---|---|---|
| 0 | `00_input_audit.R` | `report/input_audit.md`, `derived_data/input_manifest.csv` |
| 1 | `01_mobility.R` | airport→region mapping + directed regional flows |
| 2–3 | `02_source_abundance.R` | lineage frequency (smoothed) + infectious prevalence |
| 4 | `03_importation_index.R` | `derived_data/importation_index_region_lineage_month.csv` |
| 5 | `04_align_introductions.R` | introductions aligned to routes, establishment, amplification |
| 6 | `05_descriptive.R` | rank correlations, S→{C,N} shares, DENV-2V vs DENV-2II |
| 7–9 | `06_models.R` | count ladder (M0–M5), establishment, amplification models |
| 10 | `07_permutation.R` | permutation nulls (≥1,000 each) |
| 11 | `08_sensitivity.R` | sensitivity summary |
| — | `09_figures.R` | main 4-panel figure + supplements (PDF + 600-dpi PNG) |
| opt | `10_international_optional.R` | international inbound connectivity (supplement) |

## Key result

Importation pressure reproduces the introductions (Spearman ρ = 0.75) and the
South-origin direction, but DENV-2V had ~2.8× the importation opportunity of DENV-2II
and far more introductions, yet DENV-2II established (0.99 vs 0.34) and amplified more.
The DENV-2II establishment advantage survives adjustment for importation opportunity
(odds ratio 49, 95% CI 29–81); mobility does not predict amplification. See
[`report/ch1_importation_index_report.md`](report/ch1_importation_index_report.md).

## Folders

`config/` `scripts/` `derived_data/` `model_outputs/` `figures_main/`
`figures_supplement/` `tables/` `diagnostics/` `report/`
