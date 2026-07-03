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

---

## Data availability

All genomic data are available on **GenBank**. Accession numbers for every sequence used are listed in this repository. Sequences and metadata for DENV-1 to DENV-4 from Southern and Southeast Asia were downloaded for the collection window **2000-01-01 to 2025-12-31** (accessed 2026-01-04).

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

### Pipeline stages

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
