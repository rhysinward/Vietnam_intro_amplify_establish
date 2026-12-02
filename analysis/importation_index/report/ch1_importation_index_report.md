# Mobility-informed importation index for DENV-2 lineages in Vietnam
### An external triangulation of the Chapter 1 phylogeographic introductions

*Analysis folder:* `analysis_ch1_importation_index/` — self-contained; reads canonical
Chapter 1 inputs, writes nothing outside its own folder. Reproduce with `Rscript run_all.R`.

---

## 1. Data audit

The full machine-checked audit is in [`report/input_audit.md`](input_audit.md); the
manifest is [`derived_data/input_manifest.csv`](../derived_data/input_manifest.csv).
Essential inputs (all present):

| input | source | coverage |
|---|---|---|
| Within-Vietnam passenger flows | `flights_within_vietnam.csv` (IATA-derived, monthly, directional) | 2018-01–2023-11, 22 airports, `totalPassengerVolume`/`nonstopPassengerVolume` (monthly passengers) |
| Region definition | `india_foi_combined_asia.geojson` (`location`) | same polygons as the phylogeography; airports mapped by point-in-polygon |
| Dengue incidence | `dengue_districts_19982020.csv` | 4 sentinel provinces (Ha Noi→North, Khanh Hoa+Dak Lak→Central, Dong Nai→South), monthly, 1998–2021, with per-capita `incidence` |
| Inferred introductions | `posterior_introductions_2{II,V}.tsv` | 1,000 posterior trees; source, destination, lineage, `tmrca`, sampled span/size, taxa |
| Establishment + amplification | `sim_full.rds` | per-lineage renewal `p_estab`, `amp_cond_log10` |
| Environmental suitability | `regional_weekly_renv_population_weighted.csv` | R_env by region |

**Binding limitation — the index window is 2018–2021.** Passenger data begin in 2018 and
incidence ends in 2021, so the importation index (flow × infectious prevalence) is defined
only on the overlap. This window nevertheless contains the manuscript's 2018–2020 DENV-2
introduction surge. Airport mapping assigns 21/22 airports to a region; Con Dao (VCS, an
offshore island) falls outside all polygons and is flagged, not discarded. Incidence is
sentinel-province, used as a per-capita regional proxy. Because lineage frequencies and
introduction assignments both derive from the genomic dataset, this analysis is an external
**mobility-based triangulation**, not fully independent evidence.

## 2. Index definition

For source region *i*, destination *j*, lineage *g* (DENV-2II or DENV-2V), month *t*:

- **Directed regional passenger flow** `P_ijt` = Σ over airport pairs of monthly passengers.
- **Lineage frequency** `p_igt` = fraction of DENV-2 genomes in source *i* that are lineage
  *g*, estimated by a beta-binomial (Jeffreys) smooth of rolling three-month genome counts,
  with a region-level fallback when a region-month has no nearby genomes.
- **Source infectious prevalence** `V_igt = p_igt · Σ_s v_s C_{i,t-s} / N_i`, where `C/N` is
  per-capita incidence and `v_s` is the Chapter 1 renewal generation-interval kernel
  (gamma, mean 16 d, SD 5 d). At monthly resolution the kernel places 0.99 weight on the
  current month, so `V` ≈ current-month per-capita incidence × lineage frequency.
- **Importation index** `M_ijgt = P_ijt · V_igt` — relative mobility-mediated importation
  pressure. Row-normalised (`M̃`, across destinations) and route-standardised versions and
  frequency-driven 95% bounds accompany it in
  [`importation_index_region_lineage_month.csv`](../derived_data/importation_index_region_lineage_month.csv).

The index is **relative**: reported cases undercount infections, so absolute magnitudes are
not interpretable — only contrasts across routes, lineages and time.

## 3. Modelling decisions

- **Introduction counts** (route × lineage × month): negative-binomial GLMs with a
  sequencing-effort term (log destination genomes), seasonal harmonics and a linear trend.
  Ladder M0 (effort+time) → M1 (flow) → M2 (source abundance) → M3 (flow+abundance) →
  M4 (importation index) → M5 (+lineage). Compared by AIC and leave-one-year-out RMSE.
- **Establishment**: the discriminating outcome is the **sampled proxy** (≥2 descendant taxa;
  DENV-2II 0.99 vs DENV-2V 0.34), because the renewal latent-establishment binary saturates
  (~1.0) for both lineages once a lineage is seeded into an endemic region. Logistic
  regression with genotype, log importation index, R_env and destination region; standard
  errors clustered by posterior tree to respect phylogenetic replication.
- **Amplification**: linear model of renewal `amp_cond_log10` among sampled-established
  introductions, cluster-robust by tree.
- Because there are only six directed regional routes, models stay deliberately simple.

## 4. Main findings

1. **Mobility-informed importation pressure reproduces the introductions.** Cumulative
   importation pressure and inferred introductions correlate across the twelve route × lineage
   cells (Spearman ρ = 0.75, p = 0.005); the monthly correspondence is weaker (ρ = 0.39). In
   the count models the importation index has the best out-of-sample performance
   (leave-one-year-out RMSE 324 vs 332 for the effort+time baseline), and source lineage
   abundance carries most of the signal (best AIC), with passenger flow alone barely improving
   on the baseline.
2. **Passenger connectivity and source abundance reproduce the South-to-Central and
   South-to-North direction.** Routes originating in Southern Vietnam account for 49% of
   importation pressure and 39% of introductions; the South↔Central and South↔North air routes
   are the busiest (~18–20 M passengers each over the window).
3. **DENV-2V experienced far more importation opportunity than DENV-2II** — about 2.8× the
   within-Vietnam importation pressure (24,500 vs 8,700) and an order of magnitude more
   introductions — yet established and amplified less.
4. **The DENV-2II establishment advantage survives adjustment for importation opportunity.**
   The sampled-establishment odds ratio for DENV-2II is 437 unadjusted and remains 49 (95% CI
   29–81, p < 0.001) after adjusting for the log importation index; higher importation pressure
   is if anything associated with *lower* sampled establishment (OR 0.34), because DENV-2V
   combined high pressure with low success.
5. **Mobility explains arrival, not amplification.** The importation index does not predict
   post-establishment amplification (coefficient ≈ 0, p = 0.44), whereas genotype does
   (DENV-2II +0.21 log10, p < 0.001).

**Permutation tests** ([`model_outputs/permutation_results.csv`](../model_outputs/permutation_results.csv))
confirm the association is structural: shuffling lineage labels within source-region × month
destroys it (null ρ ≈ 0.13, p = 0.001) and shuffling flow months weakens it (p = 0.006), but
shuffling introduction months within route × lineage × year does not (p = 0.98) — the
correspondence lives at the route × lineage level, not in fine monthly timing, consistent with
the coarse resolution of introduction dates.

## 5. DENV-2V vs DENV-2II

| metric (2018–2021, within-Vietnam) | DENV-2II | DENV-2V |
|---|---|---|
| Importation pressure (index) | 8,657 | 24,514 |
| Expected introductions / tree | 1.5 | 20.3 |
| Sampled establishment rate (all intros into VN) | **0.99** | **0.34** |
| Amplification (log10 cumulative, established) | **3.80** | 3.59 |

DENV-2V dominated within-Vietnam mobility-mediated importation, but DENV-2II converted
introductions into established, amplifying lineages far more efficiently. Importation
opportunity and establishment/amplification success are therefore decoupled.

## 6. Sensitivity analyses

[`tables/table_sensitivity_summary.csv`](../tables/table_sensitivity_summary.csv). The route ×
lineage correlation is 0.75 under total, nonstop and no-kernel (immediate-incidence) index
definitions and in the pre-COVID window; it falls to 0.23 only when the index is row-normalised
(which removes the between-route magnitude that carries the signal). The importation-adjusted
DENV-2II establishment odds ratio stays large and positive throughout (14–417, always ≫ 1).
Lineage-frequency estimators (observed, rolling, beta-binomial, quarterly) are highly
concordant (r = 0.82–1.00), so the smoothing choice does not drive the result. Sparse genomic
coverage (9 region-months with ≥10 genomes) is the main caveat and motivates the smoothing.

## 7. Limitations

- The index window is 2018–2021 (flights ∩ incidence); earlier introductions cannot be
  assessed with mobility.
- Incidence is four sentinel provinces used as a regional per-capita proxy, and is
  all-serotype (serotype composition enters only through the sampled genomes).
- Lineage frequencies and introduction assignments depend on the genomic dataset, so this is
  triangulation, not independent confirmation.
- Genomic coverage is sparse, so monthly lineage frequencies rely on smoothing.
- Introduction dates are coarse, so the analysis supports route-level, not fine monthly,
  correspondence.
- The establishment model uses the sampled proxy because the renewal latent binary saturates
  within-region; effect sizes are large but the odds ratio is inflated by near-separation.

## 8. Recommended placement

**Supplement, with a one-line pointer in the main-text Discussion.** The analysis strengthens
the paper's central decomposition — mobility × source abundance → introduction opportunity;
destination conditions + lineage properties → establishment; renewal dynamics → amplification —
by showing an independent mobility data source reproduces the introduction *routes* while
leaving the DENV-2II establishment/amplification advantage unexplained. It is a triangulation,
not a headline result, and its 2018–2021 window and sentinel-incidence proxy are better suited
to the supplement.

## 9. Draft Results paragraph

> To test whether the inferred introductions reflect human-mobility opportunity rather than
> lineage-specific fitness, we combined observed monthly within-Vietnam passenger movements
> (2018–2021) with source-region lineage abundance to build a mobility-informed importation
> index for each directed regional route and DENV-2 lineage. The index reproduced the inferred
> introductions across routes and lineages (Spearman ρ = 0.75) and, in count models, predicted
> introductions better out of sample than passenger flow or sequencing effort alone; movements
> originating in Southern Vietnam accounted for roughly half of both importation pressure and
> introductions, recovering the observed South-to-Central and South-to-North spread. DENV-2V
> experienced about 2.8-fold greater within-Vietnam importation opportunity than DENV-2II and an
> order of magnitude more introductions, yet DENV-2II established far more often (sampled
> establishment 0.99 vs 0.34) and amplified more. The DENV-2II establishment advantage persisted
> after adjustment for the importation index (odds ratio 49, 95% CI 29–81), and the index did not
> predict post-establishment amplification (p = 0.44) whereas genotype did. Human mobility
> therefore explains where and when DENV-2 lineages arrived, but not their subsequent
> establishment and amplification.

## 10. Draft Methods subsection

> **Mobility-informed importation index.** We aggregated IATA-derived monthly directed passenger
> volumes between Vietnamese airports (2018–2021) to Northern, Central and Southern Vietnam using
> the phylogeographic region polygons (point-in-polygon assignment). For each source region,
> lineage and month we estimated DENV-2 lineage frequency from the genomic dataset with a
> beta-binomial smooth of rolling three-month counts, and combined it with per-capita dengue
> incidence (sentinel provinces) convolved with the renewal generation-interval kernel to obtain
> a relative source infectious prevalence. The importation index for a directed route was the
> product of passenger flow and source infectious prevalence. We related the index to inferred
> introductions (expected counts across 1,000 posterior trees) using rank correlations and
> negative-binomial models adjusted for sequencing effort and season, and to establishment
> (≥2 sampled descendants) and renewal amplification using regressions with genotype, R_env and
> destination region, clustering standard errors by posterior tree. We assessed robustness with
> permutation nulls (≥1,000 each; shuffling lineage labels, introduction months and flow months)
> and sensitivity analyses across passenger-volume, incidence, frequency-estimator, threshold and
> temporal choices. The index is relative; absolute magnitudes are not interpretable.

## 11. Proposed figure legend

> **Figure S| Mobility-informed importation pressure reproduces DENV-2 introduction routes but
> not establishment or amplification.** **A**, Monthly directed passenger flows among Northern,
> Central and Southern Vietnam, 2018–2021. **B**, Cumulative mobility-informed importation
> pressure by route and lineage. **C**, Inferred introductions (expected per posterior tree)
> versus cumulative importation pressure across route × lineage cells (log–log; Spearman ρ = 0.75).
> **D**, DENV-2V and DENV-2II compared on importation pressure, introductions, sampled
> establishment and amplification, each scaled to its maximum. DENV-2V dominates importation and
> introductions; DENV-2II dominates establishment and amplification.

## 12. Main text vs supplement — recommendation

Place the analysis and its four-panel figure in the **Supplement**. Add one Discussion sentence
in the main text: that an independent human-mobility dataset reproduces the introduction routes
yet leaves the DENV-2II establishment and amplification advantage unexplained, reinforcing the
separation of introduction opportunity from post-introduction success.
