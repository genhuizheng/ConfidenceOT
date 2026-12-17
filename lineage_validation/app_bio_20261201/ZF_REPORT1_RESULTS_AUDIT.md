# Zebrafish heart regeneration, full-cell ConfidenceOT: Report 1, comprehensive results and audit

Date: 2026-12-17.

**Inputs**
- OT run: job 1241553 (commit 1288a64), all cells, 8 treatment units × 2 configurations.
- Exploration: job 1245599 (commit e3877b5), `32_zebrafish_biology.py`.
- Tables and figures: `zf_bio_20261217/tables`, `zf_bio_20261217/figures`.
  - Copied home from TACC `app_bio_20261201/zf_bio_20261217`.
  - Gitignored; the per-cell table stays on TACC.

**Configurations**
- **l5best** (`ranknm256-midrank|none|scale|cos|pca50`) is primary.
- **logcpm** (`logcpm|none|noscale|sqeuc|pca30`) is the sensitivity analysis.
- Both are reported everywhere; neither was chosen by its result.

**What was not done**
- No subsampling.
- No cell, heart or unit was dropped.
- M4-R was not rerun; the ConfidenceOT implementation was not changed.

**Descriptive conventions**
These are declared in the script header and are used only to sort rows; the continuous values are in every table.
- 2-fold abundance change marks emerging / declining.
- A cell type's rejection is "high" or "low" when its Wilson 95% interval excludes the whole side's rejected fraction.
- Fewer than 20 cells counts as "too few cells".
- "Single-heart dominated": one heart holds ≥ 50% of a type's rejected cells.

## 0. Study design, verified against the paper

The source is Hu, Lelek, Spanjaard et al., *Nat Genet* 2022, doi:10.1038/s41588-022-01129-5. The full text was checked on Europe PMC.

| Point | What the source says | Consequence here |
|---|---|---|
| Morphine | "1.5 mg l−1 morphine sulfate for 6 h" after cryoinjury: post-operative analgesia. Hu also included "two morphine-treated and two control hearts from Lelek et al." | "Morphine" is not a drug perturbation of interest. The untreated-vs-morphine contrast is mainly a contrast between experimental cohorts. Lelek et al. (bioRxiv 10.1101/2020.10.01.322560) reported no significant composition change under morphine. |
| IWR-1 | i.p. 25 µl of 10 µM IWR-1 vs DMSO (0.1%); injections at 1 and 2 dpi for 3 dpi, then every 2 days | The intended contrast is IWR-1 vs DMSO hearts. |
| Vehicle hearts | Author library key (Lelek-Greskovic thesis, appendix): DMSO = Hr28 (3 dpi), Hr30 (7 dpi); IWR-1 = Hr29/34/35 (3 dpi), Hr31/32/33 (7 dpi) | The IWR-1 hearts match our IWR1 libraries exactly. The DMSO hearts sit inside our "morphine" arm. That leaves **one vehicle heart per time point**. |
| Chamber libraries | Atrium / ventricle split libraries tested chamber preferences | Ctrl H8a/H8v and untreated 7 dpi Hr6a/6v, Hr7a/7v are chamber libraries. The remaining libraries are whole-heart. |
| Reported IWR-1 effects | Fewer nppc, spock3 and valve fibroblasts and perivascular cells. col11a1a / col12a1a abundance "did not change", but the col12a1a peak moved from 7 to 3 dpi. Larger lesion at 30 dpi. | Section 6 compares these with our data. |

## 1. Units, cells and QC

| unit | source cells | target cells | solver | l5best rejected src / tgt | logcpm rejected src / tgt |
|---|---|---|---|---|---|
| untreated Ctrl→3 dpi | 23,036 | 27,164 | dense | 0.333 / 0.281 | 0.399 / 0.233 |
| untreated 3→7 | 27,164 | 73,827 | blockwise | 0.301 / 0.162 | 0.327 / 0.273 |
| untreated 7→30 | 73,827 | 16,352 | dense | 0.115 / 0.045 | 0.083 / 0.035 |
| morphine Ctrl→3 | 23,036 | 27,850 | dense | 0.627 / 0.468 | 0.690 / 0.463 |
| morphine 3→7 | 27,850 | 14,001 | dense | 0.458 / 0.033 | 0.474 / 0.045 |
| morphine 7→30 | 14,001 | 874 | dense | 0.314 / 0.065 | 0.377 / 0.119 |
| IWR1 Ctrl→3 | 23,036 | 14,648 | dense | 0.702 / 0.410 | 0.794 / 0.468 |
| IWR1 3→7 | 14,648 | 4,323 | dense | 0.427 / 0.049 | 0.474 / 0.050 |

**QC**
- **Production fits:** all 16 converged and none cycled. Where dense ran, it matched blockwise (criterion A).
- **calibration_valid = False on all 16.** The only cause is the warning "held-out M4-R validation fit ended with a terminal warning". The code treats this as expected (calibration.py:249).
- **Four fits fail the M4-R acceptance check:** morphine Ctrl→3 and IWR1 Ctrl→3, both configurations. Their aggregate M4-R acceptance is 0.989–0.9898 against 0.99, so they also carry m4e_inference_valid = False.
- **M4-E is clean on all 16:** no M4-E warnings, monotone curves, c* found by bisection.
- **Flags kept:** all of these flags are kept in every table.
- **Comparators:** gate-free UOT and BOT on the same coordinates, 32 fits. All converged with the gate fully open. UOT total mass is 0.70–0.78; BOT mass is 1.
- **Counts:** integer counts were confirmed in all 9 samples.

## 2. Cell-state census (all cells, `census.tsv`, `census_per_heart.tsv`, `temporal_patterns.tsv`)

Share of cells, %. Ctrl is shared by the three trajectories.

| cell type | Ctrl | untr 3 | untr 7 | untr 30 | morph 3 | morph 7 | morph 30 | IWR1 3 | IWR1 7 |
|---|---|---|---|---|---|---|---|---|---|
| Fibroblasts (col11a1a) | 0.01 | **2.20** | 0.12 | 0.12 | 2.88 | 0.06 | 0 | 3.17 | 0.30 |
| Fibroblasts (col12a1a) | 0.04 | 0.59 | **1.92** | 0.29 | 1.12 | 1.35 | 0 | 2.33 | 1.13 |
| Fibroblasts (nppc) | 0.03 | 0.02 | **1.31** | 0.01 | 0.02 | 0.01 | 0 | 0.05 | 0.07 |
| Fibroblasts (const.) | 5.07 | 6.62 | 7.29 | 4.16 | 5.14 | 7.54 | 10.76 | 3.10 | 9.55 |
| Fibroblasts (cfd) | 0.47 | 0.17 | 1.86 | 0.80 | 0.57 | 0.61 | 0.11 | 0.31 | 0.21 |
| Fibroblasts (cxcl12a) | 0.51 | 0.27 | 1.82 | 1.39 | 0.41 | 0.65 | 0.46 | 0.20 | 0.72 |
| Fibroblasts (spock3) | 0.11 | 0.49 | 0.39 | 0.31 | 0.18 | 0.36 | 0 | 0.20 | 0.09 |
| Fibroblasts (proliferating) | 0 | 0.31 | 0.11 | 0.01 | 0.68 | 0.04 | 0 | 1.04 | 0.25 |
| Valve fibroblasts | 0.94 | 1.60 | 1.99 | 0.89 | 0.48 | 1.27 | 0.23 | 0.19 | 0.35 |
| Perivascular cells | 0.35 | 0.45 | 0.99 | 0.39 | 0.43 | 0.31 | 0 | 0.19 | 0.16 |
| Cardiomyocytes (Ventricle) | 13.70 | 4.72 | 11.58 | 15.69 | 6.79 | 11.33 | 12.81 | 1.10 | 6.20 |
| Cardiomyocytes (Atrium) | 12.97 | 2.16 | 5.32 | 4.32 | 2.67 | 2.52 | 2.29 | 3.48 | 4.21 |
| Cardiomyocytes (ttn.2) | 4.15 | **16.72** | 2.11 | 9.21 | 0.94 | 3.55 | 3.20 | 1.75 | 1.43 |
| Endocardium (Atrium) | 21.58 | 14.79 | 10.62 | 14.77 | 6.05 | 13.33 | 4.00 | 7.78 | 4.51 |
| Endocardium (Ventricle) | 13.54 | 16.07 | 10.65 | 18.79 | 7.79 | 17.58 | 7.44 | 2.54 | 5.25 |
| Epicardium (Atrium / Ventricle) | 0.57 / 0.33 | 2.50 / 0.92 | 1.96 / 2.13 | 2.16 / 0.95 | 0.90 / 1.55 | 1.91 / 2.41 | 1.37 / 0.69 | 2.10 / 1.67 | 1.62 / 2.61 |
| Macrophages | 5.61 | 16.79 | 10.87 | 8.93 | **39.23** | 11.21 | 31.12 | **37.50** | 34.00 |
| Neutrophils | 0.16 | 1.02 | 0.61 | 0.40 | 3.51 | 0.29 | 1.03 | 2.71 | 0.56 |
| Smooth muscle cells | 8.83 | 3.48 | 11.56 | 7.13 | 6.82 | 13.25 | 5.61 | 11.18 | 8.58 |
| T-cells | 3.57 | 1.94 | 3.64 | 3.27 | 3.54 | 1.72 | 8.70 | 4.61 | 8.21 |

**Cells and hearts per sample**

| sample | cells | hearts |
|---|---|---|
| Ctrl | 23,036 | 5 |
| untreated 3 / 7 / 30 dpi | 27,164 / 73,827 / 16,352 | 4 / 10 / 3 |
| morphine 3 / 7 / 30 dpi | 27,850 / 14,001 / 874 | 6 / 3 / 2 |
| IWR1 3 / 7 dpi | 14,648 / 4,323 | 3 / 3 |

**Patterns in the untreated trajectory** (descriptive)
- **col11a1a** is a 3 dpi state: from 0.01% to 2.20%, then 0.12%.
- **col12a1a** peaks at 7 dpi.
- **nppc** is present only at untreated 7 dpi: 966 cells in 8 of 10 hearts. These match the paper's kinetics.
- **ttn.2 (dedifferentiating border-zone) cardiomyocytes** rise to 16.7% at 3 dpi. 85% of them come from one heart (Hr11). They rise again at 30 dpi (9.2%), 83% from Hr3.
- **Macrophages** expand from 5.6% to 16.8% at 3 dpi.

**Cohort differences, not treatment effects**
- Macrophages are 26–41% in every heart of the morphine and Wnt cohorts, the DMSO heart included, against 17% in the untreated cohort.
- nppc cells are nearly absent from the morphine 7 dpi hearts, the DMSO heart Hr30 included.

## 3. Rejection landscape (`rejection_landscape.tsv`; figures `rejection_<treatment>_<config>`)

Untreated trajectory, rejected fraction, l5best / logcpm.
- `+` / `-` mean the Wilson interval lies above / below the side rate.
- Values are blank below 20 cells.
- Side rates (l5best / logcpm):
  - Ctrl→3: source 0.33/0.40, target 0.28/0.23;
  - 3→7: source 0.30/0.33, target 0.16/0.27;
  - 7→30: source 0.11/0.08, target 0.04/0.04.

| cell type | Ctrl→3 src | Ctrl→3 tgt | 3→7 src | 3→7 tgt | 7→30 src | 7→30 tgt |
|---|---|---|---|---|---|---|
| col11a1a fibro | – | **1.00+ / 1.00+** | **0.84+ / 0.88+** | 0.10 / 0.28 | **0.98+ / 0.80+** | 0.05 / 0.00 |
| col12a1a fibro | – | 0.60+ / 0.55+ | 0.11− / 0.26 | 0.22+ / 0.55+ | **0.83+ / 0.79+** | 0.04 / 0.00 |
| nppc fibro | – | – | – | 0.47+ / 0.78+ | 0.25+ / 0.43+ | – |
| const. fibro | 0.31 / 0.49+ | 0.60+ / 0.45+ | 0.50+ / 0.55+ | 0.45+ / 0.54+ | 0.41+ / 0.25+ | 0.06 / 0.03 |
| spock3 fibro | 0.48 / 0.80+ | 0.54+ / 0.36+ | 0.46+ / 0.69+ | 0.34+ / 0.60+ | 0.29+ / 0.27+ | 0.06 / 0.02 |
| cfd fibro | 0.21− / 0.58+ | 0.15− / 0.21 | 0.11− / 0.21 | 0.53+ / 0.66+ | 0.23+ / 0.19+ | 0.00− / 0.00− |
| proliferating fibro | – | 0.93+ / 0.93+ | 0.54+ / 0.71+ | 0.04− / 0.24 | 0.88+ / 0.71+ | – |
| CM Atrium / Ventricle | ≤ 0.11− / ≤ 0.31− | ≤ 0.06− | ≤ 0.15− | ≤ 0.13− | ≤ 0.03− | 0.00− |
| CM ttn.2 | 0.12− / 0.16− | 0.24− / 0.18− | 0.29 / 0.42+ | 0.04− / 0.10− | 0.03− / 0.06− | 0.32+ / 0.28+ |
| Endocardium (Atrium) | 0.66+ / 0.60+ | 0.21− / 0.07− | 0.31 / 0.29− | 0.20+ / 0.23− | 0.08− / 0.01− | 0.01− / 0.00− |
| Smooth muscle | 0.62+ / 0.68+ | 0.04− / 0.09− | 0.04− / 0.09− | 0.27+ / 0.45+ | 0.08− / 0.05− | 0.02− / 0.01− |
| Macrophages | 0.10− / 0.30− | 0.44+ / 0.40+ | 0.37+ / 0.24− | 0.06− / 0.15− | 0.07− / 0.06− | 0.03− / 0.03 |
| Neutrophils | 0.00− / 0.82+ | 0.54+ / 0.27 | 0.03− / 0.32 | 0.00− / 0.39+ | 0.10 / 0.08 | 0.00 / 0.02 |
| T-cells, B-cells, monocytes, apnln EC | all low (≤ 0.17) in l5best | | | | | |

**Configuration agreement** (`config_comparison_celltype.tsv`)
- Across 421 (unit, side, type) rows with ≥ 20 cells, the same level ("high" / "low" / side-level) appears in 69.8%.
- The same side of the side average appears in 80.8%.
- Spearman ρ = 0.85 between the two configurations' rejected fractions.
- Disagreements are concentrated in endocardium, perivascular cells, valve fibroblasts and neutrophils. logcpm rejects perivascular and valve fibroblasts more and endocardium less.

## 4. Abundance × correspondence (`joint_dynamics_correspondence.tsv`; figures `joint_untreated_*`)

Untreated, categories that hold in **both** configurations (≥ 20 cells on the relevant side):

| category | transitions and types |
|---|---|
| 1 emerging, target rejected | 3→7: col12a1a, cfd, cxcl12a, nppc, lyve1 EC, myelin, smooth muscle, proliferating cells. 7→30: ttn.2 CM. |
| 2 declining, source rejected | 3→7: col11a1a, proliferating fibroblasts. 7→30: col12a1a, nppc, cfd, perivascular, proliferating fibroblasts. |
| 3 persistent, retained | CM atrium / ventricle (7→30), epicardium atrium, T-cells, B-cells, apnln EC, endocardium (7→30), smooth muscle (7→30) |
| 4 persistent, rejected | const. fibroblasts (3→7 and 7→30), spock3 and mpeg1.1 fibroblasts (3→7 and 7→30), plvapb EC, cxcl12a (7→30), myelin (7→30) |
| 5 emerging, target retained | CM atrium / ventricle (3→7, abundance recovers after 3 dpi), ventricular epicardium (3→7), monocytes (3→7) |

**Configuration-dependent rows**
- Endocardium 3→7: l5best category 4, logcpm category 3.
- Macrophages 3→7: l5best 4, logcpm 3.
- Valve fibroblasts 3→7: l5best 3, logcpm 4.
- ttn.2 CM 3→7: logcpm "declining, source rejected", l5best side-level.

**Technical covariates of rejected vs retained cells within a type** (`retained_vs_rejected_programmes.tsv`; AUC = P(rejected > retained))
- **Rejection that tracks lower depth and higher mitochondrial fraction:**
  - endocardium (3 dpi target: log10 counts AUC 0.06–0.17, mito 0.67–0.81);
  - smooth muscle (0.07–0.14 / 0.77–0.84);
  - const. fibroblasts in l5best (0.29–0.34 / 0.67–0.69).

  For these the rejection is at least partly technical.
- **No depth effect, or deeper rejected cells:**
  - col11a1a at 3→7 (0.51 / 0.53);
  - col12a1a at Ctrl→3 target (0.86–0.92);
  - nppc at 7→30 (0.53–0.71).
- **logcpm** shows the depth effect in const. fibroblasts much less (0.51–0.70). So the depth sensitivity differs between the configurations.

## 5. Retained correspondence and flows (`flows_all_methods.tsv.gz`, `flows_same_type_share.tsv`, `cross_type_retained_flows.tsv`; figures `flow_rowshare_*`, `flow_ratio_*`)

**Three quantities per pair**
- Raw mass.
- Row share: the conditional flow of a source type.
- Column share: the share of a target type's incoming mass.

**Methods compared**
- ConfidenceOT retained block (the asserted support).
- ConfidenceOT on all entries.
- Gate-free UOT.
- Balanced OT.

**Independent expectation**
- Each method is compared with its own composition-aware independent coupling: row mass × column mass / total.
- The resulting ratio is "observed / independent".

**Selected flows, untreated, l5best** (logcpm in brackets where it differs by > 0.05)

| flow | ConfidenceOT retained | gate-free UOT | balanced OT | note |
|---|---|---|---|---|
| col11a1a (3 dpi) → col12a1a (7 dpi), row share | **0.54** [0.51] | 0.29 | 0.28 [0.35] | Only 16% [12%] of col11a1a cells are retained; their mass concentrates on col12a1a. |
| col11a1a → const. fibroblasts, row share | 0.12 | 0.21 | 0.22 | |
| incoming to col12a1a (7 dpi), column share from col11a1a | 0.17 [0.24] | 0.33 | 0.32 [0.40] | BOT / UOT make col11a1a the largest contributor; ConfidenceOT gives const. 0.23 and col12a1a (3 dpi) 0.22. |
| incoming to nppc (7 dpi) from endocardium (atrium + ventricle) | **0.82** [0.85] | 0.67 | 0.63 [0.57] | |
| incoming to nppc from macrophages | **0.02** [0.01] | 0.09 | 0.14 [0.17] | Hu: nppc fibroblasts are endocardial-lineage (LINNAEUS, fli1 Cre). |
| nppc (7 dpi) → endocardium (atrium, 30 dpi), row share | 0.56 [0.44] | 0.51 | 0.53 | Similar under every method. |
| col12a1a (7 dpi) → const. / cxcl12a (30 dpi), row share | 0.29 / 0.16 | 0.20 / 0.06 | 0.15 / 0.04 | Only 17% of col12a1a cells are retained. |
| T-cells → macrophages (Ctrl→3), row share | 0.24 | 0.46 | 0.49 | Driven by macrophage expansion. ConfidenceOT halves it but does not remove it. |
| B-cells → macrophages (Ctrl→3) | 0.23 | 0.44 | 0.47 | Same as T-cells. |
| ttn.2 CM (3 dpi) incoming from Ctrl CM atrium + ventricle + ttn.2 | 0.98 | 0.89 | 0.90 | Same picture under every method. |

**Reading the flows**
- Many retained cross-type flows link labels of the same compartment: CM atrium ↔ ventricle, endocardium atrium ↔ ventricle, epicardium ↔ const. fibroblasts. They are transcriptomic correspondences, not lineage. The coupling is never described as observed lineage or fate.

## 6. Treatment-associated changes (`treatment_composition.tsv`, `treatment_rejection.tsv`, `treatment_flows.tsv`, `treatment_programmes.tsv`, `vehicle_matched_*.tsv`)

**Same step, three treatments** (rejected fraction l5best [logcpm])

| type, side, step | untreated | morphine | IWR1 |
|---|---|---|---|
| col11a1a, 3 dpi target | 1.00 | 0.99 | 0.99 |
| col11a1a, 3→7 source | 0.84 [0.88] | 0.92 [0.95] | 0.92 [0.98] |
| col12a1a, 3 dpi target | 0.60 | 0.74 | 0.57 [0.51] |
| col12a1a, 3→7 source | 0.11 [0.26] | 0.35 [0.56] | 0.31 [0.70] |
| col12a1a, 7→30 source | 0.83 | 0.78 | – (no 30 dpi) |
| macrophages, 3 dpi target | 0.44 | 0.76 | 0.75 |
| macrophages, 3→7 source | 0.37 [0.24] | 0.79 [0.74] | 0.63 [0.62] |
| neutrophils, 3→7 source | 0.03 [0.32] | 0.97 [0.94] | 0.96 [0.95] |
| Ctrl source, all cells | 0.33 | 0.63 | 0.70 |

**What the matched comparison shows**
- **Same Ctrl cells, different rejection:** the identical Ctrl cells are rejected at 0.33, 0.63 and 0.70 depending only on which cohort's 3 dpi they are matched to. Endocardium, perivascular and valve fibroblasts account for most of the rise (IWR1 unit: 0.91–0.99).
- **Cross-cohort units:** the morphine and IWR1 Ctrl→3 units are cross-cohort. They are also the 4 fits whose M4-R acceptance fell short.
- **Reading those differences:** the morphine / IWR1 vs untreated rejection differences are cohort-level and are not read as drug effects.

**IWR-1 vs DMSO hearts** (composition, %, one vehicle heart per time point)

| type | 3 dpi DMSO Hr28 | 3 dpi IWR-1 Hr29 / 34 / 35 | 7 dpi DMSO Hr30 | 7 dpi IWR-1 Hr31 / 32 / 33 |
|---|---|---|---|---|
| col11a1a | 0.21 | 0.44 / 2.36 / 4.49 | 0.18 | 0.06 / 0.07 / 0.97 |
| col12a1a | 0.45 | 1.31 / 1.21 / 3.48 | 3.80 | 0.11 / 1.13 / 2.73 |
| nppc | 0.03 | 0.00 / 0.07 / 0.04 | 0.06 | 0.00 / 0.14 / 0.09 |
| valve fibroblasts | 0.00 | 0.00 / 0.09 / 0.32 | 0.03 | 0.74 / 0.00 / 0.18 |
| perivascular | 0.08 | 0.22 / 0.09 / 0.26 | 0.24 | 0.06 / 0.28 / 0.18 |
| macrophages | 26.2 | 31.4 / 34.6 / 41.4 | 25.6 | 24.3 / 39.7 / 42.1 |

**Against the paper's reported IWR-1 effects**
- **col12a1a:** the IWR-1 hearts lean the way the paper reports for col12a1a (higher at 3 dpi, lower at 7 dpi than the vehicle heart).
- **nppc, valve fibroblasts, perivascular cells:** the reported reductions **cannot be tested here**. These states are already near zero in the DMSO hearts.
- **Sample size:** with one vehicle heart per time point, no treatment comparison is statistically defensible. The paper's reductions may rest on a different comparator set that we cannot reconstruct.

**Possible future cross-treatment OT units** (identified, not run)
- IWR-1 3 dpi vs DMSO Hr28.
- IWR-1 7 dpi vs DMSO Hr30.

Both would be within one experimental cohort. But each vehicle side is a single heart, so they would describe that heart. We do not recommend them before more vehicle hearts exist.

## 7. QC qualifications to carry into any interpretation

1. **Single-heart and chamber dominance.**
   - Ctrl source rejection of endocardium and smooth muscle comes mostly from the chamber libraries H8a/H8v (e.g. 86% of rejected atrial endocardium from H8a).
   - Most 3 dpi ttn.2 CMs come from Hr11; most 30 dpi ttn.2 CMs come from Hr3.
   - col11a1a at 3 dpi: Hr27 holds 53%, but the state is present in 3 of 4 untreated 3 dpi hearts (not Hr11) and in all 9 morphine-arm and IWR-1 3 dpi hearts (7–455 cells each).
2. **Cohort structure.** Untreated, morphine and Wnt hearts come from different experiments. Rejection in cross-cohort units mixes biology with cohort alignment.
3. **Depth and mitochondrial fraction.** These track rejection for endocardium, smooth muscle and (l5best) const. fibroblasts. They do not track it for the transient fibroblast states.
4. **Calibration flags.** These are preserved: calibration_valid False everywhere (M4-R terminal warnings); M4-R acceptance short by ≈ 0.001 in the two Ctrl→3 drug-cohort units.
5. **Gene programmes are descriptive.** They are curated lists (`programme_genes_found.json`), computed from the same RNA, and were not used as validation.
