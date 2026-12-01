# Post-hoc analyses of existing application outputs (2026-11-30)

Recommendation 4.2 of `REVIEW_AND_RECOMMENDATION.md`. No OT was fitted. Everything here is post hoc, reported beside the
frozen readouts and never instead of them. Best preprocessing (`ranknm256-midrank|none|scale|cos|pca50`), M4-E.

- **Code:** `lineage_validation/app_search_20261117/11_posthoc_baselines.py` (TACC job 1184411, commit 108c461) and
  `12_flag_sensitivity.py` (local).
- **Tables:** `results/app_search_20261117/posthoc_20261130/` (gitignored):
  - `coords_check.tsv`, `knn_identity.tsv`, `knn_fate_larry.tsv`, `knn_sisters.tsv`;
  - `depth_quartiles.tsv`, `depth_stratified_contrasts.tsv`;
  - `flag_sensitivity.tsv`.

## 0. The OT's own coordinates were rebuilt exactly

- 38 / 38 units (Kang 9, zebrafish 9, SPLINTR 16, LARRY in vitro 4) reproduce the run's `cost_max x cost_scale` and
  `cost_median` to a relative difference of at most 5e-6.
- The kNN baselines below therefore use the same geometry the OT used. They are gate-free and entropy-free.

## 1. kNN baselines in the OT geometry

### Identity (share of matches to the same cell type)

| Data set | 1-NN, all source cells | 1-NN, retained -> retained | OT, retained block | OT, whole plan | Independence |
|---|---|---|---|---|---|
| Kang (8 donors + pooled) | 0.72-0.93 | 0.72-0.94 | 0.67-0.84 | 0.61-0.81 | 0.21-0.42 |
| Zebrafish (9 units) | 0.75-0.85 | 0.79-0.91 | 0.59-0.72 | 0.18-0.54 | 0.09-0.15 |

- In every unit the 1-NN match keeps identity better than the OT coupling.
- The entropic coupling spreads mass, and the rejected rows are diffuse, which lowers the whole-plan value.
- **Reading:** identity preservation is a property of the geometry. It is not evidence for OT.

### LARRY in vitro, Neu vs Mono fate

The scored cells are the same as in `fate.tsv`. kNN-50 uses Neu + Mono target cells.

| Unit | Cells | OT AUROC / Spearman | kNN-50 (all targets) AUROC / Spearman |
|---|---|---|---|
| LSK d2->d4 (flagged) | 108 | 0.78 / 0.35 | 0.89 / 0.54 |
| LSK d2->d6 | 128 | 0.70 / 0.33 | 0.62 / 0.18 |
| LK d2->d4 | 317 | 0.78 / 0.49 | 0.71 / 0.41 |
| LK d2->d6 (flagged) | 18 | 0.67 / 0.23 | 0.70 / 0.27 |

- Mixed: OT is better in the two calibration-valid units, kNN is better in one flagged unit.
- **Reading:** fate prediction by the coupling is comparable to kNN in the same geometry, not clearly better.

### Sisters (exact relatives)

Scored cells: retained source cells with at least 1 retained sister.

| Data set | OT top-10 hit | kNN-10 top-10 hit | OT ratio median / mean | kNN-10 ratio median / mean |
|---|---|---|---|---|
| LARRY in vitro (4) | 0.003-0.018 | 0.004-0.029 | 0.50-0.76 / 1.02-3.06 | 0 / 0.36-8.0 |
| SPLINTR (16) | 0.032-0.117 | 0.039-0.104 | 0.31-0.78 / 0.83-1.43 | 0 / 0.31-1.67 |

- The coupling and plain kNN recover relatives equally rarely.
- **Reading:** no cell-level relative recovery beyond expression similarity, by either method.

## 2. Rejection by sequencing depth

Median over units of the rejected share by within-side quartile of log total counts (Q1 shallow -> Q4 deep):

| Data set | Source Q1 -> Q4 | Target Q1 -> Q4 |
|---|---|---|
| Kang | 0.04 / 0.03 / 0.05 / 0.06 | 0.05 / 0.04 / 0.04 / 0.04 |
| C. elegans | 0.31 / 0.33 / 0.28 / 0.34 | 0.16 / 0.16 / 0.17 / 0.19 |
| sciPlex2 | 0.04 / 0.16 / 0.20 / 0.10 | 0.03 / 0.11 / 0.07 / 0.01 |
| Schiebinger | 0.85 / 0.77 / 0.63 / 0.48 | 0.32 / 0.24 / 0.15 / 0.10 |
| Pancreas | 0.32 / 0.17 / 0.31 / 0.07 | 0.18 / 0.20 / 0.12 / 0.03 |
| LARRY in vitro | 0.68 / 0.65 / 0.46 / 0.27 | 0.48 / 0.40 / 0.26 / 0.10 |
| LARRY in vivo | 0.94 / 0.95 / 0.96 / 0.85 | 0.77 / 0.72 / 0.58 / 0.08 |
| SPLINTR | 0.60 / 0.83 / 0.91 / 0.95 | 0.35 / 0.21 / 0.15 / 0.18 |
| Zebrafish | 0.49 / 0.51 / 0.47 / 0.29 | 0.13 / 0.11 / 0.07 / 0.13 |

- Rejection is depth-neutral in Kang and C. elegans.
- It falls steeply with depth in Schiebinger, LARRY in vitro and pancreas (shallow cells rejected), and rises with
  depth on the SPLINTR source side (deep in vitro baseline cells rejected).

## 3. Depth-stratified contrasts: which readings survive within a depth quartile

| Reading | Within-quartile result | Verdict |
|---|---|---|
| Kang: monocytes rejected more than lymphoid cells (source, donor median) | CD14+ 0.14 / 0.17 / 0.13 / 0.08, FCGR3A+ 0.22 / 0.29 / 0.14 / 0.04; CD4 T 0.06 / 0.01 / 0.00 / 0.00; B 0 throughout | **Survives** in every quartile (smaller in Q4). CD4 T rejection is confined to the shallowest quartile. |
| Zebrafish Ctrl -> 3 dpi: col11a1a and proliferating fibroblasts rejected as targets | col11a1a 0.93 / 1.00 / 1.00 / 1.00; proliferating 1.00 / - / 0.83 / 0.95 | **Survives.** |
| Zebrafish Ctrl -> 3 dpi: col12a1a rejected as target | 0.00 / 0.36 / 0.40 / 0.92 | **Depth-dependent:** only the deeper col12a1a cells are rejected. Unexplained. |
| Zebrafish: endocardium rejected as a source | atrium 0.93 / 0.93 / 0.70 / 0.30; ventricle 0.75 / 0.72 / 0.48 / 0.16 | **Largely a depth effect.** Shallow endocardial cells are rejected; deep ones mostly not. |
| LARRY in vitro LK: cells with sisters rejected more | LK d2->d4 0.66 / 0.40 / 0.31 / 0.34 vs 0.46 / 0.25 / 0.23 / 0.17; LK d2->d6 0.95 / 0.97 / 0.87 / 0.86 vs 0.77 / 0.70 / 0.70 / 0.60 | **Survives** in every quartile. LSK: no difference. |
| SPLINTR: rejection unrelated to clone recovery | with vs without a sister are equal within each quartile | **Survives** (still a null result). |
| Schiebinger serum D16 -> iPSC: rejected sources are low-pluripotency | AUROC 0.04 / 0.03 / 0.02 / 0.02 | **Survives.** |
| Schiebinger D12 -> D16 (2i / serum): rejected sources low-pluripotency | 2i 0.39 / 0.35 / 0.13 / 0.02; serum 0.24 / 0.22 / 0.20 / 0.22 | Serum survives; 2i only in deeper cells. |
| sciPlex2: rejected vehicle cells higher G2M | Nutlin 5 µM 0.68 / 0.76 / 0.82 / 0.89; 100 µM 0.88 / 0.72 / 0.70 / 0.83; BMS 50 / 100 µM 0.71-0.88; SAHA about 0.3-0.7 | Survives for Nutlin and high-dose BMS; not for SAHA. |

## 4. Calibration-flag sensitivity (`flag_sensitivity.tsv`)

- **sciPlex2 dose Spearman is not stable without the flagged doses:**
  - Nutlin 0.86 -> 1.00 (3 doses left);
  - SAHA 0.54 -> 0.26;
  - BMS 0.32 -> 0.20;
  - Dex 0.13 -> 0.70.
- **Schiebinger:** the largest pluripotency AUROC (0.88, 2i D9 -> D10) is a flagged unit.
- **Unchanged without flagged units:** Kang, C. elegans, zebrafish and SPLINTR. LARRY's AUROC range narrows to
  0.70-0.78.

## 5. What this changes

1. **Identity and fate readouts are not evidence for OT.** Plain kNN in the same geometry matches or beats the coupling
   on identity, is comparable on fate, and is equal on exact relatives. ConfidenceOT's contribution has to be argued
   from the gate (which cells to keep), not from better pairing.
2. **Rejection readings that survive depth stratification:**
   - Kang myeloid > lymphoid;
   - zebrafish col11a1a and proliferating-fibroblast emergence;
   - Schiebinger serum D16 -> iPSC pluripotency;
   - LARRY LK with-sister > without;
   - sciPlex2 Nutlin G2M.
3. **Readings that do not survive or need qualification:**
   - zebrafish endocardial rejection (depth);
   - col12a1a target rejection (depth-dependent);
   - the sciPlex2 dose trend as a single number (flag-dependent).
4. **Still not established:** whether the gate is accurate on real data, or better than gate-free UOT. That needs the
   controls in recommendation 4.3 (real-data split null, replicated removal controls, gate-free UOT), which require new
   OT runs and the user's decision.
