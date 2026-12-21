# Application audit: logic, OT configuration and cells used (2026-12-16)

Scope: every application except Splatter and the CRISPR lineage data (user 2026-12-16). Numbers were read from TACC
on 2026-12-16 (read-only):
- `app_search_20261117/<dataset>/prep/units.tsv`;
- `larry_20261112` prep;
- every `fit.json` under `app_bio_20261201/four_methods/` and `cancer_pilots_20261201/four_methods/`;
- the per-sample counts of the cancer h5ad files.

Nothing was rerun.

## 1. Logic shared by every application

**OT unit.** One OT unit is one source sample matched to one target sample of the same system. Examples:
- vehicle -> dose;
- time t -> t+1;
- control -> stimulated, per donor;
- naive -> treated, per replicate pool.

Hearts, wells and donors are pooled within one side only where the unit says so. Labels are never inputs to the OT:
cell type, phase, clone, barcode, sort gate and lineage tree are all used only for scoring and figures.

**Data.**
- Raw integer counts, restricted to the authors' QC-passed cells.
- No extra cell QC in the OT run (`cell_qc.applied = False`).
- Exception: LTL331 went through the project's depth equalisation, which drops cells below the target depth.

**OT configuration (production, `ranknm256-midrank|none|scale|cos|pca50`):**
- Representation: rank encoding of the top 256 genes per cell (midrank), 2,000 genes, gene scaling, PCA 50.
- Cost: cosine, 2 - 2 cos, divided by the median of sampled cross-side pairs.
- Solver: ConfidenceOT-UOT, a KL-UOT backbone with ε 0.1 and λ 1, uniform marginals.
- Gate: M4-E.
- Calibration: within-side split null on min(2,000, N, M) cells per side, 5 + 5 replicates, acceptance 0.99, rejection
  budget 0.95 (not enforced), tolerance 1e-4, grid 5.
- Gate scope: one gate per cell, on every cell given to the fit.

**Two stages of fits; the figures use the second:**

| Stage | Script | Cell cap per side | How the cap picks cells |
|---|---|---|---|
| A. Production (app search, LARRY, all units) | `app_search_20261117/06_prepare_tacc.py`, `larry_20261112/02_prepare.py`, then the v3 worker (`02_run_pair`) | **10,000** | Cells carrying the dataset's truth label first (zebrafish: lineage-tree leaves; LARRY: clonally informative; C. elegans: lineage-annotated), then random others |
| B. Figure refits (`app_bio_20261201/10_four_methods.py`, `cancer_pilots_20261201/02_four_methods.py`) | from the stage-A inputs (app search) or the converted h5ad (cancer pilots) | **4,000** for zebrafish, IWR-1, LARRY and the cancer pilots; none for sciPlex2 and Kang | Zebrafish / IWR-1: every cell of 10 listed fibroblast / epicardial types kept, then random. LARRY: every barcoded day-2 cell kept. Cancer pilots: seeded random |

Both caps distort the composition. A truth-label-first cap enriches the labelled cells. A keep-list enriches the listed
types. For example, zebrafish 7 dpi macrophages are 0.033 of the figure's cells against 0.109 of all cells.

## 2. Cells per application: data -> production unit -> figure fit

"Full" means every QC-passed cell of both samples went into the fit.

### Applications in the figure decks

| Application | Data (authors' QC cells) | Production unit (stage A) | Figure fit (stage B) | Full? |
|---|---|---|---|---|
| sciPlex2 (Srivatsan 2020, pertpy) | vehicle 914-1,005 per drug; doses 86-1,296 | 28 units, none capped | 10 units, all cells (e.g. Nutlin 10 µM 1,002 / 1,096) | **Yes** |
| Kang IFN-β (GSE96583 batch 2 singlets) | ctrl 12,315, stim 12,358 (8 donors, 461-2,738 per side) | per donor: none capped; pooled: 10,000 / 10,000 | 8 donor units, all cells | **Yes** (donor units); pooled unit capped |
| Zebrafish cryoinjury (Hu 2022 via moslin) | Ctrl 23,036, 3 dpi 27,164, 7 dpi 73,827, 30 dpi 16,352 | all 9 units capped at 10,000 (tree leaves first) | 4,000 / 4,000 (keep-list), 2 seeds | **No** |
| Zebrafish IWR-1 | morphine 3 dpi 27,850, 7 dpi 14,001; + IWR-1 3 dpi 14,648, 7 dpi 4,323 | capped at 10,000 (7 dpi IWR-1 target 4,323 full) | 4,000 / 4,000 | **No** |
| LARRY in vitro (Weinreb 2020) | LSK d2 20,456, d4 29,451, d6 23,039; LK d2 7,793, d4 19,047, d6 31,101 | capped at 10,000 (informative first); LK d2 full | 4,000 / 4,000 | **No** |
| França 2024 escalation, Kuramochi (GSE206125) | 10 stages, 726-2,645 per stage | (not stage A) | all cells (max 2,645) | **Yes** |
| França 2024 acute vs adapted, Kuramochi (GSE247688) | C 2,435 / 2,155; P 263-742; A 1,584-2,038 | (not stage A) | all cells | **Yes** |
| Watermelon PC9 (GSE150949) | d0 6,778; d3 7,093 / 7,273; d7 4,770 / 3,515; d14 12,291 / 14,699 (3 gates) | (not stage A) | 4,000 random per side, except d7 rep2 (3,515) | **No** |

### Applications run but not in the current figures

| Application | Data | Production unit | Full? |
|---|---|---|---|
| França A375 / PC9 escalation | 379-2,011 / 823-1,410 per stage | all cells (stage B) | Yes |
| CLL ibrutinib (Rendeiro 2020, CLL B cells only) | 155 to more than 4,000 B cells per sample | 4,000 random cap: sources CLL5 d0 and CLL6 d30, target CLL6 d30 (units CLL5 d0->d30, CLL6 d0->d30, CLL6 d30->d120) | **No** (3 of 8 units) |
| Schiebinger reprogramming | 1,532-7,300 per time point | 14 units, none capped | Yes |
| C. elegans (GSE126954) | 458-17,437 per time bin | 5 of 12 units capped at 10,000 (lineage-annotated first) | **No** (5 of 12 units) |
| Pancreas (GSE132188) | E12.5 10,790, E13.5 5,042, E14.5 9,633, E15.5 10,886 | 2 of 3 units capped | **No** (slightly) |
| LARRY in vivo | LSK d2 18,823, d9 57,874, d16 82,514; LK d2 222, d9 22,740 | 3 units capped at 10,000; LK d2 -> d16 not formed (0 cells) | **No** |
| SPLINTR (GSE186305) | baseline 14,155 / 15,112; mice 389-2,619 | all 16 units: baseline capped at 10,000 | **No** |
| LTL331 PDX (GSE297328) | 51,726 | no cap; depth equalisation keeps 50,492 (count from the 2026-10-30 memory note, not re-read today) | Yes, after the equalisation drop |

## 3. Findings

1. **Full in the figures:** sciPlex2, Kang (donor units), and both França Kuramochi applications.
2. **Not full in the figures:** zebrafish, IWR-1, LARRY in vitro and Watermelon.
   - Zebrafish and IWR-1 are capped twice: 10,000 with tree leaves first, then 4,000 with a keep-list of the very
     fibroblast types the figure is about.
3. **Not full outside the figures:** C. elegans, pancreas, LARRY in vivo, SPLINTR and CLL are also capped in production.
4. **The truth-label-first cap is a flaw.**
   - It selects cells by the evaluation label (tree leaves, clonal information, lineage annotation).
   - The OT input therefore depends on the truth used to score it, and the composition is not the sample's.
5. **Composition panels (d) of the capped applications show the subsample, not the data.**
   - The note and decks state these shares as biology. This is wrong for zebrafish, IWR-1, LARRY and Watermelon.

## 4. What a full rerun needs (not started)

- **New inputs without a cap.** Ctrl -> 3 dpi is 23,036 x 27,164 cells and 3 -> 7 dpi is 27,164 x 73,827, which is past the
  dense solver's range.
- **Solver.** The full fits need `ConfidenceOT.fit_blockwise`, the dense torch solver on row blocks, on gh (CUDA,
  float64), as in the MOSTA runs (`mouse_embryo/23_run_mosta_pair.py`).
- **Equivalence check first.** Before any large unit, check blockwise against dense on a small unit, per the
  2026-10-08 rule. The calibration is unchanged (2,000 cells per side, dense nulls).
- **Exports.** The figure exports read a dense coupling. For 27k x 74k cells this is 2e9 entries, 8 GB in float32, so the
  exports need to compute from potentials blockwise, or the coupling has to be materialised.

## 5. Zebrafish: cells per treatment and time point (all authors' cells)

Source: `app_search_20261117/zebrafish/prep/` on TACC (`condition_celltype.tsv`, `tree_leaves_per_heart.tsv`,
`barcode_match.tsv`). Every metadata cell was matched to its raw-count barcode. The uninjured control has one group
only (no morphine, no IWR-1).

| Treatment | Time | Libraries (hearts) | Cells | Tree leaves |
|---|---|---|---|---|
| none (uninjured) | Ctrl | H5 2,095; H6 3,443; H7 8,526; H8a 5,244; H8v 3,728 (H8a/H8v are one heart) | 23,036 | 9,397 |
| untreated cryoinjury | 3 dpi | Hr11 9,887; Hr12 6,869; Hr24 4,550; Hr27 5,858 | 27,164 | 7,477 |
| untreated cryoinjury | 7 dpi | Hr1 13,017; Hr13 3,835; Hr2a 10,827; Hr2b 11,179; Hr6a 2,851; Hr6v 7,849; Hr7a 4,329; Hr7v 5,508; Hr8 5,604; Hr9 8,828 (7 hearts) | 73,827 | 21,134 |
| untreated cryoinjury | 30 dpi | Hr19 414; Hr3 8,571; Hr4 7,367 | 16,352 | 4,760 |
| morphine | 3 dpi | Hr10 10,063; Hr22 2,139; Hr23 2,689; Hr25 1,140; Hr26 8,080; Hr28 3,739 | 27,850 | 6,314 |
| morphine | 7 dpi | Hr14 5,449; Hr15 5,207; Hr30 3,345 | 14,001 | 1,659 |
| morphine | 30 dpi | Hr20 418; Hr21 456 | 874 | 484 |
| morphine + IWR-1 | 3 dpi | Hr29 1,827; Hr34 5,633; Hr35 7,188 | 14,648 | 0 |
| morphine + IWR-1 | 7 dpi | Hr31 1,767; Hr32 1,420; Hr33 1,136 | 4,323 | 0 |
| total | | 39 libraries | 202,075 | |

Production units never pooled two conditions. Each side is one (treatment, time) group, with its hearts pooled. Six
units step in time within a treatment; three compare treatments at a fixed time (untreated -> morphine at 3 dpi,
morphine -> morphine + IWR-1 at 3 and 7 dpi). The cell-type x time table given in chat on 2026-12-16 pooled the
treatments within a time point; the table above replaces it.

## 6. Full rerun under the selected configuration (2026-12-20 / 21)

User 2026-12-20: rerun every application with the benchmark-selected preprocessing, all cells. This section is the
record of that run.
- Scope: fits, the input audit, numerical validation and summary tables only; no figures and no biological reading.
- C1 is superseded. Sections 1-5 describe the C1 production and figure fits; their outputs stay in their old
  directories (`app_search_20261117/*/ot_20261123`, `app_bio_20261201/four_methods`,
  `cancer_pilots_20261201/four_methods`, zebrafish `full_20261216`).
  - They are archived, not deleted, and are not mixed with the outputs below.

**Configuration (frozen, from config selection Step 1, `config_selection_20261219`):**
- Preprocessing and cost: `ranknm512-expected|none|scale|cos|pca50`.
- W_full weighted embedding: side weights 1/(2n) in the HVG choice, the scaling and the PCA.
- Symmetric min MNN gate, then the correction:
  - open gate: local MNN shift;
  - fewer than 5 anchors: global shift;
  - closed gate: no correction.
- Fit: ConfidenceOT-UOT with M4-E, ε 0.1, λ 1.
- Calibration: within-side split null on min(2,000, N, M) cells per side, acceptance 0.99.
- Implementation: the benchmark code itself, not a reimplementation. `rep_balance.weighted_coordinates` and
  `gate_diag.gate_copy` / `local_shift` from `ot_depth_benchmark_20261117`, called by
  `lineage_validation/app_full_20261220/02_ot.py`.
- Seeds: PCA 20261112 + i, fit 20260831.

**Code and jobs:** commits ed5a8c7, ce6e5f8, 1328628.
- Provenance: job 1254484.
- Input preparation: job 1254485 failed, then 1256056 succeeded.
  - 1254485 failed on `01_prepare.py`: Watermelon's obs already has an author `sample_id` column (sample number 1-11),
    and pandas refuses a duplicate insert.
  - Fix (1328628): the author column is kept as `author_sample_id`. No cells changed.
- OT jobs (gh, GH200):
  - zebrafish 1254428 and LTL331 1254429;
  - the other 14 datasets 1256057-1256070.

```
 authors' QC-passed cells (no cap, no subsample, no label prefilter)
     |  06_prepare_tacc.py --cap 0 --rules 20261220 | 01_prepare.py | zebrafish / LTL331 manifests
     v
 one h5ad per unit side  --03_audit_inputs-->  OT input cells == sample cells: 154 / 154 units, 0 differ
     |
     |  coords: W_full + min gate (+ local shift if open)             [CPU, otdb_otbench]
     |  fit:    calibration (2,000-cell null) -> M4-E UOT, CUDA float64
     |          dense when N x M <= 1.25e9 (152 units), blockwise always (154 units)
     v
 cells.tsv.gz (gates, margins, masses), potentials.npz (coupling rebuildable), flows_<label>.tsv, fit.json
```

### 6.1 Datasets, inputs and filters

Every input is integer raw counts; the check reads the first 500 cells of every input file, and every file passes.

| Dataset | Source / version | Units (done / formed) | Input filters and basis |
|---|---|---|---|
| sciPlex2 | Srivatsan 2020, pertpy `srivatsan_2020_sciplex2` (24,262 cells) | 28 / 28 | Vehicle -> dose per drug, all cells |
| Kang IFN-β | GSE96583 batch 2 | 9 / 9 (8 donors + pooled) | Authors' singlet call only. The 6 singlets with no cell-type label are kept (missing annotation is not an author QC exclusion): stim 12,364, ctrl 12,315 |
| Schiebinger | pertpy `schiebinger_2019_16day` (68,339 x 27,998) | 14 / 14 | **Upstream subset of GSE122662**, kept per the user; never described as the full dataset |
| C. elegans | GSE126954 | 11 / 11 | Every adjacent pair of the 12 time bins, all cells (458-17,437 per bin) |
| Pancreas | GSE132188 | 3 / 3 | All cells per day |
| SPLINTR | GSE186305 | 16 / 16 | Every Cell Ranger GEX cell. The pool mouse comes from the HTO top hashtag; barcodes are labels only. The HTO call agrees with the sheet sample in 99.1-100% of barcoded cells. **Not in any unit:** 100 POOL_1 cells and 41 POOL_2 cells (10 / 33 with no HTO counts, 90 / 8 whose top hashtag is not one of the pool's mice), counted in `prep/hto_assignment.tsv` |
| LARRY in vivo | Weinreb 2020 | 3 / 3 | All cells. LK d2 -> d16 not formed: 0 LK cells at d16 |
| LARRY in vitro | Weinreb 2020, `counts_recovered.h5ad` | 4 / 4 | All cells: LSK d2 20,456, d4 29,451, d6 23,039; LK d2 7,793, d4 19,047, d6 31,101 |
| Zebrafish | Hu 2022 via moslin, manifest `full_20261216` | 8 / 8 | All cells (section 5): 3 untreated time steps, 3 morphine (Ctrl -> 3 dpi -> 7 dpi -> 30 dpi), 2 IWR-1 (Ctrl -> 3 dpi -> 7 dpi). The 3 cross-treatment units of stage A are not in this manifest |
| LTL331 | GSE297328 | 7 / 7 | **Authors' QC, 51,726 cells** (user 2026-12-20, `manifest_raw.csv`). The earlier 50,492 was project QC (≥1,000 UMI, ≥500 genes, ≤20% mito) plus depth equalisation; neither is applied here |
| França Kuramochi | GSE206125 | 11 / 11 | All cells per stage |
| Kuramochi acute / adapted | GSE247688 | 8 / 8 | All cells per sample |
| França A375 / PC9 | França 2024 | 8 / 8, 10 / 10 | All cells per stage |
| Watermelon | GSE150949 | 6 / 6 | All cells. d14 takes every sample whose name starts with `14_rep<r>` (12,291 / 14,699), as in the pilot |
| CLL | GSE111014 deposited matrix | 8 / 8 | **Every PBMC of the sample.** The B-cell call (`03_annotate_cll`) is a label only. Unit sides 965-7,172 cells |

Per unit and per sample counts: `audit/INPUT_AUDIT_units.tsv` and `audit/INPUT_AUDIT_samples.tsv`.

### 6.2 Provenance against the benchmark (job 1254484)

The check refits 5 config-selection rows (cs_run, job 1251983) with `02_ot.py`, using the benchmark seeds (20260925)
and single-threaded coordinates.

| Row | Gate | Anchors | Coordinates (sha) | Gate decision | Gate statistics (obs / ref / dis / score, both directions) | Per-cell M4-E gates differing |
|---|---|---|---|---|---|---|
| L0_matched rep1 all_shared | open | 14,882 | identical | identical | 0 difference | 0 / 10,000 |
| L5 rep1 population_emerged | open | 86 | identical | identical | 0 | 0 / 8,983 |
| L6_cells0p25_source rep1 all_shared | open | 256 | identical | identical | 0 | 0 / 6,250 |
| L5 rep1 populations_disjoint | closed | 4 | identical | identical | 0 | 0 / 3,753 |
| L6_cells0p25_source rep2 population_emerged | closed | 277 | identical | identical | 0 | 0 / 5,995 |

- The global-shift fallback (fewer than 5 anchors with the gate open) occurs in none of the 144 benchmark fits of this
  configuration (107 open, 37 closed). It has no benchmark row and is not checked here.
- It also occurs in none of the 154 application units.
- CPU vs GPU: the coordinates and the gate are computed on CPU in both the benchmark and here; only the OT fit runs on
  the GPU.

### 6.3 Dense vs blockwise

Both solvers run on every unit that fits dense: 152 application units plus the 5 provenance rows. Values are maxima
over the 152 application units. No acceptance threshold is applied; the numbers are reported as they are.

| Quantity | Max over units |
|---|---|
| Binary gates differing (source + target), final and raw | 0 |
| Coupling, max absolute entry difference | 1.8e-18 |
| Coupling, L1 difference / total mass | 2.1e-15 |
| Objective, relative difference | 2.3e-15 |
| Source marginal, max absolute difference | 1.3e-17 |
| Target marginal, max absolute difference | 3.4e-16 |
| Outer and inner iterations | identical in every unit |

**Blockwise only (dense does not fit, N x M > 1.25e9):**
- `Zebrafish_untreated_3dpi_to_7dpi`: 27,164 x 73,827 cells.
- `LARRYvivo_LSK_d2_to_d16`: 18,823 x 82,514 cells.

Both are converged (3 outer / 99-108 inner iterations, no cycle), with peak GPU memory 17.3 GiB. Both are the full
problem, with no subsampling. Their validation basis is the agreement above: the blockwise solver gives the dense
solution to float64 rounding in all 157 units where both ran, and the code path is the same.

### 6.4 Unit status, convergence and anomalies

- **Status:** 154 / 154 units done. Outer and inner loops converged in every unit, with no cycles.
- **No NaN in any OT output.** The `retained`, score, margin and mass columns are complete. NaN in `cells.tsv.gz` occurs
  only in copied author label columns, where the metadata are missing for some cells:
  - C. elegans `lineage` / `cell_type`;
  - SPLINTR `clones` for unbarcoded cells;
  - Watermelon lineage barcode;
  - LTL331 phase / latent time (413 cells);
  - França PC9 `cum_day`;
  - LARRY in vivo `recipient`;
  - zebrafish `inhib`.
- **Gate open:** the count of units per dataset.

  | Dataset | Gate open |
  |---|---|
  | Zebrafish | 8 / 8 |
  | Kang | 9 / 9 |
  | LARRY in vitro | 4 / 4 |
  | Pancreas | 3 / 3 |
  | França Kuramochi | 10 / 11 |
  | C. elegans | 9 / 11 |
  | CLL | 7 / 8 |
  | França PC9 | 7 / 10 |
  | França A375 | 6 / 8 |
  | sciPlex2 | 19 / 28 |
  | Schiebinger | 9 / 14 |
  | SPLINTR | 6 / 16 |
  | LTL331 | 1 / 7 |
  | LARRY in vivo | 0 / 3 |
  | Kuramochi acute / adapted | 0 / 8 |
  | Watermelon | 0 / 6 |

- **Calibration flags:**
  - `m4e_calibration_clean` and `feasible_cost_found` are true in all 154 units.
  - `m4e_inference_valid` is false in 58 / 154. Every one of them has the same cause: the aggregate held-out M4-R
    raw acceptance falls short of 0.99 (lowest 0.979, median 0.989).
  - `calibration_valid` is false in all 154. It is a strict conjunction that any terminal warning of an M4-R
    validation fit zeroes, and 153 / 154 units carry that warning.
  - The benchmark fits of the same configuration show the same pattern: `m4e_inference_valid` false in 43 / 144, and
    `calibration_valid` false in 143 / 144. The benchmark scored all of its fits regardless of these flags.
  - The flags are reported per unit in `summary_all_units.tsv`; no unit is dropped on them.

### 6.5 Paths

- **TACC root:** `/scratch/10119/ghzheng/OT_project/app_full_20261220/`.
  - `inputs/<dataset>/` holds the inputs, `manifest.csv` and `prep/`.
  - `ot/<dataset>/<unit>/` holds `coords.npz`, `cells_meta.tsv.gz`, `cells.tsv.gz`, `potentials.npz`,
    `partner_<label>.npz`, `flows_<label>.tsv` and `fit.json`.
  - `ot/<dataset>/summary/units.tsv`.
  - `provenance/<row>/PROVENANCE.json`.
  - `audit/`, `logs/` and `SUBMITTED.txt`.
- **Large files stay on TACC.**
  - `potentials.npz`, 435 MB in total: log u, log v, the coordinates, scale and ε. The coupling is rebuilt from it block
    by block, never materialised.
  - `partner_*.npz`, 334 MB.
  - `coords.npz`, 390 MB.
- **Local copy** (157 MB, gitignored): `results/app_full_20261220/`. It holds:
  - `cells.tsv.gz`, `flows_*.tsv`, `fit.json` and the summaries for every unit;
  - the provenance JSON;
  - the input manifests and `prep/` tables;
  - the audit;
  - `summary_all_units.tsv` and `summary_datasets.tsv`.
