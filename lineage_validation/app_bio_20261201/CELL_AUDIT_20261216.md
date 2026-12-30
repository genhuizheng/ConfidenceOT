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

## 7. França et al. 2024 HGSOC PDX, GSE247690 (started 2026-12-23)

New application (user 2026-12-23): the in-vivo arm of Starvaggi França *et al.*, *Nature* (2024), "Cellular
adaptation to cancer therapy along a resistance continuum" (doi 10.1038/s41586-024-07690-9, PMID 38987605,
PMC11925205, code
`github.com/yanailab/drug-resistance`). A BRCA2-mutant high-grade serous ovarian cancer PDX (Cybulska *et al.* 2018,
ID 66799) in NSG mice, treated with the PARP inhibitor **talazoparib**.

This is **not** the same data as the França sets already in the project. Those are the in-vitro lines
(`franca_kuramochi` GSE206125, `kuramochi_acute_adapted` GSE247688, `franca_a375`, `franca_pc9`) and they stay as they
are. It is also not the LTL331 prostate PDX of section 6.

### 7.1 Acquisition

| Item | Where | Note |
|---|---|---|
| Series metadata | `data/franca2024_pdx/geo/GSE247690_family.soft.gz`, `GSE247691_family.soft.gz` | GSE247691 is the SuperSeries (8 SubSeries: GSE206125, GSE247684-GSE247690) |
| Counts and metadata | `data/franca2024_pdx/raw/` | the four series-level supplementary files, below |
| Paper supplementary | `data/franca2024_pdx/paper/` | Supplementary Information PDF (MOESM1) and Supplementary Tables xlsx (MOESM3), from `static-content.springer.com` |
| Authors' code | `data/franca2024_pdx/code_yanailab/` | `github.com/yanailab/drug-resistance`, HEAD d72c71d |

**All four deposited files pass `gzip -t`.**

| File | Bytes | md5 |
|---|---|---|
| `GSE247690_pdx_persistence_counts_all.csv.gz` | 23,024,271 | `fb6da58a6d813969593204dfe046b152` |
| `GSE247690_pdx_persistence_metadata_g1.tsv.gz` | 106,785 | `fa9ec84bbba019d13184e28f2994d848` |
| `GSE247690_pdx_resistance_counts_all.csv.gz` | 64,349,764 | `b05570c0a10b7a53f221c3fc1d7e9e8b` |
| `GSE247690_pdx_resistance_metadata_g1.tsv.gz` | 227,324 | `173ccca18f1b24fd42696a3f2252c24f` |

Paper files: MOESM1 PDF `66c8aa23bccfb4669f5b333392163f71`, MOESM3 xlsx `4ffdd45e60b26ad46a38ca23e9d7e07e`.

**No per-sample file exists.** `!Sample_supplementary_file_1 = NONE` for all 17 GSMs; every cell is in one of the two
series-level `genes x cells` CSVs, with the sample id appended to each barcode. **Cell counts before the authors' QC
cannot be recovered**: GEO carries no unfiltered matrix, only SRA reads. Everything below is post-QC.

**Fig. 4 and Extended Data Fig. 9 source data: there is none.** The article lists Supplementary Information, 16
Supplementary Tables and the Metabolomics Workbench deposit ST003102; it carries no Source Data file for Fig. 4 or
ED Fig. 9. The underlying numbers that exist are Supplementary Table 7 (persistence cluster markers) and Table 8
(resistance cluster markers), which are what Fig. 4f is drawn from.

### 7.2 The 17 samples

Human tumour versus mouse stroma: CellRanger v3.1.0 in multi-species mode on a combined hg38/GRCh38 + mm10/GRCm39
reference; the authors kept only cells assigned to human and deposited only those. The deposited matrices carry human
symbols only, so this cannot be re-checked from the deposit — it is recorded, not verified.

**Persistence / dose response (Illumina NextSeq 500, 10 samples).** Mice randomised at 100–200 mm³; talazoparib
5 days a week by oral gavage; **treated tumours collected after 50–57 days, vehicles at the humane endpoint**.

| GSM | GEO title | sample | condition | dose mg/kg | replicate | cells (authors' QC) | listed in `metadata_g1` | of those, present in the matrix |
|---|---|---|---|---|---|---|---|---|
| GSM7898945 | vehicle_V1_per | V1 | V | 0 | 1 | 1,662 | 765 | 765 |
| GSM7898946 | vehicle_V2_per | V2 | V | 0 | 2 | 1,016 | 533 | 533 |
| GSM7898947 | persister_D1-1 | D1.1 | D1 | 0.13 | 1 | 930 | 472 | 472 |
| GSM7898948 | persister_D1-2 | D1.2 | D1 | 0.13 | 2 | 824 | 496 | 496 |
| GSM7898949 | persister_D2-1 | D2.1 | D2 | 0.23 | 1 | 673 | 417 | **403** |
| GSM7898950 | persister_D2-2 | D2.2 | D2 | 0.23 | 2 | 884 | 520 | 520 |
| GSM7898951 | persister_D3-1 | D3.1 | D3 | 0.33 | 1 | 763 | 427 | **398** |
| GSM7898952 | persister_D3-2 | D3.2 | D3 | 0.33 | 2 | 406 | 273 | **241** |
| GSM7898953 | persister_D4-1 | D4.1 | D4 | 0.66 | 1 | 550 | 347 | **333** |
| GSM7898954 | persister_D4-2 | D4.2 | D4 | 0.66 | 2 | 1,049 | 593 | 593 |
| | | | | | **total** | **8,757** | **4,843** | **4,754** |

**Resistance / serial passaging (Illumina NovaSeq 6000, 7 samples).** Talazoparib 0.33 mg/kg. Passage 1: treatment
caused remission, was interrupted, tumours relapsed, treatment was re-introduced and the tumours no longer regressed
— that is R1. One passage-1 replicate (R1\*) was re-implanted for passage 2 (**R2, never sequenced**) and then for
passage 3, which produced two treated tumours (R3.1, R3.2) and one vehicle tumour (R3.V).

| GSM | GEO title | sample | condition | treatment | passage | cells (authors' QC) | listed in `metadata_g1` | of those, present in the matrix |
|---|---|---|---|---|---|---|---|---|
| GSM7898938 | vehicle_V1 | V1 | V | vehicle | 1 | 3,702 | 1,555 | 1,555 |
| GSM7898939 | vehicle_V2 | V2 | V | vehicle | 1 | 2,719 | 1,611 | 1,611 |
| GSM7898940 | resistant_R1-1 | R1.1 | R1 | talazoparib | 1 | 1,150 | 550 | 550 |
| GSM7898941 | resistant_R1-2 | R1.2 | R1 | talazoparib | 1 | 2,686 | 1,306 | 1,306 |
| GSM7898942 | resistant_R3-V | R3.V | R3V | vehicle | 3 | 5,855 | 2,292 | 2,292 |
| GSM7898943 | resistant_R3-1 | R3.1 | R3 | talazoparib | 3 | 5,239 | 1,930 | 1,930 |
| GSM7898944 | resistant_R3-2 | R3.2 | R3 | talazoparib | 3 | 4,654 | 1,674 | 1,674 |
| | | | | | **total** | **26,005** | **10,918** | **10,918** |

Cell counts are the columns of the deposited matrices, split on the barcode suffix; the `metadata_g1` column counts
the rows of the `metadata_g1` files, and the last column counts those rows whose barcode is also a column of the
matrix. The per-sample totals above come from the headers directly and are re-derived by
`04_franca_pdx_convert.py` into `audit/samples.tsv`. The persistence V1 figure (1,662) includes the first header
field, which the quick suffix tally skipped.

**89 cells the authors analysed are not in the deposited persistence matrix.** `metadata_g1` lists 4,843
persistence cells; 4,754 of those barcodes are columns of `GSE247690_pdx_persistence_counts_all.csv.gz` and **89 are
not**, all of them in four samples: D2.1 14, D3.1 29, D3.2 32, D4.1 14. The resistance deposit is complete
(10,918 / 10,918). Checked both ways: no barcode is duplicated in either file, every barcode suffix maps to a known
GSM, and the resistance file matching exactly rules out a column-offset error in how the header is read. This is an
inconsistency in the deposit, not in our handling, and it is not recoverable here — a cell with no column has no
expression profile. Those 89 cells therefore cannot enter any analysis, by us or by anyone working from GEO; the
count, the per-sample breakdown and all 89 barcodes are written to `audit/counts_audit.json`
(`metadata_cells_missing_from_counts*`). Every number in this section that involves the authors' G1 set is computed
over the 4,754 that exist, and is labelled as such.

**`V1` and `V2` are different animals in the two experiments** — different GSMs, different sequencing platforms — so
the sample ids are kept experiment-prefixed everywhere, and the per-cell id is `cell_uid = <experiment>_<barcode>_<sample>`.

### 7.3 What `metadata_g1` means, and which cells the authors dropped

**`g1` is the G1 cell-cycle phase. Verified three ways, not assumed.**
- Methods: phases are assigned with Seurat `CellCycleScoring`; the authors state that cell-cycle effects dominate for
  all samples and that they then took the G1 cells for further analysis.
- The published code loads `data_all_g1_raw_r{1,2}.rda` (`pdx_per.R`) and `pdx_adapted_raw_g1.rda` (`pdx_adapt.R`).
- The selection itself is `basic_functions/seurat_wrapper.R::get_g1_cells`, which is exactly
  `meta.data$Phase == "G1"` after `CellCycleScoring` with the Regev-lab S and G2M gene lists. **No other filter sits
  between the deposited matrix and the `_g1` object**, so a QC-passed cell is absent from `metadata_g1` if and only
  if its phase call was S or G2M.

So the cells excluded from the authors' final analysis are **the S and G2M cells**, and the reason is cell-cycle
dominance, not quality.

| Experiment | Cells passing the authors' QC | Listed in `metadata_g1` | Of those, in the matrix | Deposited cells outside the authors' G1 set |
|---|---|---|---|---|
| Persistence | 8,757 | 4,843 | 4,754 | 4,003 (45.7%) |
| Resistance | 26,005 | 10,918 | 10,918 | 15,087 (58.0%) |

The last column counts deposited cells with no row in `metadata_g1`, so for persistence it is 8,757 - 4,754 = 4,003,
not 8,757 - 4,843: the 89 unmatched barcodes are not in the matrix to be counted either way.

The authors' QC itself, applied before deposit (GEO data processing): mitochondrial fraction < 20%, > 500 genes, and
> 1,000 UMIs (persistence) or > 500 UMIs (resistance).

**Every filter between the sequencer and the OT, and where its threshold comes from.** The only QC on these data is
the authors', and it was applied before the files reached GEO, so we cannot run it, undo it or audit its effect on
the cells it removed. **We add none of our own**: no cell filter, no gene filter, no doublet removal, no cap, no
winsorising, no imputation, no deduplication. The h5ad hold the deposited integer counts unchanged.

| step | persistence cells | resistance cells | genes | threshold source |
|---|---|---|---|---|
| sequencer → CellRanger 3.1.0, hg38+mm10 | not deposited | not deposited | — | authors; only human-assigned cells were kept |
| authors' QC, before deposit | 8,757 | 26,005 | 19,893 / 18,449 | the `!Sample_data_processing` field of GSE247690, quoted above — the authors' own numbers, not ours |
| `04_franca_pdx_convert.py` | 8,757 | 26,005 | unchanged | **no filter applied**; values only checked to be non-negative integers |
| `01_prepare.py franca_pdx` | 8,757 | 26,005 | unchanged | **no filter applied**; replicates pooled per condition |
| authors' G1 restriction | **not applied** (4,754 and 10,918 cells carry `is_g1 = True` as a label) | | | the authors apply it; we keep the cells and label them, per the decision above |

The counts-per-cell normalisation, rank transform, scaling, cosine and PCA that `02_ot.py coords` performs are part
of the frozen representation `ranknm512-expected|none|scale|cos|pca50` of section 6, identical to every other
application, and they remove no cell and no gene.

**The raw deposit is read-only.** `04_` opens `data/franca2024_pdx/raw/` for reading and writes only to `h5ad/` and
`audit/`; nothing is written back, repaired or re-saved there, including the 89 unmatched barcodes, which are
reported and left alone. The md5 sums in 7.1 are the check on that.

**Decision for this application: every cell that passed the authors' QC enters the OT; the G1 restriction is carried
as the label `is_g1` and is not applied.** Reasons: the standing rule is every cell with no label-first selection; a
cycling fraction under a PARP inhibitor *is* part of the drug response, and removing more than half the cells would
remove it; and ConfidenceOT's gate is built for populations present on one side only. The authors' cluster id
(`author_cluster`: persistence 0–4, resistance 5–9) is carried where it exists and is empty for the other cells, so
every panel can be read either way. A G1-only refit is 11 extra units and cheap if the user wants the paper's exact
cell set as the primary.

### 7.4 OT pairing from the paper's design

The two experiments are never mixed. Replicates of one condition are **pooled into one side**: the design randomises
cohorts of mice, so no dose tumour is the descendant of a particular vehicle tumour and matching replicate numbers
would invent a pairing.

| Unit | Experiment | Kind | Source → target |
|---|---|---|---|
| `FrancaPDX_per_V_to_D1` | persistence | primary | vehicle → talazoparib 0.13 mg/kg |
| `FrancaPDX_per_V_to_D2` | persistence | primary | vehicle → 0.23 mg/kg |
| `FrancaPDX_per_V_to_D3` | persistence | primary | vehicle → 0.33 mg/kg |
| `FrancaPDX_per_V_to_D4` | persistence | primary | vehicle → 0.66 mg/kg |
| `FrancaPDX_per_D1_to_D2` | persistence | auxiliary | 0.13 → 0.23 mg/kg |
| `FrancaPDX_per_D2_to_D3` | persistence | auxiliary | 0.23 → 0.33 mg/kg |
| `FrancaPDX_per_D3_to_D4` | persistence | auxiliary | 0.33 → 0.66 mg/kg |
| `FrancaPDX_res_V_to_R1` | resistance | primary | passage-1 vehicle → passage-1 resistant |
| `FrancaPDX_res_V_to_R3` | resistance | primary | passage-1 vehicle → passage-3 resistant |
| `FrancaPDX_res_R1_to_R3` | resistance | primary | passage-1 resistant → passage-3 resistant |
| `FrancaPDX_res_R3V_to_R3` | resistance | primary | passage-3 vehicle arm → passage-3 treated, same lineage |

- The **between-dose units are a correspondence between dose arms, not time evolution**: D1 and D2 are different
  cohorts of mice sampled once, not one cohort followed.
- **R3.V is the vehicle arm of passage 3 inside the resistant lineage**, not the initial vehicle. `V → R3` asks what
  survives three passages of therapy; `R3.V → R3` asks what the drug does to the already-resistant tumour in the same
  passage. Both are formed and they are not interchangeable.
- **R2 does not exist as data** and is not invented.

Known confound, recorded not corrected: in the persistence experiment the authors found a batch effect between their
replicate-1 samples (V1, D1.1 … D4.1) and replicate-2 samples (V2, D1.2 … D4.2) and applied fastMNN; they applied no
batch correction to the resistance experiment. Our fits use the frozen W_full + symmetric min MNN gate for every unit,
the same as every other application; no dataset-specific correction is added.

**What the restriction costs, and a claim it makes testable.** The fraction of cells the authors kept is itself a
dose and passage response, and their analysis cannot see it:

| Persistence | V | D1 (0.13) | D2 (0.23) | D3 (0.33) | D4 (0.66) |
|---|---|---|---|---|---|
| G1 fraction | 0.485 | 0.552 | 0.593 | 0.547 | 0.579 |
| numerator / denominator | 1,298 / 2,678 | 968 / 1,754 | 923 / 1,557 | 639 / 1,169 | 926 / 1,599 |

| Resistance | V (P1) | R1 (P1) | R3.V (P3 vehicle) | R3 (P3) |
|---|---|---|---|---|
| G1 fraction | 0.493 | 0.484 | 0.391 | 0.364 |

(From the sample tables of 7.2; these are counts, not a model. The numerator is the G1 cells that exist in the
matrix, so the 89 unmatched barcodes lower it where they fall.) In the dose experiment every treated arm sits above
vehicle, but the trend across dose is **not monotone**: D2 is highest and D3 lowest of the four. D3 is also where
most of the missing barcodes sit — 61 of 89 — so it is the least secure value of the five; computed from the
authors' listed counts instead it would be 0.599. In the resistance experiment the passage-3 tumours are the
**least** G1, i.e. the most proliferative, whether or not they were treated in that passage, and that deposit is
complete.

This connects to a result the authors themselves report **in vitro only**: in Kuramochi under olaparib, the higher
dose gave a larger G1 fraction and a smaller S fraction than the lower dose (Supplementary Fig. 2d; their
Supplementary Discussion calls it a possible "stress endurance mode"). They never tested it in the PDX, because the
PDX analysis starts after the non-G1 cells are gone. Keeping those cells is what lets us look.

### 7.5 What the paper uses SOX17, CD44, SOX2, KLF4, CDKN2A and MX1 for

Checked against the article text and the authors' code before any analysis.

| Gene | Where it is used | What it is used for |
|---|---|---|
| **SOX17** | PDX, immunofluorescence (Fig. 4g, ED Fig. 9e) **and** scRNA-seq (Fig. 4f) | HGSOC lineage / differentiation marker, with PAX8 and WT1. Kept in the persistence samples and in resistance clusters 5, 6, 8; lost in cluster 9. In R3.2 the poorly differentiated regions are SOX17-weak |
| **CD44** | PDX immunofluorescence (Fig. 4g, ED Fig. 9e) and transcript (Fig. 4f) | plasticity / stemness marker. CD44-high, SOX17-weak regions mark the poorly differentiated part of the biphasic R3.2 tumour; CD44 transcript is high in resistance cluster 9 |
| **CDKN2A** | in vitro Kuramochi (Fig. 3a: a deleted region over the CDKN2A/B locus, WES-validated, no functional test) **and** PDX (Fig. 4f: high in persistence cluster 4, lost in resistance cluster 9) | linked by the authors to growth arrest; the deletion is a genetic correlate, not a demonstrated mechanism |
| **KLF4** | in vitro Kuramochi module D, with CD44, as a stemness marker; **and** in the PDX dose-trend panel of ED Fig. 9f | no experiment manipulates it |
| **SOX2** | **not in the article text.** It appears only in the authors' PDX code: a dose-trend gene label in ED Fig. 9f and a FeaturePlot gene on the persistence replicate-2 UMAP | a displayed dose-trend gene, nothing more |
| **MX1** | **not in the article text.** Same as SOX2: a labelled gene of the ED Fig. 9f dose-trend heat map (with STAT2, IFI27, JAK1, PARP14, NFKBIA — the interferon block) | a displayed dose-trend gene |

**Where each claim is actually tested.** SOX17 is the only one of the six with a functional experiment, and it is
**in vitro**: overexpression in the adapted T320 line (ED Fig. 6a, full blot in Supplementary Fig. 6) and shRNA
knockdown (ED Fig. 6c, Supplementary Fig. 7). SNAI2/Slug is likewise overexpressed in vitro with CD44 read out
(ED Fig. 6l, Supplementary Fig. 8). **In the PDX none of the six is manipulated**: there, SOX17 and CD44 are
immunofluorescence and transcript only.

So **SOX2 and MX1 carry no claim in this paper**; treating them as named markers of a state would misread it. The
SOX17-versus-CD44 heterogeneity is an **immunofluorescence** result on **one replicate per tumour** (the Methods state
the staining was done in triplicate and one representative replicate is shown), supported by transcript levels in
Fig. 4f. Anything we add from the transcriptome is a separate, weaker line of evidence and is reported as such.

### 7.6 The authors' own gene sets, as used here

`05_franca_pdx_reference.py` copies them without re-derivation into `app_full_20261220/reference/`:
- **Modules A–F** (Supplementary Table 1), derived in vitro in Kuramochi by a Neftel-style procedure over G1 cells.
  Fig. 4e is the overlap of each PDX cluster's up-genes with these modules. Module A is the lineage block (SOX17,
  PAX8, WT1, KRT8, DSP, IFI6, IFI27) that is lost along the continuum; D is the plasticity block (CD44, KLF4, SNAI2,
  VIM, SMAD3); E and F are the metabolic / translational blocks.
- **PDX cluster markers**: Supplementary Table 7 (persistence clusters 0–4) and Table 8 (resistance clusters 5–9).
- **Panel gene lists** of Fig. 4f and ED Fig. 9f, copied from `pdx_per.R`.
Hallmark GSEA is the project standard and is used in addition, never instead.

### 7.7 The pipeline, drawn before it ran

```
 GSE247690: two series-level counts matrices. No per-sample file is deposited.
   persistence  19,893 genes x  8,757 cells, 10 GSMs, NextSeq 500
   resistance   18,449 genes x 26,005 cells,  7 GSMs, NovaSeq 6000
     |   authors' QC already applied before deposit: mito < 20%, > 500 genes,
     |   > 1,000 UMI (persistence) / > 500 UMI (resistance). Pre-QC counts are not deposited.
     |   04_franca_pdx_convert.py   values checked to be non-negative integers; the authors'
     |                              nCount / nFeature / percent.mt re-derived and compared
     v
 17 per-sample h5ad; obs carries is_g1 and author_cluster
     |   metadata_g1 lists 4,843 and 10,918 cells (Phase == "G1"); 4,754 and 10,918 of those
     |   are columns of the matrix -> 89 persistence barcodes are listed but not deposited
     |   -> the 4,003 and 15,087 non-G1 cells are KEPT and labelled, not dropped
     |   01_prepare.py franca_pdx   replicates of a condition pooled; no cap, no subsample
     v
 9 condition sides -> 11 units
   persistence  per_V 2,678 | per_D1 1,754 | per_D2 1,557 | per_D3 1,169 | per_D4 1,599
   resistance   res_V 6,421 | res_R1 3,836 | res_R3V 5,855 | res_R3 9,893
     |   02_ot.py coords  ranknm512-expected|none|scale|cos|pca50, W_full, symmetric min MNN gate
     |   02_ot.py fit     ConfidenceOT-UOT M4-E, eps 0.1, lambda 1, within-side split null,
     |                    acceptance 0.99. Largest unit 6,421 x 9,893 = 6.4e7 cell pairs, so
     |                    dense AND blockwise run on every one of the 11 units and are compared.
     v
 cells.tsv.gz (gate, score, margin, mass) + potentials.npz per unit
     |
     +--> 10_application_tables.py   cells | deg | gsea | links    one joint UMAP per experiment
     +--> 12_franca_pdx_biology.py   q1 composition | q2 cluster flows | q3 SOX17-CD44 | q4 programmes
     +--> 11_franca_pdx_figure.py    panels a-h, one PDF and PNG each
```

**The only quantity reported from these data so far** (section 7.3) is declared here in full; nothing else in this
section is a measurement.

| | |
|---|---|
| Metric | fraction of a condition's deposited cells that are **both** a column of the counts matrix and a row of the authors' `metadata_g1` table, which is Seurat `CellCycleScoring` `Phase == "G1"` and nothing else |
| Computed over | every cell of the condition that passed the authors' QC; the condition's samples pooled |
| Scored against | no null is fitted. The within-experiment reference is the vehicle arm: 0.485 (persistence) and 0.493 (resistance). The comparison is between arms of one experiment only; the two experiments were sequenced on different instruments and are not compared to each other |
| N | persistence 8,757 cells in 10 samples; resistance 26,005 in 7. The full deposit, no subsample. Numerators 4,754 and 10,918 |
| Implementation | counted from the deposited files; no model, no package |
| Scope | both numbers are counts over the same kind of object (QC-passed cells of one arm), so the arms within an experiment are comparable |
| Exclusions | every deposited cell is counted. 89 persistence barcodes listed in `metadata_g1` are absent from the deposited matrix (D2.1 14, D3.1 29, D3.2 32, D4.1 14) and cannot be counted on either side; they are reported here rather than dropped silently, and they lower the D2, D3 and D4 fractions |

**What has not been measured yet:** no OT has been fitted on these data, so nothing in this section reports a gate,
a rejected fraction, a transported mass, a DEG or a GSEA result. The code paths for all of those were exercised on
synthetic inputs only, to check that they run; those runs produced no number about this dataset and none is quoted.

### 7.9 The run, and what was checked before any of it was read

**Job 1284916** (gh-dev, node c642-012, 2026-12-28, 11 min 57 s, exit 0, commit `ad81bc4`). Every stage ran; none
was skipped from an earlier attempt. Two earlier submissions are part of the record: **1264492 and 1264574 both
failed after 14 s** in `convert`, on the `pd.read_csv(index_col=0, dtype=np.float64)` defect fixed in `8573ce7`;
nothing downstream of `convert` ran in either, so they produced no number. 1264416 was cancelled before it started.

Order: convert -> reference -> prepare -> **OT (coords, fit, summary)** -> figure tables -> biology tables -> audit.
Nothing downstream read a fit before the fit existed.

**Per unit, from `fit.json` and the rebuilt couplings; nothing here is copied from an earlier message.**

| unit | n source | n target | converged | MNN gate | source rejected | target rejected | active / total mass |
|---|---|---|---|---|---|---|---|
| per_V_to_D1 | 2,678 | 1,754 | yes | open | 0.161 | 0.144 | 0.520 / 0.734 |
| per_V_to_D2 | 2,678 | 1,557 | yes | open | 0.488 | 0.307 | 0.265 / 0.722 |
| per_V_to_D3 | 2,678 | 1,169 | yes | open | 0.275 | 0.181 | 0.429 / 0.723 |
| per_V_to_D4 | 2,678 | 1,599 | yes | open | 0.436 | 0.218 | 0.316 / 0.730 |
| per_D1_to_D2 | 1,754 | 1,557 | yes | open | 0.353 | 0.084 | 0.424 / 0.722 |
| per_D2_to_D3 | 1,557 | 1,169 | yes | open | 0.056 | 0.067 | 0.624 / 0.710 |
| per_D3_to_D4 | 1,169 | 1,599 | yes | open | 0.085 | 0.076 | 0.607 / 0.721 |
| res_V_to_R1 | 6,421 | 3,836 | yes | **closed** | 0.979 | 0.781 | **0.0050 / 0.750** |
| res_V_to_R3 | 6,421 | 9,893 | yes | **closed** | 0.987 | 0.591 | **0.0046 / 0.767** |
| res_R1_to_R3 | 3,836 | 9,893 | yes | **closed** | 0.987 | 0.608 | **0.0057 / 0.774** |
| res_R3V_to_R3 | 5,855 | 9,893 | yes | open | 0.164 | 0.202 | 0.495 / 0.743 |

**Two different gates, not one.** They are reported separately everywhere and must not be merged.
- The **MNN correction gate** is a property of the *pair*: `open = ref > dis and obs > dis` on the symmetric min
  statistic. Open means the production local-MNN displacement is applied to the target before the cost is built;
  closed means nothing moves. It never rejects a cell.
- The **binary rejection gate** is a property of each *cell*, produced by the ConfidenceOT-UOT fit against the
  within-side split null at acceptance 0.99. The "source rejected" and "target rejected" columns are this one.

**Checks run, with their outcome.**

| check | outcome |
|---|---|
| units fitted | **11 / 11**, every unit has `fit.json` |
| solver convergence | outer and inner converged on all 11; `cycle` false on all 11 |
| dense vs blockwise | both solvers run on all 11 (N x M <= 1.25e9 throughout). `criterion_a.problems` empty on all 11; gate differences 0 on both sides of every unit; decision-cost max relative difference 4.4e-16 to 1.2e-15; rejected fractions identical to the last digit. Gates reported are the dense ones |
| potentials -> coupling | rebuilt from `potentials.npz` and compared with the per-cell masses in `cells.tsv.gz`: max abs difference 1e-16 or smaller for row and column, active and all, on all 11 pairs |
| cells accounted for | `cells.tsv.gz` has 8,757 and 26,005 rows, equal to the deposit. No cell added, lost or subsampled |
| group flow tables | written for `author_cluster`, `condition`, `dose_mg_kg`, `gsm`, `is_g1`, `replicate`, `sample` on every unit |
| DEG / GSEA | franca_per 98 DEG groups and 129 GSEA runs; franca_res 52 and 68. All completed |

**Which cells entered what.** Checked in the code and in the fits, not asserted.

| step | cells used | source |
|---|---|---|
| `01_prepare.py` | **every** QC-passed deposited cell; no cap, no subsample, no label-first selection | the standing project rule (user, 2026-12-16) |
| `02_ot.py` coords and **fit** | **every** cell of both sides of every unit. `n_source` / `n_target` in each `fit.json` equal the condition totals, which equal the deposit: 8,757 and 26,005 | frozen configuration |
| `02_ot.py` **calibrate** | `min(2000, N, M)` cells **per side**, drawn without replacement at a fixed seed, for the within-side split null only | `02_ot.py:147`, identical in all 17 applications and in the Splatter benchmark that selected the configuration |
| `10_application_tables.py`, joint UMAP, DEG, GSEA | every cell; `cells.json` records `"subsample": "none"` and `cells.tsv.gz` has 8,757 and 26,005 rows | frozen recipe |
| `11_franca_pdx_figure.py` | every cell. The only `permutation` calls set draw order so no condition is painted last; they select nothing | this figure |

**The calibration subsample, declared in full.** It does not choose which cells are fitted - it estimates the
within-side null that fixes the single rejection-cost scalar. But the larger side is subsampled in **every** unit,
and heavily in the resistance units:

| unit | source cells -> null | target cells -> null |
|---|---|---|
| per_V_to_D1 | 2,678 -> 1,754 (66%) | 1,754 -> 1,754 (100%) |
| per_V_to_D2 | 2,678 -> 1,557 (58%) | 1,557 -> 1,557 (100%) |
| per_V_to_D3 | 2,678 -> 1,169 (44%) | 1,169 -> 1,169 (100%) |
| per_V_to_D4 | 2,678 -> 1,599 (60%) | 1,599 -> 1,599 (100%) |
| per_D1_to_D2 | 1,754 -> 1,557 (89%) | 1,557 -> 1,557 (100%) |
| per_D2_to_D3 | 1,557 -> 1,169 (75%) | 1,169 -> 1,169 (100%) |
| per_D3_to_D4 | 1,169 -> 1,169 (100%) | 1,599 -> 1,169 (73%) |
| res_V_to_R1 | 6,421 -> 2,000 (31%) | 3,836 -> 2,000 (52%) |
| res_V_to_R3 | 6,421 -> 2,000 (31%) | 9,893 -> 2,000 (**20%**) |
| res_R1_to_R3 | 3,836 -> 2,000 (52%) | 9,893 -> 2,000 (**20%**) |
| res_R3V_to_R3 | 5,855 -> 2,000 (34%) | 9,893 -> 2,000 (**20%**) |

So the rejection cost of the four resistance units - including the three with a closed gate and the 0.6-0.7%
effective couplings - rests on a null estimated from a fifth to a half of each side. That is the frozen method's
own cap, used identically in the benchmark that selected the configuration, and it is **not** changed here: moving
it after seeing these results would be exactly the post-hoc tuning this project forbids. It is recorded as a
standing limitation of every number that depends on the rejection cost.

**What the calibration null actually is.** Read from `src/confidenceot/calibration.py`, not from memory.

```
 one side's coordinates E_X   N x 50, unit rows, cosine geometry
     |
     |  rng.choice(N, limit, replace=False), limit = min(2000, N, M)        02_ot.py:147-148
     v
 limit cells of that side
     |
     |  10 replicates, each with its own generator  seed*1009 + r*9173 + 41
     |    permute, split at limit//2  ->  TWO DISJOINT HALVES, left and right
     |    null cost = squared_euclidean(left, right) / observed_scale
     v
 10 null cost matrices per side, each (limit//2 x limit//2)     resistance: 1000 x 1000
     |
     +--> source 5 + target 5  =  10 CALIBRATION nulls
     +--> source 5 + target 5  =  10 VALIDATION nulls, held out
     |
     |  grid: 5 geometric points spanning the nulls' own per-cell matching losses
     |  for each candidate c: fit M4-E on the 10 calibration nulls, average the
     |                        source and target RAW acceptance
     |  feasible = source acceptance >= 0.99 AND target acceptance >= 0.99
     |  refine   = joint bisection; 15 points were evaluated per unit here
     |  choose   = the SMALLEST feasible c      selection_status smallest_jointly_feasible
     v
 rejection cost c        res_V_to_R3: 0.5559
     |
     |  second opinion: re-fit the 10 HELD-OUT nulls with M4-R at that c
     v
 validation acceptance   res_V_to_R3: source 0.9895, target 0.9905
                         source below 0.99 -> m4e_inference_valid false, unit kept
```

**Why two halves of one side rather than a rotation.** The package's own docstring gives the reason: a rotation
null destroys cross-side correspondence but preserves every point's distance to its own cloud centre, and radial
position is exactly what the binary gate thresholds - so a rotation null cannot tell a homogeneous cloud from a
real correspondence, and calibrating against it puts the rejection cost below the median observed cost and rejects
nearly everything. Two disjoint halves of one sample contain **no incompatible cells by construction** and carry
that sample's own depth, detection breadth and dropout dispersion. Requiring that those halves be *accepted* at
0.99 therefore absorbs both nuisances and yields a threshold a genuinely homogeneous population passes.

**The in-silico benchmark used the same procedure.** The Splatter fits of the configuration selection run through
`wfull_min_rerun.run_task`, which recalibrates with `cancer_metastasis/02_run_pair.py` - the same
`within_side_null_costs` and `calibrate_confidence_cost`, `within_side_split`, acceptance 0.99, 5 calibration + 5
validation replicates, grid 5.

| | in silico (Splatter, config selection) | this application |
|---|---|---|
| null | `within_side_split`, two disjoint halves of one side | identical |
| replicates | 5 calibration + 5 validation | identical |
| acceptance requirement | source and target raw acceptance >= 0.99 | identical |
| selection | smallest jointly feasible cost, joint bisection | identical |
| cap on cells entering the null | `--calibration-max-cells` default **2000** | the same 2000, hard-coded |
| side size | N = 5,000 per side, so the null sees **2,000 of 5,000 = 40%** | persistence 44-100%, **resistance 20-52%** |

**The one scope difference, named rather than smoothed over.** The configuration was selected with a null that saw
40% of each side. In the resistance units it sees **20%** of a 9,893-cell side. The procedure is the same; the
coverage is not. Nothing was done about it: the cap is part of the frozen method, and lowering or raising it after
seeing these results would be the post-hoc tuning this project forbids. It is recorded as a standing limitation of
every number that depends on the rejection cost, and it is one reason the three closed-gate units are reported as
informative nulls rather than as measurements.

**Calibration flags, reported rather than filtered.** `selection_status` is `smallest_jointly_feasible` and
`feasible_cost_found` is true on all 11; the within-side raw acceptance reached 0.9895-0.9929 per side. But
`calibration_valid` is **false on all 11**, `m4r_validation_clean` false on all 11, and `m4e_inference_valid` false
on four (per_D1_to_D2, per_D3_to_D4, per_V_to_D1, res_V_to_R3), each carrying "the aggregate held-out M4-R
raw-acceptance rate fell short of the within-side minimum".

This is **not** specific to this dataset. Across all 17 applications of `app_full_20261220` (165 units),
`calibration_valid` is true on **0**, `m4r_validation_clean` on **1**; `m4e_inference_valid` is true on 7 of 11 here,
against 2 of 8 (zebrafish), 3 of 7 (LTL331) and 16 of 28 (sciPlex2). M4-R is the diagnostic branch and M4-E is the
production one, and `m4e_calibration_clean` is true on all 11. No unit is dropped for these flags; they are carried
with every number taken from the run.

**What the three closed-gate resistance units mean, and what they do not.** For `res_V_to_R1`, `res_V_to_R3` and
`res_R1_to_R3` the observed cross-side min-MNN statistic (0.025-0.114) sits **below** the disjoint reference
(0.270-0.375), so the gate is closed, and the effective coupling carries **0.6-0.7% of the total mass**. The fits
converged and their numbers are reported as they are. What they say is that these pairs share almost no structure in
this geometry. They are **not** evidence of cell death, of a lineage disappearing, or of a demonstrated effect of
talazoparib, and the 0.98 figures are not read as "98% of vehicle cells did not survive". `res_R3V_to_R3`, the one
within-passage resistance pair, is open with 0.164 / 0.202 and an effective coupling of 0.495.

**A confound these units cannot separate.** `res_V_to_R3` and `res_R1_to_R3` cross both a treatment difference and
a passage difference. `res_V_to_R1` does not - both sides are passage 1 - and its gate is closed as well, so passage
alone does not account for the pattern. Separating the two would need a vehicle-to-vehicle unit, V (P1) -> R3.V (P3);
that pair is not part of the design in 7.4 and is **not** run without the user's decision (their instruction,
2026-12-28).

### 7.10 The figures, and what the fits show

**Files.** `lineage_validation/app_full_20261220/fig_franca_pdx/` (gitignored): `FrancaPDX_persistence`,
`FrancaPDX_resistance` and `FrancaPDX_technical` as PDF and PNG at V7-V9, the individual panels at V1-V6,
`franca_pair_results.tsv` (22 rows: 11 pairs x 2 sides, with the rejection split by sample / replicate and by the
authors' cluster), `franca_cluster_composition.tsv`, and the two joint-UMAP coordinate tables. Code:
`11_franca_pdx_figure.py`, which reads only the tables of job 1284916 and recomputes no fit.

#### Two claims withdrawn

**1. The composition baseline is removed.** V5-V6 drew `1 - p_g^S`, the share of a cluster that is NOT from the
source condition, as a reference for that cluster's rejected fraction on the target side. **It is not a
theoretical rejection rate**: it ignores the cluster's own size on the target side, so two sides where a cluster
holds 10% each would be read as predicting 90% rejection. Everything that rested on it is withdrawn - both the
"the gate departs from composition by +0.60 and -0.47, so it adds information" reading and the "cluster 9's 95% is
near-trivial because the cluster has no vehicle cells" reading. No replacement metric is introduced. What remains
is the composition itself, reported as counts.

**2. The cluster-9 headline was built on the weakest pair.** The 95% figure is the `V-R3` target side, a pair
whose MNN correction gate is closed and whose active coupling holds 0.6% of the total mass. Cluster 9 is now
reported in **every** pair it enters, with its cell count on each bar:

| where | cells | rejected |
|---|---|---|
| V-R3, target side | 1,329 | 0.95 |
| R1-R3, target side | 1,329 | 0.83 |
| R3V-R3, source side | 145 | 0.03 |
| R3V-R3, target side | 1,329 | 0.51 |

Against the passage-3 vehicle arm - the one resistance pair with a non-empty coupling - **cluster 9 is about half
retained**, and the source side carries 145 cluster-9 cells of its own. "Cluster 9 lies outside any
correspondence" is therefore not supported; what is supported is that the answer depends on which arm it is
compared with, and that only one of those comparisons rests on a coupling that carries mass.

#### What the figures show

**Composition bars and coupling ribbons** (persistence e, resistance d) follow the convention of
`23_ltl331_figure.py` and `22_zebrafish_fig3_nbt.py`: one bar per fitted side, stacked by the authors' cluster,
solid for retained and hatched tint for rejected, bar height the cluster's share of that side's cells, and the
side's total rejection printed beside it. Ribbon thickness **is the transported mass**, in the same units as the
bars - uniform marginals make a cluster's nominal mass equal its share of the side - and is **never renormalised
per pair**. Verified before drawing, on all 11 pairs: the flow tables sum to `fit.json`'s `active_mass` (largest
relative difference 7e-3, from the four-decimal literals in the figure code), and no cluster's outgoing or
incoming mass exceeds its retained share, the largest ratio being 0.833 of a row and 0.772 of a column. Two
assertions enforce this at draw time. Rejected cells never enter a ribbon or a matrix.

The result is visible rather than argued: **V-R1, V-R3 and R1-R3 draw almost no ribbon at all**, while
**R3.V-R3 draws thick ones**. The cluster-to-cluster matrices (resistance e) carry the same masses on one shared
colour scale, so the three near-empty couplings render as near-blank squares. The largest single entry in the one
full matrix is unannotated -> unannotated, the cells the authors' own analysis never saw.

| Pair | MNN correction gate | active / total mass |
|---|---|---:|
| V-R1 | closed | 0.67% |
| V-R3 | closed | 0.60% |
| R1-R3 | closed | 0.74% |
| R3.V-R3 | open | 66.69% |

`V-R1` is passage 1 on both sides, so the pattern is not attributable to passage. A closed gate is not a failed
fit: all 11 units converged. A very low active mass says that under this model and gate almost no transported mass
lies between the two sides' retained cells; it is not a demonstration that a cell state has no biological
counterpart. `R3.V` is not a drug-naive control. The effective mass ratio is not a matching accuracy.

**Persistence** keeps the replicate analysis and nothing more is claimed from it. Source rejection runs
0.056-0.488 and does not track dose; split by the two biological replicates it runs 0.019-0.849 and **which
replicate is rejected flips between arms** (replicate 2 is the rejected side in V-D2, V-D3 and D1-D2, replicate 1
in V-D4). This is reported as sample- and replicate-associated heterogeneity. Replicate and processing batch are
completely confounded in this design, so biological inter-animal variation **cannot** be separated from technical
factors, and neither reading is asserted. The source of `D1-D2`, `D2-D3` and `D3-D4` is the **lower dose arm**,
not vehicle.

#### Cell identity

Only human-assigned cells were deposited, so all 34,762 cells are malignant epithelial tumour cells: this PDX has
no immune or stromal compartment and **no cell-type axis exists for it**. The identity axis is the authors'
Seurat clusters, which `pdx_per.R:503` and `pdx_adapt.R:216` renumber in order of decreasing vehicle share
(persistence 0 57% -> 4 2%; resistance 5 72% -> 9 0%); those shares are printed under the cluster key. Cells the
authors did not cluster - they clustered G1 cells only - are shown as **unannotated**, never dropped and never
given a cluster of their own.

#### Three rendered iterations

**V7** scientific content: all clusters present, bars and ribbons numerically verified, every pair on both sides.
It exposed that the bar labels were placed with the y axis inverted and that the matrix and descriptive panels
overlapped. **V8** narrative and panel sizes: the long 183 x 531 mm sheet was replaced by two page-sized figures,
the diagnostics moved to their own technical sheet, and the retained / rejected key was drawn once per figure
instead of once per row. **V9** publication pass: label sizes, the caption blocks, and the last overlaps between
the violin ticks and the caption.

#### Where this application belongs

**Supplementary, as a scope-and-limitation case**, and the figures are built to show that rather than to argue it.
What the application contributes is one interpretable contrast - a within-passage pair that couples (66.69%)
against three cross-arm pairs that do not (0.6-0.74%), with `V-R1` ruling out passage as the explanation - and a
persistence experiment whose rejection is confounded with sample and replicate. No new biological mechanism is
claimed. Nothing in the algorithm, the preprocessing, the gate, the calibration or the sample set was changed at
any point, and no run, unit or warning was dropped.

### 7.11 Decision on this application, and the state of the other sixteen

**Decision (2026-12-28): the Franca HGSOC PDX is not put in the manuscript, in the main text or in the
supplementary.** Everything is kept - the 11 fits, the tables, `11_franca_pdx_figure.py`, the V1-V9 figures and
this report section - and the reason is recorded here rather than in a new file.

Why not:
1. **Persistence is confounded.** Source rejection does not track dose (0.056-0.488), and splitting each pair's
   own source side by the two biological replicates gives 0.019-0.849 with the rejected replicate *flipping*
   between arms. Replicate and processing batch are completely confounded in this design, so the heterogeneity
   cannot be assigned to biology or to technique. No dose statement survives.
2. **Three of the four resistance pairs carry 0.6-0.74% of the transported mass**, so the only quantities they
   support are the gate decision itself and the statement that the two sides share almost no structure in this
   geometry.
3. **The one interpretable pair, `R3.V`-`R3` (66.69%), compares a passage-3 vehicle arm with its treated
   siblings**, and that vehicle arm descends from a tumour already treated in passage 1. It is a real
   correspondence, but it is not a treatment contrast, and there is one tumour per arm.
4. The cluster-9 observation, after being reported in every pair it enters rather than one, is 0.95 rejected
   against vehicle on a near-empty coupling and about half retained against `R3.V` on the full one. It does not
   carry a conclusion.

No algorithm, preprocessing, gate, calibration or sample-set change was made at any point to improve this, and
nothing is removed from the record.

**The other applications, as of 2026-12-28.** Read from the repository, the TACC job history and the fits of
`app_full_20261220`; nothing here is a plan and no job was submitted to produce it. OT fitting is complete for
**all 17 datasets, 165 units**. Downstream figure tables exist for 10, and figures for 3.

| dataset | units | MNN gates open | median active / total | downstream tables | figure |
|---|---|---|---|---|---|
| kang | 9 | 9/9 | 0.94 | yes | - |
| franca_pc9 | 10 | 7/10 | 0.97 | - | - |
| sciplex2 | 28 | 14/28 | 0.74 | yes | - |
| pancreas | 3 | 3/3 | 0.72 | - | - |
| franca_a375 | 8 | 4/8 | 0.69 | - | - |
| celegans | 11 | 8/11 | 0.65 | yes (no GSEA) | - |
| **franca_pdx** | 11 | 8/11 | 0.59 | yes | V9, not for the manuscript |
| franca_kuramochi | 11 | 9/11 | 0.52 | - | - |
| **zebrafish** | 8 | 6/8 | 0.50 | yes | Figure 3 + supplementaries |
| cll | 8 | 5/8 | 0.46 | - | - |
| larry_invitro | 4 | 2/4 | 0.33 | yes | - |
| **ltl331** | 7 | 1/7 | 0.29 | yes | Figure 4 a-g + 18-cluster supplementary |
| schiebinger | 14 | 7/14 | 0.22 | - | - |
| splintr | 16 | 6/16 | 0.13 | - | - |
| larry_invivo | 3 | 0/3 | 0.05 | - | - |
| watermelon | 6 | 0/6 | 0.03 | - | - |
| kuramochi_acute_adapted | 8 | 0/8 | 0.01 | - | - |

The two right-hand columns of that table are **properties of the fits, not verdicts**: a low median active share
says the retained-to-retained coupling is small under this model and gate, not that the data are uninformative.
Biology has been read out on this rerun for zebrafish, LTL331 and this dataset only; the findings recorded for
the other applications in earlier notes were produced under the **previous** configuration and do not carry over
to `app_full_20261220` without being redone.

### 7.12 Assessment of the remaining fourteen applications (2026-12-28)

Light assessment only, on the fits of `app_full_20261220`. No OT was re-run, no parameter touched, no earlier-run
conclusion carried over, no new TACC job submitted. For every dataset the per-unit `cells.tsv.gz` of the fits was
read and rejection was tabulated inside the authors' own label column, per side.

**Author annotation is the first filter.** Five datasets carry no cell-type or state annotation at all - the only
label columns their fits have are experimental ones: sciPlex2 (`dose`, `well`), Schiebinger (`GSM`, `stage`),
SPLINTR (`condition`, `hashtag`, `library`, `mouse`, ...), Watermelon (`sample_type`, `clone_size`, ...) and
Kuramochi acute/adapted (`condition`, `sample`, `in_author_g1_subset`). For those, "rejection by label" is
rejection by condition, which is close to tautological in a two-condition pair.

| dataset | units | gates open | median active / total | pooled rejected | where rejection concentrates (authors' labels, n >= 100) |
|---|---|---|---|---|---|
| **pancreas** | 3 | 3/3 | 0.72 | 0.24 | **source**: Multipotent 0.76, Trunk 0.68-0.99, Tip 1.00 at E14.5; **target**: Fev+ 0.50, Alpha 0.44, Beta 0.53, Epsilon 0.80, Mat. Acinar 0.52 |
| celegans | 11 | 8/11 | 0.65 | 0.20 | Germline 0.95, Z1_Z4 0.75-0.89 against Intestine 0.03, Ciliated neurons 0.08 |
| kang | 9 | 9/9 | 0.94 | 0.07 | CD14+ Monocytes 0.17, Dendritic cells 0.16 against T / NK 0.02-0.03 - **but only in 3 of 9 donors** |
| franca_pc9 | 10 | 7/10 | 0.97 | 0.24 | author clusters 0 (0.88) and 1 (0.57) against 2-4 (0.07-0.10) |
| franca_a375 | 8 | 4/8 | 0.69 | 0.29 | author clusters 0 (0.78), 1 (0.44) against 5-7 (0.02-0.07) |
| larry_invitro | 4 | 2/4 | 0.33 | 0.38 | Eos 0.56, Baso 0.55, Neutrophil 0.47 against Meg 0.13, Ccr7_DC 0.10 |
| franca_kuramochi | 11 | 9/11 | 0.52 | 0.33 | states C 0.58, S2 0.55 against S1 0.32 - spread only 0.31 |
| cll | 8 | 5/8 | 0.46 | 0.32 | CLL cells 0.41, monocytes 0.36 against NK 0.15, T 0.21 |
| sciplex2 | 28 | 14/28 | 0.74 | 0.26 | by dose only; vehicle 0.32 against 0.1 uM 0.02. **No cell annotation** |
| schiebinger | 14 | 7/14 | 0.22 | 0.49 | by stage only; D0 1.00, D2 0.84 against D10 0.15. **No cell annotation** |
| splintr | 16 | 6/16 | 0.13 | 0.71 | by condition only; baseline 0.77. **No cell annotation** |
| larry_invivo | 3 | 0/3 | 0.05 | 0.55 | Undifferentiated 0.94, B 0.89 against Baso 0.10 - but every gate closed |
| watermelon | 6 | 0/6 | 0.03 | 0.62 | by sample type only; day 0 1.00. **No cell annotation**, every gate closed |
| kuramochi_acute_adapted | 8 | 0/8 | 0.01 | 0.81 | control 0.96 - every gate closed, coupling essentially empty |

**The recommendation for Figure 5 is the pancreas development atlas.** Its cell-type composition and its
rejection agree in both directions, which no other candidate gives:

| cell type | E12.5 | E13.5 | E14.5 | E15.5 | source rejection | target rejection |
|---|---|---|---|---|---|---|
| Multipotent | 1,113 | 97 | 14 | 1 | 0.76, 0.58, 1.00 | 0.13, 0.36, 1.00 |
| Tip | 2,753 | 910 | 152 | 6 | 0.11, 0.13, **1.00** | 0.02, 0.01, 0.33 |
| Trunk | 409 | 77 | 131 | 16 | 0.68, 0.87, 0.99 | 0.20, 0.42, 0.81 |
| Alpha | 246 | 63 | 638 | 481 | 0.01, 0.00, 0.06 | 0.05, **0.44**, 0.01 |
| Beta | 7 | 53 | 586 | 591 | 0.00, 0.00, 0.02 | 0.04, **0.53**, 0.00 |
| Mat. Acinar | 0 | 0 | 108 | 6,959 | 0.32 | 0.20, **0.52** |

Progenitors that vanish are rejected on the **source** side, in the step where they vanish; differentiated types
that appear are rejected on the **target** side, in the step where they appear. The composition table is the
independent evidence, and it is the authors', not ours. All three gates are open and the effective couplings are
0.72, 0.77 and 0.38, so the retained-to-retained correspondence is real and can carry ribbons.

It is also the complementary third story: Figure 3 is regeneration after injury, Figure 4 is a cancer state
change under therapy, and this is **normal development**, where both "population lost" and "population emerged"
occur in the same time course - the two cases the Splatter benchmark was built around.

**Classification.**
- **High potential, main-text candidate:** pancreas.
- **Moderate, supplementary candidates:** C. elegans (germline and Z1/Z4 rejected against a quiet background,
  rich lineage annotation, but 3 of 11 gates closed); Franca PC9 (author clusters 0 and 1 rejected, 0.97 effective
  mass); LARRY in vitro (fate-annotated, but 2 of 4 gates closed and only 4 units).
- **Uncertain, more downstream needed:** Kang - the clean design is attractive but the monocyte signal appears in
  only 3 of 9 donors (0.51, 0.42, 0.30 against 0.01-0.06 in the rest), which is a donor confound that must be
  shown, not smoothed; Franca A375; Franca Kuramochi; CLL.
- **Low potential, archive:** sciPlex2, Schiebinger, SPLINTR, Watermelon (no author cell annotation, so the only
  available readout is rejection by condition); LARRY in vivo and Kuramochi acute/adapted (every gate closed and
  the coupling essentially empty, 0.05 and 0.01).

A low effective mass did not decide any of these: LARRY in vivo has a strong and interpretable pattern
(Undifferentiated 0.94) and is set aside only because all three gates are closed, so there is no correspondence
to show alongside it.

**Open verification before any pancreas figure:** the accession and the exact version of the annotation were not
traced in this pass - `tacc/prepare.slurm` builds it through `01_prepare.py pancreas` and the upstream path was
not followed. The labels match the Bastidas-Ponce endocrinogenesis atlas (E12.5-E15.5), but that is to be
confirmed from the source, not asserted.

### 7.13 Pancreas accession confirmed, and two things it changes

**Traced, not assumed.** `tacc/prepare.slurm` builds pancreas with
`app_search_20261117/06_prepare_tacc.py --dataset pancreas`, whose `pancreas()` reads
`data/pancreas_gse132188/`. On TACC that directory holds exactly two deposited files, both dated 2019-07-01:

| file | bytes | md5 |
|---|---|---|
| `GSE132188_adata.h5ad.h5` | 333,642,690 | `10a2d9f0cbbb83860fe10428d977da52` |
| `GSE132188_RAW.tar` | 430,428,160 | `dfd46089b8bff25e338f7542e2cefba1` |

`filelist.txt` names the four per-stage archives inside the RAW tar - `GSM3852752_E12_5`, `GSM3852753_E13_5`,
`GSM3852754_E14_5`, `GSM3852755_E15_5` - which is exactly what the prepare script opens.

**The series, from NCBI E-utilities** (`esummary db=gds id=200132188`; the GEO HTML page is behind a bot check and
was not read):

- **GSE132188**, "Comprehensive single-cell mRNA profiling reveals a detailed roadmap for pancreatic
  endocrinogenesis", *Mus musculus*, 10X, 4 samples, GPL21103, BioProject PRJNA546282, SRA SRP200419.
- Summary, verbatim: "single-cell RNA-seq (10X) data from 4 embryonic stages (E12.5-15.5) of pancreatic epithelial
  cells from Neurogenin3 (Ngn3)-Venus fusion (NVF) homozygous mice. **Endocrine progenitor cells (NVF+) were
  enriched by FACS cell sorting.**"
- Samples GSM3852752-5, titled E12_5, E13_5, E14_5, E15_5 - matching `filelist.txt`.
- Publications linked to the series: **PMID 31160421**, Bastidas-Ponce A ... Bakhti M, *Development* 2019,
  doi 10.1242/dev.173849 - the series' own paper; and **PMID 39843746**, Klein D ... Theis FJ, *Nature* 2025,
  doi 10.1038/s41586-024-08453-2, "Mapping cells through time and space with moscot".

So the annotation we call `cell_type` is the authors' `clusters_fig6_broad_final` and `cell_type_fine` is
`clusters_fig6_fine_final`, read from the authors' own h5ad (`06_prepare_tacc.py:273`), with raw counts taken
from the RAW tar and matched by barcode and stage. The prepare-time checks are in the log of job 1254485: the
obs-suffix-to-day crosstab is diagonal, and **every one of the authors' cells was matched** - 10,790 / 5,042 /
9,633 / 10,886 of 11,183 / 5,167 / 10,188 / 11,439 raw barcodes, the difference being the authors' own QC. The
three units use all of them, `source_priority_kept = 0`, no cap.

**Two consequences for the plan, both found by this check.**

1. **The composition is of a FACS-enriched population, not of the pancreas.** NVF+ endocrine progenitors were
   sorted for. The argument in 7.12 - that Multipotent falls 1,113 -> 1 and Tip 2,753 -> 6 while Alpha, Beta and
   Mature Acinar appear - is a statement about **this sorted dataset's composition**, which is still the
   independent evidence the rejection agrees with, but it is **not** a measurement of what the embryonic pancreas
   contains. Any figure must say so, and must not claim a developmental loss rate.
2. **This dataset is one of moscot's own demonstration datasets.** Choosing it for Figure 5 puts a ConfidenceOT
   result directly beside a published OT analysis of the same cells. That is an opportunity - independent OT
   evidence exists to compare against - and a risk, and it is the user's call, not ours.

### 7.14 Figure 5: the embryonic pancreas (GSE132188)

**Tables.** TACC job **1285692** (gg, 3 min 45 s, all four stages exit 0): `10_application_tables.py pancreas
cells deg gsea links`, reading only the fits of job 1284916. 36,351 cells, one joint UMAP on all of them
(CP10k, log1p, 2,000 HVG, PCA 50, 15 neighbours, min_dist 0.3, seed 0, `subsample: none`), all 33 markers of
`PANCREAS_MARKERS` present (`markers_missing: []`). `deg_pseudobulk.tsv.gz` is empty by design: one sample per
stage, so the replicate-level test is not possible and the script records that rather than inventing replicates.

**Figure.** `25_pancreas_figure.py` -> `fig_pancreas/` (gitignored): `Figure5_pancreas_V10` and
`Figure5_pancreas_supplementary_V10`, PDF and PNG, **180 x 247 mm each**, the V1-V9 renders, and `source_data/`
with the joint-UMAP coordinates, the side composition, the per-pair and per-state rejection, the 16 x 16 mass
matrices, the marker ranges and the GSEA table.

**Ten rendered iterations.** V1-V4 were an independent design that read as an algorithm description. V5-V7 moved
it into the project's language (one line above each panel, one alluvial across the course, row-normalised mass
matrices, real coupling links, per-panel percentile ranges, GSEA heat map). **V8-V10 are the redesign asked for
on 2026-12-28**: a palette grouped by the authors' lineage families, a per-state rejection heat map, the full
16 x 16 matrices in the main figure, and two focused biological panels; V9 fixed the vertical budget (the legend
had silently dropped Delta and Epsilon); V10 the last label collisions.

**Palette.** Grouped so the families separate at print size - one violet for Multipotent, orange for tip and
brown for acinar, teal for trunk and blue for ductal, pink to magenta for the endocrine progenitors, and four
separated hues for Alpha, Beta, Delta and Epsilon. The grouping is for the eye; it redefines no lineage, and all
16 author clusters are kept in every panel.

| | |
|---|---|
| a | NVF embryos, dissection, FACS enrichment, 10x; timeline with cells per stage and the three fitted pairs |
| b | the joint UMAP of all 36,351 cells, and one stage at a time |
| c | retained and rejected, every pair x side, plus the same inside every author state with its cell count; a state absent from a side is **N/A**, never 0% |
| d | one alluvial across E12.5 to E15.5, ribbons carrying the true retained-to-retained mass |
| e | the full 16 x 16 state-to-state mass of each pair, row-normalised, and the 120 largest links |
| f | progenitor remodelling |
| g | the expanded E15.5 mature acinar population |

Supplementary: every marker on the UMAP, the three couplings as **raw** mass on one shared scale, the
effective-against-total mass diagnostic, and the complete GSEA with every column (68) rather than the main
figure's cut.

**Two quantities that must not be merged**, printed separately on panel e: the absolute active mass
(0.538 / 0.597 / 0.309) and its share of the total transported mass (72% / 77% / 38%).

#### What ConfidenceOT found here

**1. The coupling reconstructs the authors' own roadmap, step by step.** At E13.5->E14.5 the retained mass of Tip
goes 91% to the proliferating acinar pool and of Prlf. Tip 93%. At E14.5->E15.5, Prlf. Acinar sends 94% of its
mass to Mature Acinar. The trunk arm is a step earlier: at **E12.5->E13.5** Trunk sends its retained mass to Ductal
(33%) and Ngn3 low EP (28%), and by E13.5->E14.5 its largest destination is Trunk itself (37%), then Ngn3 low EP
(19%) and Ductal (17%).

> Correction, 2026-12-29. The sentence above previously attributed Ductal 33% / Ngn3 low EP 28% to E13.5->E14.5.
> Those are the E12.5->E13.5 values, re-read from `e_state_mass_16x16.tsv`. No figure was affected: the figures
> read the flow table directly, and panel g's bar chart is labelled with the pair it draws.

**2. The expanded mature acinar population is half matched and half not, and the two halves differ.** E15.5 holds
6,959 mature acinar cells against 108 at E14.5. **3,323 are retained and 3,636 rejected (52%).** The mass arriving
in them is 0.1301 - 42% of the whole pair's active mass - and **96% of it comes from the E14.5 proliferating
acinar pool, only 3.6% from the 108 pre-existing mature acinar cells**. The retained half carries more Mki67
(median 0.45 against 0.00) and Sox9 (0.30 against 0.00); the rejected half more Cpa1 (4.37 against 3.85). So the
half with an E14.5 counterpart is the still-cycling, less differentiated half. Mature acinar cells are **not**
absent at E14.5; they simply carry almost none of the correspondence.

**3. Progenitors are rejected as they thin out, but not uniformly.** Multipotent is 0.76 rejected on the source
side at the first step while Tip is only 0.11; by E14.5->E15.5 both reach 1.00, on 14 and 152 cells.

#### Which of these is already in the composition, and which is not

| observation | composition alone | what the gate adds |
|---|---|---|
| progenitors thin out, endocrine and acinar appear | **yes**, the authors' counts show it | the rejection repeats it |
| mature acinar expands 108 -> 6,959 | **yes** | - |
| **which** E15.5 acinar cells have an E14.5 counterpart | **no** | 52% do not, and the split tracks Mki67, Sox9 and Cpa1 |
| **where** the counterpart is | **no** | 96% of the mass from the proliferating pool, 3.6% from the pre-existing mature cells |
| tip -> proliferating acinar, trunk -> ductal and Ngn3 | not as mass | 91-93% and 33% / 28% of the retained mass |

#### Is it enough for a third main-text application

**Yes, on this evidence.** All three gates are open, the couplings carry 72%, 77% and 38% of the transported
mass, the correspondence recovers the authors' published roadmap without being told it, and the one observation
that composition cannot give - which half of an expanded population has a counterpart, and what that half looks
like - is supported by the authors' own markers. It is also the complementary third story: regeneration,
cancer under therapy, and normal development.

**What may not be said about it.** NVF+ endocrine progenitors were FACS-enriched before sequencing, so every
composition here is of a **sorted population**: no developmental loss or gain rate may be read from it, and the
figure says so in panel a. The sorting is the same at every stage, so the direction of a change across stages is
still informative; the absolute proportions are not those of the embryonic pancreas. There is one sample per
stage, so there is no biological replicate and no replicate-level test. And the series carries a second linked
publication - the moscot paper, Klein et al., Nature 2025 - so this is one of moscot's own demonstration
datasets; a reader will compare the two, which is a reason to keep every claim to what the gate decided.

**Caption.** *ConfidenceOT on the embryonic pancreas, GSE132188.* **a**, Pancreatic epithelium of Ngn3-Venus
fusion mice at E12.5, E13.5, E14.5 and E15.5 (Bastidas-Ponce et al., Development 2019), 10X, one sample per
stage, three consecutive pairs fitted on every cell of both sides. NVF+ endocrine progenitors were enriched by
FACS, so every composition shown is that of a sorted population. **b**, One joint UMAP of all 36,351 cells
(CP10k, log1p, 2,000 HVG, PCA 50, 15 neighbours, min_dist 0.3, seed 0, no subsampling), coloured by stage, by the
authors' cluster and by their cell-cycle call; the same coordinates carry every panel and are display only.
**c**, Both sides of each pair: the binary rejection gate, one decision per cell, from ConfidenceOT-UOT against a
within-side split null at acceptance 0.99. **d**, Composition of every fitted side, stacked by the authors'
cluster, solid retained and hatched rejected, with the retained-to-retained mass drawn as ribbons whose thickness
is that mass in the bars' own units, never renormalised per pair; all three MNN correction gates are open and the
active shares are 72%, 77% and 38%. **e**, The authors' composition across the four stages, and the rejected
fraction inside each label (n >= 50) per pair and side; no baseline is derived from the composition. **f**, The
authors' lineage markers in the labels that thin out and in those that appear. Fits: job 1284916,
`ranknm512-expected|none|scale|cos|pca50`, W_full with the symmetric min MNN gate, ConfidenceOT-UOT M4-E,
epsilon 0.1, lambda 1, every cell; tables: job 1285692.

### 7.8 Code and status

- `lineage_validation/app_full_20261220/04_franca_pdx_convert.py` — deposit → one h5ad per GSM, with the audit.
- `lineage_validation/app_full_20261220/05_franca_pdx_reference.py` — the authors' sets.
- `01_prepare.py franca_pdx` — the 11 units above.
- `02_ot.py` unchanged, run through `tacc/ot.slurm franca_pdx` under the frozen configuration of section 6.
- `10_application_tables.py` entries `franca_per` and `franca_res`.
- `tacc/franca_pdx_prep.slurm` — convert → reference → prepare → input audit.

**Status: scripts committed (b76d71b, 40fa627), nothing run on TACC yet.**

## 8. Zebrafish untreated arm, Figure 3 (2026-12-23)

Ctrl → 3 → 7 → 30 dpi, untreated arm only. The figure reads the section 6 rerun outputs and nothing else: no OT
refit, no preprocessing reselection, no gate or calibration change, no growth-aware or post-OT variant, and no C1
result. The morphine and IWR-1 arms are fitted (section 6) and are left out of the main figure, as the spec asked.

```
 rerun units (section 6, frozen configuration, every author QC cell)
   Ctrl-3  23,036 x 27,164     3-7  27,164 x 73,827 (blockwise)     7-30  73,827 x 16,352
      |
      |  10_application_tables.py zebrafish  (jobs 1264088 cells, 1264089 deg+gsea, 1264090 links; commit 6d60d70)
      v
 cells      140,379 cells x 31,466 genes; each inner time point loaded from both units that hold it:
            3 dpi 27,164 and 7 dpi 73,827 cells, 0 count entries differ between the two holders
            joint UMAP: CP10k -> log1p -> HVG seurat 2000 -> PCA 50 (seed 0) -> umap-learn 15 / 0.3 (seed 0); display only
 deg        rejected vs retained inside ONE time point x pair x side x author Cell_type
              cells: scanpy Wilcoxon, tie-corrected (exploratory)      hearts: pydeseq2 ~heart + status (>= 2 hearts
                                                                       with >= 10 cells in both groups)
 gsea       hallmark prerank (ZFIN orthologs), 1,000 permutations, seed 0; positive NES = higher in rejected cells
 links      coupling rebuilt on CPU float64 from potentials.npz; per-cell masses vs cells.tsv.gz: max |diff| 1.3e-19
      |
      v
 20_zebrafish_figure.py  ->  results/app_full_20261220/figures/zebrafish/{V1,V2,V3,V4,final}/
```

### 8.1 Checks

| Check | Result |
|---|---|
| Cells in the figure | 140,379 = 23,036 + 27,164 + 73,827 + 16,352, i.e. every cell of the three untreated units |
| Hearts | Ctrl 4, 3 dpi 4, 7 dpi 7 (10 libraries), 30 dpi 3 |
| Shared time points | 3 dpi and 7 dpi identical in both units holding them (0 differing count entries) |
| Coupling rebuild | per-cell `mass_all` and `mass_active`, max abs difference 8.1e-20 to 1.3e-19; active mass 0.390 / 0.447 / 0.669 equals `summary_all_units.tsv` |
| Markers missing from the matrix | *lox*, *ccn2a*, *cdh19*, *vmhc* (not drawn) |
| Calibration | Ctrl-3 and 3-7: `m4e_inference_valid` False (held-out acceptance below 0.99); 7-30: True. `calibration_valid` False in all three (strict conjunction, section 6.4). Shown in panel a, not hidden |
| Pairs not covered | none in the untreated arm; morphine and IWR-1 arms excluded from the figure by design |
| Myelin cells in the UMAP | 415 cells; 52.5% of each cell's 15 UMAP neighbours are Myelin cells (label share 0.3%); they sit in two islands, so the local zoom (e2) is a 10-90% quantile box |

### 8.2 The C1 stories, re-verified on the rerun

| C1 claim | Rerun result | Verdict |
|---|---|---|
| *col11a1a* fibroblasts at 3 dpi: MYC / glycolysis | target of Ctrl→3: 579/597 rejected (97%); source of 3→7: 365/597 (61%). 3→7 source, 2 hearts: MYC V1 +2.39, MYC V2 +2.14, E2F +1.79, G2M +1.61, glycolysis +1.51 (FDR 0.047), EMT −2.42 | holds |
| *col12a1a* fibroblasts at 7 dpi: rejected cells EMT NES 2.71 | source of 7→30: 1,092/1,418 rejected (77%); 5 hearts: EMT +2.20, TNFα −2.17, G2M +1.93 (all FDR < 0.01). Target of 3→7: 236/1,418 (17%), EMT −1.85 | NES 2.71 → 2.20; direction holds on the source side only, reverses on the target side |
| *nppc* fibroblasts at 7 dpi: rejected cells EMT / OXPHOS | target of 3→7 (483/966, 3 hearts): OXPHOS +2.54, MYC V1 +2.12, EMT +1.81, TNFα −2.69, p53 −2.30. Source of 7→30 (425/966, 3 hearts): OXPHOS +2.43, MYC V1 +2.26, EMT +2.05, TNFα −2.81 | holds on both sides; TNFα / p53 lower in rejected cells is the strongest signal |
| *col11a1a* → *col12a1a* 0.54 (C1: balanced OT refit on retained cells) | real coupling, 3→7: 0.469 of the retained→retained mass leaving *col11a1a* lands on *col12a1a*; that group holds 0.015 of all retained→retained target mass. Over all support: 0.141 | replaced by the coupling's own number; correspondence, not lineage |
| (new) *nppc* fibroblasts and endocardium | retained→retained mass from *nppc* lands on endocardium: Ctrl→3 0.526 ventricle + 0.382 atrium (target shares 0.137, 0.130); 7→30 0.538 atrium + 0.354 ventricle (0.140, 0.164) | transcriptional correspondence only; says nothing about origin |
| (new) Myelin cells | rejected 27/37 (Ctrl src), 23/41 (3 dpi tgt), 27/41 (3 dpi src), 181/287 (7 dpi tgt), 102/287 (7 dpi src), 11/50 (30 dpi tgt). 7 dpi target, 3 hearts: MYC V1 −2.87, OXPHOS −2.48, E2F −2.08, TNFα +2.59, EMT +2.06; 7 dpi source, 5 hearts: MYC V1 −2.56, E2F −2.19, EMT +1.97. Pseudobulk DEG at 7 dpi target: 1 gene at FDR < 0.05 (*hmgn2*, lower in rejected) | exploratory: pathway level only, gene level has almost no power with 3 hearts |

### 8.3 Statistics, declared

| | |
|---|---|
| Rejected fraction | rejected / all cells of an author Cell_type at one time point, for one pair and one side; no null fitted; the reference is the same quantity for other cell types of the same side |
| Transition share (c2) | per source display group, share of its retained→retained coupling mass that lands in each target display group (rows sum to 1; groups with no retained mass blank). Baseline quoted in 8.2: the target group's share of all retained→retained mass |
| DEG | cells: Wilcoxon, exploratory, cells are not independent. Hearts: pydeseq2 Wald, ~heart + status, BH FDR; the volcano panels use hearts only |
| GSEA | hallmark, gseapy prerank; heart-level ranking where it exists, else cell-level (rows marked "(cells)"). Shown terms: FDR < 0.05 in ≥ 3 of the 12 rows (19 of 50); every term for every row is in `source_data/d6_e6_gsea_rows_shown_all_terms.tsv` and `analysis/zebrafish/gsea_hallmark.tsv.gz` |
| Program scores | scanpy `score_genes` on log1p CP10k, hallmark sets through ZFIN orthologs, ctrl_size 50, seed 0 |
| N | every cell of the three untreated units, no subsample |
| Exclusions | none. Groups with too few cells for a test are recorded as not run in `deg_index.tsv` |

### 8.4 Iteration log (each version rendered at 400 dpi and viewed whole)

| Version | Focus | What was wrong and changed |
|---|---|---|
| V1 | data correctness | counts, pairs, rebuild and alignment checks pass. Layout: panel a flag text overlapping, footer cut; b2 labels over cells; fibroblast crop covered the whole UMAP (2-98% box on the seven named fibroblast states from V2); Myelin crop not local; d1/e1 titles colliding; GSEA title over term labels; NES size labels clipped |
| V2 | narrative and layout | pair facts as a small table in a; b1 title left; d/e side by side. Still: b2 labels clipped, e3 cut at the right edge, d3 counts over cells, volcano labels overlapping, no key for the expression ramp. GSEA display rule changed from ≥ 2 rows (25 terms) to ≥ 3 rows (19 terms) to fit; the full table is unchanged |
| V3 | publication polish | b2 and d3/e3 counts under each panel; redundant d2 colour labels removed (b1 legend keys them); expression ramp added to the merged key; volcano labels with leader lines. Still: d3 counts colliding, one heatmap title touched by b2, "target group" over d3 |
| V4 | polish | counts shortened, single heatmap axis caption, d/e row moved down. Long GSEA term names still touched the d5 axis label |
| V4b | polish | term names shortened (UPR, estrogen early / late, inflammatory); volcano leader lines start at the text edge |
| V5 | legends (user 2026-12-28: some legends unclear or missing) | added a key under b3 (filled = source cell, open = its target, colour = source cell type); panel a rows renamed (coupling mass on retained→retained; calibration: held-out acceptance ≥ 0.99); d2/e2 titled "colours as b1"; merged two-row key: cells, zoom box, expression ramp, violin median, volcano colours / grey / FDR line, GSEA size, sign, open circle. The GSEA note crowded the row labels and the key was clipped on the right |
| V6, final | legends | GSEA note moved above the row labels and shortened; key row condensed; blank GSEA cells explained (fewer than 15 genes of the set ranked, gseapy min_size 15, not tested) |
| final (2026-12-28) | legends | the retained / rejected / other-cells key moved next to the b2 title (user could not tell navy from magenta; the key had been at the page foot only); the foot row now says d and e use the b2 colours; b2 and b3 titles aligned |
| a1 (panel a only) | panel a (user 2026-12-28: iterate panel a three times) | values moved under their arrows as per-pair cards; rejected share drawn as a navy / magenta bar in the b2 colours. Still: src / tgt repeated in every card, "pair 1-3" unlike the "Ctrl → 3 dpi" names used in b and c, short arrows, empty band above the key, "mass" undefined in place |
| a2 | panel a | row labels once on the left (source cells, target cells, coupling mass, held-out acceptance), pairs named as in b and c, total coupling mass added from fit.json (0.39 / 0.77 etc.) instead of an unchecked normalisation claim. Still: first-column values ran into the long row labels, uneven column spacing, empty space under the table |
| a3, final | panel a | evenly spaced table columns each joined to its arrow by a dotted elbow; short row labels; rows spread over the panel; the "untreated arm only" note moved to the caption, the bar key kept in the panel and lifted clear of b2 |

### 8.5 Caption

**Figure 3 | ConfidenceOT on zebrafish heart regeneration (untreated arm).** **a**, Design: uninjured (Ctrl) and 3,
7 and 30 days after cryoinjury (Hu et al., Nat. Genet. 2022), cells and hearts per time point, and the three
consecutive pairs fitted with ConfidenceOT-UOT under the frozen configuration on every author QC cell. Per pair, in
the column joined to its arrow: share of source and target cells retained (navy) and rejected (magenta), coupling mass
on retained×retained cells over the total coupling mass, and whether the held-out acceptance reached 0.99 (no for
Ctrl→3 and 3→7; their rejection calls carry that calibration warning). Untreated arm only; the morphine and IWR-1
arms are fitted but not shown. **b1**, Joint
UMAP of all 140,379 cells (CP10k, log1p, 2,000 HVGs, 50 PCs, 15 neighbours, min_dist 0.3, seed 0), coloured by the
authors' cell types; display only, not used by OT. **b2**, Retained (navy) and rejected (magenta) cells of each time
point, separately as target of the previous pair and source of the next. **b3**, For each pair, the single largest
retained→retained coupling entry per source author cell type, drawn from source cell (filled) to target cell (open).
**c1**, Composition per time point. **c2**, Share of each source group's retained→retained mass landing in each target
group. **d**, Fibroblasts: d1 location, d2 local zoom of the same coordinates, d3 retained / rejected per pair and side
(rejected/all cells of the fibroblast states), d4 *col11a1a*, *col12a1a*, *nppc* expression, d5 pseudobulk DEG of
rejected vs retained *col12a1a* fibroblasts at 7 dpi as source of 7→30 dpi (5 hearts, DESeq2 paired by heart, BH
FDR), d6 hallmark GSEA (top: one row per time point × pair × side × cell type; heart-level ranking unless marked
"cells", in which case exploratory) and program scores (right). **e**, Myelin cells, same layout; e5 at 7 dpi as
target of 3→7 dpi (3 hearts). Rejection means no reliable transcriptional counterpart in the paired time point under
this model; it does not mean cell death or a new cell population, and OT correspondence is not lineage. No claim on
remyelination is made.

### 8.6 Paths

- Code: `lineage_validation/app_full_20261220/10_application_tables.py` (tables), `20_zebrafish_figure.py` (figure).
- Tables: `results/app_full_20261220/analysis/zebrafish/` (cells, DEG cells and pseudobulk, GSEA, links, argmax,
  rebuild check); TACC `$R/analysis/zebrafish/`.
- Figure: `results/app_full_20261220/figures/zebrafish/final/Figure3_zebrafish.{pdf,png}` and `source_data/`;
  V1-V4 beside it.

### 8.7 Figure 3, second design: fibroblast remodelling (2026-12-28)

User request 2026-12-28: panel a design only; larger UMAPs; b3 rebuilt from aggregated coupling; fibroblast
remodelling as the story (Ctrl→3 / 7→30 asymmetry, 7 dpi *col12a1a* retained vs rejected); Myelin cells to the
supplement; the two GSEA evidence levels apart; the transition-matrix denominators explicit. Same inputs as 8.1: no OT
refit, no gate, preprocessing or cell change, one fixed UMAP. Code `21_zebrafish_fig3_v2.py` (imports the helpers
of `20_zebrafish_figure.py`); output `results/app_full_20261220/figures/zebrafish_v2/{V1..V5,S1..S4,final}/`.

**The focal numbers, re-verified (7 dpi *col12a1a* fibroblasts as source of 7→30 dpi).**

| Quantity | Value | Source |
|---|---|---|
| cells | 1,418: 326 retained, 1,092 rejected | `deg_index.tsv`, `cells.tsv.gz` |
| hearts in the pseudobulk | 5 of 7 (Hr1, Hr2, Hr6, Hr7, Hr9); Hr8 (9 rejected) and Hr13 (5 retained) miss the ≥ 10 cells per group rule, 63 cells | `replicates_qualifying` |
| genes | 3,661 tested, 2,596 with an adjusted p (DESeq2 independent filtering) | `deg_pseudobulk.tsv.gz` |
| FDR < 0.05 | 100 higher in rejected, 214 higher in retained | same |
| agreement with the cell-level test | all 314 FDR < 0.05 genes have the same sign in the Wilcoxon; Spearman of log2 FC over 3,661 genes 0.929 | `deg_cells.tsv.gz` |
| depth and quality | rejected vs retained medians: UMI 6,073 vs 5,372, genes 1,359 vs 1,217, mito 3.7% vs 2.9%. Rejected cells are not the low-depth cells | `cells.tsv.gz` |
| exported markers at FDR < 0.05 | higher in rejected: *col11a1a* (+4.0 log2), *col12a1a*, *cthrc1a*, *postnb*, *tagln*, *pcna*, *acta2*, *col5a1*, *col1a1a*, *col1a2*; higher in retained: *tcf21* (−1.4), *frzb*, *cxcl12a*, *jun*, *pmp22a*, *dcn*, *fn1b* | same |
| hallmark GSEA, 5 hearts | 41 of 50 sets tested, 15 at FDR < 0.05: higher in rejected EMT +2.20, G2M +1.93, DNA repair +1.79; higher in retained TNFα −2.17, estrogen early −2.15, KRAS down −2.11, IL2-STAT5, IFNγ, p53, IFNα, peroxisome, IL6-JAK-STAT3, inflammatory, hypoxia, estrogen late | `gsea_hallmark.tsv.gz` |
| per-heart program scores (d6) | rejected > retained in 5/5 hearts (EMT), 4/5 (G2M), 0/5 (TNFα), 0/5 (estrogen early); programs picked by rule: the two highest and two lowest NES among the FDR < 0.05 sets | `d6_per_heart_scores.tsv` |

**What the figure says (and does not).**

- Asymmetry (d1). Injury-induced fibroblast states at 3 dpi have no counterpart in the uninjured heart: as target of
  Ctrl→3 dpi, 97% of *col11a1a* (579/597), 93% of proliferating (79/85) and 55% of constitutive fibroblasts are
  rejected. At the other end, 7 dpi activated states lack a counterpart at 30 dpi (source of 7→30: *col11a1a* 92%,
  proliferating 89%, *col12a1a* 77%), while 30 dpi fibroblasts are almost all matched (target rejected ≤ 6%). Read
  as: the uninjured and the late heart each find their fibroblasts in the activated 3 / 7 dpi populations, not the
  reverse. Rejection is a statement about transcriptional correspondence under this model, not about death or new cells.
- Two different rejected subsets of 7 dpi *col12a1a* fibroblasts (d2, d5). As target of 3→7 dpi (236 rejected) the
  rejected cells are TNFα / inflammatory-high; as source of 7→30 dpi (1,092 rejected) they are EMT / G2M-high and
  TNFα-low, and they sit in a different part of the fixed UMAP. The 7→30 rejected cells carry activated-matrix markers
  (*postnb*, *cthrc1a*, *col11a1a*, *tagln*); the retained ones carry *tcf21* and *cxcl12a*.
- b3 / c are conditional on retained cells. Every share in b3 and c divides by the source state's own retained→retained
  mass; the denominators are printed beside c (fraction of the state's cells retained, the state's share of the pair's
  retained→retained mass, which is at most 4.8% for any fibroblast state). The arrows say where the retained part of a
  state is matched, not what fraction of the whole population recovers or transitions.
- Calibration. Ctrl→3 and 3→7 dpi have held-out source acceptance 0.9898 (< 0.99, `m4e_inference_valid` False); M4-R
  validation is not clean in all three pairs and `calibration_valid` is False in all three. Moved from panel a to
  Fig. S3a; must be stated in the main text and Methods.
- Myelin cells moved to Fig. S3d as exploratory: pathway-level signal only, 1 gene at FDR < 0.05 with 3 hearts.

**Main figure iterations (each rendered at 400 dpi and viewed whole).**

| Version | Focus | Changes / problems found |
|---|---|---|
| V1 | data and new layout | numbers match 8.7 table; d6 per-heart directions agree with GSEA. b3 as UMAP arrows with width = share of the pair: all widths near the minimum (shares 0.000-0.020), unreadable. Row 5 overlapped row 4; panel a text overflowed; b2 key on the column titles; d2 counts over cells; c colour bar off the page; c "mass share" printed 0.000 |
| V2 | b3 width = share of the state's own mass, labels; layout re-budgeted | b3 arrows still crowded inside the fibroblast cluster, labels overlapping; d1 hatch unexplained; d6 "n/5" unexplained; d5 column titles overlapping; empty band between rows 4 and 5 |
| V3 | b3 redrawn as a state-level graph (time columns x state rows); keys for hatch and d6; b2 key below b2 | b3 readable; edges from < 10 retained source cells dashed. Labels on edges still touched lines; c title collided with pair titles |
| V4 | b3 labels on a white chip | "endocardium" row label touched the c title; c pair titles on the denominator headers |
| V5 | spacing | none left (b3 as a state graph) |
| V6 (user 2026-12-28: b3 should be a bar plot, as the Splatter L5 / LTL331 flow figure) | b3 redrawn with `flow()` of `realdata_benchmark/v3_grid/figures/pdx_figures.py`: per time point two stacked bars over fibroblast cells (target of the previous pair, source of the next), solid retained / hatched rejected, bands = retained→retained mass between fibroblast states | band ends divide by ALL mass leaving / entering the state (every target group counted), so the unbanded part of a retained segment is mass exchanged with non-fibroblast groups (nppc → endocardium), not re-normalised inside the fibroblast block. Time labels touched the c title |
| V7, final | spacing | none left |

**Supplementary Fig. S3 iterations.** S1: table header on its first row, no GSEA key, no d keys. S2: keys added; GSEA
key collided with the d title, d5 title clipped. S3: d3 counts on the key row, volcano label on the *sox10* panel.
S4 = final.

**Display rules declared in the figure (none removes data).** b3 (final): no selection, every fibroblast-to-fibroblast band
is drawn. d1: hatched when fewer than 10 cells.
d3: exported markers (the 70-gene panel of `10_application_tables.py`) with heart-level FDR < 0.05, two per direction,
excluding the state's own label gene; genes outside the panel (e.g. *rbp4*, *timp2b*) are not in `cells.tsv.gz` and are
shown only in the volcano. d5: the 15 sets at FDR < 0.05 in the 5-heart test; all 50 for every row and both levels in S3c.

**Caption, Figure 3.** **a**, Design: zebrafish ventricle cryoinjury, untreated arm (Hu et al., Nat. Genet. 2022);
cells and hearts per time point; arrows, the three consecutive pairs fitted with ConfidenceOT-UOT under the frozen
configuration on every author QC cell (per-pair rejection, coupling mass and calibration in Fig. S3a). **b1**, Joint UMAP
of all 140,379 cells (CP10k, log1p, 2,000 HVGs, 50 PCs, 15 neighbours, min_dist 0.3, seed 0; display only, not used by
OT), author cell types. **b2**, Retained and rejected cells per pair (rows) and side (columns). **b3**, Fibroblast
states over time: per time point, its fibroblasts as target of the previous pair (left bar) and as source of the next
(right bar); segment, the state's share of the time point's fibroblasts, solid retained, hatched rejected; number, % of
the bar rejected. Bands, retained→retained coupling mass between fibroblast states (rebuilt from the fitted potentials,
summed over cells); each end is that mass as a share of all retained→retained mass leaving (source) or entering
(target) the state, times the state's retained share, so the unbanded part of a retained segment is mass exchanged
with other cell types (c). **c**, The full fibroblast rows: share of each state's retained→retained mass by target
group (rows sum to 1), with the fraction of the state's cells retained and the state's share of the pair's
retained→retained mass. **d1**, Rejected fraction of each fibroblast state per pair and side; hatched, fewer than 10
cells. **d2**, 7 dpi *col12a1a* fibroblasts on the fixed UMAP as target of 3→7 dpi and as source of 7→30 dpi.
**d3**, Marker expression (log1p CP10k, 0 to the 99th percentile in the zoom). **d4**, Pseudobulk DESeq2 of rejected vs
retained 7 dpi *col12a1a* fibroblasts as source of 7→30 dpi, paired by heart (5 hearts with ≥ 10 cells in both groups),
BH FDR. **d5**, Hallmark GSEA (gseapy prerank on the Wald statistic, ZFIN orthologs) for the two 7 dpi *col12a1a*
contrasts, heart-level; the 15 sets at FDR < 0.05 in the 7→30 contrast. **d6**, Program scores (scanpy score_genes)
averaged per heart, retained vs rejected, for the 5 hearts of d4; n/5, hearts with rejected > retained. Rejection
denotes no reliable transcriptional counterpart in the paired time point under this model; it does not denote cell
death or a new population, and OT correspondence is not lineage. Ctrl→3 and 3→7 dpi did not reach the 0.99 held-out
acceptance (Fig. S3a).

**Caption, Figure S3.** **a**, Per pair: cells, rejected fractions, coupling mass on retained→retained and on all
cells, MNN gate, anchors, rejection cost, held-out acceptance per side, calibration checks (italic: not passed),
convergence, solver. **b**, Retained→retained coupling mass between display groups, as share of the source row (top)
and of the pair's total (bottom). **c**, Hallmark GSEA for every fibroblast and Myelin contrast, all 50 sets:
heart-level pseudobulk ranking (top) and cell-level Wilcoxon ranking, exploratory (bottom); blank, fewer than 15 genes
of the set ranked. **d**, Myelin cells, exploratory: location, zoom, retained / rejected per pair and side, markers,
heart-level pseudobulk at 7 dpi as target of 3→7 dpi (3 hearts; 1 gene at FDR < 0.05).

## 9. LTL331 prostate PDX, GSE297328, Figure 4 (2026-12-28)

### 9.1 Which paper this is, and what could not be read

The dataset is Sar et al., *Genome Medicine* 2026, doi `10.1186/s13073-026-01806-8`, deposited as GSE297328.

**The published article could not be read while this section was written.** Springer returned HTTP 503
("Backend is unhealthy") for the article, for the BMC mirror, through the DOI resolver, and for every
`static-content.springer.com` supplementary URL probed (MOESM1-4, three extensions each, 12 of 12 refused); the
same 503 came back in a real browser. PubMed, PMC and Europe PMC hold no record of the DOI. GEO's own page is
behind a bot challenge, but its metadata was read instead from `ftp.ncbi.nlm.nih.gov` (`GSE297328_family.soft.gz`),
which is not.

**The annotation therefore comes from the matching preprint: Sar et al., bioRxiv `10.1101/2025.04.25.650369`,
version 2, posted 2025-04-29** (the user supplied the PDF). It is the same study: same title, same author list
lead, and the same dataset — 51,726 cells, 8 time points, 18 clusters, all three verified against the deposit
below. Every figure panel that uses a state name carries the preprint as its source. **The published version is
not assumed to be identical**; when the article becomes reachable, the state map and the claim table are to be
re-checked against it before the caption is finalised.

A second preprint was considered and **rejected as a source**: Ni et al., bioRxiv `10.1101/2025.05.14.653660`
("RUNX1T1 as an early driver"), same model and overlapping authors, but a different analysis — **30,351 cells,
seven time points, fifteen clusters (0-14)**. Its cluster numbers do not refer to the same objects as ours, so
none of them is used. Its biology (two-step model, ASCL1-high before FOXA2-high, RUNX1T1) may be cited as
published background, never as a measurement on these 51,726 cells.

### 9.2 Design and QC

From `!Series_overall_design` and the sample records of GSE297328, and the preprint Methods:

| | |
|---|---|
| Model | LTL331 PDX, **11th generation**, grafted under the **kidney capsule of NOD-SCID mice** |
| Intervention | **host castration**; tumour regresses ~75% by week 4, relapses at week 20 |
| Sampling | preCx and 2, 4, 8, 12, 16 weeks post-castration; two relapsed tumours at 20 and 22 weeks |
| Tumours | **one tumour per time point** (GSM titles say tumor 1 or tumor 2; there is no biological replicate) |
| Chemistry | 10x Chromium Single Cell 3' v3.1, ~10,000 cells loaded, 47,760 reads/cell |
| Instrument | NextSeq 550 and DNBSEQ-G50 (**the platform differs between samples** - a batch confound, recorded, not corrected) |
| Alignment | Cell Ranger 6.0.0 against GRCh38 (Ensembl 90) + GRCm38; **only cells with > 80% human reads kept**; `aggr` without normalisation |
| Clustering | Seurat 4.1.1 defaults, top 50 PCs, `FindNeighbors` / `FindClusters`; the obs column is `RNA_snn_res.0.4`, i.e. **resolution 0.4**, and it is identical to `seurat_clusters` cell by cell |
| Batch correction | **none on LTL331**. Harmony appears in the Methods only for the two public patient cohorts (Gao, Li) |

Every filter between the sequencer and the OT, with the source of each threshold:

| step | cells | genes | threshold source |
|---|---|---|---|
| Cell Ranger output | not deposited | - | - |
| human-read fraction > 80% | not deposited | - | authors, `!Series_overall_design` |
| genes in < 10 cells dropped | - | - | authors, same text |
| mito < 25%, log-UMI and gene count within 3 MAD of the median, >= 1,000 UMI | **51,726** | 29,622 in our matrix | authors, same text |
| `01_prepare.py` -> 8 condition sides | 51,726 | unchanged | **no filter applied here** |
| `02_ot.py` -> 7 units | 51,726 | unchanged | **no filter applied here** |

**No QC of our own is applied**: no cell filter, no gene filter, no doublet removal, no cap, no subsample. The
authors' own doublet removal (to 49,568 cells) was their sensitivity analysis and is not in the deposit. Per time
point the cells are preCx 1,661 | 2 wk 6,004 | 4 wk 5,264 | 8 wk 1,139 | 12 wk 12,863 | 16 wk 3,987 | 20 wk (R)
1,355 | 22 wk (R) 19,453, and these are exactly the `n_source` / `n_target` of the seven fitted units.

### 9.3 The 18 clusters, and the paper's own claims re-checked on our input

`22_ltl331_annotation_check.py` reads `analysis/ltl331/cells.tsv.gz` - the same table the figure reads - applies the
preprint's grouping and recomputes every composition statement. The grouping is quoted from the preprint Results,
not inferred:

**Eight states, not four.** The first pass of the figure grouped the 18 clusters into four states and lost exactly
the distinctions the paper is about - the pre-EMT clusters, the intermediate, and ASCL1-positive against
ASCL1-negative NEPC. The map below is the eight-state one, each line with the sentence that fixes it:

| State | Clusters | Verbatim source in the preprint |
|---|---|---|
| AR-high PRAD | 11, 15 | "(1) ARhigh PRAD clusters (11 and 15): Dominated the preCX tumor (80%)" |
| AR-low PRAD | 0, 2, 5, 8, 12, 16 | "(2) ARlow PRAD clusters (0, 2, 4, 5, 6, 8, 12, and 16)", less 4 and 6 |
| pre / early EMT | 4, 6 | "positioned PRAD clusters 4 and 6 as pre or early EMT states"; 6 is also GEP7, ciliogenesis |
| intermediate EMT / stem | 17 | "(3) Intermediate cluster (17): Emerged at 8-12 weeks postCX." |
| NEPC ASCL1+ | 10 | Table 1 "GEP6 NEPC ASCL1 positive: 10"; "clusters 13 (ASCL1 negative) and 10 (ASCL1 positive)" |
| early NEPC ASCL1- | 13 | "its relatively low NE gene signature score ... suggests that it represents an early NEPC state" |
| terminal NEPC ASCL1- | 7 | "four terminal states ... in clusters 11, 0, 6, 8, and one terminal state in NEPC cluster 7" |
| other NEPC ASCL1- | 1, 3, 9, 14 | the rest of Table 1's "GEP1 NEPC ASCL1 negative: 7, 9, 1, 13, 14, 3"; 3 is the proliferative NEPC cluster, and 10 and 13 "converge onto cluster 14" |

The coarse three-way split the paper phrases its composition claims in is kept beside it: PRAD = the first three
states (10 clusters), intermediate = 17, NEPC = the last four (7 clusters), which is what the claim table checks.

**Two differences from the map this project used before 2026-12-28, both decided by the preprint, not by
preference:**

| Cluster | Earlier project map | What the preprint says |
|---|---|---|
| 4 | AR-low PRAD | "positioned PRAD clusters **4 and 6** as pre or early EMT states", so 4 joins 6 |
| 1 and 9 | terminal NEPC with 7 | "four terminal states ... in clusters 11, 0, 6, 8, and **one terminal state in NEPC cluster 7**" - among the NE clusters only 7 is terminal, and the other four CellRank terminal states are PRAD clusters. 1 and 9 therefore sit with 3 and 14 as other ASCL1-negative NEPC |

**Result: 21 of 22 checkable claims agree.** Cell count 51,726, 18 clusters, 8 time points, 10 PRAD and 7 NEPC
clusters, preCx cluster 11 = 62.9% (paper 63%) and cluster 15 = 15.4% (paper 15%), AR-high = 78.2% of preCx (paper
80%), eight of ten PRAD clusters present at preCx, no NEPC cell at preCx, no AR-high cell at 2 weeks, cluster 17
first seen at 8 weeks, cluster 10 by 8-12 weeks, and the dominant cluster at each of the eight time points is
11 / 2 / 2 / 0 / 0 / 4 / 10 / 1 exactly as published.

**The one disagreement, reported and kept:** the preprint says the dominant cluster constitutes "50% or more of
the tumor" at any given time. Recomputed, three time points fall just below: 2 wk 48.5%, 4 wk 48.5%, 22 wk (R)
48.0%. The other five are 57.6-76.0%. One further claim is a range ("0.4% to 13%" for the minor preCx clusters;
ours 0.5%-13.4%) and is recorded without a pass or fail, because no tolerance for it was stated in advance.

**Two things the preprint leaves open, recorded rather than resolved.** Table 1's seven GEPs cover 16 clusters:
**clusters 2 and 17 belong to no GEP**. And **cluster 12** is listed in the Results text among the ARlow PRAD
clusters while Table 1 places it in GEP4, "PRAD ARhigh clusters from preCX tumor: 11, 12, 15". The state map
follows the Results text and carries the Table 1 assignment beside it in `STATE_MAP.tsv`.

### 9.4 The two gates, which are different things

| unit | nS | nT | converged | MNN obs | ref | dis | **MNN correction gate** | source rejected | target rejected | active mass |
|---|---|---|---|---|---|---|---|---|---|---|
| preCx -> 2 wk | 1,661 | 6,004 | yes | 0.144 | 0.990 | 0.419 | **closed** | 0.786 | 0.615 | 0.076 |
| 2 -> 4 wk | 6,004 | 5,264 | yes | 0.639 | 0.986 | 0.461 | **open** | 0.107 | 0.059 | 0.604 |
| 4 -> 8 wk | 5,264 | 1,139 | yes | 0.255 | 0.975 | 0.456 | **closed** | 0.588 | 0.263 | 0.217 |
| 8 -> 12 wk | 1,139 | 12,863 | yes | 0.162 | 0.988 | 0.494 | **closed** | 0.241 | 0.293 | 0.382 |
| 12 -> 16 wk | 12,863 | 3,987 | yes | 0.127 | 0.979 | 0.497 | **closed** | 0.786 | 0.463 | 0.095 |
| 16 -> 20 wk (R) | 3,987 | 1,355 | yes | 0.076 | 0.989 | 0.387 | **closed** | 0.957 | 0.594 | **0.015** |
| 20 -> 22 wk (R) | 1,355 | 19,453 | yes | 0.085 | 0.997 | 0.679 | **closed** | 0.511 | 0.178 | 0.294 |

Read from the seven `fit.json` directly. All seven converged on both loops, `cycle` false, `criterion_a.problems`
empty, and the gates are the dense ones; dense and blockwise differ in no gate decision.

**The "open / closed" column is the MNN correction gate**: `open = ref > dis and obs > dis`, and it decides only
whether the local displacement correction is applied to the target coordinates. **It is not the per-cell rejection
gate.** The rejection columns come from the ConfidenceOT-UOT fit itself and exist for every unit, open or closed.
Six of seven closed means the correction was applied once, and the fits are otherwise unaffected.

**What a small active mass does and does not mean.** `active mass` is the retained x retained transported mass. At
16 -> 20 wk it is 0.015, so for that pair the correspondence is **effectively empty** and no state-level
correspondence will be drawn from it beyond saying so. A high rejected fraction is a statement about
**correspondence in this geometry**, not about cell death, population loss or a lineage transition; the figure
must not be read that way, and the caption says so.

### 9.5 The pipeline, drawn before the figure

```
 GSE297328 deposit, authors' QC already applied   51,726 cells x 29,622 genes, 8 samples
     |   one tumour per time point; no biological replicate anywhere
     |   01_prepare.py ltl331     no filter, no cap, no subsample
     v
 8 condition sides   preCx 1,661 | 2wk 6,004 | 4wk 5,264 | 8wk 1,139
                     12wk 12,863 | 16wk 3,987 | 20wkR 1,355 | 22wkR 19,453
     |   02_ot.py  ranknm512-expected|none|scale|cos|pca50, W_full, symmetric min MNN gate,
     |             ConfidenceOT-UOT M4-E, eps 0.1, lambda 1, acceptance 0.99   (job 1254429, frozen)
     v
 7 adjacent-pair units -> cells.tsv.gz (51,726 rows x 208 cols)
     |      a middle time point carries TWO independent gates, as target of the earlier pair and
     |      as source of the later one; they are never merged (gates_per_side.tsv, 14 rows)
     |
     +--> joint UMAP, computed once over all 51,726 cells, reused by every panel
     |        CP10k -> log1p -> HVG seurat 2,000 -> PCA 50 (seed 0)
     |        -> umap-learn 15 neighbours, min_dist 0.3, euclidean, seed 0, subsample none
     |
     +--> links_<pair>.tsv.gz    500 largest retained->retained entries, rebuilt from the dual
     |                           potentials and checked against cells.tsv.gz masses (max abs
     |                           difference 1e-16 on every row and column of all 7 pairs)
     +--> flows_seurat_clusters.tsv   state x state transported mass, per unit
     +--> deg_index.tsv (98 contrasts) + gsea (job 1285143)
     v
 Figure 4, panels a-f
```

### 9.6 What each panel measures, declared before it is drawn

| Panel | Shows | Metric, and what it is computed over | Denominator / limit |
|---|---|---|---|
| a | Design: PDX, kidney-capsule graft, castration, 8 collections, scRNA-seq | cell counts per time point | one tumour per time point; no replicate |
| b | One joint UMAP, coloured by the four states; 8 chronological snapshots | fraction of the time point's cells in each state | all 51,726 cells, no subsample |
| c | Retained / rejected on the same UMAP, **source side and target side of every pair separately** | rejected fraction = rejected cells / that side's cells | 14 panels, one per pair x side |
| d | **The bar panel** (added 2026-12-28 on the user's instruction, the grammar of `22_zebrafish_fig3_nbt.py` panel d): one stacked bar per fitted side, states stacked, solid retained and hatched rejected, with the side's rejected percentage under the bar; ribbons between a pair's two bars carry its retained->retained mass | each segment is that state's cells over **that side's** cells; the solid part is its retained cells over the same denominator; a ribbon's thickness at the source end is the state's retained share times its row share of the pair's mass, and at the target end its column share | a middle time point gets two adjacent bars, never one; ribbons exist only where mass is transported |
| e | State-level correspondence: 4 x 4 heatmap of retained->retained mass per pair, plus the real coupling links of one open-gate and one near-empty pair | share of the source state's transported mass; MNN gate state and active mass printed on every pair | pairs with active mass < 0.10 are framed and read as near-empty, not as a correspondence |
| f | Key states on the fixed UMAP: AR / KLK3, NCAM1, ASCL1, FOXA2, VIM, and the authors' AD / NE / EMT UCell panels | log1p CP10k expression; `scanpy.tl.score_genes`, ctrl_size 50, n_bins 25, seed 0 | descriptive; each panel on its own 1st-99th percentile range, so no shared colour bar |
| g | DEG and hallmark GSEA, retained vs rejected within one time point, pair side and cluster | Wilcoxon rank-sum per cell; hallmark GSEA prerank | **cell-level only, exploratory**: one tumour per time point means no pseudobulk and no replicate-level test. `deg_pseudobulk.tsv.gz` is empty by design, not by failure |

**Nothing here is called lineage tracing.** The OT links expression states between two tumours collected at
different times; it does not follow a cell to its descendant.


### 8.8 Figure 3, NBT-style pass (2026-12-28)

User: the design of 8.7 is right but the figure is not NBT style. Same data, same panels; `22_zebrafish_fig3_nbt.py`
(imports 21_), output `results/app_full_20261220/figures/zebrafish_nbt/{N1..N5,final}/`. Rules applied from the
nbt-figure-style skill: one bold lower-case letter per panel, no sub-numbering; short titles, every definition moved to
the caption, no paragraphs in the figure; frameless untitled keys next to the panel that first uses an encoding; type
only from the nbt_style scale (ticks 5.8, labels and titles 6.4, annotations 5.2, nothing under 5.0); left / bottom
spines, no grid, 0.55 pt lines and box outlines; UMAPs unframed with one UMAP1 / UMAP2 glyph, zooms with a thin
neutral frame; gene symbols italic; rows share left margins. Fibroblast states named by a gene are labelled with the
gene alone, in italic, under a "fibroblast states" bracket in the b key.

Letters (8.7 → 8.8): a design; b joint UMAP (b1); c calls per pair and side (b2); d fibroblast alluvial (b3);
e rejected % per fibroblast state (d1); f fibroblast rows of the transition matrix with denominators (c); g 7 dpi
*col12a1a* fibroblasts (d2); h markers (d3); i heart-level volcano (d4); j heart-level hallmark GSEA (d5); k program
scores per heart (d6).

| Version | Problems found and changed |
|---|---|
| N1 | mathtext italic set the digits of *col11a1a* upright; rows 4 and 5 overlapped (g counts on the i title, h key on the j title); f colour bar off the page; k label "estrogen early" clipped |
| N2 | italics by fontstyle (state labels = gene symbol), titles with a gene built from an italic and a roman text; rows re-budgeted; colour bar moved. Left: g title on the g subtitles, h title on the *postnb* title, a gap above e, b key gave no hint that the gene labels are fibroblast states |
| N3 | g title raised, h title dropped (the gene titles carry it), e moved up, bracket added; the bracket sat too far right |
| N4 | bracket next to the labels; key dots drawn as ellipses (radius in figure-width units on a non-square page) |
| N5 | true circles (Ellipse with width / height in their own units); nothing left |
| A1-A4 (panel a, user's icons 2026-12-28) | A1: icons placed (adult zebrafish → cryoinjury; one heart per time point, uninjured for Ctrl, injured for 3 / 7 / 30 dpi; dissociation → scRNA-seq); large empty band above the dissociation row, labels at two heights, no link from hearts to cells. A2: rows spread, labels aligned, one arrow from 30 dpi only, which read as if only 30 dpi was sequenced; top labels touched the Ctrl heart. A3: one bracket line joining all four hearts down to the cells; drew two arrowheads and a gap. A4: one polyline with a single arrowhead; nothing left |
| N6, final | full figure with the A4 panel a; nothing left |

**Caption, Figure 3 (supersedes 8.7).** **a**, Design: adult zebrafish, ventricular cryoinjury, untreated arm (Hu et al.,
Nat. Genet. 2022); hearts collected uninjured (Ctrl) and 3, 7 and 30 days post injury, dissociated and profiled by
single-cell RNA-seq; cells and hearts per time point; arrows, the three consecutive pairs fitted with ConfidenceOT-UOT under
the frozen configuration on every author QC cell (per-pair rejection, coupling mass and calibration in Fig. S3a).
**b**, Joint UMAP of all 140,379 cells (CP10k, log1p, 2,000 HVGs, 50 PCs, 15 neighbours, min_dist 0.3, seed 0; display
only, not used by OT), author cell types; fibroblast states are labelled by the gene they are named after. **c**,
Retained and rejected cells per pair (rows) and side (columns). **d**, Fibroblast states over time: per time point, its
fibroblasts as target of the previous pair (left bar) and as source of the next (right bar); segment, the state's share
of the time point's fibroblasts, solid retained, hatched rejected; number, % of the bar rejected. Bands, retained→
retained coupling mass between fibroblast states (rebuilt from the fitted potentials, summed over cells); each end is
that mass as a share of all retained→retained mass leaving (source) or entering (target) the state, times the state's
retained share, so the unbanded part of a retained segment is mass exchanged with other cell types (f). **e**, Rejected
fraction of each fibroblast state per pair and side (%); hatched, fewer than 10 cells. **f**, Share of each fibroblast
state's retained→retained coupling mass by target group (rows sum to 1), with the % of the state's cells retained and
the state's % of the pair's retained→retained mass. **g**, 7 dpi *col12a1a* fibroblasts on the fixed UMAP as target of
3→7 dpi and as source of 7→30 dpi. **h**, Expression on the same zoom (log1p CP10k, 0 to the 99th percentile in the
zoom); genes: exported markers with heart-level FDR < 0.05 in i, two per direction. **i**, Pseudobulk DESeq2, rejected vs
retained 7 dpi *col12a1a* fibroblasts as source of 7→30 dpi, paired by heart (5 hearts with ≥ 10 cells in both groups),
BH FDR; labels, the three lowest FDR per direction and the genes of h. **j**, Hallmark GSEA (gseapy prerank on the Wald
statistic, ZFIN orthologs) for the two 7 dpi *col12a1a* contrasts, heart level; the 15 sets at FDR < 0.05 in the 7→30
contrast. **k**, Program scores (scanpy score_genes) averaged per heart, retained vs rejected, for the 5 hearts of i,
centred and scaled per program; n/5, hearts with rejected > retained; programs, the two highest and two lowest NES
among the FDR < 0.05 sets of j. Rejection denotes no reliable transcriptional counterpart in the paired time point under
this model; it does not denote cell death or a new population, and OT correspondence is not lineage. Ctrl→3 and 3→7 dpi
did not reach the 0.99 held-out acceptance (Fig. S3a).

### 9.7 The four rendered iterations, and what each one changed

Every version was rendered to PDF and PNG and looked at; nothing below was changed on the strength of reading the
code alone. Outputs in `results/app_full_20261220/figures/ltl331/<version>/` (gitignored), with
`source_data/` and `figure_provenance.json` beside each.

| Version | Checked | Found, and fixed in the next version |
|---|---|---|
| V1 | data correctness, cell-id alignment, agreement with the paper | **Data correct**: the 14 rejected fractions printed on panel c equal `gates_per_side.tsv` to the percent, the seven active masses equal `fit.json`, the state colouring reproduces the published composition. **Layout broken**: panel e was drawn on top of panel d, d's titles collided with each other, ~1.1 in of dead space above f, f's columns were in alphabetical order (`w0-2, w12-16, w16-20R, w2-4, ...`) rather than the experiment's, and three labels ran off the sheet |
| V2 | biological narrative, UMAP layout, logic between panels | Layout rebuilt as explicit top-down blocks, so no two panels can collide; f's columns ordered by the experiment; a second links panel added so that an open gate and a near-empty one are shown side by side. **Found**: the twelve panels of e each had their own colour range but shared one colour bar, which asserts a scale that is not drawn; the c key had drifted next to d; "no mass" and "share 0" were both white in d |
| V3 | the encodings themselves | Shared colour bar on e removed and each panel's 1st-99th percentile range printed in its own corner; "no mass" in d given its own grey with a key entry. **Found**: the c key now overlapped d's title, and e's second title line was clipped at the right edge |
| V4 | final legibility pass | c's key moved into the free space beside its own bottom row; e's title split over two lines inside the sheet. No overlap, no clipping, every encoding keyed once |
| V5 | **the bar panel added** (user: "还有bar plot哈，参考PPT的chat对话"). Its grammar is taken from `22_zebrafish_fig3_nbt.py` panel d, written the same day in the deck conversation: stacked composition per fitted side, solid retained / hatched rejected, rejected % under each bar, alluvial ribbons carrying the retained->retained mass. Panels relettered a-g and the sheet set to 180 x 247 mm, the full-page limit | The bar panel carries the whole narrative at a glance. **Found**: d's time-axis labels collided with e's title, the two links panels' titles ran into each other, f's per-panel ranges touched g's title |
| V6 | the three collisions | Blocks re-spaced; links titles shortened. **Found**: b's title sat above the sheet edge, and the links titles still ran into e's section title |
| V7 | the top and the right | b's UMAP and title moved inside; links titles cut to two lines. **Found**: e's section title was long enough to reach the links panels |
| V8 | final | e's section title shortened, its second clause moved to the caption. No overlap, no clipping, nothing outside the sheet |
| V9 | the user showed the deck's own LTL331 alluvial and asked whether the figure was only half done | **It was.** Four states hid the pre-EMT clusters, the intermediate and the ASCL1 split, which is what the paper is about. Rebuilt on the eight states of 9.3 with the deck's palette, and the retained / rejected key moved next to the state key in b so one legend serves b, c and d. **Found**: eight-state matrices in e no longer fit beside the links panels |
| V10 | the e row | Matrices shrunk to 0.06 in cells with no tick labels - eight labels cannot fit - and the state order carried instead by colour strips down the left and along the bottom of every matrix, keyed by b's legend. No overlap; the diagonal walking from PRAD to NEPC across the seven pairs is legible |

### 9.8 Figure 4 caption

**Figure 4. ConfidenceOT on the LTL331 patient-derived xenograft model of neuroendocrine transdifferentiation.**
All panels use the 51,726 cells of GSE297328 with no subsampling, the frozen application configuration
(`ranknm512-expected|none|scale|cos|pca50`, W_full coordinates, symmetric min MNN gate, ConfidenceOT-UOT M4-E,
epsilon 0.1, lambda 1, within-side split null, acceptance 0.99), and one joint UMAP computed once over all cells
(CP10k, log1p, 2,000 Seurat HVGs, 50 PCs, umap-learn with 15 neighbours and min_dist 0.3, seed 0) and reused
without recomputation.
**(a)** The biological design, drawn as a schematic in two layers. Top: the patient's prostate tumour
(LTL331, PRAD, AR+), grafted under the renal capsule of a male NOD-SCID host at the 11th graft generation, and
each collected tumour dissociated for 10x 3' v3.1 sequencing. Bottom: the eight collections, with the cells each
contributed; the host is castrated at week 0, between the pre-castration tumour and the 2-week collection, and
the two relapse collections (the deposit's own term, at 20 and 22 weeks, marked R) carry the same warm ink as
the castration marker. The time points are drawn equally spaced and are **not to scale**, the tumour icon is the
same size at every point and is never scaled by cell count, and **one tumour was collected per time point, so
the design contains no biological replicate**. Cell numbers are those passing the authors' quality control,
which was applied before deposit. The schematic's palette is disjoint from the state colours of b-g, so that no
shape in it can be read as a key. ConfidenceOT was fitted on the seven adjacent pairs of this series - preCx to
2 wk, 2 to 4, 4 to 8, 8 to 12, 12 to 16, 16 to 20 wk R and 20 to 22 wk R - so each middle time point enters two
fits, once as the target of the earlier pair and once as the source of the later one, and the two gates are
never merged; those fits are the subject of c to e and are not drawn in a.
**(b)** The joint UMAP coloured by the authors' states. The 18 published clusters are grouped into eight states -
AR-high PRAD (11, 15), AR-low PRAD (0, 2, 5, 8, 12, 16), pre / early EMT (4, 6), the intermediate EMT / stem
cluster (17), ASCL1-positive NEPC (10), early ASCL1-negative NEPC (13), the terminal NEPC state (7) and the
remaining ASCL1-negative NEPC clusters (1, 3, 9, 14) - each quoted from Sar et al., bioRxiv 2025.04.25.650369v2
in section 9.3; the Genome Medicine version of that paper could not be retrieved while this figure was made and
its annotation is not assumed to be identical. The legend also carries the retained / rejected fill used in d.
Below, the same UMAP with one time point highlighted at a time.
**(c)** Retained and rejected cells of every pair and side. Each middle time point appears twice with two
independent gates, which are never merged: for example 12 weeks is 29% rejected as the target of 8->12 and 79%
rejected as the source of 12->16. The percentage is rejected cells over that side's cells.
**(d)** Composition of every fitted side. Each pair contributes two bars, the source on the left of its interval
and the target on the right, so a middle time point appears twice and its two gates are never pooled. Within a
bar the four states are stacked as fractions of that side's cells; the solid part of a segment is its retained
cells and the hatched part its rejected cells, and the percentage printed under the bar is the whole side's
rejected fraction. Ribbons between a pair's two bars carry its retained-to-retained transported mass, coloured by
the source state: a ribbon's thickness at the source end is that state's retained share times its share of the
mass leaving it, and at the target end its share of the mass arriving. Where a pair transports almost nothing the
ribbons are correspondingly thin; nothing is rescaled to fill the gap.
**(e)** Correspondence between states. For each pair, the retained-to-retained transported mass between the eight
states, normalised within each source state; grey marks a source state that transports no mass at all. Rows are the
source side and columns the target side, in the same order on every matrix: each is marked with its state's colour
and with the number 1 to 8 that b's legend gives that state, so a matrix can be read without counting cells and
without a second state key. Above each
matrix: whether the MNN **correction** gate is open - it decides only whether the local displacement correction is
applied, and is open for 2->4 weeks alone - and the active mass, the total retained-to-retained mass. A red frame
marks the pairs whose active mass is below 0.10, a threshold stated before the figure was drawn; for those pairs
the correspondence is effectively empty and is shown as such rather than drawn as a transition. At the right, the
120 largest real retained-to-retained links for one pair with an open gate and high active mass (2->4 weeks,
0.604) and one with a closed gate and almost none (16->20 weeks, 0.015). **These links are optimal-transport
correspondences between two tumours collected at different times; they are not lineage tracing, and a high
rejected fraction is a statement about correspondence in this geometry, not about cell death or the loss of a
population.**
**(f)** Molecular evidence on the same UMAP: the AR axis (AR, KLK3), the neuroendocrine marker NCAM1, the two NE
subtype factors (ASCL1, FOXA2), the EMT gene VIM, and the authors' AD, NE and EMT UCell panels scored with
`scanpy.tl.score_genes` (ctrl_size 50, 25 bins, seed 0). Each panel is scaled to its own 1st-99th percentile,
printed in its corner; there is deliberately no shared colour bar.
**(g)** Hallmark GSEA of rejected against retained cells, within one time point, one pair side and one author
cluster, for the clusters the paper places at the centre of the transition. Dots mark FDR < 0.05.
**This is a cell-level, exploratory comparison: with one tumour per time point there is no replicate-level test,
`deg_pseudobulk` is empty by design rather than by failure, and no claim here is a statement about tumours in
general.**

### 9.9 The ribbon geometry, checked and corrected

The first bar panel (V5-V10) scaled each ribbon end by a conditional share: the source end was the state's
retained share times its **row** share of the pair's mass, the target end its **column** share. Those shares sum
to one by construction, so the ribbons filled the retained segment of every bar **whatever the pair actually
transported**. A pair carrying an active mass of 0.015 therefore looked as connected as one carrying 0.604. That
is the renormalisation the specification forbids, and it was in the figure.

**What was checked before changing it.** The marginals of this fit are uniform, so a cell's nominal mass is 1/n on
its side and a group's nominal mass is its share of that side's cells: mass and bar height are the same units.
Measured on all seven pairs:

| pair | active mass | sum of the flow table | largest row mass / that state's retained share | same for columns |
|---|---|---|---|---|
| preCx->2 | 0.0758 | 0.0758 | 0.443 | 0.477 |
| 2->4 | 0.6038 | 0.6038 | 0.737 | 0.798 |
| 4->8 | 0.2168 | 0.2168 | 0.647 | 0.481 |
| 8->12 | 0.3818 | 0.3818 | 0.671 | 0.716 |
| 12->16 | 0.0947 | 0.0947 | 0.536 | 0.508 |
| 16->20R | 0.0155 | 0.0155 | 0.385 | 0.357 |
| 20R->22R | 0.2943 | 0.2943 | 0.748 | 0.531 |

The flow table sums **exactly** to `fit.json`'s active mass, and no state ever transports more than its retained
share, the largest ratio being 0.748 of a row and 0.798 of a column.

**The correction.** A ribbon's thickness is now the transported mass itself, the same at both ends, on the same
axis as the bars, and nothing is normalised per pair. The uncovered part of a retained segment is therefore
retained mass that went nowhere on the retained x retained block, and 16 -> 20 weeks draws ribbons covering 1.5%
of a bar - visibly almost disconnected. The drawing code asserts on every pair that the ribbons leaving a bar do
not exceed its retained height; the assertion has held on all seven.

### 9.10 Supplementary Figures S4 and S5: the 18-cluster result in full

`24_ltl331_supplementary.py`. Every one of the 18 clusters appears in every panel; none is dropped for being
small, for being almost entirely rejected, or for having no cells on a side.

| | |
|---|---|
| S4 a | the fixed joint UMAP, all 18 clusters, each numbered at its median position |
| S4 b | the same UMAP, one time point at a time |
| S4 c | cluster composition per time point, the shape of the paper's own Fig. 3A |
| S4 d | stacked retained / rejected bars per fitted side at cluster resolution, with the mass-true ribbons of 9.9 |
| S4 e | rejected % per cluster x pair, source side and target side separately. **A combination with no cells reads N/A, never a rejected fraction of zero**; fewer than 10 cells is marked with a dotted outline and still shown |
| S4 f | what the eight-state merge hides: the state's own rejected fraction against the range its clusters span |
| S5 g | the seven 18 x 18 correspondence matrices, row-normalised |
| S5 h | the same seven as transported mass, each on its own scale with its maximum printed |

Cluster colours are shades of their state's colour and the cluster order follows the eight states, so the
supplementary reads directly against the main figure.

### 9.11 What the eight-state merge does and does not hide

Same coupling, two resolutions; nothing refitted.

**It hides large differences in rejection inside one state.** The widest cases, all of them AR-low PRAD:

| pair | side | state rejected | clusters span | cells |
|---|---|---|---|---|
| 12->16 | source | 0.816 | 0.117 (c12) to 0.910 | 11,062 |
| preCx->2 | target | 0.699 | 0.014 to 0.842 | 5,061 |
| 4->8 | source | 0.631 | 0.117 to 0.828 | 4,846 |
| 12->16 | target | 0.269 | 0.000 to 0.722 | 614 |
| 16->20R | target | 0.805 | 0.000 to 1.000 | 41 |

The 41-cell rows are read with their n, not as fractions. The 11,062-cell row is not: at 12 -> 16 weeks the
state-level figure of 82% rejected is an average over clusters running from 12% to 91%.

**Some state flows are one cluster pair wearing a state's name.** For every state -> state flow worth more than
5% of its pair's active mass:

| pair | flow | share of the pair's active mass | cluster pairs carrying it | largest single pair |
|---|---|---|---|---|
| 16->20R | ASCL1+ -> ASCL1+ | 0.506 | **1** | **1.000** |
| 20R->22R | ASCL1+ -> terminal NEPC | 0.079 | **1** | **1.000** |
| preCx->2 | AR-high -> pre / early EMT | 0.171 | 4 | 0.951 |
| 12->16 | pre / early EMT -> itself | 0.193 | 4 | 0.748 |
| 4->8 | pre / early EMT -> AR-low PRAD | 0.111 | 10 | 0.719 |
| 16->20R | AR-low PRAD -> other NEPC | 0.136 | 12 | 0.706 |

The first row matters: **half of everything 16 -> 20 weeks transports is a single cluster mapping to itself
(c10 -> c10)**, inside a pair whose active mass is 0.015 to begin with. At state resolution that cell of the
matrix is the darkest one in the pair; at cluster resolution it is one square.

**What does not change.** The shape of the result is the same at both resolutions: correspondence within PRAD
through 2, 4, 8 and 12 weeks, correspondence within NEPC at 20 and 22 weeks, and almost none across the
transdifferentiation switch. The near-empty pairs are near-empty at cluster resolution too. **No conclusion in
the main figure rests on the merge**; what the merge costs is the spread inside AR-low PRAD, and S4 e and f are
there so that cost is visible.

### 9.12 Iterations V11 to V13

| Version | Checked | Found and changed |
|---|---|---|
| V11 | the ribbon geometry, and the complete cluster-level reporting | **The ribbon was renormalised per pair** (9.9) - corrected to mass-true, with the inequality verified on all seven pairs and asserted at draw time. S4 and S5 written: all 18 clusters in every panel, N/A where a cluster has no cell. **Found**: S4 left 2.5 in of dead space, S5's h title ran through g's second row |
| V12 | the two supplementary sheets | S4's foot now carries panel f, the merge-versus-cluster comparison; S5's blocks separated and its matrices enlarged. **Found**: the GSEA columns of the main figure still could not be placed without reading a long label |
| V13 | all three sheets together | Main g gained a white rule between pairs and a source / target strip with its own key; S4 gained air between c and d; S5's matrices enlarged again to use the sheet. Rendered and inspected; no overlap, no clipping |


### 9.13 Panel a redesigned on the project's own line art (V14 / V15, 2026-12-28)

User request 2026-12-28: rebuild panel a around four supplied line-art icons (a mouse; the same mouse with a kidney
and a graft nodule; a patient silhouette with a pale tumour; the same silhouette with a dark red tumour).

**The icons are vector, not a bitmap.** The four drawings are flat-colour artwork on a transparent ground, so
`26_cartoon_assets.py` converts them exactly rather than tracing them: every opaque pixel is assigned to one of four
classes by its own colour - stroke (achromatic and dark), blue (kidney), pink (ears, paws, tail, tumour tissue), fill
(the pale body) - and each class mask is contoured with `cv2.findContours(RETR_CCOMP)`, simplified at 0.9 px and
normalised to unit height. Fill masks are dilated by 3 px, half the stroke width, so no white seam shows under the
outline; the classes are drawn back to front, so that overlap is covered. Output `assets/cartoons.json` (74 KB, 68
rings, 4,181 points), with the md5 of each source image; `23_ltl331_figure.py` draws it as `PathPatch`es. Nothing in
panel a is rasterised: the 79 image objects in the PDF are the UMAP scatters, which were already rasterised by design.

**What the panel now shows**, left to right: the patient's AR+ PRAD **+** the male NOD-SCID host, an arrow labelled
*graft*, the same host carrying the graft under the renal capsule (a hairline leader runs from the graft nodule to its
caption; the leader's start is computed from the blue layer's own extent, not hard-coded), a dashed arrow labelled
*castration, week 0 / relapse by 20 wk*, and the relapsed tumour as the clinical entity it models. The mice are drawn
at 0.27 in and the people at 0.33 in, aligned on a shared centre line: that is both true to scale and what lets four
icons share one row 3.80 in wide. Below it, unchanged in content: the eight collections with their cell counts from
the same table the other panels read, the no-replicate statement, and the seven adjacent-pair fits.

**Three decisions worth recording.**

| Decision | Why |
|---|---|
| The cartoon palette is disjoint from the state colours of panels b-e | A drawn shape must not be readable as a key. Pale `#E9CBCB` tissue and `#BF645B` for the relapsed tumour are in neither `SCOL` nor the retained / rejected pair |
| The two human icons differ only in the tumour's colour | That is the one comparison they are there to make: AR+ PRAD against treatment-induced NEPC |
| All four icons are drawn, with the first two joined by `+` rather than by an arrow | A chain `patient -> host -> grafted host` reads as two mice in sequence, which is wrong: there is one host. `tumour + host --graft--> grafted host` states the same step with no second animal implied. `figure_provenance.json` records which icons are drawn |

The arrow into the relapsed tumour is dashed because it is a correspondence, not a procedure performed on a patient;
the solid arrow is the one experimental step the panel draws. "schematic" is stated in the panel title, not as grey
text inside the drawing.

| Version | Checked | Found and changed |
|---|---|---|
| V14 | panel a, rendered and viewed at full size three times | First attempt: the castration arrow was drawn as an arc from the third icon back to the timeline and swept across both mice and all three captions - removed, and castration moved onto the arrow that spans the time course. "schematic" had been set as grey text in the drawing - moved into the panel title. The plain mouse and the grafted mouse stood next to each other for one step, so the plain mouse was dropped. The leader to the kidney started at the kidney's centroid and crossed the hind leg - moved to the graft nodule and shortened |
| V15 | the four icons in one row, then the whole page | User asked for all four. The redundancy of V14 is resolved by the grammar rather than by removal: `tumour + host --graft--> grafted host`. Mice reduced to 0.27 in, people to 0.33 in, centres aligned, captions shortened so that neighbouring captions do not touch; the kidney leader re-anchored to the smaller icon. Whole page re-rendered and viewed: no overlap between a and b, and the rest of the figure is untouched. Supplementary S4 and S5 have no design panel and are unchanged |


### 9.14 Panel a rebuilt as a four-station schematic (V16, iterations A1-A5, 2026-12-29)

User request 2026-12-29: panel a only. Panels b-g, the OT fits, the UMAP, the preprocessing and every parameter are
untouched; nothing was rerun. The figure is rendered as V16 and panel a is also kept on its own under
`results/app_full_20261220/figures/ltl331/panel_a/` as `A1`-`A5` plus `panel_a_final` (PNG, PDF and SVG each).

**The deposit's own words, re-read before writing any label.** `GSE297328_family.soft.gz` was fetched again from
the NCBI FTP mirror (the GEO web page is behind a CAPTCHA). All eight samples read `tissue: prostate` and
`LTL331; 11th genenation ... tumor`, the week counts are `N weeks after PDX host castration`, and 20 and 22 weeks
are the deposit's own `relapsed tumor`. So "host castration", "11th generation" and "relapsed" are quoted, not
inferred. The titles end in `tumor 1` or `tumor 2`, a tumour index that repeats across time points, so it does not
identify an animal: the panel says **eight separately collected tumours, one per time point**, which the deposit
supports, and says nothing about how many hosts, which it does not.

**The four stations**, replacing the three-icon chain of V15:

| Station | Drawn as | Why it changed |
|---|---|---|
| Patient prostate tumour | a drawn bladder, prostate, prostatic urethra and a tumour nodule | The human silhouette could not show *where* the tumour was; a prostate can. The nodule is the traced tumour, so one shape means tumour tissue everywhere in the panel |
| PDX host | the traced mouse with the kidney and the graft, hairline leader to its caption | unchanged |
| Collection and library | the traced tumour, an arrow, eleven dissociated cells, caption `10x 3' v3.1` | V15 ended the row with a **human** icon for the relapsed graft. That was wrong: the relapsed tumour is in the mouse, and the icon could be read as re-implantation into a patient. Both human icons are now unused |
| The time course | its own layer below | - |

**The timeline.** The black ellipses of V13-V15 meant nothing; each time point is now the small tumour icon, the
same shape at the same size everywhere - **the icon is never scaled by cell count, and no tumour-volume curve is
drawn**, because the design supports neither. `host castration, week 0` is a dashed rule between preCx and 2 wk, in
the same warm ink as the two relapse labels and the two warm tumour icons, which is the panel's only use of that
colour and is keyed in one line. The note states that the points are equally spaced and not to scale, and that
there is no biological replicate.

**The analysis layer is separated from the experiment.** The seven adjacent-pair arrows now sit in their own tinted
band, labelled `ConfidenceOT analysis`, drawn in a colour (`#5B7C8D`) used nowhere else: they are a computational
correspondence, not an observed transition, and the band is what says so. No rejection rate or effective mass
appears here - panels c to e carry those.

**Line weight.** The traced artwork's outline measures 0.0073 icon heights (signed contour area over half the
contour length), which is under 0.2 pt at the sizes used - thinner than most journals' minimum rule. Every outline,
traced or drawn, now gets 0.15 pt of stroke added, so the drawn prostate and the traced mouse match and both print.

| Iteration | What was checked | Found and changed |
|---|---|---|
| A1 | scientific correctness: organ, graft site, castration timing, relapsed tumour, counts, and whether experiment and analysis are told apart | The dissociated cells were `Circle`s in an axes whose x and y units differ, so they drew as ellipses - replaced by a dot helper that scales each axis separately. `host castration, week 0` sat in the time-label row and ran through "2 wk" and "4 wk". "relapsed tumours" ran into "22 wk R". The standalone sheet clipped its own title |
| A2 | visual storytelling, read as someone who has not read the paper | The note under the timeline was 4.6 in of text in a 3.80 in panel and ran off **both** edges - shortened, with the relapse key moved up beside the castration label. The first caption overran the left edge - the whole chain shifted right. The bladder sat on the prostate like a separate cap |
| A3 | the prostate at its printed size, magnified from the rendered PNG | Still read as a circle with a blue hat: the gland was flattened and widened, the bladder enlarged and seated in the notch, the urethra darkened, the nodule enlarged, the icon taken to 0.40 in |
| A4 | the panel inside the whole page, against panel b | The timeline guide lines ran through the `ConfidenceOT analysis` label - stopped below it |
| A5, final | the finished panel at full size, and the page | No overlap, no clipping, nothing off the sheet. `panel_a_final.svg` carries no embedded image: the panel is entirely vector |

### 9.15 The analysis layer leaves panel a (V17, iterations B1-B3, 2026-12-29)

User request 2026-12-29: drop the grey `ConfidenceOT analysis` band, its seven arrows and its note from panel a,
keep the PDX establishment, castration, collection, library and all eight time points, enlarge what remains and
redistribute the space. Panel a is now about the biological design only; the pairing moved into the Figure 4
caption, where it states the seven pairs and the two-gate rule, and panels c to e remain its evidence. Panels b
to g, the OT fits and every parameter are untouched; nothing was rerun. Rendered as V17.

| Iteration | What was checked | Found and changed |
|---|---|---|
| B1 | the band removed and the remaining two layers enlarged into the space | Enlarged too far: the library station and its caption ran off the right edge and only one of the eleven dissociated cells was still on the sheet |
| B2 | the row refitted | Fits, but both layers sat in the upper two thirds with all the freed space at the foot |
| B3, final | spread, then the whole page | Drawing and time course each gained about a fifth in size, margins even, no overlap. The page is unchanged below panel a |

### 9.16 Panel e's states annotated on the matrices (V18, 2026-12-29)

User request 2026-12-29: annotate the cell types in panel e, directly or beside. Panel e is seven 8 x 8 matrices
0.48 in wide; the state names run to 23 characters, which neither the rows nor the columns can carry, and a second
named key in panel e would be a second legend for an encoding the figure already keys once in b.

So the states are **numbered 1 to 8** in the order b's legend lists them, and that number is printed beside the
colour strip on both axes of **every** matrix, not only the first - a reader looking at the fifth matrix does not
have to count cells back to the edge. b's legend now carries the same numbers, so the figure still has exactly one
state key. The panel title says `numbered 1-8 as in b's legend`.

The numbers lengthened the longest legend entry, `4 intermediate EMT / stem`, to the page edge; the key was moved
from x = 6.08 to 6.03 and widened to 1.00 in, which restores a 0.13 in margin. Rendered as V18 and checked whole.
Also corrected in the caption: panel e's text still said "between the four states" from the four-state draft.

**Only the current version is kept on disk** (user, 2026-12-29). `figures/ltl331/` held V1 to V18, 63 MB; V1 to V17
were deleted. V18 was first completed by rerunning `24_ltl331_supplementary.py --version V18`, and its S4, S5 and
every source-data table were checked against V15 before anything was removed: identical, the two `.tsv.gz` files
differing only in the gzip timestamp. The panel a iterations under `figures/ltl331/panel_a/` are kept, since
sections 9.14 and 9.15 cite them and the earlier ones cannot be re-rendered from the current code. Everything here
is generated output and is gitignored; V18 is reproduced by `23_ltl331_figure.py --version V18` and
`24_ltl331_supplementary.py --version V18`.

### 9.17 Figure 4 as slides, and one defect it exposed (2026-12-29)

User request 2026-12-29: put the figure on slides, pictures only, a + b together, c alone, d + e together,
f + g together. `27_ltl331_slides.py` cuts the rendered page into four bands and places each on its own slide.

**The cuts are at gaps the layout already has**, taken from `23_ltl331_figure.py`'s own block arithmetic rather
than by eye (inches from the foot of the 9.72 in page): a + b 6.865-9.720, c 5.075-6.865, d + e 2.315-5.075,
f + g 0.000-2.315. Each boundary falls between the bottom of one block and the top of the next block's title,
so no cut crosses a panel, a title or a tick label; all four bands were rendered and inspected.

**The deck.** Base `Progress_report2026_1229_before_fig2.pptx` (22 slides, 13.333 x 7.5 in), written out as
`Progress_report2026_1229_fig4_ltl331.pptx` with four slides appended - the base file is not modified, and
neither is `Progress_report2026_1229.pptx`, which was open in PowerPoint at the time and is another session's.
The new slides reuse the deck's own chrome, copied from its last slide: the logo at 0.10/0.10, the burnt-orange
footer bar, the slide number. Each band is centred in the deck's content area at its 12.14 in width, which puts
the figure on the slide at 234 ppi - the same effective resolution as the deck's existing figures. No text is
added to the slides; panels keep the titles they have in the figure.

**A defect the magnification exposed.** At 1.7x, panel g's title line was seen to run into the source / target
key. The key moved from `y7 + 0.52` to `y7 + 0.44` and `dot: FDR < 0.05` from `+ 0.44` to `+ 0.36`. The first
attempt at that edit put a comment at the end of the `kg = sh.ax(...)` line, which commented out the rest of it:
the key axes then drew its own spines and 0-1 ticks over the heatmap. Caught on the next render and fixed. V18
was re-rendered; only panel g's key block moved.

### 9.18 LTL331 rebuilt as a narrowing argument (N1-N10, 2026-12-29)

User request 2026-12-29: the LTL331 application is scientifically weaker than the zebrafish one; rebuild it so it
narrows from the whole tumour to one population to its molecules, and say what ConfidenceOT adds beyond the
paper. Nothing was refitted, recalibrated or re-preprocessed; every number comes from the frozen rerun.
`28_ltl331_candidates.py` chooses the focus, `29_ltl331_figure_v2.py` draws the page and its supplement.

**The mass accounting was checked, not assumed.** On all fourteen fitted sides sum(mass_all) = total_mass and
sum(mass_active) = active_mass to 3e-13, mass_active is 0 for every rejected cell, and **no cell has mass_all
above its nominal 1/n**. The brief was right to warn that a UOT marginal need not stay under its nominal value:
because it does here, the per-side split into active / to-a-rejected-partner / untransported is a partition and
panel e is not a forced percentage. Every side transports only 0.73-0.78 of its nominal mass.

**Choosing the focus.** Five criteria were written into the script before any number was read (300 cells on the
side; rejection in [0.10, 0.90], two-sided so a population is neither excluded for a low rate nor chosen for the
highest; pair active mass >= 0.05; the state fitted on both sides of one middle collection; |AUROC - 0.5| >= 0.10
on one of the authors' own programmes). Eleven of 64 non-empty state x pair x side combinations pass, and
supplementary panel c plots all 64 with the criteria drawn on it, not only the winner.

**The focus: 12 wk AR-low PRAD, 11,062 cells**, the only large population fitted twice.

| | rejected | active mass | share of that pair's active mass |
|---|---|---|---|
| target of 8 -> 12 wk | 0.295 | 0.332 | 0.87 |
| source of 12 -> 16 wk | **0.816** | 0.071 | 0.75 |

**Two results in it.**

1. *The two gates are nested.* both 2,035 · backward only 5,768 · neither 3,258 · **forward only 1**. Of
   11,062 cells, one is retained forward but not backward. Correspondence is lost in one direction, not
   reshuffled.
2. *What the forward gate separates is the AR axis, and it survives depth.* AUROC rejected vs retained:
   AR 0.581, NKX3-1 0.626, FOLH1 0.588, the authors' AD programme 0.587 and PRAD panel 0.613 - **the same sign in
   every one of the four depth quartiles**. CHGA, SYP, ASCL1, INSM1 and NCAM1 sit at 0.50: at 12 weeks the NE
   markers are simply off, so this is loss of the AR axis, not NE gain. Replicated in a second state at the same
   collection, 12 wk pre / early EMT (AR 0.616, NKX3-1 0.608, FOLH1 0.614, n = 1,635).
   The depth control is reported beside it: total counts gives AUROC 0.664, which is why the raw DE list is
   topped by ribosomal genes. They are shown faded rather than filtered out, and the depth-stratified AUROC, not
   the fold-change list, is the evidence.

**What is new against the paper.** Sar et al. describe the PRAD -> EMT -> NEPC trajectory between clusters. This
says something inside one cluster at one collection: cluster 0 at 12 weeks is not homogeneous with respect to
the next tumour, and the part with a counterpart at 16 weeks is the part that has already lost the androgen
programme. Cluster-level heterogeneity is in the same direction (forward rejection c12 0.117, c8 0.552,
c0 0.865, c16 0.910; c12 also has the lowest mean AR).

**What is not claimed.** Rejection is not death, the gate is not lineage, a low active mass is not proof that no
intermediate exists, and the AR association is not causal. The series has one tumour per collection, so every
cell-level contrast is exploratory and cells are not replicates.

**The page.** a design · b joint UMAP and the eight collections · c the mass-true alluvial · d rejection per
state and side · e where each side's nominal mass goes · f the focal population in its two fits · g the two
gates crossed, per cell and per cluster · h the AR axis then NE on the same cells · i one DE contrast ·
j programmes with the depth control. Supplement S6: the fourteen gate UMAPs, the fourteen state matrices
(absolute and row-normalised), and the full candidate assessment.

| Iteration | What was checked | Found and changed |
|---|---|---|
| N1 | scientific correctness: cell ids, annotation, gate definitions, mass accounting, focal choice | Twelve panels rendered, but the page overflowed the sheet and four row titles ran into the row above. The absolute matrices were invisible: a linear scale on a shared maximum leaves every pair but 2->4 blank, so they went to a square-root scale |
| N2-N4 | the layout, on a cursor that walks down and cannot be moved back | The cursor's assert caught a 0.19 in overflow instead of letting it run off the page. d's tick labels hung into the e/f titles; f's rotated axis label crossed them; e's 0.126 in columns put "16->20R" on top of "20R->22R" |
| N5 | the narrative, read as a reader who has not seen the paper | Twelve panels fitted, but the biological payload had the thinnest rows on the page. The fourteen gate UMAPs and the fourteen matrices moved to the supplement - panel d says per state and per side, with numbers, what the UMAPs say spatially - and the focal chain took the space |
| N6-N9 | the focal chain at full size | The DE list is topped by ribosomal genes, which the depth difference predicts: shown faded and labelled rather than filtered. Row titles still sat on the panels' own titles - `row()` puts the content top exactly at the title baseline, so the clearance has to live inside content_h; raising title_h moves both and changes nothing |
| N10, final | the whole page, and the supplement | b2's facet labels collided at a 0.545 in pitch; c's title crossed the alluvial's rotated y label. The supplement was rebuilt on the same cursor, losing 1.7 in of dead space |

**Verdict on the five questions** is in the session reply and stands on the tables in
`figures/ltl331/N10/source_data/` and `figures/ltl331/assessment/`.

### 9.19 The revision that changed the conclusion: depth adjustment, and the transport put back (R1-R4, 2026-12-29)

User request 2026-12-29, ten points. The two that mattered scientifically were 5 and 6: total counts reach
AUROC 0.664 against the programmes' 0.59-0.61, and agreement of sign across depth quartiles does not show the
confounding is gone. `30_ltl331_focal_stats.py` does the work the quartile check was not.

**The focused transport, verified twice.** Read from each fit's own retained x retained cluster table; each
state table sums to that pair's `active_mass`, and the focal row and column equal the per-cell `mass_active`
of the same cells to 1e-9.

| into 12 wk AR-low PRAD, from 8 wk | mass | share | out of it, to 16 wk | mass | share |
|---|---|---|---|---|---|
| AR-low PRAD | 0.3048 | **91.9%** | pre / early EMT | 0.0392 | **55.0%** |
| pre / early EMT | 0.0264 | 8.0% | AR-low PRAD | 0.0291 | 40.9% |
| everything else | 0.0005 | 0.2% | everything else | 0.0029 | 4.1% |
| **total** | **0.3317** | | **total** | **0.0712** | |

The population's correspondence does not only shrink by a factor of 4.7 on the way out, it changes
destination: it arrives almost entirely from its own state and leaves mostly to a different one. The share
column is meaningless without the total beside it, which is why the panel prints both.

**The depth adjustment, and what it did to the story.** Each programme and marker refitted as
`rejected ~ term + log10(counts) + log10(genes) + mito`, all terms standardised, and separately compared on
2,036 rejected / retained pairs matched on log10 counts to within 0.05 dex (depth AUROC after matching: 0.500).

| term | OR unadj | OR adj (95% CI) | p adj | AUROC all | AUROC matched |
|---|---|---|---|---|---|
| NKX3-1 | 1.58 | **1.28** (1.21-1.36) | <1e-15 | 0.626 | **0.593** |
| PRAD panel | 1.48 | **1.34** (1.27-1.42) | <1e-15 | 0.613 | **0.595** |
| AD panel | 1.33 | **1.25** (1.19-1.32) | <1e-15 | 0.587 | **0.568** |
| FOLH1 | 1.36 | 1.17 (1.11-1.23) | <1e-7 | 0.588 | 0.552 |
| AR | 1.37 | 1.14 (1.08-1.20) | <1e-5 | 0.581 | 0.541 |
| KLK3 | 1.12 | 1.06 (1.00-1.12) | 0.063 | 0.522 | 0.508 |
| TMPRSS2 | 1.13 | 1.02 (0.96-1.07) | 0.577 | 0.559 | 0.508 |
| NE panel | 0.55 | 0.78 (0.73-0.83) | <1e-15 | 0.307 | 0.419 |
| **Neuroendocrine panel** | 0.57 | **1.04** (0.95-1.13) | **0.375** | 0.327 | 0.457 |

**The AR-axis association survives both adjustments but is weak**: the best single marker is NKX3-1 at a
matched AUROC of 0.593 and an adjusted 1.28-fold odds per SD. TMPRSS2 and KLK3 lose significance. **The NE
direction does not survive**: the Neuroendocrine panel's association is gone after adjustment. Section 9.18
overstated this; the corrected reading is in the table above.

**Wording corrected, per points 7 and 9.** pre / early EMT at the same collection is **consistency across two
states of one sampled tumour**, not independent biological replication - there is one tumour per collection,
so no independent replicate exists anywhere in this series. And the finding is **relatively lower AR-axis
expression**, not loss of androgen identity; the flat NE markers say those genes are not detected in these
cells at this collection, not that no neuroendocrine differentiation occurs.

**The figure.** The DE bar chart became a volcano with all 105 ribosomal and mitochondrial genes kept and
marked, nothing removed. Panel h is the focused transport, h and k carry absolute mass beside conditional
share and unadjusted beside adjusted, panel e became the per-state mass accounting of the two focal pairs,
and the aggregate version moved to the supplement with the gate UMAPs, the matrices and the candidates.

| Iteration | Found and changed |
|---|---|
| R1 | All panels in and the page fits, but h's and k's own titles ran into the row titles above - the clearance has to live inside content_h. A note block of prose had crept into the figure; notes belong in the caption, so it became the depth-matched AUROC panel instead, which shows the same thing as data |
| R2 | The log x axis leaked a "6x10^-0.7" minor tick under k; the volcano's ten ribosomal labels piled on each other and its key sat over k's row labels |
| R3 | Labels thinned to the AR-axis and NE genes, key moved inside the volcano, k's two sub-titles split. h's row title still ran into i's |
| R4, final | h's title shortened; supplement extended to four panels and re-laid on the same cursor |

**Recommendation: Supplementary, not main text.** The correspondence results are solid - the nested gates
(one cell of 11,062 retained forward but not backward), the 4.7-fold drop in transported mass with a change of
destination, the per-state mass accounting. The molecular result that would make it a *biological* main-text
application is weak after honest adjustment: a matched AUROC of 0.59 at best, with the NE half of the story
gone and one tumour per collection, so no replicate exists. The zebrafish application has multiple hearts and
should carry the main text. If LTL331 appears in the main text at all, it should be the transport and gate
structure, with the molecular panel stated as exploratory and attenuated.

### 9.20 Rebuilt from the original figure, with the focused levels added (W1-W5, 2026-12-29)

User correction 2026-12-29: the N and R series **replaced** the global correspondence results with a focused
statistical investigation. The intent was to **extend** the original figure. Rebuilt in `31_ltl331_figure_v3.py`
on 23_'s panels, in the zebrafish figure's three levels. Nothing refitted; the depth adjustment of 9.19 is
reused as it stands.

| Level | Panels |
|---|---|
| I, global | a design · b joint UMAP and the eight collections · c **all fourteen gate UMAPs, back in the main figure** |
| II, state-specific | d mass-true alluvial · e rejection per state and side, **with state names** · f where each source state's nominal mass goes, **all eight states x all seven pairs** · g **all seven state matrices, back in the main figure** |
| III, focal | h the focal population in a **zoomed region** of the same UMAP, and the two gates crossed · i its incoming and outgoing transport by named state · j its markers on the same region · k the volcano · l the programme distributions with the adjustment's verdict |

**Panel f is new work, not a relabelling.** For every source state of every pair it splits that state's own
nominal mass four ways: retained → retained **within the same state**, retained → retained **to other
states**, mass whose partner was rejected, and mass that never moved. The within / cross split comes from the
diagonal and off-diagonal of each pair's state matrix; the other two from the per-cell masses. The four sum to
the state's nominal mass, which is a partition only because 28_ checked that no cell exceeds its nominal 1/n.

**Panel g keeps the conditional matrices with each pair's absolute total printed beside it** and a red frame
under 0.10, so a concentrated row cannot read as strong correspondence; the absolute matrices are in the
supplement, as the brief allows.

| Iteration | Found and changed |
|---|---|
| W1 | All twelve panels in, 0.37 in to spare. Label collisions everywhere the page tightened: b2's and c's facet titles, d's rotated y label against e's title, e's pair labels at 0.082 in per column, i's state names running back into the crossed-gate panel, l's title against its own axes title |
| W2 | e's pair labels turned 90 degrees, i moved right, the facet pitches widened. The cursor's assert caught the 0.10 in this cost before anything ran off the page. g was still leaving 2.5 in of the page empty |
| W3 | g's matrices enlarged to fill the width; e's and f's titles separated; h's subtitles shortened. d's y label still reached its own title, and l's axes title still reached the row title |
| W4 | d given clearance above its axes, l's axes title split over two lines, and c's columns titled with the short pair names (23_'s `PLAB` swapped for the call only, so the old figure is untouched) |
| W5 | The odds ratios in l were drawn at the axes top, which is where its title goes - moved inside the axes |
| W6-W8 | d had no key of its own: the state colours are keyed once in b, but the **fill pattern** - solid retained against hatched rejected - and the **ribbon** are used by d alone and were only described in words. A key under d's axis now carries all three, and the title drops what it duplicates. The 0.13 in it costs came out of a, c and j. Then c's facet labels, the last collision on the page, were shortened by swapping `TLAB` for that call as well |
| W9, final | The user asked for the cell types to be keyed at d too. b's legend is five inches up the page and d, e, f and g all colour by state, so the one-legend rule gives way here: d's key is now two lines, the eight states above and the fill pattern and ribbon below. The 0.11 in came out of c, g, j and the gaps; 0.022 in is left at the foot |

**What the figure now says, and what it does not.** ConfidenceOT finds **partial and asymmetric transcriptional
correspondence** during treatment-induced remodelling: the gates differ by side at every middle collection
(panel c, e), the transported mass is 0.73-0.78 of nominal everywhere and collapses across the switch (d, f, g),
and within one annotated state at one collection the two directions disagree - 12 wk AR-low PRAD is 29.5%
rejected looking back and 81.6% looking forward, its incoming mass is 91.9% from its own state while 55.0% of
the little that leaves goes to a different one (h, i). The molecular reading is **exploratory context**: after
adjustment the AR axis holds but weakens (NKX3-1 AUROC 0.63 → 0.59 depth-matched, OR 1.28) and the NE
direction does not hold. **Not claimed**: complete androgen identity loss, validated lineage conversion, or
independent biological replication - there is one tumour per collection, so pre / early EMT at 12 wk is
consistency across two states of the same tumour, nothing more.

Per the user's instruction, the earlier recommendation to move the application to the supplement is withdrawn
as premature: LTL331's contribution is the characterisation of partial and asymmetric correspondence, and the
manuscript decision comes after all applications are compared.

### 9.22 No captions on the figure, and panel l reports p values (W10 / W11, 2026-12-29)

Two user decisions, 2026-12-29.

**1. The captions above the panels are gone, from the page as well as the slides.** `ttl` is shadowed
inside both layout functions, so every row caption switches off in one place; the volcano's and the
violins' own sentences go with them, and the paragraph of caveat that sat beside panel l is removed. What
those lines said now lives in the caption below, where a reader looks for it. The "0" marks also go from
panel e: white is already zero on that scale and grey is already "no cell", and the four entries that
reach exactly zero hold 1, 1, 2 and 33 cells, so the mark drew the eye to the thinnest numbers on the
panel. The slide keeps no odds ratios either - a term that needs a sentence has no room on a slide.

**2. Panel l is p values instead of violins**, at the user's suggestion. *(Reversed later the same
day, at the user's request: panel l is violins again, with significance brackets from the same adjusted
p. The matched AUROC printed under each bar went with the bars and is now reported in the supplement and
in the technical disclosure below. The reasoning in this paragraph still holds and is why the AUROC is
reported at all.)* The violins showed distributions
that overlap almost completely, which is honest but unreadable. The bar is now -log10 of the adjusted p
from `rejected ~ programme + log10 counts + log10 genes + mito`, red where the programme is higher in
rejected cells and grey where it is lower, with the dashed line at p = 0.05.

**The number at the end of each bar is the depth-matched AUROC, and it is there because the p value is
not a measure of size.** At n = 11,062 the panel makes that impossible to miss: *Proliferation* has by far
the largest -log10 p, about 104, on a matched AUROC of **0.45** - a difference too small to see, measured
very precisely. PRAD and AD, the two that matter, sit at -log10 p of 25 and 15 on matched AUROC 0.59 and
0.57. The bar is the evidence against no association; the number is the association.

#### Figure caption (v4, two sheets)

**ConfidenceOT on the LTL331 neuroendocrine transdifferentiation PDX (GSE297328).** The figure is two
sheets at 180 mm width: **a-g** (180 x 247 mm) the global and state-level result, **h-l** (180 x 179 mm)
the focal population. The split is a layout consequence of drawing every row at full width; no panel was
dropped or moved to the supplement. All panels use the
51,726 cells of the deposit with no subsampling, the frozen application configuration
(`ranknm512-expected|none|scale|cos|pca50`, W_full coordinates, symmetric min MNN gate, ConfidenceOT-UOT
M4-E, epsilon 0.1, lambda 1, within-side split null, acceptance 0.99) and one joint UMAP computed once
over all cells and reused. **(a)** Design, schematic; eight separately collected tumours, one per time
point, so the series contains no biological replicate; the points are equally spaced and not to scale.
**(b)** The joint UMAP by the authors' eight states (18 published clusters grouped per Sar et al.,
bioRxiv 2025.04.25.650369v2), then one collection at a time. **(c)** Retained and rejected cells of all
seven pairs on both sides; **a middle collection carries two independent gates, which are never merged**.
**(d)** Composition of every fitted side, solid retained and hatched rejected; **ribbon thickness is the
transported retained-to-retained mass itself and is never rescaled per pair** - the marginals are uniform,
so a state's nominal mass is its share of that side's cells. **(e)** Rejected fraction of each state on
each fitted side; grey is no cell of that state there, a dotted outline is fewer than 30 cells, s and t
are the source and target sides. The rejection cost of each fit is set by a
**calibration target**: within-sample split-null raw acceptance of at least 0.99 (`calibration` in
`fit.json`). That is a property of the calibration procedure on splits of one sample. It is **not** a
validated background rate for cross-time comparisons, and the fractions here are not fold-changes
over a universal 1% null; the calibration curves and their held-out behaviour are reported
separately in the supplement. **(f)** Where each source state's own nominal mass goes, all eight states
by all seven pairs: retained to retained within the same state, retained to retained to other states,
transported to a rejected partner, never transported. The four are a partition because no cell's
transported mass exceeds its nominal 1/n, which was verified on all fourteen sides. **(g)** State to state
mass, row-normalised, with each pair's absolute total printed above each matrix; the absolute matrices
are in the supplement. **(h)** The focal population,
AR-low PRAD at 12 weeks (11,062 cells), in the focal region of the same UMAP and in each of its two fits,
with the two gates crossed per cell. **(i)** Its own retained-to-retained mass, in from 8 weeks and out to 16 weeks, as absolute mass with
the conditional share printed, then the same cells and region coloured for the AR axis (NKX3-1, AR,
FOLH1, KLK3) and for NE (CHGA, SYP); the range under each is the 1st to 99th percentile within the focal
cells, so CHGA's 0.0-0.0 means it is not detected in them. **(j)** Rejected
versus retained inside author cluster 0 at 12 weeks as the source of 12 to 16 weeks (8,466 versus 1,316
cells), Wilcoxon with BH; **all 105 ribosomal and mitochondrial genes are kept and marked, nothing was
removed**. **(k)** Hallmark GSEA already computed for that same contrast, cell-level ranking, sets at
FDR < 0.05; dot area is (|NES| x 2.4)^1.7, filled below FDR 0.05 and hollow above, coloured by direction.
**(l)** Programme-score distributions of retained and rejected cells with significance brackets
(*** p < 0.001, ** < 0.01, * < 0.05, ns above). **Those p values are covariate-adjusted association p
values over cells** from `rejected ~ programme + log10 counts + log10 genes + mito`; they are not a test
between biological replicates.

**Technical disclosure.** Sequencing depth is associated with rejection in this population (total counts
reach AUROC 0.664 for the forward gate). Every molecular association attenuates after adjusting for depth
and mitochondrial fraction, and what survives is modest: depth-matched AUROC 0.59 +/- 0.01 for PRAD, 0.57
for the AD programme, 0.59 for NKX3-1, while the Neuroendocrine panel's association disappears
(adjusted OR 1.04, p = 0.38). **There is one tumour per collection, so cells are not biological
replicates and every molecular comparison here is exploratory.** The full depth analysis - unadjusted and
adjusted odds ratios, matched AUROCs, the caliper sensitivity and the candidate assessment - is in the
supplement, not repeated beside the panels.

Rejection is a statement about correspondence in this geometry, not
about cell death, and these are not observed transitions.

### 9.23 Metric audit (user, /execution-fidelity, 2026-12-29)

Every quantity reported for LTL331 is a standard one, and none was invented: the rejected fraction is the
gate's own readout, active and total mass and the per-cell `mass_active` / `mass_all` are written by the
fit, AUROC is rank AUROC against 0.5, the odds ratio is `exp(coef)` of a standardised term in a
`statsmodels` logistic regression against 1, the p value is that model's Wald p, and the fold changes come
from the project's existing Wilcoxon DE. No hand-rolled score appears anywhere.

**The null that was missing.** The rejection fractions had never been reported against anything. The fit's
`calibration` block sets the rejection cost so that **a side split against itself accepts at least 0.99**,
so the null rejection rate is 1% by construction, and the figure's 29.5% and 81.6% are 30 and 80 times it.
Added to the caption.

**What is mine rather than sourced** - thresholds, not metrics, all fixed before the numbers were read and
none of them hiding a row, since all 64 candidates are plotted in the supplement:

| threshold | used for | source |
|---|---|---|
| 300 cells; rejection in [0.10, 0.90]; active mass >= 0.05; \|AUROC - 0.5\| >= 0.10 | choosing the focal population | mine (28_) |
| 0.05 dex | the depth-matching caliper | mine (30_) |
| 30 cells | the dotted outline in e | mine (9.6) |
| ~~active mass < 0.10~~ | ~~the red frame in g~~ | **withdrawn 9.24**: a cutoff of mine, keyed nowhere, over a number every title already prints |

**The caliper, the only one that moves a reported number, was tested rather than defended.** Matched pairs
are 2,036 at every caliper from 0.01 to 0.20 dex, because the 2,036 retained cells bind before the caliper
does, and PRAD stays at 0.598-0.599, NKX3-1 at 0.585-0.588. The greedy matching **order** matters more:
over three seeds PRAD is 0.584-0.599. So the depth-matched AUROCs should be read as 0.59 +/- 0.01, which
is now in the caption.

**Still open.** The prostate is the one icon in the project that is drawn rather than supplied. If an icon in the
same style is produced for it, `26_cartoon_assets.py` takes any flat-colour PNG on a transparent ground and it
drops straight in.

### 9.24 Rebuilt as drawn axes at publication size, on two sheets (V19, 2026-12-29)

User instruction: audit the rendering, then rebuild so the plots occupy the page; name the panels that
were too small; at least three rendered inspections; the PowerPoint stays individually rendered and
individually inserted plots.

**The audit answered the wrong suspicion, which is itself the finding.** `31_ltl331_figure_v3.py` has no
`imread`, no `Image.open`, no `imshow` of a picture, no `OffsetImage` and no `figimage`. Every panel is a
`fig.add_axes` through `nbt_style.Sheet.ax`, panel a's illustration is `PathPatch` from
`assets/cartoons.json`, and the only raster in the page is five `rasterized=True` scatter calls (the UMAP
point clouds, deliberately, at 400 dpi). Nothing was ever pasted. The fault was the layout arithmetic:
panel c placed seven columns of 0.262 in across 3.0 in of a 7.09 in page, so a third of the width was
white.

**Why the figure is now two sheets.** Filling 180 mm of width with the rows the figure has - fourteen gate
UMAPs, seven 8 x 8 matrices, eight collections, six marker UMAPs - needs about 11.5 in of height. A
180 x 247 mm page gives 9.6 in. The arithmetic was run twice (short by 2.43 in, then by 1.79 in after the
UMAP aspect was corrected) before the page was split at the boundary the narrative already has:

| sheet | size | panels |
|---|---|---|
| `Figure_ltl331_v4_global` | 7.09 x 9.72 in = 180 x 247 mm | a-g, the global and state-level result |
| `Figure_ltl331_v4_focal`  | 7.09 x 7.04 in = 180 x 179 mm | h-l, the 12 wk AR-low PRAD population |

Nothing was dropped and no panel was moved to the supplement. **This is an engineering consequence of
filling the width, not an approved manuscript decision**: one page is still available at smaller panels.

**Three structural fixes, now in the code.**

| fix | before | after |
|---|---|---|
| `spread(n, size, span)` | gaps guessed per row | `(span - n*size)/(n-1)`, so a row provably reaches both margins |
| UMAP aspect | square axes | the joint UMAP is 1.27 : 1 and the focal window 0.84 : 1; square axes wasted ~21% of each panel's height. New `panel_c_rect` for the gate grid |
| cursor | `row(title_h, content_h)` | unchanged, but clearance for a panel's own axes title must sit inside `content_h`: raising `title_h` moves content down with it |

**Seven rendered inspections (Y1-Y7), each at 400 dpi and read at full size.** Y1 row 1 collided and only
six of eight collections were visible; Y2 filled every row but clipped panel a's note; Y3 fixed row 1; Y4
over-grew e / f / g so d's time labels fell into its key and g's matrices touched; Y5 restored d and
re-gapped g; Y6 fixed the colour-bar labels, which at `labelpad=1` sat on their own ticks; Y7 took the
dead space out of sheet 2 and stopped the volcano's x = 0 line running up into empty headroom. V19 is Y7
plus the g colour bar moved in from the page edge. The intermediate folders (N, R, W, X, Y: 118 MB) were
deleted; V18 and V19 are kept.

**Two things removed as unsourced.** The red frame on panel g marked `active_mass < 0.10` - a cutoff of
mine, keyed nowhere, over a number printed in every matrix title (9.23 table amended). The GSEA key's
circles were figure-fraction `Circle` patches, so they were ellipses on any non-square sheet; they are
`Ellipse` with both axes in inches now.

**The deck (`Progress_report2026_1229_fig4_ltl331.pptx`, 27 slides).** `31_ --what assets` renders each
plot again at its own slide size, `enlarge(scale=1.55, floor=9.0)` grows every label, and `32_` inserts
each file as its own picture; the script reopens the saved file and asserts the picture count per slide
(3 / 2 / 3 / 4 / 3). At 9 pt type four plots no longer fitted their boxes and were rebuilt rather than
shrunk: panel a now spans the full slide width (its station captions were clipped at the left edge), the
eight collections go two rows of four, panel f's key moved under its bars, and the crossed-gate panel
wraps its title and keys in one column. Slides were checked by compositing the manifest's own positions
onto a 13.333 x 7.5 in canvas.

**Unchanged, and checked unchanged.** 51,726 cells, 8 collections, 7 adjacent-pair fits,
`ranknm512-expected|none|scale|cos|pca50`, W_full, symmetric-min MNN gate, ConfidenceOT-UOT, M4-E,
eps 0.1, lambda 1, the existing within-side split null. No OT was rerun and no number recomputed; the
source-data tables under `V19/source_data/` are written by the same calls that draw the panels.

### 9.25 One integrated figure: rejection shown with expression, the global molecular context back, no volcano (E1-E4, 2026-12-29)

User instruction: integrate into one figure, the PowerPoint stays the priority; restore the global Feature
UMAPs and the global multi-comparison GSEA heatmap; put the rejection decision and marker expression in the
same UMAP; and **"DEG 都烂成这样了就不放了"** - the volcano comes out. Code `34_ltl331_figure_v5.py`
(page and slide assets) and `33_ltl331_rejection_marker.py` (the three designs and the rejected-fraction
field). Nothing was rerun: coordinates, gates, couplings, expression, DE and GSEA are read as fitted.

**The three integrated designs were rendered before one was chosen (D1).**

| design | what it does | verdict |
|---|---|---|
| A: fill = expression, ring = rejected | 9,026 of 11,062 cells carry a ring | **rejected.** The rings darken the whole panel and what stands out is the 18% *without* one; it reads as separation that the data does not have |
| B: expression + contours of the local rejected fraction | real structure, but repeated on every marker the contours become the panel's loudest feature and the inline labels break up | **kept once**, as a panel of its own, not per marker |
| C: the same marker twice, retained then rejected, identical window / scale / background | sparse retained cells against the filled rejected body, directly comparable | **chosen** |

The figure therefore shows C for NKX3-1, AR, FOLH1, KLK3, the PRAD programme and the AD programme, beside
one B-style panel: each cell coloured by **the local rejected fraction of the cells around it**.

**That field is a display object and it is defined here.** On a 56 x 56 grid over the focal window, the
rejected count and the total count are each smoothed with a Gaussian (sigma 1.6 bins) and divided; a bin is
blank where fewer than about 10 cells contribute. It is normalised by the total, so the 9,026 : 2,036
imbalance is divided out, and it is **not** an estimated decision boundary. Grid, sigma and support were
fixed before it was rendered. It is drawn on the cells themselves rather than as a painted grid, so the
UMAP's own shape is not replaced by a blob (that was E1; corrected in E2).

**What the field actually says, including the part that is weak.**

| local rejected fraction | share of the occupied window |
|---|---|
| 0.00-0.25 | 10.4% |
| 0.25-0.50 | 4.6% |
| 0.50-0.75 | 13.8% |
| 0.75-0.90 | 34.6% |
| 0.90-1.00 | 36.6% |

Retained cells sit at a median local rejected fraction of **0.759** (IQR 0.189-0.843), rejected cells at
**0.878** (IQR 0.811-0.927); the global fraction is 0.816. So there is **one genuinely retained-enriched
pocket** - about 15% of the occupied window below 0.5, where a quarter of the retained cells live - and
**outside it retained and rejected cells are intermixed**. The figure shows the overlap rather than
cropping to the pocket.

**Restored.** Panel h: the nine global Feature UMAPs on the joint embedding (AR, KLK3, NCAM1, ASCL1, FOXA2,
VIM, AD / NE / EMT UCell panels), each with its own 1st-99th percentile range printed on it because one
shared bar would imply one scale across genes and scores. Panel m: the multi-comparison GSEA heatmap, 12
hallmark sets x 42 comparisons (7 adjacent pairs x source / target x the preprint's focal clusters),
diverging NES, a dot at FDR < 0.05, a dark / light strip for source / target, white rules between pairs -
and **grey now means the comparison does not exist** (that cluster has no cells on that side), which white
previously confused with NES ~ 0.

**Removed.** The volcano, at the user's instruction. The differential expression itself is untouched and
stays in `source_data/` and the supplement.

**The single page is 180 x 495 mm.** The height is computed from the rows rather than assumed and printed
on every run. Thirteen panels at a size where the gate UMAPs, the nine global Feature UMAPs and the 42-column
GSEA heatmap stay readable need 19.49 in; a 180 x 247 mm page gives 9.6 in. The figure is one sheet, as
asked, but it is **two journal pages tall**; `--scale` shrinks every panel if it has to fit one. This is
reported, not resolved: it is the user's call.

**Four rendered inspections.** D1 the three designs; E1 the first assembly (the field was a painted grid
over the UMAP; panel j had 0.12 in for six state rows; the GSEA colour bar sat on its own last columns);
E2 the field on the cells and the missing-comparison grey; E3 j given a row of its own with the violins
beside it, and the GSEA note clear of its rotated labels; E4 the slide plots centred in their boxes.

**The deck: `Progress_report2026_1229_fig4_ltl331_v5.pptx`, 28 slides, six of them LTL331.** Written under a
new name because the previous file was open. Seventeen plots, each rendered again at its slide size and
inserted as its own picture; the script reopens the saved file and asserts the count per slide
(3 / 2 / 3 / 2 / 4 / 3).

| slide | content |
|---|---|
| 23 | a design, b joint UMAP, the eight collections |
| 24 | c the fourteen gate UMAPs, d the alluvial |
| 25 | e state rejection, f state mass, g the transport matrices |
| 26 | h the nine global Feature UMAPs, m the global GSEA heatmap |
| 27 | i the focal population and its two gates, j its incoming and outgoing mass, l the programme violins |
| 28 | k the local rejected fraction, and six markers / programmes retained vs rejected |

**Unchanged and checked unchanged.** 51,726 cells, 8 collections, 7 adjacent-pair fits,
`ranknm512-expected|none|scale|cos|pca50`, W_full, symmetric-min MNN gate, ConfidenceOT-UOT, M4-E, eps 0.1,
lambda 1, the existing within-side split null. The rejection drawn in k and l is the **source side of
12 -> 16** throughout; the 8 -> 12 gate is a separate decision and the two are never merged, which the panel
says on its own face.

### 9.26 Layout refinement: the paired grid, three sections, no new science (F1-F3, 2026-12-29)

User instruction: the scientific content is approved; this is layout only. Pair retained and rejected
explicitly, reorganise into three sections with a fixed reading order, widen the GSEA heatmap, remove
blank regions, keep every panel, metric and number.

**1. Panel k is now a grid, not a run of side-by-side pairs.** Columns are the six markers and programmes
(NKX3-1, AR, FOLH1, KLK3, PRAD programme, AD programme); the upper row is the cells the 12 -> 16 source
gate retains, the lower row those it rejects. Within a column both rows share one colour scale, one
window, one point size, one plotting order and one grey background, so the only thing that differs is
which cells are drawn. Row labels carry the counts (2,036 / 9,026) and the 1st-99th percentile range is
printed once per column. The colour scales are **not** normalised per group. The rejected row holds 4.4x
more cells and is therefore denser everywhere: that is group size, not expression, and it is said in the
caption rather than on the panel. The local rejected-fraction panel sits immediately to the left of the
grid with its own horizontal colour bar, so it precedes the paired block without interrupting it.

**2. The reading order the brief sets.** The three parts are a property of the order, not of any mark on the page: the dividing rules, then the I / II / III headings, then the wider gap at each boundary were all removed at the user's request (2026-12-29), so every row is spaced alike and nothing divides the figure:

| section | panels |
|---|---|
| I the global cellular landscape | a design, b joint UMAP + the eight collections, c the fourteen gate UMAPs, d the alluvial |
| II state-specific correspondence | e state rejection, f mass decomposition, g the seven transport matrices, h the nine global Feature UMAPs |
| III the 12 wk AR-low PRAD population | i focal UMAPs + the four-category gate comparison, j incoming and outgoing mass, k the paired grid, l the programme violins, m the global GSEA heatmap |

The violins moved out of j's row to sit after k, so transport and molecular panels no longer alternate:
focal population -> rejection decisions -> transport destinations -> paired molecular -> quantitative
molecular -> GSEA context. Letters follow that order.

**3. Blank regions removed.** g's matrices took back the 0.18 in the colour bar was holding and its label
now clears the page edge; k lost a 0.46 in dead band under the grid; l spans the full text width instead
of leaving two inches of white beside it; the explanatory line under k was deleted from the figure and
moved to the caption, per the standing rule that notes belong in captions.

**Page: 180 x 506 mm** (537 mm before the section marks came out). Still computed from the rows and printed on every run, still two journal pages
tall, still `--scale` if it must fit one. Nothing was shrunk to make it fit.

**Three rendered inspections.** F1 established the paired grid and the sections (the caption line ran off
the right edge; l left a blank quarter-page; the k row's height was computed from a cell size the grid did
not use). F2 fixed those three. F3 recovered g's colour-bar label, closed k's dead band and gave the
section labels air; the slide assets were then rebuilt and slide 28 inspected.

**Deck: `Progress_report2026_1229_fig4_ltl331_v6.pptx`, 28 slides.** Slide 28 now carries the same paired
structure as the page: the rejected-fraction panel at the left, the 6 x 2 grid beside it, as two separately
inserted pictures. Sixteen plots in all, each rendered at its slide size; the script reopens the file and
asserts the count per slide (3 / 2 / 3 / 2 / 4 / 2). No unrelated slide was touched.

**Nothing scientific changed.** No OT, no preprocessing, no UMAP coordinates, no rejection decision, no
transported mass, no new metric or model, no marker redefined, no panel removed, violins still violins,
significance annotations and the depth qualifications unchanged.

### 8.9 Figure 3 with the authors' fibroblast subtypes, and the complete supplementary set (2026-12-28)

User request 2026-12-28 (complete cell-type reporting, heart / library robustness, no merged 'other fib.'). Code
`23_zebrafish_fig3_complete.py` (`--what data|main|global|matrices|alluvial|robust|robust_cells|molecular|technical`);
output `results/app_full_20261220/figures/zebrafish_complete/final/` (iterations M1-M3, S1-S5 beside it). Same inputs as
8.1: no OT refit, no gate / null / preprocessing / parameter change, no batch correction, no cell type or heart removed.

**Benchmark identity (reused, not rerun).** Preprocessing, W_full embedding, symmetric-min MNN gate, local MNN shift,
within-side split null with at most 2,000 cells per side, ConfidenceOT-UOT, M4-E, dense / blockwise: the application
code reproduced five benchmark rows exactly (6.2: identical coordinates, gate statistics and per-cell gates) and the
two solvers agree to float64 rounding (6.3). What this does not cover: the benchmark (Splatter L3-L5) simulates one batch
per side (source vs target); the zebrafish sides pool 3-7 hearts and up to 10 libraries with no within-side correction,
and the null sees 2.7-12.2% of a side here (2,000 of 16,352-73,827) against 40% in the benchmark (2,000 of 5,000). The
null sample is not the OT sample: OT uses every cell. Numerical reproduction does not show that within-side batch
structure is handled.

**Metadata, checked against the data.**

| Item | Result | Basis |
|---|---|---|
| author cell types | 32 (`Cell_type`) | `cells.tsv.gz` |
| fibroblasts | 10: the nine `Fibroblasts (cfd, col11a1a, col12a1a, const., cxcl12a, mpeg1.1, nppc, proliferating, spock3)` and `Valve fibroblasts`; `Perivascular cells` kept apart, not a fibroblast | the authors' label text |
| hearts / libraries | 18 hearts, 22 libraries. H8a / H8v, Hr6a / Hr6v, Hr7a / Hr7v: atrium / ventricle libraries of one heart (`AV` = Atrium / Ventricle); Hr2a / Hr2b: GSM4817934 `Hr2_filtered_matrix` and GSM4817935 `Hr2_morecells_filtered_matrix` of one heart | author metadata; GEO file names (`app_search_20261117/zebrafish/prep/barcode_match.tsv`) |
| GEO naming, outside the untreated arm | metadata Hr22 reads `GSM4815760_Hr23`, metadata Hr23 reads `GSM4817950_Hr22` (morphine 3 dpi); recorded, not used here | same file |

The 8.7 / 8.8 group 'other fib.' (Valve fibroblasts 216 / 435 / 1,469 / 146, Perivascular 80 / 121 / 732 / 63,
spock3 25 / 134 / 287 / 51, mpeg1.1 9 / 76 / 206 / 23 cells at Ctrl / 3 / 7 / 30 dpi) was my own merge; it hid the high
rejection of mpeg1.1 (78% as target of Ctrl→3) and spock3 (61%). Withdrawn: every figure now shows the authors' types.

**Mass accounting** (UOT marginals uniform, summing to 1 per side; `potentials.npz` checked). Per type and side:
input n/N = retained→retained to fibroblasts + to other types + mass with a rejected cell (all-support minus
retained-support row sum) + not transported (input minus all-support row sum). The retained→retained part from the
flow tables equals the per-cell sums to 1.2e-15. Not transported: 7.2-32.5% of the input across types (21-31% for most),
the KL relaxation, not type-specific. Mass with a rejected cell: from 12% (cxcl12a, source of 7→30) to 73% (col11a1a,
source of 7→30). Table `source_data/mass_accounting_by_type.tsv`; drawn in Fig. 3f.

**Heart-level robustness (observational; no heart excluded).**

| Question | Answer from `rejection_by_type_heart_library.tsv` |
|---|---|
| Is rejection concentrated in single hearts? | Partly. Ctrl as source of Ctrl→3: H5 / H6 / H7 9-12%, **H8 58%** (the only control heart split into atrium and ventricle libraries; endocardium types carry most of it). 3 dpi as target: Hr11 40%, others 11-26%. 7 dpi as target of 3→7: Hr8 28%, Hr9 30%, others 2-16% |
| Is the main fibroblast result driven by a few hearts? | No for the main contrast: col12a1a at 7 dpi as source of 7→30 is rejected at 77-89% in Hr1, Hr13, Hr6, Hr7, Hr9, 64% in Hr2, 38% in Hr8 (n = 24). col11a1a at 3 dpi as target: 95-99% in all three hearts that have it |
| Weaker conclusions | **col12a1a at 7 dpi as target of 3→7: 125 of its 236 rejected cells come from Hr9** (42% there, 4-10% in most hearts). The 'inflammatory rejected subset' of 8.7 is therefore mostly one heart and is reported as such, not as a population-level result |
| Myelin cells | 7 dpi as target of 3→7: 35-82% across hearts; heart-level DEG 1 gene (3→7 target, 3 hearts) and 2 genes (*scn4ab*, *calm2b* up in rejected; 7→30 source, 5 hearts). Kept exploratory, supplement only |
| Library identity / composition | Hr24 (3 dpi) is 60% immune and forms its own island in the joint UMAP; Hr11 has its own region. Composition differs between hearts and can explain part of the heart differences; no claim that these are technical batch effects |

**Figures delivered (final/).**

| File | Content |
|---|---|
| `Figure3_zebrafish` | a design (user's icons); b joint UMAP + composition per time (10 fibroblast types, perivascular, 7 families); c calls per pair and side; d alluvial over the 10 fibroblast types; e rejected % per fibroblast type; f mass accounting per fibroblast type; g fibroblast rows of the correspondence with non-fibroblast targets; h-l 7 dpi col12a1a (zoom, markers, 5-heart volcano, heart-level GSEA, per-heart scores) |
| `FigS_zebrafish_all_types_rejection` | all 32 types: composition, cells per type and time, rejected % source and target side (N/A: no cells; hatched < 10) |
| `FigS_zebrafish_correspondence_32x32_raw` / `_row` | three 32 x 32 matrices: share of the pair's retained→retained mass (one log scale) / share of the source row (grey: no cells; light grey: cells but none retained) |
| `FigS_zebrafish_all_types_alluvial` | every band between any two of the 32 types |
| `FigS_zebrafish_heart_library_robustness` | UMAP by heart and library, composition per heart, rejected fraction per heart and per library, fibroblast types and Myelin per heart |
| `FigS_zebrafish_types_x_hearts` | 32 types x hearts rejected fraction, every pair and side |
| `FigS_zebrafish_deg_counts` | DEG counts for all 32 types, heart level and cell level (n.r. = not run) |
| `FigS_zebrafish_gsea_all` | hallmark GSEA for every fibroblast type, perivascular and Myelin contrast, heart level and cell level separately |
| `FigS_zebrafish_myelin` | Myelin cells, exploratory |
| `FigS_zebrafish_technical` | per pair: rejection, mass, MNN gate statistics, null coverage, calibration checks, convergence, solver agreement |

Tables: `source_data/` (rejection by type / heart / library / heart x type / library x type, 32 x 32 matrices,
mass accounting, composition, hearts and libraries), `source_data_deg_counts.tsv`, `source_data_technical.tsv`.

**Iterations (each rendered at 400 dpi and viewed whole).**

| Version | Problems found and changed |
|---|---|
| M1 | c column titles off the top; g title on the matrices; f key crowding g; j title on the h counts |
| M2 | rows re-budgeted, f key labels shortened. c titles touching the top edge; g matrices narrow; k key at the page foot |
| M3, final | c moved, g widened, k raised; then the c key collided twice (bottom labels, then the f title) and was placed between |
| S1 | global page: large gap between a and b, author labels italicised whole; matrices: 0.064 in cells, labels overlapping, no-cell rows drawn as zero; alluvial: empty top band, a paragraph in the figure |
| S2 | labels upright verbatim, gap closed; matrices one page per kind, 2 x 2, no-cell rows / columns grey and N/A; paragraph moved to the caption. Right colour bar off the page |
| S3 | robustness pages added; types x hearts with empty top and colour bar off the page; robustness c without a colour key |
| S4 | molecular and technical pages added; Myelin zoom drew no cells (the shared helper looked up the old group names, fixed with a legacy grouping); technical group headers misplaced |
| S5, final | fixed; matrices on one shared scale per page with one colour bar (per-matrix bars collided); bar label wrapped |

## 10. C1-era claims rechecked on the full-cell rerun: Kang, LARRY in vitro, sciPlex2, Schiebinger, C. elegans (2026-12-28)

User 2026-12-28: downstream for Kang and LARRY in vitro, then "按照你的意见也可以" (also sciPlex2, Schiebinger, C. elegans).

**Pipeline.** Tables: `10_application_tables.py` (059f7e6), TACC jobs 1285300-1285304 (cells, deg, gsea, links; LARRY also
clones). Claims: `13_c1_claims_check.py` (5ec2e20, ed1f4cb), job 1285734 (1285670 stopped: lineage has no flows table where
it has > 200 names; the coupling is now rebuilt from potentials.npz). No readout is new: each reuses the code of the
script that defined it (09_score_apps, 10_score_schiebinger_signatures, 11_posthoc_baselines part_depth). Fit: rerun,
ranknm512-expected|none|scale|cos|pca50, W_full + min, ConfidenceOT-UOT M4-E, every cell. Local copies:
`results/app_full_20261220/analysis/{kang,larry_in,sciplex2,schiebinger,celegans,c1_claims}/` (small tables only).

**Verification of the tables.** Cells: Kang 24,679, LARRY 130,887, sciPlex2 23,733, Schiebinger 68,339, C. elegans 86,024;
time points shared by two units hold identical counts (0 differing entries). Rebuilt couplings vs saved masses: max
|diff| <= 1.1e-16 in all 66 fits; blockwise gates = primary gates in 66/66. Gates per side = OT summary in every side
(Kang donor group: source 813 / target 551 rejected = sum of the eight donor fits). C. elegans mito genes: 0 matched the
'MTCE.' prefix, so its mito_fraction column is 0 (QC display only). Missing markers: Mki67 (LARRY), H1-0 (sciPlex2).

**Claims.** The C1 numbers came from different fits (capped cells, C1 preprocessing); differences are reported, not attributed.

| Claim (C1) | Rerun | Holds? |
|---|---|---|
| Kang: myeloid rejected more than lymphoid (pooled CD14 Mono 0.39, DC 0.29, FCGR3A 0.19 vs T / B / NK <= 0.03) | Pooled source: CD14 Mono 0.295, DC 0.261, FCGR3A 0.124, Mk 0.107 vs B / T / NK 0.011-0.018. Within depth quartiles CD14 Mono 0.28-0.36 vs lymphoid <= 0.07. Donor fits: medians CD14 0.052, FCGR3A 0.073, DC 0.026 vs lymphoid 0.007-0.016, but CD14 Mono is 0.51 (1015) and 0.42 (107), 0.12 (1244), <= 0.06 in the other five | Yes pooled and depth-stratified; in donor fits driven by 2-3 donors |
| Kang: rejected CD4 T are ISG-high (8/8 donors) | IFN-alpha hallmark score, rejected vs retained CD4 T, target side: AUROC 0.64-0.92 in 8/8 donor fits (2-64 rejected cells each); source side 0.14-0.66 | Yes on the stimulated side, few cells |
| LARRY: barcoded day-2 cells with a target sister rejected more (LK, survived depth) | LK d2->d4 0.52 vs 0.37 (higher in all 4 depth quartiles); LK d2->d6 0.96 vs 0.83 (all quartiles); LSK d2->d4 0.31 vs 0.35, d2->d6 0.63 vs 0.66 | Yes for LK, not for LSK (as before). Direction: cells whose clone has day-4/6 descendants are rejected MORE |
| sciPlex2: source rejection rises with dose (Spearman Nutlin 0.86, SAHA 0.54, BMS 0.32, Dex 0.13) | Nutlin 1.00 (0.002 -> 0.77; 100 uM has 86 target cells); SAHA 0.39 (0.004, 0.39, then 0.86-0.88 plateau from 1 uM); BMS 0.46 (peak 0.74 at 1 uM, non-monotone, 129-512 target cells above 0.5 uM); Dex 0.50 but every dose <= 0.021 | Nutlin yes; SAHA step-and-plateau; BMS no; Dex stays ~0 (its Spearman is over noise) |
| sciPlex2: rejected source cells G2M-high | Nutlin >= 5 uM AUROC 0.61-0.82 and 0.51-0.89 within depth quartiles; SAHA >= 1 uM 0.71-0.74 overall but 0.26-0.69 within quartiles | Nutlin yes; SAHA not depth-robust |
| Schiebinger: serum D16->iPSC source rejection falls with Pluripotency (Q1-Q4 0.98/0.99/0.73/0.03, AUROC 0.02) | 0.99/0.99/0.81/0.09, AUROC 0.02; within depth quartiles AUROC 0.01-0.07 | Yes |
| Schiebinger: serum D12->D16 MEF / SASP rejected higher; serum D10->D12 target Trophoblast 0.91; D12->D16 target Neural 0.75 | MEF AUROC 0.81, SASP 0.74; Trophoblast Q4 0.87, AUROC 0.91; Neural Q4 0.77, AUROC 0.77 | Yes |
| Schiebinger 2i D16->iPSC weak / reversed | Pluripotency Q1-Q4 0.55/0.93/0.86/0.74, AUROC 0.61 | Still weak |
| C. elegans: retained mass on lineage-compatible pairs 0.22-0.33 vs independent 0.01-0.02 (bins 100-510) | 0.18-0.26 vs 0.008-0.055 from 100-130 to 450-510 (10-24x from 130-170 on); late bins: annotated block 0.1-0.5% of retained mass, no signal | Yes, slightly lower shares |

**Caveats carried over (section 3 / post hoc 2026-11-30).** Identity and fate readouts (here: C. elegans lineage
compatibility) are also reached by kNN in the OT geometry and are not OT-specific evidence; the gate readouts are the
argument. m4e_inference_valid is false for the Kang pooled fit and for 4 of 8 donor fits, 12/28 sciPlex2, 8/11
C. elegans, 5/14 Schiebinger, 1/4 LARRY (kept and marked, never dropped).

### 7.15 Figure 5 captions (V17, 2026-12-29)

For `Figure5_pancreas_V17.pdf` and `Figure5_pancreas_supplementary_V17.pdf`
(`lineage_validation/app_full_20261220/fig_pancreas/`, gitignored). Every number below was re-read from the
figure's own `source_data/` tables and from each unit's `fit.json` on 2026-12-29, not carried over from an
earlier draft. Panel letters are V17's: the per-stage UMAP row became panel c in V15, so d-h here are the
panels that were c-g up to V14.

#### Main figure

**Figure 5 | ConfidenceOT on normal pancreatic development reproduces the authors' roadmap and separates the
expanded acinar pool into a matched and an unmatched half.**

**a**, Design. Ngn3-Venus fusion (NVF) embryos, pancreas dissected, endocrine progenitors enriched by FACS,
one 10x sample per embryonic day (GSE132188; Bastidas-Ponce et al., *Development* 2019). Cells per stage
10,790 / 5,042 / 9,633 / 10,886, 36,351 in all. Three ConfidenceOT fits on adjacent stages; a middle stage is
fitted twice, once as target and once as source, and those two gates are independent. **Because the population
was FACS-enriched, no rate of developmental loss or gain may be read from any composition in this figure.**

**b**, Joint UMAP of all 36,351 cells, coloured by the authors' sixteen cell states, grouped into five lineage
families. This key serves every panel of the figure.

**c**, The same embedding, one stage at a time; cells of the other three stages in light grey.

**d**, Retained and rejected cells of each pair and side on the joint embedding (left), and the same inside
every author state with that state's cell count (right). Rejected fraction per side: source 21.9% / 13.7% /
39.3%, target 7.2% / 9.9% / 35.7%. Grey marks a state absent from that side; it is not a rejection of zero.

**e**, Composition of every fitted side, stacked by author state as a share of that side's cells; solid is
retained, hatched tint rejected. Ribbon thickness is the retained-to-retained transported mass in the bars'
own units and is never renormalised per pair, so ribbons are comparable between pairs and a thin ribbon means
little mass, not a weak association.

**f**, Left, the full 16 x 16 state-to-state mass of each pair, row-normalised, with the pair's effective mass
against its total: 0.538 of 0.751 (72%), 0.597 of 0.778 (77%), 0.309 of 0.811 (38%). All three MNN correction
gates are open. Right, the 120 largest retained-to-retained entries of each pair drawn on the embedding - a
selection of entries, not a measure of mass.

**g**, Progenitor remodelling. Progenitor cells per stage 6,879 / 1,791 / 438 / 60. Source rejection of each
progenitor state rises across the course. Where the retained mass goes, E13.5->E14.5: Tip 91% and Prlf. Tip
93% to the proliferating acinar pool.

**h**, The expanded E15.5 mature acinar population: 6,959 cells against 108 at E14.5, of which 3,323 are
retained and 3,636 rejected (52%). The mass arriving in them is 0.1301, 42% of that pair's active mass, and
96% of it comes from the E14.5 proliferating acinar pool against 3.6% from the 108 pre-existing mature acinar
cells. Retained and rejected halves differ in the authors' own markers (median log CP10k, retained vs
rejected): *Cpa1* 3.85 vs 4.37, *Mki67* 0.45 vs 0.00, *Sox9* 0.30 vs 0.00.

#### Supplementary figure

**Supplementary Figure | Markers, raw coupling mass, fit diagnostics and the complete hallmark GSEA.**

**a**, Every marker gene of the panel on the joint UMAP; dark is high; each panel carries its own 1st-99th
percentile range, printed in the panel. 11 of the 33 markers requested are shown; all 33 were present in the
matrix (`markers_missing: []`).

**b**, The same three couplings as raw transported mass on one shared scale, not row-normalised.

**c**, Effective against total transported mass per pair.

**d**, Hallmark GSEA of rejected against retained cells within one stage x pair side x author state, every
group kept, cell level, exploratory. 16 sets x 68 columns; dots mark FDR < 0.05.

#### Statements that must travel with the figure

- **Preprocessing and fit.** `ranknm512-expected | none | scale | cos | pca50`, W_full weighted coordinates,
  symmetric `min` MNN correction gate with local-shift correction, ConfidenceOT-UOT (M4-E), epsilon 0.1,
  lambda 1, within-side split null, acceptance 0.99, CUDA float64, tolerance 1e-4. All cells, no cap, no
  subsample (`source_priority_kept = 0`).
- **Calibration.** `calibration_valid` is false on all three units and `m4r_validation_clean` on all three.
  Project-wide this holds for 165 of 165 units of this rerun, so it is a property of the frozen pipeline, not
  of this dataset. It is stated, never used to drop a unit.
- **No replicate.** One sample per stage, so no biological replicate and no pseudobulk DEG
  (`deg_pseudobulk.tsv.gz` is empty by design, not by failure).
- **QC.** None was applied by us. The counts are the authors' deposited matrix; depth equalisation and the
  frozen representation above are the only transforms, and the UMAP recipe (CP10k, log1p, 2,000 HVG, 50 PCs,
  15 neighbours, min_dist 0.3, seed 0) is for display only and enters no fit.
- **This dataset is one of moscot's own demonstration datasets** (Klein et al., *Nature* 2025), which should
  be said wherever it is presented as an independent application.

### 7.16 C. elegans GSEA: the plan was wrong, and the dataset has a prior problem (2026-12-29)

We were about to build a worm -> human ortholog map so that the C. elegans fits could be scored with the same
MSigDB hallmark sets as every other application. A literature check (Claude subagent, per the 2026-12-17 rule;
codex is out of quota) says that plan is close to unattested in the worm field, and three things measured here
say the dataset has a problem that no ortholog map would fix. Nothing has been run or changed on the strength of
this; it is recorded so the decision can be taken with the numbers in view.

#### Dataset identity, settled

`inputs/celegans` is the **stock Packer et al., Science 365:eaax1971 (2019) atlas**, GEO GSE126954, WormBase
WS260. Confirmed four ways, each independently of the literature check:

| check | this dataset | stock Packer |
|---|---|---|
| cells in `analysis/celegans/cells.tsv.gz` | 86,024 | 86,024 after QC |
| `n_vars` | 20,222 | 20,222 |
| the twelve CGC mitochondrial genes | 12 of 12 present | present |
| mitochondrial tRNA / rRNA | absent | absent |
| time bins | lt100 ... gt650, 12 bins | the released bin levels, exactly |

Gene names are the WormBase public-name convention, which is **mixed**: 9,985 CGC names (`pha-4`, `nduo-6`) and
10,235 sequence names (`Y38C1AB.5`, `T05C7.4`).

#### A real bug in the existing entry: mito_fraction is 0 for every cell

`DATASETS["celegans"]` carries `mito_prefix="MTCE."`. **No gene in the matrix starts with `MTCE.`**, so
`mito_fraction` is 0.0 for all 86,024 cells of `analysis/celegans/cells.tsv.gz`. `MTCE.*` is the correct
WormBase *sequence* naming for the mitochondrial genome, but this matrix uses CGC names for exactly those genes.
A correct test matches both: `^MTCE\.` or one of
`nduo-1..6, ndfl-4, atp-6, ctb-1, ctc-1..3`. Fixing it means re-running the celegans tables, so it is left alone
pending the user's decision. **Not introduced by this session; it has been wrong since the entry was written.**

#### What the field actually does

Europe PMC counts for worm-titled papers: Gene Ontology 659, WormCat 64, clusterProfiler 54, Tissue Enrichment
Analysis / WormBase Enrichment Suite 36, WormExp 26, MSigDB 3, **"hallmark gene sets" 0, "HALLMARK_" 0,
"Molecular Signatures Database" 0**. The single worm precedent for ortholog-mapped hallmark GSEA is a
*humanised disease model* (Cells 12:186, 2023), where mapping onto human cancer hallmarks was the question.
**Packer et al. themselves ran no gene-set or GO enrichment at all** - their claims come from marker genes,
lineage assignment against the invariant lineage, and terminal-selector analysis.

The expected worm-native tools are **WormCat 2.0**, **GO** (g:Profiler `organism="celegans"`, or clusterProfiler
with `org.Ce.eg.db`), and - because our clusters are cell types in an embryo atlas - the **Tissue Enrichment
Analysis** of the WormBase Enrichment Suite, which is the only tool carrying C. elegans anatomy terms. All of
them take our identifiers directly and need no ortholog mapping.

#### The comparison we wanted is not actually available

Measured against the Alliance of Genome Resources "Stringent" orthology table (2026-04-05):

- **36.6% of this matrix's 20,222 genes have any human ortholog.** Roughly 63% of the measured transcriptome is
  discarded before scoring.
- 61.8% of hallmark gene slots have at least one worm ortholog, **but the loss is not random**: IL-6/JAK/STAT3
  24%, Interferon Gamma 34%, Inflammatory Response 34.5%, Interferon Alpha 36%, TNFA via NFKB 39% - in an animal
  with no NF-kB, no MyD88, no interferons and no canonical JAK. Best covered are MYC Targets V1 92%, OxPhos 89%,
  Protein Secretion 88.5%, UPR 86%, DNA Repair 80%.
- So a worm `HALLMARK_INTERFERON_GAMMA_RESPONSE` NES is **not the same quantity** as that NES in the ovarian or
  prostate data. Putting them on one colour scale is the cross-dataset scope violation the project has already
  ruled out elsewhere (execution-fidelity section 4, "one metric, one definition, across everything it
  compares").
- Many-to-many is severe: human UGT2B7 has 48 worm "orthologs". Strict reciprocal 1:1 pairs number 3,011 under
  the Alliance table and 2,213 under OrthoList 2 - 15% and 11% of the worm protein-coding genome.

#### The problem that comes before any of this: label coverage tracks developmental time

Read from the inputs, all 22 fitted sides, 168,674 side-cells:

| time bin | cell_type labelled | lineage labelled |
|---|---|---|
| lt100 | 81% | 86% |
| 100-130 | **3%** | 55% |
| 130-170 | 11% | 68% |
| 170-210 | 17% | 79% |
| 210-270 | 35% | 82% |
| 270-330 | 57% | 81% |
| 330-390 | 77% | 64% |
| 390-450 | 86% | **38%** |
| 450-510 | 83% | 33% |
| 510-580 | 78% | **1%** |
| 580-650 | 80% | 1% |
| gt650 | 78% | 4% |
| **all sides** | **63.2%** | **56.4%** |

Both label columns vary monotonically with embryo time, **in opposite directions**: terminal identity becomes
recognisable late, lineage becomes untrackable late. Every pair therefore compares a source and a target whose
label coverage differ, and the difference is aligned with the very axis under study. The 450-510 -> 510-580 pair
compares 33% lineage coverage against 1%. This is a property of the atlas, not of any method, and no ortholog
map touches it.

#### Open decision (the user's, not ours)

1. Worm-native enrichment (WormCat / GO / TEA) as the C. elegans result, with ortholog-mapped hallmark either
   omitted or carried as a separate, separately-scaled panel with its per-set mapped fraction printed - or
   neither, and C. elegans stays a gate-and-coupling result with no enrichment at all.
2. What to do about the coverage confound: restrict to cells labelled on both sides, stratify, or make no
   cross-pair statement inside a label.
3. Whether to fix `mito_prefix` and re-run the celegans tables.

**Correction, for the record.** In briefing the literature check this session described the matrix's gene names
as "MTCE.*", which was read off the `mito_prefix` in our config rather than off the data. The data never
contained `MTCE.*`. The check caught it with its own diagnostic; the identification above rests on the measured
counts, not on that briefing.

### 7.17 C. elegans: the germline is the population ConfidenceOT finds (2026-12-29)

Computed from `analysis/celegans/cells.tsv.gz` as it stands (job 1285304), the frozen fits untouched. These
numbers do not depend on the pending rerun: the rerun changes `mito_fraction` and adds worm gene-set score
columns, neither of which enters anything below.

#### The time axis is not clean at both ends, and this has to be said first

Packer et al. place the Z2/Z3 primordial germ cells on **their own pseudotime axis**
(`lineage = Z2/Z3:pseudotime_bin_1..3`) and give them `embryo_time` 0. In our binning they therefore land at
the two extremes:

| bin | cells | of which Z2/Z3 | their embryo_time (median) | the rest's embryo_time |
|---|---|---|---|---|
| lt100 | 458 | **368 (80%)** | **0** | 65 |
| 100-130 | 462 | 9 (2%) | 110 | 120 |
| gt650 | 2,916 | 102 (3%) | 830 | 700 |

So **`lt100` is not an early-embryo sample**: four fifths of it is germline parked at time 0. Any statement
about the first pair is a statement about germline against somatic blastomeres, not about one embryo stage
against the next. Recorded as a limitation; no cell is removed.

#### Rejection separates germline from soma inside a single side

| side | group | n | rejected |
|---|---|---|---|
| lt100, source of lt100->100-130 | Z2/Z3 germline | 368 | **0.997** |
| | the rest | 90 | 0.544 |
| gt650, target of 580-650->gt650 | Z2/Z3 germline | 102 | **1.000** |
| | the rest | 2,814 | **0.071** |

The gt650 target is the clean comparison: one fit, one gate, one side, and a fourteenfold difference between
two groups of cells that the gate never saw labelled.

#### Depth is not the explanation, and the check runs the other way

On that same side the germ cells are the **deepest** cells present, not the shallowest:

| group | n | UMI (median) | genes (median) | rejected |
|---|---|---|---|---|
| Z2/Z3 germline | 102 | 5,646 | 2,466 | 1.000 |
| somatic | 2,814 | 1,380 | 624 | 0.071 |

Within the somatic cells, depth barely predicts rejection at all - by UMI quintile 0.071, 0.085, 0.053, 0.020,
0.128, not monotone. Matched on depth, restricting both groups to the somatic 5th-95th percentile UMI band:
**77 germ cells rejected 1.000 against 1,877 somatic cells rejected 0.064.**

`mito_fraction` could not be used as a second control because of the bug in 7.16; it becomes available after
the rerun.

#### Reading, and what it is not

The germline is a population that **does not take part in the somatic differentiation flow**: primordial germ
cells are transcriptionally quiescent and have no counterpart among the somatic cells of the next time bin.
ConfidenceOT rejects essentially all of them while retaining 94% of the depth-matched somatic cells beside
them. This is the opposite of reading high rejection as differentiation or lineage divergence - it is a
population correctly found to have no correspondence, which is what the gate is for.

#### Pooling across sides double-counts, and the earlier figures did

The 7.12 assessment reported "Germline 0.95, Z1_Z4 0.75-0.89" pooled over all sides. Those pooled values
**double-count every middle bin**, which appears once as a target and once as a source, and they are carried
by two sides only: Germline's 0.95 is lt100-source (370 cells) and gt650-target (105); every bin in between
holds one to three germline cells, whose rates are noise. Z1_Z4's figure is the same 265 cells counted twice.
Per-side numbers with their denominators are what this section and the figure use. The 7.12 line stands as
written but should be read with this correction.

### 7.18 C. elegans rerun: the method, drawn before it runs (2026-12-29)

Drawn before submission, not after, so that a missing control is still cheap to fix. Counts on the edges are
measured; the three marked `?` are filled in by the run itself and are not guessed here.

```
 Packer GSE126954, WormBase WS260          RAW, READ ONLY, never rewritten
 86,024 cells x 20,222 genes
     |
     |  QC APPLIED BY US: none. No cell, gene or count is filtered, capped,
     |  imputed or collapsed anywhere in this pipeline.
     |  INHERITED QC: the authors' own, as deposited (86,024 is already their
     |  post-QC count). We did not reproduce or alter it.
     v
 01_prepare.py --------> 22 side h5ad = 11 adjacent-time pairs x 2 sides
     |                   every cell of a bin enters both sides it belongs to;
     |                   a middle bin is a target once and a source once
     v
 02_ot.py  ConfidenceOT-UOT (M4-E), FROZEN, NOT RERUN
     |     ranknm512-expected | none | scale | cos | pca50, W_full, symmetric
     |     min MNN gate, eps 0.1, lambda 1, within-side split null,
     |     acceptance 0.99, CUDA float64, tol 1e-4
     |     ---> potentials.npz, fit.json, cells.tsv.gz   (untouched by this rerun)
     v
 29_worm_gene_sets.py                      THE ONLY NEW CODE
     |
     |  GSE126954_gene_annotation.csv.gz -> WBGene <-> gene_short_name
     |      asserted one to one; conversion 20,222 / 20,222 = 100%
     |
     +--> g:Profiler celegans ENSG GMT, 20,959 sets
     |      drop HP 9,921 + REAC 1,302 + MIRNA 69 + WP 58  (projected from human)
     |      keep GO 9,609 -> namespace == biological_process via go-basic.obo
     |      -> GO BP sets: ?        covers 9,343 / 20,222 genes (46.2%)
     |
     +--> WormCat 2.0 whole genome, 31,389 rows, joined on WBGene
     |      (joining on its Sequence ID column would match 10,036, not 20,004)
     |      -> Cat1 34 / Cat2 249 / Cat3 471 before the >= 3 gene floor
     |      covers 20,004 / 20,222 genes (98.9%)
     v
 celegans_score_sets.gmt  (WormCat Cat1 only)      celegans_gsea_sets.gmt (GO BP + Cat1-3)
     |                                                   |
     v                                                   v
 10_application_tables.py cells, deg, links       10_application_tables.py gsea
     |  UNCHANGED except mito_index():                   |  UNCHANGED
     |  mito now the 12 CGC names, not "MTCE."           |  gseapy.prerank, Wilcoxon z,
     |  -> mito_fraction becomes real (was 0.0           |  min_size 15, max_size 500,
     |     on all 86,024 cells)                          |  1000 permutations, seed 0
     |  -> score__<WormCat1 set> columns appear          |  -> NES, nominal p, FDR q
     |     (0 columns before: all 50 hallmark            |  sets within 15..500: ?
     |      sets matched 0 worm genes)                   |
     v                                                   v
 analysis/celegans/cells.tsv.gz                   analysis/celegans/gsea_hallmark.tsv.gz
 (filename kept by the unchanged stage; its content is worm-native, not hallmark)
     |
     v
 30_celegans_figure.py  -> main + supplementary, >= 3 rendered iterations
```

**What this rerun does NOT change:** no OT fit, no gate, no coupling, no rejection decision, no cell count.
`mito_prefix` was traced through the whole pipeline and is read at one place only, producing a reported
column; `01_prepare.py` and `02_ot.py` contain no reference to it.

**One thing the rerun does change that is worth watching:** the `cells` stage recomputes the UMAP
(CP10k, log1p, 2,000 HVG, 50 PCs, 15 neighbours, min_dist 0.3, seed 0). Same seed and same input, but
umap-learn is not guaranteed bit-identical across machines, so the embedding may shift slightly. No figure
exists yet that would have to stay consistent with the old one.

#### Declarations for every number reported from C. elegans so far

| | |
|---|---|
| **Metric** | Rejected fraction = cells whose ConfidenceOT-UOT gate is false, divided by the cells of that side. Nothing else is defined or derived. |
| **Computed over** | One (pair, side) at a time, and within it one author label at a time. Never pooled across sides: a middle bin appears as a target and again as a source, and pooling counts it twice (this is the correction to 7.12). |
| **Scored against** | The contrast is within a single side, so the gate, the fit and the null are shared and the comparison is internal: germline against the somatic cells beside it, and against those same somatic cells restricted to the germline's own depth band. |
| **N** | All 86,024 cells, all 11 pairs, all 22 sides. Full data; no cap, no subsample, no label-based selection. Every per-group number is reported with its denominator. |
| **Implementation** | Rejection is read from the frozen fits. GO/WormCat sets go to the project's existing `scanpy.pp` / `gseapy.prerank 1.3.1` paths, unchanged. One reimplementation: the go-basic.obo namespace parser in `29_worm_gene_sets.py`, written because `goatools` is in neither environment. Verified against the GO consortium's own GAF aspect column: **0 disagreements over 6,788 shared terms**; obsolete handling reconciled exactly against an independent stanza count (30,885 BP stanzas - 6,911 obsolete = 23,974, equal to the parser's output); the 5 `[Typedef]` stanzas correctly excluded. |
| **Scope** | Worm scores are never placed beside the hallmark scores of the other applications. Different organisms use different, species-appropriate annotation, and cross-species pathway scores are not compared (user instruction, 2026-12-29). |
| **Exclusions** | **None.** No cell, side, pair or unit is dropped. Unannotated cells are kept as their own category. From the gene-set *collections*, HP / REAC / MIRNA / WP are dropped before any result was seen, because they are projected from human; the counts are in the diagram. |
| **QC** | **None applied by us** - no filter, cap, normalisation, imputation or collapse anywhere. The inherited QC is the authors', as deposited. `mito_fraction` is reported, never used as a threshold. |
