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
