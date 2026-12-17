# L6: unequal cell numbers per side (Splatter N = 5,000)

User request 2026-12-16. L1-L5 stay as they are; L6 is added after L5.

## Design

L6 = L5 + one side keeps a fraction f of its cells.

| Factor | L6 |
|---|---|
| Inherits | everything in L5: target depth x 0.5, dropout on both sides, batch (facLoc 0.1, facScale 0.1), Group1 perturbation, target proportions 0.40 / 0.25 / 0.15 / 0.12 / 0.08 |
| Adds | one side keeps f of its L5 cells |
| f | 0.75, 0.5, 0.25 (user 2026-12-16). Without population loss this gives 5,000 vs 3,750 / 2,500 / 1,250 cells |
| Smaller side | source, then target, as separate levels |
| Cases | all_shared, population_lost, population_emerged, populations_disjoint (as in L5) |
| Replicates | 1-3 (as in L0-L5) |
| Levels | `L6_cells0p75_source`, `L6_cells0p5_source`, `L6_cells0p25_source`, and the same three with `_target` |
| Units | 6 levels x 4 cases x 3 replicates = 72 |
| No ablation | there is no A6 (user 2026-12-16) |

How the cells are chosen:
- The cells are the L5 cells of the same replicate and case, so each L6 unit is paired with its L5 unit.
- The smaller side is subsampled within each population. Its composition stays the same. Per-population counts come from the
  largest remainder of f x n_group, and the total is round(f x n_side).
- Subsets are nested across f: the 0.25 subset lies inside the 0.5 subset, which lies inside the 0.75 subset. Each
  population gets one random order, with seed 20261216 + 1000 x replicate + case index + 10 x side index.
- The other side is the L5 file, copied byte for byte.
- Truth is the L5 truth restricted to the kept cells. Nothing is relabelled.
- `SUBSAMPLE.json` in each pair folder records the seed, per-population counts before and after, and the kept ids.

## Methods (all of them, as for L0-L5)

| Worklist | Rows | Content |
|---|---|---|
| internal | 288 | 72 units x C1-C4, each row fits every solver of `otdb_common.SOLVERS`: independent, exact BOT, BOT, UOT, partial OT, ConfidenceOT-BOT, ConfidenceOT-UOT (M4-E, acceptance 0.99) via `run_splatter.fit_one`, stage s1 |
| external | 648 | 72 units x wot, moscot balanced / unbalanced / temporal, CINEMA-OT tutorial / default, CINEMA-OTW, OT-CFM, SB-CFM (`run_external.py`, each with its authors' preprocessing) |
| cellot | 72 | 72 units x CellOT, 8 threads per row |

Cost families:
- C1 `ranknm256-midrank|none|scale|cos|pca50`
- C2 scanpy log1p / HVG / scale / PCA50 / squared Euclidean
- C3 `ranknm512-expected|noscale|cos|pca30`
- C4 `logcpm|noscale|cos|pca30`

S2 / S2b (depth-identity conflict arms) are not extended to L6.

## Code

L6 runs on commit 8526258, the commit that fitted L0-L5 (job 1176013) and the external methods. `submit_l6.sh` exports
it with `git archive` into `$ROOT/code`, so the shared checkout is only read. The only later change to these scripts was
01ee731, which touched CNV only.

## Files

- `build_l6.py`: `build` creates the conditions, and `worklists` writes the three worklists in the `otdb_tacc.py` row
  format. It refuses to overwrite an existing level folder or a different worklist.
- `build_l6.slurm`: the build job. It uses 1 gg node and one thread, then writes the worklists.
- `submit_l6.sh`: exports the code, then submits the build and the three worker jobs (afterok on the build).

Root on TACC: `/scratch/10119/ghzheng/OT_project/ot_depth_benchmark_20261117/l6_cellnumber_20261216/`
(`data/`, `code/`, `internal/`, `external/`, `cellot/`, `logs/`, `SUBMITTED.txt`).

## Readout

Readouts are the same as for L0-L5: Rejection F1 per side on the effective readout, matching accuracy on the retained
support, and false asserted mass for populations_disjoint. Gate-free methods have no rejection decision, so no F1 is
reported for them. There is no composite score and no pair selection. An iteration cap counts as a result, and is
flagged; only NaN / Inf counts as a failure.
