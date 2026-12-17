# v3 preprocessing grid on L0 and L6 (Splatter N = 5,000)

User request 2026-12-17 ("grid要跑"). The 2026-11 grids covered L1-L5 only:
- `v3_grid_20261104/splatter`: ConfidenceOT-UOT backbone.
- `v3_grid_bot_20261118/splatter`: ConfidenceOT-BOT backbone (`V3_BACKBONE=balanced`).

Each has 60 units × 37 encoding keys = 2,220 rows and 17,760 fits. This folder adds the missing levels with the same
grid, calibration, readout and fit arguments.

| Part | Backbone | Levels | Units | Rows | Fits | Nodes |
|---|---|---|---|---|---|---|
| uot_l0 | UOT | L0_matched | 12 | 444 | 3,552 | 2 |
| uot_l6 | UOT | six L6 arms | 72 | 2,664 | 21,312 | 7 |
| bot_l0 | BOT | L0_matched | 12 | 444 | 3,552 | 2 |
| bot_l6 | BOT | six L6 arms | 72 | 2,664 | 21,312 | 7 |
| check_uot | UOT | L1, L5 (rep 1) | 8 | 16 | 128 | 1 |

`check_uot` refits 16 rows of the 2026-11-04 UOT grid with this code and environment. `compare_check.py` compares them
with the original rows (rejected counts must be equal).

## What is unchanged

- The grid: 37 keys × PCA {30, 50} × scaling × {cos, sqeuc} = 296 configurations.
- Calibration `within_side_split+mnncovlocal`, acceptance 0.99, effective readout, no downsampling.
- Seeds: `20260925 + manifest index`, as the worker sets them.
- Couplings saved, as in the L1-L5 grids.

## What differs, and why

| Item | 2026-11 grids | This run | Why |
|---|---|---|---|
| Code | shared checkout at adf8ace (UOT) / ec418dc (BOT) | git archive of one commit in `$ROOT/code` | the shared checkout is only read. Since adf8ace, `src/` is unchanged; `02_run_pair.py` and the v3 scripts only gained opt-in arguments whose defaults equal the earlier behaviour |
| Python | conda `worldmodel_withconfidenceot` | venv `otdb_otbench` (`V3_VENV`) | the scratch purge removed the conda interpreter. The venv gave the conda gates on 49 KP units × 2 configurations (RNA + CNV run, 2026-11-23); `check_uot` repeats that check on Splatter |
| Worklist size field | 5000 × 5000 | 5000 × 5000 for L6 as well | it only orders the rows and limits concurrent large rows; it never changes a result |

Three script changes, all opt-in with defaults unchanged:
- `submit_v3.sh` gains `V3_WL_EXTRA` (extra `build_worklist.py` arguments: `--levels`, `--replicates`, `--keys`). It
  also gains `V3_VENV` for the worklist and collect jobs; the workers already had it.
- `submit_v3.sh` chain gains `V3_NO_PILOT`: the run starts after the worklist, with no pilot. 19 gg nodes in all
  (user 2026-12-17: about 20).
- `summarize_local.py` lists the L6 level names after A5. This affects column order only.

## Files

- `submit_grid_l0l6.sh`: `[--dry-run] all | check | uot_l0 | uot_l6 | bot_l0 | bot_l6 | status`.
- `compare_check.py`: the environment check.

Root on TACC: `/scratch/10119/ghzheng/OT_project/v3_grid_l0l6_20261217/`.
