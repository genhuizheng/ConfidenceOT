# Figure-to-source mapping (2026-11-30)

## Figure A sources

| Panel | File (repo-relative) | Rows / metric |
|---|---|---|
| a | `results/app_search_20261117/tacc_ot_20261123/kang/gates.tsv` | `cells`, donor units, M4-E, best, label != ALL, summed over donors |
| b | `.../kang/coupling.tsv` | `p_target_given_source`, donor units, M4-E, best; missing pairs = 0; median over donors |
| b text | `.../kang/same_label.tsv` | `same_label_mass`, `independent_expectation` |
| c | `.../kang/gates.tsv` | `rejected_share` per donor x side x label |
| d | `.../kang/gates.tsv`, `.../kang/ifn_shift.tsv` | source `rejected_share` and `mean_shift`, donor medians |
| e | `results/app_search_20261117/kang_pilot/score/truth.tsv` | M4-E rows K1_noB_in_stim, K2_noFCGR3A_in_ctrl |
| flags | `.../tacc_ot_20261123/m4e_flags.tsv` | `calibration_m4e_inference_valid` |

Scoring code: `lineage_validation/app_search_20261117/09_score_apps.py` (TACC job 1164902); pilot `04_score_pilot.py`.
Plotted values: `out/FigureA_Kang/data/*.tsv`.

## Figure B sources

| Panel | File (repo-relative) | Rows / metric |
|---|---|---|
| a | `results/larry_20261112/score_tacc_20261113/gates_by_type.tsv` | `cells` per unit x side x cell type, M4-E, best |
| b | `.../gates.tsv` | `rejected_share`, `rejected_with_sisters`, `rejected_without_sisters`, M4-E, best |
| c | `.../per_cell.tsv.gz` | `pred_neu_share`, `true_neu_share`, LK d2->d4, M4-E, best (rows with both values) |
| c, d | `.../fate.tsv` | `neumono_auroc`, `neumono_spearman`, `median_tv`, `null_median_tv_mean`, `p_null_le_obs` |
| e | `.../clone_mass.tsv` | `median_m_over_uniform`, `top10_hit_rate`, `top10_chance` |
| flags | `.../pair_metrics/rows/<unit>/<key>/<config>/pair_metrics.csv` | `calibration_m4e_inference_valid`, M4-E |
| d reference | Yeo et al. 2021, PMC8163769, Fig. 2f-g | AUROC 0.692 / 0.725, upper bound 0.771 (verified 2026-11-30) |

TACC origin: `/scratch/10119/ghzheng/OT_project/larry_20261112/score/` (scored 2026-11-13 by
`lineage_validation/larry_20261112/03_score.py`). Plotted values: `out/FigureB_LARRY/data/*.tsv`.

## Figure C sources

| Panel | File (repo-relative) | Rows / metric |
|---|---|---|
| a | `results/app_search_20261117/tacc_ot_20261123/sz_20261130/zebrafish/prep/condition_celltype.tsv` | cells per type, untreated (morphine Ctrl, inhib NULL) columns |
| b | `.../zebrafish/ot_20261123/score/gates.tsv` | `rejected_share`, `cells`, M4-E, best, untreated units |
| c | `.../score/coupling.tsv` | `mass` of the retained x retained block, M4-E; shares of incoming mass per target type |
| c | `.../score/gates.tsv` | target `cells`, `rejected_share` -> retained target cells |
| c reference | Lange et al. 2024 (moslin), PMC11492637, Fig. 4c | 77% / 87% (verified 2026-11-30); origin sets from a summary of the Methods (not verified verbatim) |
| d | `.../score/same_label.tsv`, `.../score/tree_relatedness.tsv` | `same_label_mass`, `independent_expectation`; `spearman_coupling_vs_relatedness` |
| flags | `.../zebrafish/ot_20261123/rows/<unit>/<key>/<config>/pair_metrics.csv` | `calibration_m4e_inference_valid` |

OT: TACC job 1176238; scoring job 1176276 (`lineage_validation/app_search_20261117/09_score_apps.py`, definitions fixed
2026-11-27). Plotted values: `out/FigureC_Zebrafish/data/*.tsv`.

