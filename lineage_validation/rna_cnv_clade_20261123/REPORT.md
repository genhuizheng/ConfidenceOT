# RNA vs RNA + CNV on the CRISPR lineage units (2026-11-30)

User 2026-11-23: compare RNA with RNA + CNV (infercnvpy), with c = c_rna + beta * c_cnv as a hyperparameter, and no
chance baseline.

## Runs

All runs are v3-grid M4-E fits (frozen calibration v3, acceptance 0.99) on the same 113 units and cells. Only the
two RNA configurations of the clade analysis were fitted: l5best (ranknm256-midrank, scale, cos, PCA 50) and
logcpm_pca. Roots are under `/scratch/10119/ghzheng/OT_project/v3_grid_rnacnv_20261123/`.

| Arm | Cost | Job | Rows |
|---|---|---|---|
| rna | RNA only. Same environment as the CNV arms; every cell's gate equals the 2026-11-04 fits (49 units x 2 configs, \|decision cost\| difference <= 2e-4) | 1164766 | 226/226 |
| rna_cnv_bB, B = 0.25, 0.5, 1, 2, 4 | c_rna / median + B * c_cnv / median. CNV = the existing infercnvpy profile, PCA 30 | 1176056-1176060 | 226/226 each |
| cnv | CNV only | 1176061 | 226/226 |

- **Every CNV fit has a CNV block of 30 PCs** (run.json `cnv.pcs`).
- **The first rna_cnv run (job 1164767) is invalid.** Its CNV block had 0 PCs, so it was an RNA-only fit. The root is
  kept with an INVALID.txt; the fix is commit 01ee731.

**Scoring.** `10_score_arms.py` (job 1184037), on the 49 bundle units, reports two quantities, both defined on 2026-11-19:
- the gates (retained fractions);
- the own-clade mass on the retained block (`clade_overlap_20261119`).

Tables: `results/rna_cnv_clade_20261123/score_beta_20261130/` (gitignored).

## Results (l5best; logcpm_pca agrees in direction)

**Same-clade mass, median over mice:**

| Stratum | Mice | RNA | beta 0.25 | 0.5 | 1 | 2 | 4 | CNV only |
|---|---|---|---|---|---|---|---|---|
| KP primary -> one metastasis | 10 | 0.386 | 0.377 | 0.376 | 0.375 | 0.375 | 0.376 | 0.375 |
| KP pooled metastases | 4 | 0.301 | 0.292 | 0.289 | 0.289 | 0.289 | 0.288 | 0.287 |
| Quinn | 4 | 0.424 | 0.458 | 0.479 | 0.496 | 0.509 | 0.511 | 0.512 |

**Source retained fraction, median over mice:**

| Stratum | RNA | beta 0.25 | 1 | 4 | CNV only |
|---|---|---|---|---|---|
| KP pair | 0.939 | 0.972 | 0.975 | 0.980 | 0.982 |
| KP pooled | 0.790 | 0.927 | 0.974 | 0.986 | 0.988 |
| Quinn | 0.987 | 0.982 | 0.984 | 0.990 | 0.990 |

**Per mouse (l5best):**
- **KP 3724 (pairs):**
  - RNA keeps 0.349 of the source and puts 0.844 of the mass in the same clade.
  - With beta 0.25 it keeps 0.832 and puts 0.549 in the same clade; CNV only gives 0.962 and 0.479.
- **KP 3724 pooled:** same-clade mass falls from 0.954 to 0.896 (beta 0.25) and 0.851 (CNV only).
- **KP 3457:** source retained rises from 0.714 to 0.917-0.990, and same-clade mass falls from 0.301 to 0.28.
- **Other KP mice:** unchanged within ±0.01.
- **Quinn 100k:** same-clade mass rises from 0.546 to 0.590 (beta 0.25), 0.636 (beta 1) and 0.661 (CNV only).
- **Quinn 10k:** 0.301 to 0.356 (beta 1), 0.363 (CNV only).
- **Quinn 5k and 30k:** unchanged within ±0.01.

**Gate changes against RNA** (median share of cells with the same M4-E gate):
- l5best: source 0.92-0.95, target 0.98;
- logcpm_pca: source 0.95-0.98, target 0.98-0.99.

## Reading (descriptive; no test statistic)

- **The curve is monotone in beta**, and beta >= 1 is close to CNV only. Even beta 0.25 moves most of the way, so the
  CNV block dominates once it is added at median scale.
- **KP: adding CNV makes the M4-E gate keep almost every source cell.** Where RNA rejected source cells of clades
  absent from the metastasis (3724, 3457, 3508, 3515), the RNA + CNV gate keeps them, and the same-clade mass falls in
  3724 and 3457.
  - The KP infercnvpy profiles are referenced to the authors' normal cells, so the tumour cells of one mouse differ
    little from one another.
  - That this is why the gate stops rejecting is plausible but not tested here.
- **Quinn: CNV adds same-clade mass in 100k and 10k without changing the gates**, i.e. through the pairing.
  - This agrees with Level 2, where Quinn 100k LG4 was the one case that CNV recovered better than RNA.
  - The Quinn profiles have no reference: they are relative between A549 subclones.
- **No beta was selected.** Choosing beta by the CRISPR result would tune on the test labels.

## CNV tools at beta 1 (2026-12-01)

Same fits as rna_cnv_b1, with the CNV block taken from each tool's export (`cnv_exports/<tool>`,
`cnv_exports_extra/<tool>`; PCA 30, or fewer when a tool has fewer features). Full-coverage rule (user 2026-12-01): a
unit in which any source or target cell has no profile fails and is reported, never filtered.

| Tool | Kind | Job | Rows | CNV PCs |
|---|---|---|---|---|
| infercnvpy | existing arm (rna_cnv_b1) | 1176056 | 226/226 | 30 |
| inferCNV 1.26 (R) | independent | 1187293 | 226/226 | 30 |
| pyinfercnv 0.2.1 | port of inferCNV | 1187313 | 226/226 | 30 |
| CopyKAT 1.2.5 (R) | independent | 1187295 | 154/226 | 30 |
| pycopykat 0.2.0 | port of CopyKAT | 1187341 | 154/226 | 30 |
| CONICSmat (R) | independent | 1187297 | 226/226 | 19 (218 rows), 22 (8): features are chromosome-arm regions |
| genomicInstability 1.16 (R), no reference | independent | 1187311 | 226/226 | 30 |
| SCEVAN | independent | not yet: Quinn 5k export (job 1186955) still running | | |

- **CopyKAT and pycopykat fail the same 36 units** (72 rows): 1-5 source or target cells per unit have no profile
  (`02_run_pair.cnv_coordinates` KeyError). This includes all 4 Quinn units, KP 3457, 3513 and 3724 (every pair), and
  some pairs of 3451 and 3508.
- **The Quinn lineage units are subsets of the exported Quinn cells.** inferCNV drops 4,787 of 8,218 cells in the Quinn
  10k export, but all 2,517 cells of the Quinn 10k unit (381 source, 2,136 target) have a profile, so the fit runs.

Scoring: `10_score_arms.py` (job 1187749), 49 bundle units, reference rna. Tables:
`results/rna_cnv_clade_20261123/score_tools_20261201/` (gitignored).

**Same-clade mass, l5best, mean over a mouse's units** (blank = the unit failed coverage):

| Stratum | Mouse | RNA | infercnvpy | inferCNV | pyinfercnv | CopyKAT | pycopykat | CONICSmat | genomicInstability |
|---|---|---|---|---|---|---|---|---|---|
| KP pair | 3724 | 0.844 | 0.497 | 0.521 | 0.508 | | | 0.472 | 0.516 |
| KP pair | 3457 | 0.301 | 0.278 | 0.278 | 0.278 | | | 0.275 | 0.278 |
| KP pair | 3451 | 0.485 | 0.478 | 0.477 | 0.476 | 0.457 | 0.456 | 0.475 | 0.480 |
| KP pair | other 7 mice | within ±0.02 of RNA for every tool | | | | | | | |
| KP pooled | 3454, 3515 | within ±0.03 of RNA for every tool | | | | | | | |
| KP pooled | 3724 | 0.954 | 0.890 | 0.900 | 0.901 | | | 0.761 | 0.889 |
| KP pooled | 3457 | 0.423 | 0.396 | 0.396 | 0.396 | | | 0.391 | 0.398 |
| Quinn | 100k | 0.546 | 0.636 | 0.656 | 0.659 | | | 0.664 | 0.615 |
| Quinn | 10k | 0.301 | 0.356 | 0.337 | 0.314 | | | 0.260 | 0.314 |
| Quinn | 30k | 0.890 | 0.898 | 0.904 | 0.905 | | | 0.932 | 0.896 |
| Quinn | 5k | 0.185 | 0.185 | 0.190 | 0.190 | | | 0.191 | 0.233 |

**Source retained fraction, l5best:**

| Mouse | RNA | infercnvpy | inferCNV | pyinfercnv | CopyKAT | CONICSmat | genomicInstability |
|---|---|---|---|---|---|---|---|
| KP 3724 pairs | 0.349 | 0.922 | 0.887 | 0.913 | | 0.957 | 0.903 |
| KP 3457 pairs | 0.714 | 0.976 | 0.992 | 0.991 | | 0.994 | 0.973 |
| KP 3508 pairs | 0.792 | 0.957 | 0.956 | 0.958 | 0.890 | 0.863 | 0.844 |
| KP 3515 pairs | 0.802 | 0.940 | 0.947 | 0.948 | 0.933 | 0.985 | 0.819 |
| Quinn 5k | 0.914 | 0.965 | 0.985 | 0.980 | | 0.994 | 0.461 |

- **Gate agreement with RNA:** median share of cells with the same M4-E gate is 0.91-0.93 (source) and 0.97-0.99
  (target) for l5best, for every tool. For logcpm_pca it is 0.94-0.97 and 0.98-0.99.
- **logcpm_pca** agrees in direction (tables in the folder).
- **Medians over mice are not comparable for CopyKAT.** It covers a different set of mice (no 3457, 3513, 3724, Quinn),
  so its stratum median (0.106) reflects which mice remain, not the tool. Per mouse it equals the other tools within 0.03.

## Reading (descriptive)

- **Every tool reproduces the infercnvpy pattern; the CNV method changes the size of the effect, not its direction.**
  - KP: adding CNV makes the gate keep almost every source cell, and same-clade mass falls in 3724 (0.844 to
    0.47-0.52) and 3457. Elsewhere KP is unchanged.
  - Quinn 100k: same-clade mass rises with every tool (0.546 to 0.615-0.664).
- **No tool strengthens KP.** genomicInstability without a reference and CONICSmat behave like the reference-based tools,
  so the KP drop is not specific to infercnvpy's normal-cell reference.
- **Quinn 10k and 5k are tool-dependent.**
  - 10k rises most with infercnvpy (0.356) and least with CONICSmat (0.260, below RNA).
  - 5k is unchanged except for genomicInstability (0.233). That tool's gate also rejects half of the 5k source (0.461
    retained), so the gain comes from the gate, not the pairing.
- **The ports match their originals.** pyinfercnv tracks inferCNV within 0.02 everywhere except Quinn 10k (0.314 vs
  0.337). pycopykat equals CopyKAT within 0.001. The ports are not independent confirmation.
- **No tool is selected.** Choosing a CNV method by the CRISPR result would tune on the test labels, as for beta.

## Not done yet

- SCEVAN RNA+CNV: waits for the Quinn 5k export (job 1186955). If 5k fails, SCEVAN is discarded for Quinn 5k only and
  the other 14 units are fitted.
- M4-R is not scored.
