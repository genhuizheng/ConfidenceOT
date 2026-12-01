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

## Not done yet

- The other CNV tools (inferCNV, CopyKAT, SCEVAN, CONICSmat): the pilot on KP 3466 and Quinn 30k passed for inferCNV
  and CONICSmat; the CopyKAT and SCEVAN fixes are in 916ad3b.
- M4-R is not scored.
