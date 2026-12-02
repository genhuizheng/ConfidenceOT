# Cancer longitudinal applications: survey, pilots, França 2024, 2026-12-01

Status of Part II of the user brief. Figures E (França 2024) and F (Watermelon) are in `report_20261201_bio/FIGURES.md`.

## 1. Dataset inventory

**Sources**
- Full table: `CANCER_LONGITUDINAL_codex_20261201.md`. 19 studies; literature check by Codex gpt-6.2-astra with a source URL per claim.
- Accessions and files were then checked here directly on the GEO FTP listings.

**Verified here (file listing, size, sample labels inside the matrices)**

| Accession | Study | Files used | Labels found in the data |
|---|---|---|---|
| GSE150949 | Watermelon PC9 | pc9_count_matrix.csv.gz 117 MB; metaData_with_lineage.txt.gz 1.7 MB | 56,419 cells: day 0 6,778; d3 rep1/2 7,093 / 7,273; d7 rep1/2 4,770 / 3,515; d14 rep1/2 × high/med/low 2,690-5,449; lineage barcode on 63% of cells |
| GSE247688 | França, Kuramochi acute / adapted | counts_all csv 34 MB; metadata_g1 95 KB | C, T10.P, T320.P, T10.A, T320.A × R1 / R2; 13,800 cells |
| GSE206125 | França, Kuramochi escalation (inDrop) | all_C_to_T320 csv 26 MB; metadata_g1 148 KB | 10 stages, 18,209 cells; authors' state S1-S5 for G1 cells; T40 barcodes did not match the G1 metadata |
| GSE247684 | França, A375 and PC9 escalation | a375 26 MB, pc9 28 MB; metadata_g1 | A375 9 stages, 8,505 cells; PC9 9 stages + P1.2, 11,258 cells; authors' Seurat clusters for G1 cells |
| GSE111014 | Rendeiro CLL ibrutinib | matrix.mtx.gz 96 MB | 12 patient-day samples, 48,016 cells (CLL1 d0/120, CLL5 d0/30/150, CLL6 d0/30/120/280, CLL8 d0/30/120) |

All matrices are integer counts, already filtered by the authors. Nothing was imputed or re-filtered.

## 2. Ranking (temporal design, independent validation, practicality)

| Rank | Dataset | Tier | Why |
|---|---|---|---|
| 1 | **França 2024 (Kuramochi / A375 / PC9)** | B (escalation, serial ancestry) + C (naive → acute, replicated) | User priority. Stagewise design. Replicated acute vs adapted at matched dose. Functional dose-response curves. Done (Figure E). |
| 2 | **Watermelon PC9 (GSE150949)** | A | Repeated sampling, 2 replicates, a FACS division-history label and lineage barcodes, none used in fitting. Done (Figure F). |
| 3 | TraCe-seq T-47D, giredestrant / palbociclib (GSE260703) | A | Clone-tagged endocrine / CDK4/6 time course (days 1-26, 6 months). ≈1.1 GB. Next pilot. |
| 4 | Schaff-Fasse WM989 (GSE253739) | B / C | Same week-4 population seeds continuing vs switched therapy. gDNA clone census. 613 MB. Next pilot. |
| 5 | ClonMapper HG3 CLL line (GSE151569) | A | Chemotherapy bottleneck and recovery, clone retrieval, WGS, apoptosis. 183 MB. Next pilot. |
| 6 | NeoLetExe breast biopsies (EGA) | A (clinical) | Crossover letrozole / exemestane with downstaging. Controlled access (EGA approval). |
| 7 | Jeon GBM131 radiation (GSE162931) | A (culture) | Senescence / mesenchymal shift with SA-β-gal. Integer counts not confirmed (TPM spreadsheets). |
| 8 | Rendeiro CLL (GSE111014) | A (patients) | Done as a pilot. Negative (section 3). |
| 9 | FLARE AML (GSE289454) | C / B | Lineage recorder; large (4 GB). |
| 10 | Wang GBM primary / recurrence (GSE174554) | C | snRNA; region sampling confounds disappearance. |

scCT-DB: 41 longitudinal entries are reported, but the portal timed out, so its membership is not verified.

## 3. Pilot results (four methods, identical cells, RNA-only fitting; TACC job 1187503)

**França 2024 (primary; Figure E)**
- **Continuum.**
  - Adjacent escalation stages keep their transcriptional counterparts: PC9 0.93-1.00 of target cells; A375 0.92-0.99 after the first step.
  - Naive → late keeps few: PC9 naive cells retained 0.06-0.09 against T1.2 or P1.2.
- **Kuramochi discontinuities.** The low-retention steps are 5 → 10 µM (0.46) and 80 → 160 µM (0.44). They coincide with the authors' state transitions (S1/S2 → S2-S4; S3/S4 → S5).
- **State-consistent matching at those steps.** BOT/UOT spread state S3/S4 mass across states. ConfidenceOT keeps it state-consistent: S3 → S3 0.43 → 0.68; S4 → S5 0.70 → 0.86.
- **History dependence at matched dose** (replicated in both pools):
  - acute persisters keep naive counterparts (target retained 0.82-0.92);
  - adapted lines do not (0.06-0.50).
  - Naive cells matched to persisters are non-cycling and interferon-high: the unmatched naive cells have E2F / G2M / MYC NES +2.5-2.9 and IFN −2.1 to −3.4.
  - Adapted 10 µM cells without a naive counterpart are EMT-high (NES 3.4 / 3.5), with VIM, FN1, TGFBI, COL1A1 up.
- **Caveats.**
  - Two different platforms (inDrop escalation, 10x acute / adapted), never combined.
  - One RNA sample per escalation stage.
  - Shallow cells dominate the few rejections between adjacent A375 / PC9 stages.
  - Population-level result only.

**Watermelon PC9 (Figure F)**
- From day 7 to day 14, ConfidenceOT keeps mCherry-high (few divisions) cells at 0.89-0.96 but cycling persisters (mCherry-low) at only 0.44-0.52, in both replicates.
- The unmatched day-14 cells are E2F / MYC / G2M-high.
- The division-history label is independent of RNA. Barcodes show no relative recovery by any method.
- Day 0 → 3 rejects nearly all naive cells. Day 3 → 7 differs between replicates.

**CLL ibrutinib (negative)**
- CLL cells were called by light-chain restriction.
- Retention is inconsistent across patients over the same interval: d0 → d30 1.00 (CLL6), 0.86 (CLL5), 0.19 (CLL8).
- No reproducible programme. Not developed further.

## 4. Verified vs not verified for França 2024

**Verified here**
- Stage labels, cell counts, authors' states / clusters, the replicate structure of the acute / adapted experiment, and integer counts.

**From the literature check, not re-verified here**
- Cumulative culture days per stage (read from the figure).
- Exposure durations (acute 9 days).
- That each stage seeds the next.
- The viability curves.
- The T320W withdrawal (ATAC only; no RNA).

**Not done**
- No reanalysis of the functional, genomic or ATAC data.

## 5. Next pilots (proposed, not started)

ClonMapper HG3 (183 MB), Schaff-Fasse WM989 (613 MB) and TraCe-seq T-47D (≈1.1 GB). All three have clone identity measured independently of RNA. Same pipeline: 01_ convert → 02_ four methods → 04_ story, one TACC job.
