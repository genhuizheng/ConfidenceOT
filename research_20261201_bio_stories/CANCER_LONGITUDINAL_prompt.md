# Research task: longitudinal / time-series cancer single-cell RNA-seq datasets for an optimal-transport application

Search the live web and put a source URL next to every claim. Verify accessions on the repository pages themselves
(GEO / SRA / ArrayExpress / BioStudies / Broad Single Cell Portal / CELLxGENE / Zenodo / figshare / GitHub), not only in
the paper text. If something could not be verified, write "not verified".

## Context
We develop ConfidenceOT: optimal transport between scRNA-seq snapshots (source = earlier time / pre-treatment,
target = later / post-treatment) with a per-cell gate that leaves cells without a credible counterpart unmatched. We
want cancer applications where treatment or progression changes the cell-state composition, so that ordinary balanced
OT would force correspondences between biologically distinct states. We need integer UMI count matrices (we do our own
preprocessing), real sampling times, replicate / patient / clone identity, and ideally validation independent of RNA
(DNA barcodes, CRISPR lineage, somatic mutations / clonal genotyping, flow / functional drug response, clinical response).

## Required investigation
1. França et al., Nature 2024, "Cellular adaptation to cancer therapy along a resistance continuum"
   (https://www.nature.com/articles/s41586-024-07690-9, GEO GSE247691, https://github.com/yanailab/drug-resistance).
   For the Kuramochi, A375 and PC9 systems: what samples exist (drug, dose, exposure duration, days of treatment, drug
   holiday / re-challenge, resistant lines), which are genuinely repeated samplings of the same culture over time versus
   separate dose / resistant-line conditions, number of cells per sample, whether integer counts are deposited, cell-state
   annotations, any barcoding / lineage / genomic validation, and orthogonal functional measurements.
2. scCT-DB (https://scctdb.ncpsb.org.cn ; paper https://doi.org/10.1093/nar/gkaf1065): which of its datasets have >= 3
   sampling time points; list the original studies (DOI + accession) relevant to cancer-cell-intrinsic change.
3. Leads to verify: melanoma sequential-treatment clonal tracking GSE253739; longitudinal breast cancer aromatase-inhibitor
   treatment (Nature Genetics 2026); longitudinal colorectal cancer immunotherapy scRNA-seq; cancer drug-resistance
   studies with paired scRNA-seq and expressed lineage barcodes (e.g. ClonMapper, Watermelon (Oren et al. 2021,
   PC9 persisters), Rewind, CaTCH, SPLINTR, FateMap (Goyal et al. 2023), TraCe-seq, ClonTracer).
4. Search more widely for: drug-tolerant persisters with time courses; acquired resistance with multiple time points;
   drug holiday / resistance reversal; sequential therapy; longitudinal patient biopsies (same patient, >= 3 times or
   pre / on / post); primary -> recurrence / metastasis within the same patient; hormone therapy (prostate ADT / ARSI,
   breast endocrine), radiation, immunotherapy time courses with malignant cells captured; lineage-traced in vivo tumour
   evolution (e.g. KP-Tracer is already used by us: exclude it).

## Classification (required for every dataset)
- Tier A: repeated sampling of the same patient / clone / culture at >= 3 recorded times.
- Tier B: experimentally ordered drug exposure / resistance stages with documented history.
- Tier C: paired pre / post treatment (two times).
- Tier D: cross-sectional or pseudotime only (must be labelled as such, never as a time series).

## Answer format
A. One markdown table, 15-30 rows, columns: study (first author, journal, year, DOI) | accession(s) verified (Y/N) |
   cancer type | model (patient / PDX / cell line / mouse) | treatment / question | genuine time points and intervals |
   identity tracked (patient / clone / culture) | replicates | cells per time point (approx.) | integer counts available
   (Y/N/unknown, file names) | cell-state annotations | independent validation (lineage / genomic / functional / clinical)
   | tier | download size estimate | suitability notes.
B. A ranked shortlist of 8-12 with 2-3 sentences each: biological question an OT-with-rejection analysis could answer,
   what independent evidence could validate it, practical risks (batch, cross-patient pooling, malignant-cell
   identification, size).
C. Your recommendation of the best 2-3 for a small pilot, and for each: exactly which files to download (URLs), the
   source -> target comparisons, and the expected cell states.
D. Specific details for França 2024 (point 1) in their own section.
Every factual statement needs a URL.
