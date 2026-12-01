# Candidate new data sets for discrete ConfidenceOT (review 2026-11-30)

**Scope and limits of this search.** The project's research hand-off (Codex / Gemini CLI) was not usable in this
session: the Codex runs of 2026-11-30 (`/tmp/dns-run-data.log`, `/tmp/dns-run-lit.log`) stopped at the account usage
limit, and neither `codex` nor `agy` is on this shell's PATH. No open web search was therefore run. The candidates
below are the reviewer's own leads (some were also being queried in the stopped Codex data run), each checked only at
the level stated. Fields that could not be checked are written "not verified". This list is short on purpose; it is
not a complete search, and the brief in `report_20261130_apps/stage2/CHATGPT_PROMPT_B_datasets.md` should be rerun
when the research tool is available.

Verification sources:
- GEO records via NCBI E-utilities esummary:
  https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gds&id=200150949,200141259,200099915,200112294&retmode=json
- PubMed records: https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&id=34381210,32678092,30518857,36584685,29700229&retmode=json
- Abstracts: https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=PMCID:PMC9209846%20OR%20PMCID:PMC6635140%20OR%20PMCID:PMC6083445&resultType=core&format=json
- The GEO HTML pages and the PMC full texts of Oren 2021 and Biddy 2018 could not be read (browser check / HTTP 500),
  so file names, raw-count status, per-time-point cell numbers and survival fractions are not verified.

## Table B1

| # | Data set | Paper, DOI | Accession | Biological question | Time points / cells | Annotations | Independent validation | Original OT use | Discrete ConfidenceOT feasibility | What rejection would contribute | Main limitations |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | **Watermelon PC9 persisters** | Oren et al., Nature 2021, doi:10.1038/s41586-021-03796-6 (PMC9209846) | GSE150949 (19 samples; supplementary CSV / TXT; GPL20795) | Do cycling vs non-cycling drug-tolerant persisters come from distinct pre-existing lineages? | Day 0, 3, 7, 14 of drug treatment (GEO summary); cell numbers not verified | Expressed lentiviral barcode (clone), proliferative-state reporter, transcriptional state (GEO summary) | **Expressed clone barcodes independent of the RNA state**; perturbations of oxidative stress / metabolism change the cycling-persister fraction (abstract) | Not verified (none known to the reviewer) | Day 0 -> day 3 / 7 / 14 under drug, plus day-to-day steps; in vitro, one cell line | Source side: day-0 cells whose lineage is absent at day 14 are a clone-level truth for "no counterpart"; the test is whether rejected day-0 cells are enriched in lineages that do not persist, against a depth-matched null | Drug, cell cycle and time are confounded with library; persisters are rare, so few positive clones; counts format and drug identity / dose not verified |
| 2 | **CellTag direct reprogramming** | Biddy et al., Nature 2018, doi:10.1038/s41586-018-0744-4 (PMC6635140); reanalysis Kamimoto et al. 2023, doi:10.1016/j.stemcr.2022.11.010 | GSE99915 (28 samples; MTX / TSV / TXT; GPL17021, GPL21493) | Fibroblast -> induced endoderm progenitor: when are reprogramming vs dead-end fates set? | Two time courses: "timepoints 0-4" and "days 0-28 by 10x" (GEO summary); exact days and cell numbers not verified | Combinatorial CellTag clone barcodes; reprogrammed vs dead-end trajectory labels (paper) | **Clonal CellTags**; Mettl7a1 added to the cocktail raises iEP yield (abstract) | Not verified (the reviewer believes CoSpar used these data; not checked) | Adjacent days; early day -> day 28 | Target side: late reprogrammed / dead-end states with no early counterpart; source side: early cells of clones that end dead-end vs reprogrammed; truth is clone fate, not RNA | Dead-end vs reprogrammed labels come partly from RNA clustering; clone recovery and barcode dropout need an audit; MTX raw-count status not verified |
| 3 | **Zebrafish embryo TracerSeq** | Wagner et al., Science 2018, doi:10.1126/science.aar4362 (PMC6083445) | GSE112294 (18 samples; CSV / TXT; GPL20828) | State landscape and clonal restriction during the first day of zebrafish development; chordin / tyrosinase CRISPR perturbations | 4, 6, 8, 10, 14, 18, 24 hpf; > 92,000 cells (GEO summary) | Cell states from the graph; TracerSeq clones in 5 embryos; chordin-targeted embryos | **TracerSeq clones (within embryo)**; chordin perturbation as a designed population shift | Not verified | Adjacent hpf; wild type vs chordin at matched hpf | Emergence of new germ-layer / organogenesis states as target-side rejection; chordin vs control at the same hpf gives a designed contrast where specific (ventral / dorsal) states change | Like LINNAEUS, clones are within one embryo and each time point is different embryos, so clones validate state structure, not cross-time pairs; count matrix format not verified |
| 4 | Bleomycin lung regeneration (lower priority) | Strunz et al., Nat Commun 2020, doi:10.1038/s41467-020-17358-3 (PMC7366678) | GSE141259 (60 samples; CSV / MTX / TXT; GPL21103) | Alveolar regeneration through a Krt8+ transitional state | Whole lung: day 3, 7, 10, 14, 21, 28 + saline; epithelial set daily for 2 weeks then day 21, 28, 36, 54 (GEO summary) | Cell types from RNA | Paper title names a Krt8+ transitional state; whether an independent lineage-tracing readout exists in these data is **not verified** | Not verified | Saline -> day 3 / 7 ..., adjacent days; good time density | Target-side rejection of the transitional Krt8+ state when it appears; source-side rejection of lost alveolar cells | No clonal truth verified; Drop-seq depth; per-mouse batch = time point |

Not proposed: further transplant designs of the LARRY in vivo / SPLINTR type (our two transplant settings were not
evaluable: `results/app_search_20261117/VALIDATION_TABLE_20261130.md` rows 9-10).

## B2. The two best, in more depth

### 1. Watermelon (Oren 2021, GSE150949)
- **Why first:** the only candidate where the independent truth (expressed clone barcode) directly addresses the
  rejection claim on the source side (which day-0 lineages have no descendants under drug), and where the biology
  says most lineages disappear and a minority persists.
- **Units (proposed):** day 0 -> day 3, day 3 -> day 7, day 7 -> day 14, and day 0 -> day 14; one unit per
  replicate / condition as available. Clone labels never enter the OT.
- **Independent check (pre-specify):** AUROC of the gate's rejection score for "lineage absent at the later day" among
  day-0 cells with a detected barcode, against (a) a depth-matched null (rejection score residualised on log UMI), (b) a
  kNN baseline (cross-sample kNN distance ratio), (c) gate-free UOT row mass. Report precision / recall and the clone
  sampling floor (a lineage can be absent by sampling).
- **Files:** the GEO supplementary CSV / TXT (names and raw-count status not verified; audit first, as for LARRY).
- **Main risk:** absence of a lineage at the later day is mostly sampling (few cells per lineage), so the positive
  set is noisy; and the drug kills cycling cells, so rejection may only read cell cycle (our sciPlex2 G2M result).

### 2. CellTag reprogramming (Biddy 2018, GSE99915)
- **Why:** clonal truth for two fates (reprogrammed vs dead-end) fixed early; the late states are absent early, so
  target-side rejection has a clear expectation, and the source-side question (do early cells of dead-end clones get
  matched to reprogrammed late cells?) is a direct test of whether retained correspondences respect clonal fate.
- **Units:** adjacent days of the 10x time course; early day -> day 28.
- **Independent check:** for retained early cells, coupling mass on late cells of the same clone vs a kNN baseline and
  vs uniform (report mean and median); fate AUROC (reprogrammed vs dead-end) from the coupling vs the clone label.
- **Main risk:** CellTag clone calling and dropout; trajectory labels partly from RNA.

## Recommendation

Do not add a data set before the cheaper controls in `REPORT.md` section 6 are done: the main gaps are missing
baselines (gate-free UOT, kNN) and real-data null controls on data already in the collection, not missing data. If one
data set is added, Watermelon (GSE150949) is the best fit, because its clone barcodes test the source-side rejection
claim itself; its counts format and cell numbers must be audited first.
