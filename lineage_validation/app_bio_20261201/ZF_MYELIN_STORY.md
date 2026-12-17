# Zebrafish heart regeneration, Story B: "Myelin cells"

Date 2026-12-17. Data, configurations and conventions as in ZF_FIBROBLAST_STORY.md:
- all author-QC cells;
- l5best primary, with logcpm in [brackets];
- tables in `zf_two_stories_20261217/tables/` (B_*, focus_*, A_* rows for Myelin cells, L_*);
- figures B_myelin_share_per_heart and B_myelin_marker_detection.

Focus: the untreated cohort.

## Bottom line

1. **Identity: putative myelinating Schwann cells, with a caveat in the other cohorts.**
   - In the untreated hearts, the cells labelled "Myelin cells" express mbpa, mpz, mbpb and plp1b in about half the cells. These genes are essentially absent elsewhere (≤ 1% of other cells).
   - They lack neuronal genes (elavl3, snap25a, gap43 ≤ 2%) and lack fibroblast, endothelial and immune markers.
   - The authors' own intermediate annotation calls 521 of the 569 cells "Schwann cells".
   - An independent adult zebrafish heart atlas annotates cardiac Schwann cells with the same mbpa/mpz pair.
   - In the morphine and IWR-1 cohorts the same label covers cells with few myelin transcripts (mbpa 0-24%). The label is not uniform across batches.
2. **The 7 dpi increase is mostly a chamber-library effect.**
   - The pooled 0.39% at 7 dpi includes two atrial libraries (Hr6a 1.65%, Hr7a 0.99%), which hold 90 of the 287 cells.
   - Whole-heart libraries alone give 0.31% at 7 dpi vs 0.15% at 3 dpi. The per-heart ranges overlap (3 dpi 0.01-0.32%; 7 dpi 0.05-0.48%).
   - The atrial enrichment fits the anatomy: most intracardiac neurons sit at the sinoatrial plexus.
3. **The early high rejection is small-population, configuration-dependent rejection, not evidence of remodelling.**
   - Ctrl -> 3 dpi rejection is 0.89 / 0.76 in l5best, but 0.54 / 0.39 in logcpm, with cell-level agreement 0.54 / 0.49.
   - Retained Ctrl Myelin cells send their mass to endocardium and cardiomyocytes, not to Myelin cells.
4. **The Myelin -> Myelin correspondence exists only in l5best.**
   - Same-type retained-block share in l5best: 0.78 (3 -> 7) and 0.55 (7 -> 30).
   - In logcpm it is 0.03 and 0.06; balanced OT over all cells gives 0.035 and 0.040.
   - The representation decides whether these rare cells map to each other at all.
5. **Rejected vs retained (l5best).** Rejected Myelin cells carry fewer myelin transcripts (myelin-structural AUC 0.08-0.22). In logcpm the difference is mitochondrial vs heat-shock transcripts, a technical axis.
6. **Verdict: inconclusive. Not a second defensible ConfidenceOT story.**
   - Identity is defensible in the untreated cohort.
   - Abundance and rejection dynamics are not reproducible across configurations and chamber libraries.
   - No reinnervation or remyelination claim can be made from these data.

## 1. Identity audit

**Author labels (B_myelin_author_labels).** All 569 cells carry paper.ident = work.ident = "Myelin cells". In the authors' intermediate passes:
- zoom.ident, plot.ident, CM.ident and fibro.subtypes call 521 of them "Schwann cells". The other 48 carry: endocardium 24, cardiomyocyte 12, fibroblast 6, smooth muscle 4, immune 1, proliferating 1.
- In untreated 7 dpi, 263 of 287 are "Schwann cells".
- work.ident2 places 538 of them in a broader "Neuronal cells" group.

So about 8% of the label carries a non-glial author sub-label.

**Markers (B_marker_panel; detection = fraction of cells with ≥ 1 UMI).**

| gene | Ctrl | untr. 3 dpi | untr. 7 dpi | untr. 30 dpi | morphine 3 / 7 dpi | IWR-1 3 / 7 dpi | other cells | Neuronal cells |
|---|---|---|---|---|---|---|---|---|
| cells | 37 | 41 | 287 | 50 | 96 / 37 | 10 / 11 | | 3-34 per sample |
| mbpa | 0.51 | 0.41 | 0.49 | 0.48 | 0.24 / 0.05 | 0 / 0 | ≤ 0.010 | ≈ 0 |
| mpz | 0.54 | 0.46 | 0.52 | 0.48 | 0.36 / 0.24 | 0.1 / 0 | ≤ 0.002 | 0 |
| mbpb | 0.51 | 0.44 | 0.55 | 0.54 | 0.30 / 0.11 | 0 / 0.09 | | |
| plp1b | 0.41 | 0.29 | 0.56 | 0.54 | 0.19 / 0.22 | 0 / 0 | ≤ 0.006 | |
| cldnk | 0.30 | 0.15 | 0.28 | 0.42 | 0.12 / 0 | 0 / 0 | | |
| egr2b | 0.22 | 0.17 | 0.22 | 0.20 | 0.11 / 0.03 | 0.1 / 0 | | |
| sox10 | 0.24 | 0.32 | 0.37 | 0.10 | 0.42 / 0.41 | 0.4 / 0.36 | ≤ 0.005 | 0-0.12 |
| foxd3 | 0.14 | 0.17 | 0.14 | 0.12 | 0.28 / 0.30 | 0.5 / 0.27 | | |
| pmp22a | 0.11 | 0.12 | 0.13 | 0.08 | 0.23 / 0.27 | 0.4 / 0.09 | | |
| mag, prx | ≤ 0.07 | | | | | | | |
| gfap | 0 | 0 | 0 | 0 | 0 | 0 | | |
| elavl3 / snap25a | 0 / 0 | 0 / 0 | 0 / 0.01 | 0 / 0 | 0 | 0 | 0 | 0.33-1 / 0.67-1 |
| col1a1a / kdrl / mfap4 | ≤ 0.07 / ≤ 0.02 / ≤ 0.02 | | | | ≤ 0.12 | | | |
| scn4ab | 0.68 | 0.66 | 0.46 | 0.50 | 0.74 / 0.57 | 0.9 / 1.0 | ≤ 0.01 | |
| myl7 | 0.95 | 0.66 | 0.82 | 0.96 | 0.69 / 0.65 | 0.2 / 0.73 | 0.35-0.96 | |

**What the panel shows:**
- The untreated "Myelin cells" are a myelin-gene-expressing population, distinct from neurons, with sox10/foxd3/egr2b in a subset. That is the profile of myelinating Schwann cells.
- In the zebrafish heart, sox10 alone would not do: sox10-lineage cardiomyocytes exist (Sande-Melón 2019, search result). Myelin genes alone also would not do: oligodendrocytes express them, though none are expected in the heart.
- myl7 detection matches the background of all other cells, i.e. ambient cardiomyocyte RNA, not doublets.
- scn4ab is specific to this cluster in these data. Its meaning here is not established.

**In morphine and IWR-1 the label covers a different mix.** These cells have few myelin transcripts but keep sox10 / foxd3 / pmp22a. Possible readings:
- non-myelinating Schwann or other neural-crest-derived cells;
- a cluster-transfer artefact.

Any cross-cohort comparison of this label compares different cells.

**Independent identity evidence.** Pedroni et al. 2024 Nat Commun (PMC11618350; checked in full text):
- They annotate Schwann cells in the adult zebrafish heart with mbpa and mpz, separate neurons with elavl3 / sv2a, and describe a sox10 / dlx5a-high Schwann subcluster.
- 74% of intracardiac neurons sit at the sinoatrial valve, forming the sinoatrial plexus.

Hu's thesis lists mbpa, mpz, mbpb and plp1b among the top cluster genes (search result, not opened by me). No histological confirmation of myelin around cardiac axons was found for this dataset.

Over-assignment avoided: the defensible label is "mbpa+/mpz+ putative myelinating Schwann cells" in the untreated cohort. Neither "glia" in general nor "repair Schwann cells" is supported: ngfrb ≤ 0.06, gfap 0, and jun / atf3 (0.66-0.82 / 0.51-0.62) are only somewhat above the dissociation background of other cells (0.50-0.64 / 0.28-0.48).

## 2. Is the 7 dpi abundance increase reproducible across hearts? (B_myelin_per_heart, figure B_myelin_share_per_heart)

Myelin cells as % of each library:

| sample | whole-heart libraries | chamber libraries |
|---|---|---|
| Ctrl | H5 0.05, H6 0.15, H7 0.33 | H8a (atrium) 0.06, H8v (ventricle) 0 |
| untreated 3 dpi | Hr11 0.01, Hr24 0.11, Hr12 0.23, Hr27 0.32 | — |
| untreated 7 dpi | Hr13 0.05, Hr1 0.22, Hr2a 0.31, Hr8 0.32, Hr2b 0.37, Hr9 0.48 | **Hr6a (atrium) 1.65, Hr7a (atrium) 0.99**, Hr6v 0.32, Hr7v 0.13 |
| untreated 30 dpi | Hr4 0.10, Hr19 0.24, Hr3 0.49 | — |

- Pooled whole-heart: 0.15% at 3 dpi (41 / 27,164) vs 0.31% at 7 dpi (165 / 53,290).
- The ranges overlap, and 7 dpi has one low heart (Hr13).
- The two atrial libraries contain 90 of the 287 cells counted at 7 dpi. They are the reason the 7 dpi share looked like 0.39%. The same animals' ventricle libraries hold 0.13-0.32%.
- A modest whole-heart rise at 7 dpi is possible, but on 4 vs 6 hearts with overlapping ranges it is not established.
- The atrial enrichment agrees with the sinoatrial location of the intracardiac nervous system.

## 3. Rejection, both configurations (focus_config_agreement, focus_heart_rejection)

| unit, side | cells | rejected, l5best | rejected, logcpm | cell-level agreement |
|---|---|---|---|---|
| Ctrl -> 3 dpi, source | 37 | 0.89 | 0.54 | 0.54 |
| Ctrl -> 3 dpi, target | 41 | 0.76 | 0.39 | 0.49 |
| 3 -> 7 dpi, source | 41 | 0.44 | 0.56 | 0.54 |
| 3 -> 7 dpi, target | 287 | 0.26 | 0.48 | 0.62 |
| 7 -> 30 dpi, source | 287 | 0.21 | 0.26 | 0.68 |
| 7 -> 30 dpi, target | 50 | 0.16 | 0.06 | 0.82 |

- The early "high rejection" halves in logcpm.
- At the cell level the two configurations agree on 49-82% of these cells.
- Where the retained mass goes (A_decomposition, retained block):

  | step | l5best | logcpm |
  |---|---|---|
  | Ctrl -> 3 dpi | endocardium (V 0.32, A 0.27), ttn.2 cardiomyocytes (0.19) | similar |
  | 3 -> 7 dpi | Myelin cells 0.78 | endocardium, constitutive fibroblasts and smooth muscle (≈ 0.10 each); Myelin 0.03 |
  | 7 -> 30 dpi | Myelin cells 0.55 | endocardium (0.20, 0.15); Myelin 0.06 |

  Even the cells kept at Ctrl -> 3 dpi have no Myelin partner: only 41 Myelin cells exist at 3 dpi.
- The same-type share in l5best is not a gate effect:
  - 3 -> 7: balanced OT gives 0.47 over all cells and 0.78 refitted on the retained cells.
  - 7 -> 30: UOT and BOT refits give 0.52 and 0.45, vs 0.55 for ConfidenceOT.
- **k-nearest neighbours (7 -> 30):** 41% of a Myelin cell's 50 nearest 30 dpi cells are Myelin in l5best vs 21% in logcpm.

The rejection pattern cannot be read as remodelling:
- it is not stable across representations;
- at Ctrl -> 3 dpi it reflects a 37-to-41-cell population with no matched partner of its own type in the coupling;
- the morphine and IWR-1 values compare differently defined cells, and cross-cohort rejection is not validation in any case.

## 4. Retained vs rejected Myelin cells (retained_vs_rejected_genes, retained_vs_rejected_programmes_per_heart)

- **l5best, 3 -> 7 target (75 rejected / 212 retained) and 7 -> 30 source (60 / 227):**
  - Retained cells have more mbpa, mbpb, mpz, plp1b, pmp22b, cd59 and apoeb (myelin-structural AUC rejected > retained 0.17 and 0.22).
  - Rejected cells have more scn4ab, serpinh1b, s100a10b, krt4, anxa2a, junba and calmodulins.
  - Technical covariates differ mildly: mito AUC 0.35-0.42, depth 0.54-0.59.
  - The gate keeps the cells that look most like the population's mature core. Hence the high same-type share.
- **logcpm, same comparisons:**
  - Retained cells have more mitochondrial transcripts (mt-nd1/2/4, mt-atp6, mt-co1-3).
  - Rejected cells have more heat-shock transcripts (hsp70 family, dnajb1b) and more counts (depth AUC 0.69-0.80).
  - That is a technical / dissociation-stress axis.
- **Ctrl -> 3 dpi:** no gene reaches q < 0.05 (31 vs 10 cells in l5best).
- **Programmes:** glial, neural-crest and neuronal programmes are flat (AUC 0.36-0.66). repair_injury_glia is higher in rejected cells in some comparisons (0.61-0.72). This is driven by jun / junba / atf3, which are also dissociation genes.

## 5. LINNAEUS feasibility for Myelin cells (L_coverage, L_clade_mate_tests, L_clade_association)

- Clade-assigned Myelin leaves are few:
  - untreated 7 dpi: 39 retained and 13 rejected in l5best, from 2 animals with both;
  - 3 dpi: 1-10 per heart.
- Clade-mate tests are uninformative (p 0.08-1.0).
- One association test reaches p = 0.033 (l5best, clade level). It is absent at the top level and in logcpm.
- The scars are embryonic and the cells come from different fish, so lineage cannot address reinnervation or the origin of new Myelin cells in any case.
- **Lineage validation is not feasible for this population.**

## 6. Literature (cardiac innervation and glia)

The items marked "checked" were read in the full text through Europe PMC; the others come from the literature search (GPT-6.2 Astra via Codex) and were not opened by me.

- **Pedroni et al. 2024**, Nat Commun 15:10483 (doi 10.1038/s41467-024-54830-w; PMC11618350): adult zebrafish intracardiac nervous system; Schwann cells annotated with mbpa / mpz; sinoatrial plexus holds 74% of neurons. *Checked.*
- **Mahmoud et al. 2015**, Dev Cell (doi 10.1016/j.devcel.2015.06.017): nerves regulate cardiomyocyte proliferation after ventricular resection in zebrafish and neonatal mouse. *Search result.*
- **Cautery injury** (J Cardiovasc Dev Dis 2020, doi 10.3390/jcdd7040041): Zn12+ fibres lost from the injured apex, back by 30 days, baseline density by 120 days. *Search result.* No comparable cryoinjury axon-regrowth time course was found.
- **sox10-lineage cardiomyocytes** (Sande-Melón 2019, doi 10.1016/j.celrep.2019.09.041; Abdul-Wajid 2018; Cavanaugh 2015): sox10 is not a Schwann-specific marker in the zebrafish heart. *Search result.*
- **Nexus glia** (PLoS Biol 2021, doi 10.1371/journal.pbio.3001444): gfap+ cardiac glia without MBP in developing zebrafish. *Search result*; consistent with gfap = 0 here.
- No study was found of a Schwann-cell-specific perturbation required for zebrafish heart regeneration.

## 7. Scientific evaluation

- **Phenomenon:** a rare mbpa+/mpz+ population (0.1-0.5% of whole-heart libraries) present at every time point, enriched in atrial libraries.
- **ConfidenceOT quantities:**
  - early high rejection (0.89 / 0.76 at Ctrl -> 3 dpi);
  - lower later rejection;
  - a same-type share of 0.78 / 0.55 in l5best.
- **Representation check:**
  - rejection halves in logcpm at Ctrl -> 3 dpi;
  - the same-type correspondence disappears in logcpm (0.03 / 0.06);
  - cell-level agreement is 0.49-0.82.
- **Sample check:**
  - the 7 dpi abundance peak is carried by two atrial libraries;
  - whole-heart ranges overlap;
  - the label means different cells in the morphine and IWR-1 cohorts.
- **Added value over abundance and BOT/UOT:** none demonstrated. In l5best, balanced OT and UOT reproduce the same-type share once given the retained cells.
- **Independent evidence:** identity is supported (marker pattern plus an independent atlas). Dynamics and correspondence are not.
- **Open hypotheses:**
  - Schwann cells associated with the sinoatrial / atrial nerve plexus are sampled in proportion to how much atrium a library contains;
  - a modest whole-heart rise at 7 dpi, which would need more hearts or imaging of nerve and myelin markers in cryoinjured ventricles.
- **Strongest contradictions:** the logcpm sensitivity analysis, and the chamber-library composition.

**Decision: inconclusive.** Story B is not a second defensible ConfidenceOT story. It remains useful as a cautionary example: a rare population whose apparent emergence and rejection pattern dissolve under sample composition and representation checks.
