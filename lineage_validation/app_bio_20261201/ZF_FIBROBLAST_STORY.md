# Zebrafish heart regeneration, Story A: col11a1a -> col12a1a fibroblast remodelling

Date 2026-12-17. Data: Hu et al. 2022 (cryoinjury, scRNA-seq + LINNAEUS), all author-QC cells, no cap or subsample.
Inputs:
- ConfidenceOT-UOT fits from job 1241553 (zf_full_20261216).
- Tables from 32_zebrafish_biology.py (job 1245599).
- New analysis: 33_zebrafish_two_stories.py, TACC job 1245809, commit a0fb203.
  - Tables: `zf_two_stories_20261217/tables/`.
  - Exploratory figures: `zf_two_stories_20261217/figures/`.
  - Both folders are gitignored.

Configurations:
- l5best (ranknm256-midrank|none|scale|cos|pca50) is primary.
- logcpm (logcpm|none|noscale|sqeuc|pca30) is the sensitivity configuration.
- Numbers below are l5best, with logcpm in [brackets].

Focus: untreated regeneration. Morphine is a 6 h analgesic, so untreated vs morphine is a cohort (batch) contrast. IWR-1 is exploratory: one DMSO heart per time point (Hr28, Hr30). Differences between cohorts are never used as validation.

## Bottom line

1. **The 0.54 is reproduced by an ungated method once it is given the same cells.** In the retained block, the col11a1a -> col12a1a row share is 0.542 [0.512]. Refit on exactly the retained cells:
   - balanced OT gives 0.545 [0.557];
   - gate-free KL-UOT gives 0.536 [0.554].

   Over all cells, balanced OT gives 0.279 [0.353]. The whole gap between 0.28 and 0.54 comes from which cells are kept. The ConfidenceOT coupling adds nothing beyond that selection.
2. **The selection is not random, but it is a proximity rule.** The retained col11a1a cells are the ones already most col12a1a-like:
   - In the balanced-OT plan over all cells, they send 0.403 of their mass to col12a1a, against 0.257 for the rejected cells.
   - 70% [57%] of their 50 nearest 7 dpi neighbours are col12a1a, against 62% [52%] for the rejected cells.
   - They express more col12a1a, postnb, fn1b, mmp2, dcn, lum and col6a1, and less col11a1a, tnc and tagln.

   The gate keeps the cells that have a close counterpart at 7 dpi.
3. **Mechanical concentration is real but secondary.** Under balanced OT, restricting the targets to retained cells raises the share from 0.403 to 0.466. Random within-type target retention already gives 0.438 (95% range 0.433-0.443), so most of that step is target composition. Renormalising the marginals on the retained subset (refit) adds the last step, to 0.545.
4. **Rejection is dominated by heart-level abundance.** In the one heart with few col11a1a cells, most are kept; in the two hearts with many, about 90% are rejected:

   | heart | col11a1a cells | rejected |
   |---|---|---|
   | Hr12 | 60 | 28% [20%] |
   | Hr24 | 223 | 93% [93%] |
   | Hr27 | 314 | 89% [98%] |

   Hr28 and Hr29 (8 cells each) are 0% rejected. This is what unmatched excess mass looks like.
5. **LINNAEUS cannot validate the correspondence.**
   - 3 dpi and 7 dpi are different fish, the scars were laid down in the embryo, and the trees are shallow (6-30 clades per animal).
   - The legitimate within-animal tests find no lineage difference between retained and rejected col11a1a cells.
   - col11a1a and col12a1a ancestry distributions are indistinguishable in two animals and distinguishable in three.
6. **Verdict:** a descriptive demonstration of what the gate selects. It is not evidence for a col11a1a -> col12a1a transition, and not an advantage of the ConfidenceOT coupling over BOT/UOT. The defensible statement: among 3 dpi col11a1a cells, ConfidenceOT keeps a minority with close 7 dpi col12a1a counterparts and rejects the rest as unmatched. That minority is transcriptionally closer to col12a1a in all three untreated hearts and in both configurations.

## 1. Phenomenon and the ConfidenceOT quantity

- **Abundance (32_ census):** col11a1a is 2.20% of untreated 3 dpi cells and 0.12% at 7 dpi. col12a1a is 0.59% at 3 dpi and 1.92% at 7 dpi. Hu 2022 reports both as transient states at the peak of regeneration.
- **Quantity:** the retained-block row share of col11a1a (untreated 3->7 source) going to col12a1a.
  - Before refit, its ratio to the column marginal is about 31. col12a1a takes only 1.7% [1.1%] of all retained-block mass, and is 1.8% [1.2%] of the retained target cells.
  - In the other cohorts it is 0.245 [0.155] (morphine) and 0.316 [0.163] (IWR-1).
- **Not lineage accuracy:** the share is a property of a coupling between different fish, and is read here only as one.

## 2. The mechanical-concentration test (A_decomposition, A_nulls, figure A_decomposition_col11a1a_*)

Row share col11a1a -> col12a1a, untreated 3 dpi -> 7 dpi, 597 col11a1a source cells, 93 [69] retained:

| plan | sources | targets | l5best | logcpm |
|---|---|---|---|---|
| BOT, all cells | all | all | 0.279 | 0.353 |
| BOT | rejected | all | 0.257 | 0.348 |
| BOT | retained | all | 0.403 | 0.390 |
| BOT | retained | retained | 0.466 | 0.445 |
| BOT refitted on retained cells | retained | retained | **0.545** | **0.557** |
| UOT, all cells | all | all | 0.293 | 0.358 |
| UOT | retained | retained | 0.477 | 0.445 |
| UOT refitted on retained cells | retained | retained | **0.536** | **0.554** |
| ConfidenceOT-UOT retained block | retained | retained | **0.542** | **0.512** |

Randomisation nulls inside the balanced-OT plan (B = 1000; observed 0.466 [0.445]):

| null | l5best mean (2.5-97.5%) | logcpm mean (2.5-97.5%) | reading |
|---|---|---|---|
| random source subset of the same size, actual retained targets | 0.348 (0.325-0.368) | 0.411 (0.354-0.470) | which col11a1a cells are kept matters in l5best (p = 0.001) but not in logcpm (p = 0.13) |
| actual retained sources, random within-type target retention | 0.438 (0.433-0.443) | 0.351 (0.339-0.362) | target composition carries most of the target step; which target cells are kept adds a little |
| both random | 0.305 (0.282-0.326) | 0.314 (0.275-0.354) | the selection-free reference |

The same nulls inside the ConfidenceOT all-entries plan are not used. In that plan, a rejected row carries its rejection penalty, so a random source subset sends almost no mass to col12a1a (mean 0.089); this is not a selection-free reference.

**Incoming side (A_incoming).** In the retained block, 7 dpi col12a1a cells receive 0.168 [0.243] of their mass from col11a1a. Balanced OT gives the identical 0.168 [0.263] on the same retained cells, and 0.320 [0.403] over all cells. The lower incoming share under ConfidenceOT is fully explained by rejecting 84% [88%] of the col11a1a sources.

**Other cohorts.** Refit on their retained cells, the ConfidenceOT retained block exceeds balanced OT:

| cohort | ConfidenceOT retained block | balanced-OT refit | difference |
|---|---|---|---|
| morphine | 0.245 [0.155] | 0.169 [0.146] | 0.08 [0.01] |
| IWR-1 (38 [10] retained cells) | 0.316 [0.163] | 0.225 [0.142] | 0.09 [0.02] |

Here the coupling itself adds concentration in l5best, but almost none in logcpm. In untreated, the cohort this story is about, it adds none.

## 3. Are retained col11a1a cells biologically distinct? (retained_vs_rejected_genes, _programmes_per_heart)

**Untreated, l5best.** 6,660 genes tested, 504 rejected vs 93 retained cells, 1,193 genes at q < 0.05 (Mann-Whitney, Benjamini-Hochberg).

- **Higher in retained cells**, with the same sign in all 3 hearts:
  - fn1b (+1.25 mean log-normalised expression);
  - postnb (+1.09; 3.41 vs 2.32);
  - col12a1a (3.27 vs 2.56; AUC rejected > retained 0.28);
  - also mmp2, dcn, lum, col6a1, col1a1a, and the epicardial genes aldh1a2 (0.89 vs 0.59), tcf21 (0.14 vs 0.06) and wt1b.
- **Higher in rejected cells:**
  - tagln, tnc, col11a1a (2.16 vs 1.87; 3/3 hearts), jun, loxl2a, tnfaip6;
  - mitochondrial transcripts (mt-nd1, mt-cyb, and NC_002333.* entries, the zebrafish mitochondrial genome).
- **logcpm:** the same picture for col12a1a, postnb and fn1b (3/3 hearts).
- **Morphine and IWR-1** sharpen it: retained cells have far less col11a1a (0.73 vs 1.97; 0.66 vs 1.54) and far more fn1b.

**Programme AUCs** (rejected > retained, pooled untreated):

| variable | l5best | logcpm | reading |
|---|---|---|---|
| ECM_remodeling | 0.36 | 0.29 | retained cells higher |
| epicardial_RA | 0.35 | 0.46 | retained cells higher in l5best |
| log10 counts | 0.51 | 0.53 | no technical difference pooled |
| genes detected | 0.51 | 0.54 | no technical difference pooled |
| mito fraction | 0.53 | 0.41 | no consistent technical difference |

Per heart, the depth AUC is 0.38 / 0.61 / 0.39 (Hr12 / Hr24 / Hr27), so there is no consistent technical axis. In morphine and IWR-1 under logcpm, rejected cells have more counts (AUC 0.69-0.88). That is a configuration-dependent technical component, outside the untreated cohort.

**Reading.** The retained subset is the most col12a1a-like, most matrix-mature end of the col11a1a cluster. This fits two explanations equally:
- an intermediate population on its way to col12a1a;
- cells near the col11a1a / col12a1a annotation boundary.

The comparison uses the same RNA that defined the gate, so it describes the selection; it does not validate it.

## 4. Consistency across hearts and configurations (A_per_source_heart, A_per_target_heart, focus_heart_rejection)

Retained-block row share by source heart:

| heart | ConfidenceOT | balanced-OT refit |
|---|---|---|
| Hr12 | 0.533 [0.442] | 0.533 [0.482] |
| Hr24 | 0.559 [0.742] | 0.561 [0.718] |
| Hr27 | 0.548 [0.709] | 0.552 [0.755] |

The ConfidenceOT share equals the refit share in every heart. Hr27 keeps only 5 cells in logcpm.

On the target side, the retained-block mass lands mostly in Hr1 (39%), Hr6v (20%) and Hr9 (12%). Within each target heart, the col12a1a share follows that heart's col12a1a content (Hr6v 0.70, Hr1 0.62, Hr7a 0.002); atrial libraries contain almost no col12a1a.

Hr11 (untreated 3 dpi) has no col11a1a cells. The story therefore rests on 3 of the 4 untreated 3 dpi hearts. Hr12 contributes 43 of the 93 retained cells from only 60 col11a1a cells.

## 5. LINNAEUS feasibility (read-only audit) and the within-animal tests

**Audit (L_tree_structure, L_coverage).**
- trees.pkl holds 25 networkx trees, one per animal: Hr2 = Hr2a + Hr2b, Hr6 = Hr6a + Hr6v, Hr7 = Hr7a + Hr7v, H8 = H8a + H8v.
- Every leaf is an author Cell ID, so tree cells link exactly to the ConfidenceOT cells (the tree_leaf column).
- There are no trees for the Wnt cohort (Hr28-Hr35, including both DMSO hearts) or for Hr8 / Hr9.
- The trees are shallow:
  - 6-30 leaf-bearing clades per animal;
  - median clade size 12-183 cells, the largest 2,287;
  - 17-379 leaves per animal attach directly to the root, i.e. carry no clade information.
- Untreated 3 dpi col11a1a leaves: Hr12 28, Hr24 79, Hr27 175; Hr11 has none. Of these, 50 retained and 210 rejected leaves carry clade information.
- Scars are laid down in the embryo (Hu 2022; moslin). 3 and 7 dpi are different animals, so no source-target pair shares a clone, and clone IDs mean nothing across animals.
- **Direct validation of an OT correspondence is impossible with these data.**

**Legitimate within-animal tests (L_clade_mate_tests, L_clade_association, L_ancestry_similarity, figure L_clade_mate_difference_*).**
- **Clade-mate composition** of retained vs rejected untreated 3 dpi col11a1a cells (permutation within animal; 10,000 draws; differences and nulls in the table):
  - col12a1a fraction: 0.027 vs 0.039 (p = 0.74) [0.043 vs 0.036, p = 0.052];
  - epicardium: 0.200 vs 0.185 (p = 0.19);
  - constitutive fibroblasts: p = 0.46.
- **Retained status vs clade identity:** G test p = 0.38 at clade level, 0.29 at top level [0.40; 0.035].
- **Morphine cohort:** one epicardium result reaches p = 0.002 (0.142 vs 0.084) in l5best but not in logcpm (p = 0.13). About 100 such tests were run, so it is not taken as a finding.
- **Reading:** the gate splits col11a1a cells without regard to embryonic clone. That is expected if the split is a transcriptional proximity rule.
- **Ancestry similarity, col11a1a vs col12a1a**, in 3 dpi animals with ≥ 10 clade-assigned leaves of each (TVD = total-variation distance between the two types' clade distributions):

  | animal | cohort | TVD observed | null mean | p |
  |---|---|---|---|---|
  | Hr25 | morphine | 0.21 | 0.27 | 0.78 |
  | Hr27 | untreated | 0.28 | 0.23 | 0.27 |
  | Hr10 | morphine | 0.64 | 0.41 | 0.013 |
  | Hr24 | untreated | 0.51 | 0.25 | < 0.001 |
  | Hr26 | morphine | 0.44 | 0.13 | < 0.001 |
  | Hr12 | untreated | — | — | degenerate: every col11a1a leaf sits in the one clade that also holds every col12a1a leaf (TVD 0, also against T- and B-cells) |

  col12a1a is not the type with the most similar ancestry to col11a1a in any informative animal except Hr25. Epicardium (Ventricle) is closest in Hr24, Epicardium (Atrium) in Hr27, and cfd in Hr10.
- **What these tests can establish:** whether two states share embryonic clones within one heart. Hu 2022 already showed that both states group with epicardium in the trees.
- **What they cannot establish:** an injury-period transition, its direction, or the correctness of a cross-fish coupling.

## 6. Independent evidence

The three items marked "checked" were read in the full text through Europe PMC; the rest are as returned by the literature search (GPT-6.2 Astra via Codex) and were not opened by me.

| what it validates | evidence | status |
|---|---|---|
| identity and location | Hu 2022 Fig. 3b: FISH for col12a1a, col11a1a and nppc at 3 and 7 dpi, in the border zone and injury area | checked |
| function of col12a1a+ cells | Hu 2022 Fig. 3g-j: Tg(-4kbcol12a1a:GAL4VP16;UAS:NTR:RFP) ablation; fewer proliferating cardiomyocytes at 7 dpi (5 of 6 hearts, P = 0.0547); larger residual injury at 30 dpi (P = 0.0027) | checked |
| epicardial origin of col12a1a cells | Hu 2022 Fig. 4e: tcf21:CreER lineage label colocalises with col12a1a at 7 dpi (tcf21 also marks resident fibroblasts) | search result |
| temporal dynamics of collagen XII | Marro et al. 2016 PLoS One (doi 10.1371/journal.pone.0165497): collagen XII protein in the epicardial cap at 4 days, at the wound at 7-14 days, TGF-beta dependent | search result |
| col12a1a in another regeneration context | Wehner 2017 Nat Commun (doi 10.1038/s41467-017-00143-0); Tsata 2021 Dev Cell (doi 10.1016/j.devcel.2020.12.009): spinal cord | search result |
| independent datasets | Ma 2021 EMBO Rep (doi 10.15252/embr.202152901): an activated fibroblast state with col12a1a/postnb, no clear velocity transitions; de Bakker 2021 Development (doi 10.1242/dev.198937): col11a1a/b among injury fibroblast genes | search result |
| the transition itself | Hu 2022: PAGA + RNA velocity only; no experiment fate-mapped 3 dpi col11a1a cells into 7 dpi col12a1a | checked (Results text) |
| another OT on the same data | moslin (Lange et al. 2024 Genome Biol, PMC11492637): 57% (95% CI 30-69%) of 3 dpi col11a1a mass goes to col12a1a, 31% (18-41%) of col12a1a incoming mass; it used the trees and pooled morphine and untreated hearts (nine 3 dpi fish) | checked |

None of this validates the specific correspondence:
- Items 1-2 validate identity and function.
- Item 4 validates temporal dynamics.
- moslin is a second model of the same cells, so its agreement with our 0.54 is not independent evidence.

## 7. Scientific evaluation

- **Phenomenon:** a transient col11a1a state at 3 dpi and a col12a1a state peaking at 7 dpi.
- **ConfidenceOT quantity:** the retained-block row share of 0.54 [0.51], with 84% [88%] of col11a1a source cells rejected.
- **Representation and sample checks:**
  - same direction in both configurations;
  - per-heart shares consistent across the three untreated hearts with col11a1a;
  - no consistent depth or mito axis in untreated;
  - Hr11 has no col11a1a;
  - rejection is heart-abundance-driven.
- **Added value over abundance:** large; the share is about 30 times the column marginal.
- **Added value over BOT/UOT:** in untreated, none in the coupling. Given the same cells, balanced OT and UOT reproduce the share in every heart. The added value is the selection: which col11a1a cells to keep. That selection follows proximity to col12a1a and target availability, not lineage.
- **Independent evidence:** identity, location and function of the states are established. The transition is not; the published trajectory rests on RNA velocity and PAGA.
- **Open hypotheses:**
  - (H1) the retained col11a1a subset is a transitional population;
  - (H2) it is the col12a1a-adjacent boundary of a cluster label;
  - (H3) col11a1a cells largely leave or die rather than convert.

  An injury-time lineage experiment is needed to tell these apart, for example inducible col11a1a:CreER labelling at 3 dpi read out at 7 dpi.
- **Strongest contradictions:**
  1. Refitting ungated OT on the retained cells gives the same 0.54.
  2. In logcpm, a random same-size subset of col11a1a cells gives the same composition (p = 0.13).
  3. Rejection fractions are set by how many col11a1a cells a heart contributes (28% vs about 90%).
  4. LINNAEUS shows no lineage structure in the gate.

Not claimed:
- that ConfidenceOT recovers lineage;
- that col11a1a converts to col12a1a;
- any morphine or IWR-1 effect.

The cohort numbers are reported for consistency only.
