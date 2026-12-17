# Zebrafish heart regeneration, full-cell ConfidenceOT: Report 2, biological story evaluation

Date: 2026-12-17.

**Scope and sources**
- Evidence: Report 1 (`ZF_REPORT1_RESULTS_AUDIT.md`) and the tables in `zf_bio_20261217/tables`.
- l5best is primary and logcpm is the sensitivity analysis; values appear as l5best [logcpm].
- **Literature tags:**
  - **[Hu2022]** marks claims from Hu, Lelek, Spanjaard et al., *Nat Genet* 2022 (doi:10.1038/s41588-022-01129-5). The full text was checked on Europe PMC.
  - **[Lit]** marks other literature. These items were found by a literature search (Codex, GPT Astra), with sources listed in Section 5. Only the Hu 2022 items were opened and checked by me.
- **ConfidenceOT readout:** "retained" / "rejected" means supported / unsupported cross-time transcriptomic correspondence. It is never read as death, birth or ancestry.

## 1. Established biology this dataset sits on

**Transient activated fibroblast states [Hu2022]**
- Three activated fibroblast states, col11a1a, col12a1a and nppc, are "transiently present at the peak of regeneration (3 and 7 d.p.i.) but virtually absent before injury and after regeneration".
- col11a1a is the earliest (3 dpi).
- col12a1a peaks at 7 dpi.
- nppc is a 7 dpi state.

**Lineage origins [Hu2022]**
- col11a1a and col12a1a are epicardial-lineage (LINNAEUS, tcf21 Cre).
- RNA velocity suggested a transition from col11a1a toward col12a1a.
- nppc, together with spock3, cfd and valve fibroblasts, correlates with the endocardium in the lineage trees.
- nppc cells keep endothelial genes and express aldh1a2 [Hu2022]. They were proposed to undergo a partial mesenchymal transition.

**Function of col12a1a [Hu2022]**
- Ablating col12a1a-expressing cells reduced cardiomyocyte proliferation at 7 dpi (P = 0.055).
- The same ablation enlarged the 30 dpi lesion (P = 0.0027).

**Cardiomyocytes**
- ttn.2 / nppa cardiomyocytes are an early dedifferentiating population [Hu2022].
- Pre-existing cardiomyocytes dedifferentiate and proliferate to rebuild the myocardium [Lit: Jopling 2010, doi:10.1038/nature08899].

**Fibroblast resolution [Lit]**
- Activated fibroblasts can inactivate rather than disappear during resolution (Sánchez-Iranzo 2018, doi:10.1073/pnas.1716713115).

**Drugs**
- Morphine was a 6-hour analgesic [Hu2022]. The dedicated study found no composition effect [Lit: Lelek et al. bioRxiv 10.1101/2020.10.01.322560].
- IWR-1 (Wnt inhibition) enlarged the 30 dpi lesion and reduced nppc, spock3, valve fibroblasts and perivascular cells [Hu2022]. It did not change col11a1a or col12a1a abundance, but moved the col12a1a peak to 3 dpi [Hu2022].

## 2. Candidate stories

### A. The epicardial activation trajectory: col11a1a (3 dpi) has little supported correspondence, and what it has points to col12a1a

1. **Phenomenon.** In the untreated trajectory, col11a1a fibroblasts at 3 dpi (597 cells) map forward to 7 dpi.
2. **Abundance.**
   - col11a1a appears at 3 dpi and declines by 7 dpi: 0.01% → 2.20% → 0.12%.
   - It is present in 3 of 4 untreated hearts and all 9 hearts of the other two cohorts at 3 dpi.
3. **What ConfidenceOT adds.**
   - **Backward (Ctrl→3):** target rejection 1.00 [1.00]. This is the expected behaviour for a state with no Ctrl counterpart, a sanity check rather than a finding.
   - **Forward:** source rejection is 0.84 [0.88], even though 7 dpi contains 1,418 col12a1a cells and 90 col11a1a cells.
   - **Where the retained minority goes:** the retained 16% [12%] send 54% [51%] of their mass to col12a1a, 39× [106×] the composition-independent expectation.
   - **Comparators:** gate-free UOT and balanced OT force all col11a1a mass to land somewhere. They send only 28–35% to col12a1a and spread the rest (21–22% to const. fibroblasts).
   - **Seen from the target side:** BOT / UOT make col11a1a the largest source of 7 dpi col12a1a (column share 0.32–0.40). ConfidenceOT makes it a minor one (0.17 [0.24]), behind const. fibroblasts and 3 dpi col12a1a.
4. **Why it matters.** It bears on the paper's velocity-based proposal that col11a1a feeds col12a1a. ConfidenceOT says that a correspondence exists for a minority of col11a1a cells and is specific to col12a1a, while most col11a1a cells have no supported 7 dpi counterpart.
5. **Drugs.** The pattern repeats in the morphine-arm and IWR-1 cohorts:
   - 3→7 source rejection 0.92 [0.95] and 0.92 [0.98];
   - 803 and 464 cells.
   Treatment does not change it, so it is a robust property of this state, not a treatment effect.
6. **Alternatives.**
   - The 3→7 gap may simply be too long for a 3 dpi-only state: no 5 dpi sample exists.
   - Rejected and retained col11a1a cells do not differ in depth or mitochondrial fraction (AUC 0.51 / 0.53), so a quality artefact is unlikely.
   - Retained col11a1a cells score higher on ECM and epicardial/RA programmes (AUC for rejected 0.36 and 0.35). This describes the cells; it is not evidence.
   - Hr27 holds 53% of the untreated col11a1a cells, although the state is in 12 of 13 3 dpi hearts.
7. **Support.**
   - Representation sensitivity: both configurations agree.
   - Replication: three independent cohorts.
   - Literature: the paper's lineage tree places col11a1a and col12a1a in one epicardial lineage [Hu2022].
   - Missing: no independent (non-RNA) test of the specific correspondence yet.

### B. Resolution (7→30 dpi): the ECM-high core of the transient states is unsupported, and a lower-activation minority corresponds to resting states

1. **Phenomenon.** Untreated 7→30 dpi, for col12a1a (1,418 cells) and nppc (966 cells).
2. **Abundance.** Both decline: col12a1a 1.92% → 0.29%; nppc 1.31% → 0.01%.
3. **What ConfidenceOT adds.**
   - **Rejected fractions:** col12a1a 0.83 [0.79]; nppc 0.25 [0.43] against a side rate of 0.11 [0.08].
   - **Within-subtype split:** rejected cells are the ECM-high ones (AUC rejected > retained: col12a1a 0.81 [0.72], nppc 0.83 [0.83]), with no depth difference (0.48–0.71).
   - **Where retained col12a1a goes:** const. 0.29 and cxcl12a 0.16 fibroblasts. Under BOT this is 0.15 / 0.04.
   - **Where retained nppc goes:** atrial endocardium 0.56 [0.44]. BOT gives 0.53, so this part is not specific to ConfidenceOT.
   - **What abundance alone cannot give:** this within-subtype split (activated core unsupported, low-activation cells supported) is invisible to abundance analysis.
4. **Why it matters.**
   - It is compatible with the literature view that activated fibroblasts inactivate during resolution [Lit: Sánchez-Iranzo 2018].
   - nppc cells are endocardial-lineage [Hu2022], so their correspondence to endocardium fits a partial, reversible mesenchymal transition. ConfidenceOT cannot show that.
5. **Drugs.** **Contradicted in the morphine arm:**
   - morphine 7→30 col12a1a is rejected at 0.78 [0.79], but the rejected cells are *lower* on ECM (AUC 0.32 [0.36]);
   - the morphine 30 dpi target has only 874 cells from 2 hearts;
   - no nppc cells exist outside the untreated 7 dpi cohort;
   - IWR-1 has no 30 dpi.
6. **Alternatives.**
   - The ECM score is computed from the same RNA that drove the gate. Rejecting the most extreme cells is close to what a correspondence test does by construction, so the split is a description, not validation.
   - The 30 dpi sample has 3 hearts.
   - 7 dpi includes chamber libraries.
7. **Support.**
   - Both configurations agree in the untreated cohort.
   - The second cohort contradicts the ECM direction for col12a1a.
   - Overall weaker than A.

### C. Constitutive fibroblasts: persistent abundance, persistent rejection ("remodelling within a subtype")

1. **Phenomenon.** const. fibroblasts at 3→7 and 7→30.
2. **Abundance.** Stable: 6.6% → 7.3% → 4.2%.
3. **What ConfidenceOT adds.**
   - Rejected well above the side rate in both configurations: 3→7 source 0.50 [0.55] and target 0.45 [0.54]; 7→30 source 0.41 [0.25].
   - spock3 and mpeg1.1 fibroblasts behave the same way.
   - This is category 4: it cannot come from abundance change.
4. **Why it matters.** Hu noted that "established markers for activated fibroblasts ... captured some but not all" of the response. A transcriptional shift inside the resident fibroblast pool would fit that.
5. **Drugs.** Not consistent:
   - morphine 3→7 const. source 0.18 [0.20] (low);
   - IWR-1 0.39 [0.42].
6. **Alternatives.**
   - In l5best, rejected const. cells have lower depth (AUC 0.29–0.34) and higher mitochondrial fraction (0.67–0.69).
   - In logcpm the depth effect weakens (0.51–0.70).
   - Part of this rejection is a cell-quality axis, and it depends on the representation.
7. **Verdict.** Confounded. Do not build on it without a quality-matched check.

### D. Endocardial correspondence of the nppc state: ConfidenceOT removes implausible donors

1. **Phenomenon.** 7 dpi nppc fibroblasts, incoming retained mass from 3 dpi.
2. **Abundance.** nppc is new at 7 dpi (6 → 966 cells; 8 of 10 hearts).
3. **What ConfidenceOT adds.**
   - nppc is target-rejected at 0.47 [0.78].
   - Of the retained incoming mass, endocardium supplies 0.82 [0.85] versus 0.63 [0.57] under BOT.
   - Macrophages supply 0.02 [0.01] versus 0.14 [0.17] under BOT, which reaches the macrophage-nppc pairing only because macrophages are abundant at 3 dpi.
4. **Why it matters.** It agrees with an independent, non-RNA result: LINNAEUS lineage trees and fli1 Cre labelling place nppc in the endocardial lineage [Hu2022].
5. **Drugs.** Not testable: nppc is essentially absent from the morphine-arm and IWR-1 7 dpi hearts, the DMSO heart included.
6. **Alternatives.**
   - The gate-free UOT already lowers the macrophage share to 0.09. Part of the gain comes from unbalanced mass, not from the gate.
   - The correspondence is transcriptomic similarity. Endocardium and nppc share endothelial genes.
7. **Verdict.** A clear demonstration that conventional OT and ConfidenceOT give different pictures. The biological claim is limited to agreeing with known lineage.

### E. Border-zone (ttn.2) cardiomyocytes

1. **Abundance.** 16.7% at 3 dpi; 85% of them from Hr11.
2. **What ConfidenceOT shows.**
   - Retained: target 0.24 [0.18].
   - They correspond to Ctrl cardiomyocytes (0.98 of incoming retained mass from CM atrium / ventricle / ttn.2).
   - BOT and UOT give the same picture.
   - The 30 dpi ttn.2 rejection (0.32 [0.28]) is 87% Hr3.
3. **Verdict.** It matches dedifferentiation of existing cardiomyocytes [Hu2022; Lit: Jopling 2010]. ConfidenceOT adds nothing beyond standard OT, and the result is dominated by single hearts.

### F. Phase II: drug-associated patterns

**Morphine**
- It is a cohort contrast, not a perturbation.
- Its most striking pattern also appears in the Wnt cohort, the DMSO heart included:
  - macrophages 39% at 3 dpi against 17% untreated;
  - 3 dpi macrophage target rejection 0.76 against 0.44;
  - neutrophil 3→7 source rejection 0.97 against 0.03.
- So it is a cohort / experiment property. It is not read as an analgesia effect, and the dedicated study reported no immune composition change [Lit: Lelek].

**IWR-1**
- **The only perturbation of interest**, but there is one vehicle heart per time point.
- **col12a1a:** IWR-1 hearts are higher than the vehicle at 3 dpi (1.2–3.5% vs 0.45%) and lower at 7 dpi in all three (0.11–2.73% vs 3.80%). This is directionally consistent with the reported earlier col12a1a peak [Hu2022].
- **ConfidenceOT under IWR-1:**
  - col12a1a 3→7 source rejection 0.31 [0.70] vs morphine arm 0.35 [0.56];
  - col11a1a 0.92 in both.
  - There is no IWR-1-specific correspondence change that survives both configurations.
- **Not testable here:** the paper's reductions of nppc, valve and perivascular cells, because these states are already near zero in the DMSO hearts.

**Same cells, different rejection**
- The same 23,036 Ctrl cells are rejected at 0.33, 0.63 and 0.70 against the three cohorts' 3 dpi samples.
- That is the clearest evidence that the Ctrl→3 rejection in the drug units reflects cohort alignment.

## 3. Overall evaluation

**The strongest defensible message**
- During zebrafish heart regeneration, the transient epicardial-lineage activation state col11a1a has little supported transcriptomic correspondence to any 7 dpi state.
- The minority that does correspond maps specifically onto col12a1a, the pro-regenerative state that peaks at 7 dpi.
- This holds in both representations and in three independent experimental cohorts. Conventional OT and UOT instead spread col11a1a mass over several fibroblast types and make col11a1a look like the main source of col12a1a.
- At resolution (7→30), the same approach separates an unsupported ECM-high core from a lower-activation minority that corresponds to resting fibroblast or endocardial states. This holds in the untreated cohort only, and is contradicted for col12a1a in the morphine arm.

**Do the drug perturbations strengthen or change it?**
- **Neither.** Morphine is a cohort contrast.
- IWR-1 has one vehicle heart per time point and no 30 dpi.
- The col11a1a pattern is unchanged under IWR-1, which shows robustness but no modulation.
- No defensible drug-modulation claim can be made from this design.

**What ConfidenceOT contributes beyond abundance and conventional OT**
- Within-subtype splits (A and B) that abundance cannot give.
- Concentration of the supported correspondence on one partner instead of a forced spread (A).
- Removal of donor flows that are driven by composition rather than similarity (D: macrophage → nppc). Part of this is already achieved by gate-free UOT.

**What it does not do**
- **Technical rejection:** for endocardium, smooth muscle and (l5best) const. fibroblasts, rejection follows depth and mitochondrial fraction.
- **Heart and cohort effects:** Ctrl chamber libraries, single-heart types and cross-cohort units drive large parts of the rejection.

**Main figure or demonstration?**
- **A descriptive demonstration, not yet a full main application figure.**
- Story A is internally consistent and replicated. But its biological claim, that the correspondence is real and specific, has no non-RNA validation yet.
- The drug arm cannot carry a perturbation message.
- The data could support a main figure if an independent check of story A holds. The LINNAEUS lineage barcodes of these hearts (Hu 2022 / moslin) can test whether retained col11a1a → col12a1a pairs share clones more often than rejected col11a1a cells do.

**Negative and contradictory findings, kept**
- The col12a1a resolution split reverses direction in the morphine arm.
- The const. fibroblast "remodelling" is confounded with cell quality.
- The paper's IWR-1 reductions (nppc, valve, perivascular) cannot be tested, because the vehicle heart already lacks them.
- 69.8% level agreement between configurations means about 30% of subtype calls depend on the representation.

## 4. Established fact vs ConfidenceOT finding

| statement | type |
|---|---|
| col11a1a / col12a1a / nppc are transient injury states with the kinetics above | established [Hu2022]; reproduced in our census |
| col11a1a and col12a1a share an epicardial lineage; nppc is endocardial | established [Hu2022] (lineage tracing) |
| col12a1a-expressing cells support regeneration | established [Hu2022] (ablation) |
| Most col11a1a cells have no supported 7 dpi correspondence; the supported minority maps to col12a1a | **ConfidenceOT finding** (both configurations, 3 cohorts) |
| ECM-high col12a1a / nppc cells at 7 dpi lack 30 dpi correspondence | **ConfidenceOT finding**, untreated cohort only, contradicted in the morphine arm |
| Retained nppc correspondence comes from endocardium, not macrophages | **ConfidenceOT finding** consistent with established lineage; partly shared with UOT |
| Morphine changes macrophage composition or correspondence | **not supported**: cohort effect |

## 5. Literature consulted

- Hu B., Lelek S., Spanjaard B. et al. *Nat Genet* 54, 1227–1237 (2022), doi:10.1038/s41588-022-01129-5. Full text checked on Europe PMC: Methods for morphine and IWR-1; Results for the fibroblast states and Wnt effects.
- Lelek S. et al., bioRxiv 2020, doi:10.1101/2020.10.01.322560, and Lelek-Greskovic S., doctoral thesis, FU Berlin (library key, appendix pp. 140–141). Not opened by me.
- Sánchez-Iranzo H. et al. *PNAS* 2018, doi:10.1073/pnas.1716713115. Not opened by me.
- Jopling C. et al. *Nature* 2010, doi:10.1038/nature08899. Not opened by me.
- Kikuchi K. et al. *Dev Cell* 2011, doi:10.1016/j.devcel.2011.01.010 (endocardial and epicardial aldh1a2). Not opened by me.
