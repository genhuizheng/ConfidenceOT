# Figure 2 (Phase 2 evaluation), caption draft, 2026-12-21

**Figure 2 | Rejection of populations without a counterpart, and coupling quality, on Splatter simulations with known truth.**

**a,** Benchmark design (schematic).
- Splatter generates a source and a target with five cell populations (G1–G5).
- *Case 1:* every population is shared.
- *Case 2:* one population has no counterpart. It is either lost (present in the source only) or emerged (present in the target only).
- *Case 3:* no population is shared.
- Cases are built from the same generated pair by removing whole populations from one side (dashed circles). Red rings mark cells that should be rejected.
- Difficulty settings are cumulative:
  - L0: no technical difference;
  - L1: target sequencing depth halved;
  - L2: + dropout on both sides;
  - L3: + batch effect;
  - L4: + Group 1 perturbed on the target (10% of genes);
  - L5: + unequal target proportions (40/25/15/12/8%);
  - L6: L5 with one side keeping 75%, 50% or 25% of its cells.
- Three independent replicate simulations per setting (new seeds, never used for preprocessing selection).

**b–e,** Rejection F1 = 2TP / (2TP + FP + FN), where a positive is a cell without a counterpart. Shown on the side holding the unmatched population: **b**, Case 2 lost, source side; **c**, Case 2 emerged, target side; **d**, **e**, Case 3, source and target sides.
- ConfidenceOT rejects by its effective gate.
- Every other method rejects a cell when its relative transported mass r is below 0.5.

**f–h,** Mass-F1 of the coupling: **f**, Case 1; **g**, Case 2 lost; **h**, Case 2 emerged.
- Over the shared populations S:
  - M* = Σ_S min(A_g, B_g);
  - TP_m = Σ_S min(m_g, A_g, B_g);
  - FP_m = M_eff − TP_m;
  - FN_m = M* − TP_m;
  - Mass-F1 = 2TP_m / (M_eff + M*).
- A_g and B_g are the population masses of the independent coupling. m_g is the coupling's mass between the same population on the two sides. M_eff is the total mass of the effective coupling: the retained × retained block for ConfidenceOT and the whole coupling for every other method.
- No 0.5 cutoff is used.

**Methods.**
- *ConfidenceOT-UOT (main) and ConfidenceOT-BOT:* the selected preprocessing (rank-normalised top-512 genes, expected ties, scaled, cosine, 50 PCs), the side-balanced W_full embedding and the symmetric minimum MNN gate.
- *moscot, CINEMA-OT and WOT:* their authors' pipelines.

**Bars.**
- L0–L5 and the three L6 settings in which the source keeps fewer cells are shown. All 12 settings, including the three in which the target keeps fewer cells, are in the Supplementary Figure.
- Each bar is the mean ± s.d. over the three replicate simulations. No replicate is removed.
- Cross-hatching marks bars that include at least one replicate whose fit did not converge (moscot) or whose plan did not meet its marginals (CINEMA-OT). These values are included in the mean; means without them are in the source data.
- A thick baseline marks a value of 0.

Methods shown: ConfidenceOT-UOT, ConfidenceOT-BOT, and the external benchmark (moscot balanced, temporal and unbalanced; CINEMA-OT tutorial and default; WOT).

**i (Supplementary), cell level.**
- ConfidenceOT-UOT gate against the known truth for L5 replicate 101, both Case 2 directions. The replicate was chosen as the one with the median Rejection F1 of the three.
- UMAP of the coordinates the gate was fitted on (display layout min_dist 2, spread 4).
