# Zebrafish application: Results and figure legends

Figure files (in `fig_zf_application/`): `Figure_Zebrafish_Overview`, `Figure_Zebrafish_Biology` and `Figure_Zebrafish_S_Rejection`, each as .pdf, .svg and .png. Panel data and the panel-to-source map: `fig_zf_application/panel_data/` (PANEL_SOURCES.tsv). Code: `34_zebrafish_application_figure.py` (embed stage, TACC job 1245881) and `zf_figure_plot.py` (plot stage).

## Results

**Selective cell-state correspondence during zebrafish heart regeneration**

*Global temporal state correspondence during regeneration.* The adult zebrafish ventricle regenerates after cryoinjury through a transient response in which activated fibroblast states appear and then resolve[1]. We applied ConfidenceOT-UOT to the untreated time course of Hu et al.[1]: uninjured hearts and hearts at 3, 7 and 30 days post injury (dpi), 140,379 cells, one fit per consecutive pair, no subsampling (Fig. 1a). For each pair we asked which cells have a supported transcriptomic correspondence at the neighbouring stage.
- **Rejection over time.** The share of cells that lacked sufficiently supported counterparts under the model was highest across injury: 33% of uninjured source cells and 28% of 3 dpi target cells. It fell to 11% and 4% between 7 and 30 dpi.
- **Stable compartments.** The retained coupling of cardiomyocytes, endocardium and immune cells stayed mostly within the same compartment (0.82–0.98 of their retained outgoing coupling).
- **Fibroblast states.** The rejected fraction was highest in the injury-associated fibroblast states (Fig. 1b). By count, most rejected cells belonged to abundant compartments, for example endocardium (64% of rejected uninjured source cells) and cardiomyocytes (67% of rejected 30 dpi target cells; Supplementary Fig. 1). Within the fibroblast states:
  - 3 dpi col11a1a fibroblasts were almost entirely rejected;
  - 7 dpi col12a1a fibroblasts were mostly rejected as sources toward 30 dpi;
  - every 30 dpi fibroblast state was retained as a target (rejected fraction ≤ 0.06; Supplementary Fig. 1).
- **Myelin cells.** From 3 dpi onward, Myelin cells formed a small retained segment coupled to Myelin cells of the next stage.

*Injury-associated fibroblast remodelling and selective retention.* col11a1a fibroblasts rose from 0.01% of uninjured cells to 2.2% at 3 dpi and fell again by 7 dpi. col12a1a and nppc fibroblasts peaked at 7 dpi (Fig. 2a).
- **col11a1a at 3 dpi.** Nearly all 3 dpi col11a1a cells (595 of 597) lacked a supported counterpart in the uninjured heart, consistent with an injury-induced state.
- **Selective retention toward 7 dpi.** ConfidenceOT selectively retained 93 of the 597 cells.
  - Retained cells expressed higher levels of matrix-remodelling genes: col12a1a, postnb, fn1b, mmp2, dcn, lum and col6a1.
  - The rejected majority expressed more col11a1a, tnc, tagln, loxl2a, tnfaip6 and eno1a (Fig. 2c).
  - In the shared embedding, some retained cells lay next to 7 dpi col12a1a fibroblasts and the rest within the rejected population. The gate therefore does not isolate a compact subpopulation in expression space (Fig. 2b).
- **Coupling targets.** Of the retained cells' outgoing coupling, 54% went to 7 dpi col12a1a fibroblasts and 12% to constitutive fibroblasts (Fig. 2d).
- **Interpretation.** The correspondence suggests that a matrix-remodelling, col12a1a-like minority of the early injury state is transcriptomically similar to the 7 dpi col12a1a state, which ablation experiments have shown to contribute to regeneration[1]. It is not evidence of col11a1a-to-col12a1a conversion.
- **Caveats on the 54%.** The figure is conditional on the retained cells. Balanced and unbalanced OT refitted on the same cells give 0.545 and 0.536, so the distinctive contribution here is selective retention, not a better coupling of the same cells. Retention also differs between the three 3 dpi hearts: 28% of col11a1a cells were rejected in the heart with 60 such cells, against 93% and 89% in the hearts with 223 and 314, so 43 of the 93 retained cells come from the heart that holds 10% of the col11a1a cells.
- **Resolution, 7 → 30 dpi.** 83% of col12a1a fibroblasts lacked supported counterparts. The 240 retained cells corresponded to:
  - constitutive fibroblasts (0.29), cxcl12a fibroblasts (0.16) and col12a1a fibroblasts (0.12);
  - epicardium (0.12) and endocardium (0.10) (Fig. 2d).

  This is consistent with the partial inactivation of activated fibroblasts during scar regression[2].
- **nppc fibroblasts.** These endocardium-derived cells[1] were mostly retained (720 of 966), and 90% of their retained coupling went to 30 dpi endocardium. nppc fibroblasts are nearly absent at 30 dpi (2 cells), so no same-state target exists.

*Schwann-like cell-state heterogeneity and cross-stage correspondence.* The rare population annotated "Myelin cells" expressed mbpa, mbpb, mpz, plp1b and sox10 and lacked neuronal markers (Fig. 2e). This matches the Schwann cells of an adult zebrafish intracardiac atlas[3]. It made up 0.01–0.5% of whole-heart library cells and up to 1.65% of atrial library cells (Fig. 2f), so its pooled rise at 7 dpi partly reflects library composition. Whole-heart libraries alone still rise from 0.15% at 3 dpi to 0.31% at 7 dpi; abundance across different fish does not by itself establish expansion.
- **Myelin genes and the gate.** On both sides of the 3 → 7 and 7 → 30 dpi pairs, ConfidenceOT preferentially retained myelin-gene-positive cells: 0.76–0.84 of retained versus 0.25–0.45 of rejected Myelin cells (Fig. 2g; the 30 dpi target side has only 8 rejected cells). The uninjured → 3 dpi pair, with only 4 and 10 retained cells, did not follow this pattern.
- **The same 287 cells, two gates.** The 287 cells at 7 dpi separated consistently whether gated against 3 dpi or against 30 dpi (Fig. 2h):
  - Retained cells carried the myelin structural programme (mbpa, mbpb, mpz, plp1b, pmp22b), together with egr2b and s100b.
  - Rejected cells had almost no mbpa, mbpb or plp1b. They expressed more foxd3, s100a10b, anxa2a, krt18, serpinh1b, calm3a, scn4ab, junba and socs3b.
  - sox10 did not differ significantly (q = 0.66 and 0.14) and was detected in a minority of cells of both subsets (33–50%); a non-significant test does not show equal expression.
- **Coupling targets.** Retained Myelin cells coupled mainly to Myelin cells of the next stage: 0.78 from 3 to 7 dpi and 0.55 from 7 to 30 dpi (Fig. 2i).
- **Interpretation.** ConfidenceOT thus separates a myelin-gene-high subset with supported cross-stage correspondence from a myelin-low subset that lacked sufficiently supported counterparts under the model.
  - The myelin-low subset is consistent with non-myelinating or injury-responsive Schwann-like cells; in zebrafish larvae, Schwann cells lose myelin basic protein distal to a nerve injury[4].
  - Stress-associated genes such as junba do not by themselves define a repair phenotype.
  - Cardiac nerves have been implicated in zebrafish heart regeneration[5], but these data do not measure reinnervation or remyelination.
- **Representation dependence.** The Myelin correspondence depends on the representation. Under log-CPM, Myelin-to-Myelin coupling is 0.03 (3 → 7 dpi) and 0.06 (7 → 30 dpi), against 0.51 for col11a1a → col12a1a. We therefore report it as a property of the primary l5best geometry. The two configurations differ in both preprocessing and cost.

## Figure legends

**Figure 1 | Cell-state composition, ConfidenceOT gates and retained-block coupling during zebrafish heart regeneration.**

*Data and fit.* Hu et al.[1], untreated cohort, all author-QC cells (140,379; no subsampling). ConfidenceOT-UOT (KL-UOT, ε = 0.1, λ = 1, acceptance 0.99) was fitted once per consecutive time pair in the l5best representation (rank-normalised counts, 256 bins, scaled, PCA 50, cosine cost). The morphine cohort (6 h analgesia; its 3 and 7 dpi libraries include the DMSO vehicle hearts) and the morphine + IWR-1 cohort are separate batches and are not shown.

**a, All cells.**
- *Bars.* Each intermediate time point has two bars holding the same cells: left, as targets of the pair from the previous time point; right, as sources of the pair to the next. Only the retained / rejected split differs between them, because each pair gates its cells separately.
- *Segments.* Segment height is the group's share of all cells of that time point (observed abundance). Solid segments are retained cells, hatched segments rejected cells.
- *Rejected %.* The number above each bar is the rejected % of all its cells.
- *Counts.* Cells and libraries per time point are given below the bars; whole-heart, atrial and ventricular libraries are counted separately.
- *Ribbons.* Ribbons show inferred coupling mass on the retained source × retained target block, summed by source group × target group. They join retained segments only.
  - At the source end, each group's retained segment is divided among target groups in proportion to the coupling mass it sends (row-normalised).
  - At the target end, each group's retained segment is divided among source groups in proportion to the mass it receives (column-normalised).
  - Ribbon width therefore shows the composition of each retained segment's coupling, on the cell-share scale of the segments. It is not an absolute transported cell count and not an observed lineage transition.
  - The retained block holds 45%, 56% and 84% of the fitted coupling mass of the three pairs.
- *Groups.* other fib.: spock3, mpeg1.1 and valve fibroblasts, and perivascular cells; immune cells: macrophages, monocytes, neutrophils, T and B cells; vessels, SMC: blood-vessel endothelium and smooth muscle.

**b, Fibroblast states and Myelin cells, enlarged.**
- The same bars and ribbons as in a, restricted to the eight fibroblast groups (upper) and Myelin cells (lower).
- The y-axes remain % of all cells of the time point, with their own ranges: 0–19% (fibroblast states) and 0–0.5% (Myelin cells). Rare states are magnified, not renormalised.
- Ribbon end heights are those of a. Grey stubs mark the part of a retained segment coupled to, or from, groups outside the view.

**Figure 2 | Biological interpretation: fibroblast remodelling and Schwann-like cell heterogeneity.**

*Definitions.*
- **Retained / rejected:** the per-cell gate of the fit, evaluated separately for source and target cells.
- **Share of retained outgoing coupling:** the coupling restricted to retained source × retained target cells, summed by target group and normalised within the source type. It is an inferred transcriptomic correspondence, not an observed lineage.
- **Dot plots (c, e, h):**
  - Dot size is the fraction of cells with ≥ 1 UMI.
  - Colour is mean log-normalised expression (counts / total × 10⁴, log1p), on one shared scale capped at 3.5.
  - Gene comparisons use a Mann–Whitney test with Benjamini–Hochberg q.

**a,** col11a1a, col12a1a, nppc and constitutive fibroblasts as % of library cells.
- Small symbols: individual libraries (circle, whole heart; up-triangle, atrium; down-triangle, ventricle).
- Line: pooled libraries. y-axes differ between states.

**b,** UMAP of the 18,073 cells annotated 'Fibroblasts (…)' or epicardium in the 3 → 7 dpi pair (3,907 at 3 dpi, 14,166 at 7 dpi).
- Computed in that fit's production coordinates (cosine metric, 30 neighbours, min_dist 0.3, seed 20261217).
- Highlighted: retained (93) and rejected (504) 3 dpi col11a1a cells, and 7 dpi col12a1a cells (1,418). All other cells are grey.
- Valve fibroblasts and perivascular cells are not included.

**c,** Retained versus rejected 3 dpi col11a1a cells (gate toward 7 dpi).
- Genes are grouped into matrix remodelling (higher in retained cells) and other injury-associated genes (higher in rejected cells).
- All genes q < 0.01.

**d,** Share of retained outgoing coupling of 3 dpi col11a1a (→ 7 dpi), 7 dpi col12a1a and 7 dpi nppc fibroblasts (→ 30 dpi).
- Retained / total source cells are shown at left.
- Target groups below 3% in every bar are pooled as "other targets".
- Values ≥ 0.08 are labelled.

**e,** Marker detection in Myelin cells at each stage (uninjured, 3, 7, 30 dpi: 37, 41, 287 and 50 cells), in 7 dpi neuronal cells (N, 34) and in all other 7 dpi cells (O, 73,506).
- Genes are grouped as myelin structural, Schwann / neural crest (NC), neuronal, and other lineages.

**f,** Myelin cells as % of each library, by library type.

**g,** Fraction of retained (teal) and rejected (grey) Myelin cells with ≥ 1 UMI of mbpa, mpz, plp1b or pmp22a, for the source (src) and target (tgt) side of each pair.
- Numbers: cells per bar.

**h,** The same 287 7 dpi Myelin cells gated against 3 dpi (as targets; 212 retained / 75 rejected) and against 30 dpi (as sources; 227 / 60).
- Genes are grouped as myelin structural, Schwann / neural crest, and alternative / stress-associated.
- All genes q < 0.05 in both comparisons except sox10 (n.s.; q = 0.66 and 0.14).

**i,** Share of the retained outgoing coupling of Myelin cells that goes to Myelin cells of the next stage (teal) versus all other cell types (grey).
- Retained / total source cells are shown at left.
- The 4 uninjured Myelin cells retained toward 3 dpi coupled mainly to endocardium (0.59) and cardiomyocytes (0.31).

**Supplementary Figure 1 | Rejected fraction of every author cell type.** Untreated cohort, l5best, source and target side of each pair.
- Values are rejected cells / cells of that type on that side, rounded to two decimals; the number of cells of that type on that side is given in brackets. Many fractions rest on few cells (for example 1 of 2, 3 of 3).
- Hatched: type absent on that side.

**Limitations (Methods or legend).**
- **Gate versus pairing.** Balanced and unbalanced OT refitted on all retained 3 dpi × retained 7 dpi cells, read out on the col11a1a rows, reproduce the col12a1a share (0.545 and 0.536).
- **Representation.** Myelin-to-Myelin coupling under log-CPM is 0.03 (3 → 7 dpi) and 0.06 (7 → 30 dpi).
- **Abundance and hearts.** col11a1a rejection differs between the three 3 dpi hearts (28% with 60 cells; 93% and 89% with 223 and 314 cells), and 43 of the 93 retained cells come from one heart. Three hearts cannot establish a dependence on abundance. Myelin abundance depends on atrial library content.
- **Lineage.** LINNAEUS scars cannot validate cross-time correspondences, because each time point comes from different fish.

## References

1. Hu B., Lelek S., Spanjaard B. et al. Origin and function of activated fibroblast states during zebrafish heart regeneration. *Nat Genet* 54, 1227–1237 (2022). doi:10.1038/s41588-022-01129-5. Full text checked: fibroblast states, col12a1a ablation, nppc endocardial origin, morphine and IWR-1 design.
2. Sánchez-Iranzo H. et al. Transient fibrosis resolves via fibroblast inactivation in the regenerating zebrafish heart. *PNAS* 115, 4188–4193 (2018). doi:10.1073/pnas.1716713115. Full text checked: postnb-traced cells persist at 90 dpi with reduced, not baseline, ECM expression.
3. Pedroni A. et al. Decoding the molecular, cellular, and functional heterogeneity of zebrafish intracardiac nervous system. *Nat Commun* 15, 10483 (2024). doi:10.1038/s41467-024-54830-w. Full text checked: Schwann cells annotated by mbpa / mpz.
4. Ceci M.L. et al. Axon-Schwann cell interactions during peripheral nerve regeneration in zebrafish larvae. *Neural Dev* 9, 22 (2014). doi:10.1186/1749-8104-9-22. Full text checked: MBP lost distal to a lateral-line neurectomy by 48 h.
5. Mahmoud A.I., O'Meara C.C., Gemberling M. et al. Nerves regulate cardiomyocyte proliferation and heart regeneration. *Dev Cell* 34, 387–399 (2015). doi:10.1016/j.devcel.2015.06.017. Bibliographic details verified on PubMed. Only the opening abstract sentences could be read (PubMed and Europe PMC blocked automated access); they state that inhibiting cardiac innervation in transgenic zebrafish affects regeneration. Cited only for that general point.
