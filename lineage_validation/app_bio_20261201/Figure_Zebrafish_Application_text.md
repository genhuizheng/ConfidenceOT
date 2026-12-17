# Zebrafish application figure: Results text and figure legend

Figure files: `fig_zf_application/Figure_Zebrafish_Application.{pdf,svg,png}`. Panel data and the panel-to-source map: `fig_zf_application/panel_data/` (PANEL_SOURCES.tsv). Script: `34_zebrafish_application_figure.py` (embed stage on TACC; plot stage via `zf_figure_plot.py`).

## Results

**Selective cell-state correspondence during zebrafish heart regeneration.**

*Overview.* We applied ConfidenceOT-UOT to the scRNA-seq time course of adult zebrafish ventricular cryoinjury of Hu et al.[1]: the untreated cohort, uninjured to 3, 7 and 30 days post injury (dpi), 140,379 author-QC cells, one fit per consecutive pair (Fig. a). Rejection was largest early (33% of source and 28% of target cells, uninjured → 3 dpi) and fell to 11% and 4% from 7 to 30 dpi. The retained mass of cardiomyocytes, endocardium and immune cells stayed mostly within the same compartment (0.82–0.98 of retained outgoing mass), whereas the small injury-associated segments differed: 3 dpi col11a1a cells were almost entirely rejected, and 7 dpi col12a1a cells mostly rejected as sources (Fig. a, magnified strip). By cell type (Fig. b), atrial and ventricular cardiomyocytes were rejected at < 0.12 in every pair, and every 30 dpi fibroblast state was retained as a target (≤ 0.06).

*Fibroblast remodelling.* Three activated fibroblast states, col11a1a, col12a1a and nppc, rise transiently after injury; constitutive fibroblasts persist (Fig. c).

- **col11a1a (3 dpi).** 595 of 597 col11a1a cells were rejected as targets of the uninjured heart, i.e. without a pre-injury counterpart. Toward 7 dpi, 504 of these cells (84%) were rejected as sources. Part of the 93 retained cells lie beside 7 dpi col12a1a cells and the rest within the rejected population (Fig. d). They express more col12a1a, postnb, fn1b, mmp2, dcn and lum, and less tagln, tnc, loxl2a and col11a1a (Fig. e).
- **Their correspondence.** 54% of the retained cells' outgoing mass corresponded to 7 dpi col12a1a and 12% to constitutive fibroblasts (Fig. f).
- **What this means.** ConfidenceOT singles out a matrix-remodelling, col12a1a-like minority of the early injury state as having a supported 7 dpi counterpart; the tagln/tnc-high majority has none. This is an inferred transcriptomic correspondence, not an observed col11a1a-to-col12a1a fate.
- **Resolution (7 → 30 dpi).** 83% of col12a1a cells were rejected as sources. The 240 retained cells corresponded mainly to resting fibroblast states: constitutive 0.29, cxcl12a 0.16 and cfd 0.07, with col12a1a 0.12, epicardium 0.12 and endocardium 0.10 (Fig. f). This is consistent with the partial inactivation of activated fibroblasts during scar regression[2].
- **nppc fibroblasts.** Of these endocardium-derived cells[1], 720 of 966 were retained; 90% of their retained mass corresponded to 30 dpi endocardium, compatible with the partial mesenchymal state proposed by Hu et al.[1]

*Myelin / Schwann-like cells.* The cells annotated "Myelin cells" express mbpa, mbpb, mpz, plp1b and sox10, and lack neuronal markers (Fig. g), like the Schwann cells of an adult zebrafish intracardiac atlas[3]. It is rare: 0.01–0.5% of whole-heart and up to 1.65% of atrial library cells (Fig. h).

- **What the gate separates.** From the 3 → 7 dpi pair onward, retained Myelin cells were myelin-gene positive more often than rejected ones (0.79–0.84 vs 0.37–0.45 at 7 dpi; Fig. i). The uninjured → 3 dpi pair, with only 4 and 10 retained cells, is reversed. Rejected 7 dpi Myelin cells had essentially no mbpa, mbpb or plp1b. They expressed more scn4ab, s100a10b, anxa2a, serpinh1b, krt18 and junba, against both 3 and 30 dpi (Fig. j).
- **Where retained mass goes.** To next-stage Myelin cells: 0.78 (3 → 7 dpi) and 0.55 (7 → 30 dpi). The four Ctrl Myelin cells retained toward 3 dpi corresponded to endocardium and cardiomyocytes instead (Fig. k).
- **Reading.** ConfidenceOT thus separates a myelin-gene-high core with cross-stage correspondence from a myelin-low, annexin/keratin-expressing subset that has none. The rejected subset could be injury-responsive Schwann-like cells, which down-regulate myelin genes after nerve injury[4,5], or non-Schwann cells; these data cannot tell, and do not address reinnervation or remyelination.

## Figure legend

**Figure | Selective cell-state correspondence in zebrafish heart regeneration.** Data: Hu et al.[1], untreated cohort, all author-QC cells (no subsampling). ConfidenceOT-UOT (KL-UOT, ε = 0.1, λ = 1, acceptance 0.99) was fitted once per consecutive time pair in the l5best representation (rank-normalised counts, 256 bins, scaled, PCA 50, cosine cost).

- **Definitions.**
  - *Retained / rejected:* the per-cell gate of that fit, evaluated separately for source and target cells.
  - *Rejected fraction:* rejected cells / cells of that type on that side.
  - *Share of retained outgoing mass:* the coupling restricted to retained source × retained target cells, summed by target type and normalised within each source type. It is an inferred transcriptomic correspondence, not an observed lineage.
- **a**, Cell-state flow, uninjured → 3 → 7 → 30 dpi (PDX-style layout).
  - Each intermediate time point has two bars of the same cells: left, as targets of the pair from the previous time point; right, as sources of the pair to the next. Only the retained / rejected split differs, because each pair gates its cells separately.
  - Segment height: the group's share of that time point's cells (observed abundance). Solid: retained; hatched: rejected.
  - Number above a bar: rejected % of all its cells (source 33 / 30 / 11%, target 28 / 16 / 4% for the three pairs).
  - Ribbons: inferred coupling mass on the retained source × retained target block, summed by source group × target group. Normalisation: at the source end, each group's retained segment is divided among target groups in proportion to the mass it sends (row-normalised); at the target end, each group's retained segment is divided among source groups in proportion to the mass it receives (column-normalised). Ribbon width therefore shows the composition of each retained segment's coupling, on the same cell-share scale in every pair; it does not show absolute mass. The retained block holds 45%, 56% and 84% of the fitted coupling mass of the three pairs.
  - Groups (top to bottom): col11a1a, col12a1a and nppc fibroblasts and Myelin cells (kept separate); constitutive fibroblasts; other fibroblasts (proliferating, cxcl12a, cfd, spock3, mpeg1.1, valve, perivascular); epicardium; endocardium; cardiomyocytes; vessel endothelium and smooth muscle; immune cells (macrophages, monocytes, neutrophils, T and B cells); neuronal and proliferating cells.
  - Upper strip: the top 4% of every bar magnified (dashed box on the full-scale axis), where the four followed states sit; ribbons leaving that range are cut at the strip's lower edge.
  - Hearts: injured (red tip) or uninjured. Cells and libraries per time point below the bars (whole-heart, atrial and ventricular libraries counted separately).
  - The morphine cohort (6 h analgesia; its 3 and 7 dpi libraries include the DMSO vehicle hearts Hr28 and Hr30) and the morphine + IWR-1 cohort are separate batches and are not shown.
- **b**, Rejected fraction for every author cell type (columns) on the source (src) and target (tgt) side of each pair (rows).
  - Coloured labels mark the states in c–k.
  - Hatched: type absent on that side. Values are rounded to two decimals ("1" = 595 of 597 col11a1a cells).
- **c**, Fibroblast states as % of library cells.
  - Small symbols: individual libraries (circle whole heart, up-triangle atrium, down-triangle ventricle).
  - Line: all libraries pooled.
  - y-axes differ between states.
- **d**, UMAP of the cells annotated 'Fibroblasts (…)' or epicardium in the 3 → 7 dpi pair (valve fibroblasts and perivascular cells not included): 18,073 cells (3,907 at 3 dpi, 14,166 at 7 dpi).
  - Computed in that fit's own production coordinates (cosine metric, 30 neighbours, min_dist 0.3, seed 20261217).
  - Left: 7 dpi cells by state.
  - Right: 3 dpi col11a1a cells by gate, with 7 dpi col12a1a cells for orientation.
- **e**, Retained (93) vs rejected (504) 3 dpi col11a1a cells.
  - Dot size: fraction of cells with ≥ 1 UMI.
  - Colour: mean log-normalised expression (counts / total × 10⁴, log1p).
  - All genes shown differ at Benjamini–Hochberg q < 0.01 (Mann–Whitney).
- **f**, Share of retained outgoing mass for 3 dpi col11a1a → 7 dpi and for 7 dpi col12a1a / nppc → 30 dpi.
  - Retained / total source cells at left.
  - "other fib." = spock3, mpeg1.1, valve and perivascular fibroblasts.
- **g**, Marker detection in Myelin cells (Ctrl, 3, 7, 30 dpi; 37, 41, 287, 50 cells), 7 dpi Neuronal cells (N, 34) and all other 7 dpi cells (O, 73,506).
- **h**, Myelin cells as % of each library, by library type.
- **i**, Fraction of retained (teal) and rejected (grey) Myelin cells with ≥ 1 UMI of mbpa, mpz, plp1b or pmp22a, for each side of each pair.
  - Numbers: cells per bar.
- **j**, Retained vs rejected 7 dpi Myelin cells.
  - The same 287 cells, gated against 3 dpi (as targets; 212 / 75) and against 30 dpi (as sources; 227 / 60).
  - Encoding as in e. All genes shown q < 0.001.
- **k**, Share of retained outgoing mass of Myelin cells for each pair (retained / total source cells in parentheses).

**Limitations (for the legend's last sentences or the Methods).**
- **Gate versus pairing.** Balanced and unbalanced OT refitted on exactly the retained col11a1a and 7 dpi cells reproduce the col12a1a share (0.545 and 0.536). The contribution of ConfidenceOT here is which cells it retains, not a better pairing of the same cells.
- **Representation dependence.** The Myelin same-type correspondence depends on the representation. Under log-CPM it is 0.03 (3 → 7) and 0.06 (7 → 30), whereas the col11a1a → col12a1a share is 0.51.
- **Rejection reflects abundance.** col11a1a rejection follows heart-level abundance: 28% in the heart with 60 col11a1a cells, about 90% in the two hearts with 223 and 314.
- **Abundance, Myelin.** Myelin abundance depends on atrial library content, and the pooled 7 dpi value does not establish expansion.
- **Lineage.** LINNAEUS scars cannot validate cross-time correspondences because each time point comes from different fish.

## Sources

1. Hu B., Lelek S., Spanjaard B. et al. Origin and function of activated fibroblast states during zebrafish heart regeneration. *Nat Genet* 54, 1227–1237 (2022). doi:10.1038/s41588-022-01129-5. Full text checked (fibroblast states, col12a1a ablation, nppc endocardial lineage and partial mesenchymal transition, morphine and IWR-1 design).
2. Sánchez-Iranzo H. et al. Transient fibrosis resolves via fibroblast inactivation in the regenerating zebrafish heart. *PNAS* 115, 4188–4193 (2018). doi:10.1073/pnas.1716713115. Full text checked:
   - postnb-traced cells persist at 90 dpi;
   - their ECM gene expression decreases from 7 to 60 dpi, but not fully back to baseline;
   - few are TUNEL+.
3. Pedroni A. et al. Decoding the molecular, cellular, and functional heterogeneity of zebrafish intracardiac nervous system. *Nat Commun* 15, 10483 (2024). doi:10.1038/s41467-024-54830-w. Full text checked (Schwann cells annotated by mbpa/mpz; most intracardiac neurons at the sinoatrial plexus).
4. Arthur-Farraj P.J. et al. c-Jun reprograms Schwann cells of injured nerves to generate a repair cell essential for regeneration. *Neuron* 75, 633–647 (2012). doi:10.1016/j.neuron.2012.06.021. Found by literature search; not opened.
5. Ceci M.L. et al. Axon-Schwann cell interactions during peripheral nerve regeneration in zebrafish larvae. *Neural Dev* 9, 22 (2014). doi:10.1186/1749-8104-9-22. Full text checked: MBP lost distal to a lateral-line neurectomy by 48 h in GFP+ Schwann cells, while Schwann cells at the injury site die.
