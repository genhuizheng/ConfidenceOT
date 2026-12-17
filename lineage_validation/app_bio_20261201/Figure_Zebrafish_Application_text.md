# Zebrafish application figure: Results text and figure legend

Figure files: `fig_zf_application/Figure_Zebrafish_Application.{pdf,svg,png}`. Panel data and the panel-to-source map: `fig_zf_application/panel_data/` (PANEL_SOURCES.tsv). Script: `34_zebrafish_application_figure.py` (embed stage on TACC; plot stage via `zf_figure_plot.py`).

## Results

**Selective cell-state correspondence during zebrafish heart regeneration.**

*Design and global pattern.* We applied ConfidenceOT-UOT to the scRNA-seq time course of adult zebrafish ventricular cryoinjury of Hu et al.[1]: the untreated cohort, uninjured to 3, 7 and 30 days post injury (dpi), 140,379 author-QC cells, with one fit for each consecutive pair (Fig. a). Rejection was concentrated in injury-associated states (Fig. b). Atrial and ventricular cardiomyocytes were almost fully retained in every pair (rejected fraction ≤ 0.11). At 30 dpi every fibroblast state was retained as a target (rejected fraction ≤ 0.06), so the fibroblast compartment of the regenerating heart corresponds to states already present at 7 dpi.

*Fibroblast remodelling.* Three activated fibroblast states, col11a1a, col12a1a and nppc, rise transiently after injury and are rare in uninjured and 30 dpi hearts. Constitutive fibroblasts persist throughout (Fig. c).

- **col11a1a (3 dpi).** 595 of 597 col11a1a cells were rejected as targets of the uninjured heart, consistent with a state that has no pre-injury counterpart. Toward 7 dpi, 504 of these cells (84%) were rejected as sources. The 93 retained cells occupy the col12a1a-proximal part of the population (Fig. d). They express more col12a1a, postnb, fn1b, mmp2, dcn and lum, and less tagln, tnc, loxl2a and col11a1a (Fig. e).
- **Their correspondence.** Of the retained cells' outgoing mass, 54% corresponded to 7 dpi col12a1a fibroblasts and 12% to constitutive fibroblasts (Fig. f).
- **What this means.** ConfidenceOT therefore singles out a matrix-remodelling, col12a1a-like minority of the early injury state as having a supported 7 dpi counterpart. The tagln/tnc-high majority is left without one. col12a1a cells contribute to regeneration in ablation experiments[1], but the retained correspondence is an inferred transcriptomic similarity, not an observed col11a1a-to-col12a1a fate.
- **Resolution (7 → 30 dpi).** 83% of col12a1a cells were rejected as sources. The 240 retained cells corresponded mainly to resting fibroblast states: constitutive 0.29, cxcl12a 0.16 and cfd 0.07, with col12a1a 0.12 (Fig. f). This pattern is consistent with the partial inactivation of activated fibroblasts during scar regression, which was shown by lineage tracing of postnb-expressing cells[2].
- **nppc fibroblasts.** These cells, which originate in the endocardium[1], were mostly retained (720 of 966). 90% of their retained mass corresponded to 30 dpi endocardium, compatible with the partial, endothelial-retaining mesenchymal state proposed by Hu et al.[1].

*Myelin / Schwann-like cells.* The cells annotated "Myelin cells" express mbpa, mbpb, mpz, plp1b and sox10, and lack neuronal markers (Fig. g). This matches the Schwann cells described in an adult zebrafish intracardiac atlas[3]. The population is rare: 0.01–0.5% of whole-heart libraries, and up to 1.65% in atrial libraries (Fig. h).

- **What the gate separates.** From 3 dpi onward, retained Myelin cells were myelin-gene positive more often than rejected ones (0.79–0.84 vs 0.37–0.45 at 7 dpi; Fig. i). The uninjured → 3 dpi pair is the exception: only 4 and 10 cells were retained there, and the direction reversed. Rejected 7 dpi Myelin cells had essentially no mbpa, mbpb or plp1b. Instead they expressed scn4ab, s100a10b, anxa2a, serpinh1b, krt18 and junba, and did so consistently against both 3 dpi and 30 dpi (Fig. j).
- **Where retained mass goes.** It corresponded to Myelin cells in the next stage: 0.78 from 3 to 7 dpi and 0.55 from 7 to 30 dpi. The four Ctrl Myelin cells retained toward 3 dpi corresponded to endocardium and cardiomyocytes instead (Fig. k).
- **Reading.** ConfidenceOT thus separates a myelin-gene-high core with cross-stage correspondence from a myelin-low, annexin/keratin-expressing subset that has none. The rejected subset could be non-myelinating or injury-responsive Schwann-like cells, which in peripheral-nerve injury down-regulate myelin genes[4,5], or cells outside the Schwann lineage. These data cannot distinguish the two, and they do not address reinnervation or remyelination.

## Figure legend

**Figure | Selective cell-state correspondence in zebrafish heart regeneration.** Data: Hu et al.[1], untreated cohort, all author-QC cells (no subsampling). ConfidenceOT-UOT (KL-UOT, ε = 0.1, λ = 1, acceptance 0.99) was fitted once per consecutive time pair in the l5best representation (rank-normalised counts, 256 bins, scaled, PCA 50, cosine cost).

- **Definitions.**
  - *Retained / rejected:* the per-cell gate of that fit, evaluated separately for source and target cells.
  - *Rejected fraction:* rejected cells / cells of that type on that side.
  - *Share of retained outgoing mass:* the coupling restricted to retained source × retained target cells, summed by target type and normalised within each source type. It is an inferred transcriptomic correspondence, not an observed lineage.
- **a**, Design.
  - Libraries per stage (whole-heart, atrial and ventricular libraries counted separately) and cells per stage.
  - The morphine cohort (6 h analgesia; its 3 and 7 dpi libraries include the DMSO vehicle hearts Hr28 and Hr30) and the morphine + IWR-1 cohort are separate batches and are not shown.
- **b**, Rejected fraction for every author cell type, on the source and target side of each pair.
  - Coloured labels mark the states in c–k.
  - Hatched: type absent on that side. Values are rounded to two decimals ("1" = 595 of 597 col11a1a cells).
- **c**, Fibroblast states as % of library cells.
  - Small symbols: individual libraries (circle whole heart, up-triangle atrium, down-triangle ventricle).
  - Line: all libraries pooled.
  - y-axes differ between states.
- **d**, UMAP of all fibroblast-lineage cells (fibroblast subtypes + epicardium) of the 3 → 7 dpi pair.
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
