# Captions: application figures (2026-11-30)

# Figure A | Kang PBMC: OT keeps cell identity under IFN-β stimulation, rejects few cells, and rejects cells whose counterpart was removed

Data: Kang et al. 2018 (GSE96583, batch 2), PBMCs of 8 donors, control and IFN-β 6 h, 12,315 / 12,358 singlets with
the authors' cell-type labels. Cell types are labels from expression and are never an OT input. ConfidenceOT: unbalanced
OT with a per-cell keep / reject gate (M4-E), best preprocessing `ranknm256-midrank|none|scale|cos|pca50`, frozen
calibration v3 (within-sample split null, acceptance 0.99). One OT unit per donor: Source = that donor's control cells,
Target = the same donor's IFN-β cells (all cells; no cap needed). The coupling is a correspondence between cells of two
samples; it is not ancestry.

**a**, Left, schematic of the design. Right, cells per type and condition, summed over the 8 donor units (data).

**b**, Coupling of the retained x retained block, row-normalised: for each control type, the fraction of its retained mass
that goes to each IFN-β type; median over the 8 donors. Diagonal values printed: CD4 T 0.82,
CD14+ monocytes 0.83, NK 0.66, B 0.65, FCGR3A+ monocytes 0.61,
DC 0.53; CD8 T (0.22) and megakaryocytes (0.31) send most of their retained mass to CD4 T
cells, so for these two types the coupling does not resolve the labelled type. Over all types, the share of retained mass between
equal types is 0.67-0.84 per donor against
0.21-0.42 expected under independence (`same_label.tsv`).
Independence is the weakest null. A plain 1-nearest-neighbour match in the OT's own coordinates (rebuilt exactly,
checked against each run's cost) keeps the type for 0.72-0.94 of retained control cells, above the coupling's
retained block in every unit (post hoc, `results/app_search_20261117/posthoc_20261130/knn_identity.tsv`). Identity
preservation is a property of the geometry, not evidence for OT.

**c**, Rejected fraction of each type's cells, per donor (dots) and median (bar), on the Source side (control cells with no
credible IFN-β counterpart) and the Target side (IFN-β cells with no credible control counterpart). Denominator: that
donor's cells of that type on that side. Overall donor median: Source 0.042, Target 0.037.
Rejection is low everywhere and highest in CD14+ monocytes on the Source side. Small types (DC, Mk: 203 / 122 control
cells over 8 donors) give noisy per-donor values. Within each quartile of sequencing depth the monocytes stay above the
lymphoid cells (CD14+ 0.08-0.17, FCGR3A+ 0.04-0.29, CD4 T 0.00-0.06; donor medians; post hoc,
`posthoc_20261130/depth_stratified_contrasts.tsv`), so the pattern is not a depth artefact.

**d**, Source rejected fraction (donor median) against the IFN-α/γ hallmark score shift of matched cells (coupling-weighted
mean over each control cell's retained IFN-β partners minus its own score; donor median of the type mean). The two
monocyte types have both the largest shifts and the most rejection, but the association across types is weak
(Spearman ρ = 0.31, 8 types): dendritic cells have a large shift and are not rejected, megakaryocytes are rejected
with a small shift. The shift is computed from the same RNA; this is an association, not a cause.

**e**, Known-truth control on the same data (local pilot, pooled donors, 3,000 cells per side, best preprocessing): one
type is removed from one side, so its cells on the other side have no counterpart. Bars: rejected fraction of the removed
type's cells and of all other cells on that side; AUROC of the gate's rejection score for the removed type.
B cells kept only in control: 0.54 vs 0.11, AUROC 0.86
(precision 0.35, recall 0.54). FCGR3A+ monocytes kept only in IFN-β: 0.51 vs
0.05, AUROC 0.81. Constructed controls test the gate, not the biology.

Calibration: M4-E inference valid in 8 of 9 units with best preprocessing (the pooled unit is flagged; all 8 donor units
are valid); every fit converged. logCPM only is not shown: its rejection follows sequencing depth (Kang depth AUROC 0.82 vs
0.56) and its calibration is valid in 2 of 9 units (`tacc_ot_20261123/RESULTS_SUMMARY.md`).
What the figure cannot show: which cells are true IFN-β descendants of which control cells (cells are different
individuals); rejection is not cell death or loss of a population.

# Figure B | LARRY in vitro: the day-2 coupling carries clonal fate, but hardly identifies the actual relatives

Data: Weinreb et al. 2020 (GSE140802), haematopoietic progenitors barcoded with heritable DNA barcodes (LARRY), cultured
and sampled at day 2, 4 and 6; integer counts recovered as in `larry_20261112/01_audit.py`; the authors' cell-type labels
(from expression). Populations analysed separately: LSK (Lin- Sca1+ Kit+) and LK (Lin- Kit+). Four OT units: Source =
day-2 cells, Target = day-4 or day-6 cells of the same population; at most 10,000 cells per side (clonally informative
cells first; LK day 2 has 7,793 cells). ConfidenceOT (unbalanced OT + per-cell gate, M4-E), best preprocessing
`ranknm256-midrank|none|scale|cos|pca50`, comparison logCPM only `logcpm|none|noscale|sqeuc|pca30`. Clone barcodes are
never an OT input. A sister is a cell of the day-2 cell's clone on the target day; the clone is shared ancestry, the
coupling is not.

**a**, Left, schematic. Right, cell-type composition of each side (data; `gates_by_type.tsv`); n = cells per side.

**b**, Rejected fraction, best preprocessing. Day-2 cells with a sister on the target day vs without one (lines join
the pair), and all target-day cells. Denominators: day-2 cells with / without sisters among that unit's source cells; all
target cells. Rejection does not separate cells with and without relatives: e.g. LSK d2->d4
0.24 vs 0.25; in both LK units cells
with sisters are rejected more (d2->d4 0.41 vs 0.29; d2->d6
0.91 vs 0.70), the opposite of what a 'no descendant' reading would predict; this holds within every quartile of sequencing depth (post hoc,
`results/app_search_20261117/posthoc_20261130/depth_stratified_contrasts.tsv`), although overall rejection falls
steeply with depth (source 0.68 in the shallowest quartile vs 0.27 in the deepest, median over units).
Day-6 units reject most day-2 cells (0.72 LSK, 0.72 LK).
† M4-E calibration flag (LSK_d2->d4, LK_d2->d6); shown, not removed.

**c**, Fate prediction for LK d2->d4 (calibration valid). Each dot is a retained day-2 cell whose clone has at least 2
neutrophil + monocyte sisters at day 4 (317 cells, 200 clones). x: share of the cell's coupling mass
to neutrophils among its mass to neutrophils + monocytes. y: the clone's neutrophil share among its neutrophil + monocyte
sisters. Colour: clone majority. AUROC 0.78 for Neu- vs Mono-majority clones (ties at 0.5
excluded), Spearman 0.49. Most predicted shares lie above 0.75, so the
coupling ranks clones by fate rather than giving calibrated fate probabilities.

**d**, Left, Neu vs Mono AUROC for all four units and both configurations (open: calibration flag). Grey band: PRESCIENT
on the same Weinreb in vitro data, 0.692-0.725 (Yeo et al. 2021, Fig. 2f-g); dashed: its held-out-clone upper bound 0.771.
PRESCIENT used its own clone split and endpoint, so the comparison is approximate, not a ranking. Right, fate distance
(median total variation between predicted and clonal fate distribution over 10 mature types; lower is closer) for the
observed clone labels and for labels shuffled among scored cells (mean of 100 draws, seed 20261112). Observed is below
the shuffled mean in 4 of 4 units (p = 0.01 each).
Scored day-2 cells (Neu vs Mono): LSK_d2_to_d4 108, LSK_d2_to_d6 128, LK_d2_to_d4 317, LK_d2_to_d6 18.

**e**, Exact relatives. Left: for each retained day-2 cell with at least 1 retained sister, the share of its coupling mass
on its sisters divided by the uniform expectation (sisters / retained target cells); median over cells; dashed line = 1.
Denominator: retained day-2 cells with at least 1 retained sister (scored cells per unit in `data/e_clone_mass.tsv`).
Median ratio 0.50-0.76 (best; the pre-specified readout): the typical
day-2 cell puts less mass on its relatives than uniform. The distribution is skewed: the mean ratio is 1.0-3.1 and
31-42% of cells are above uniform (post hoc, `per_cell.tsv.gz`), so a minority of cells concentrate mass on relatives.
In the OT's own coordinates (rebuilt exactly), plain kNN-10 finds a sister in its top 10 as rarely as the coupling
(0.4-2.9% vs 0.3-1.8% of cells), and kNN-50 predicts Neu vs Mono fate about as well (AUROC 0.62-0.89 vs 0.67-0.78;
post hoc, `results/app_search_20261117/posthoc_20261130/knn_fate_larry.tsv`, `knn_sisters.tsv`): fate-level
agreement is a property of the expression geometry, not specific to OT. Right: share of day-2 cells whose 10
highest-mass partners include a sister ("top-10 hit"), vs chance: 0.3-1.8% vs
0.3-0.5%. In the two LK units the hit rate is about 3x chance
(LK d2->d4 1.6% vs 0.5%), but it concerns under 2% of cells;
in the LSK units it is at chance.

What the figure establishes: the coupling carries population-level fate information that agrees with independent clonal
barcodes at the level PRESCIENT reported. What it cannot establish: which target cells are a day-2 cell's relatives, or
that rejection marks cells without descendants (rejection is not death or commitment).

# Figure C | Zebrafish heart regeneration: injury fibroblasts lack a pre-injury counterpart, and the retained coupling of nppc fibroblasts points to the endocardium

Data: Hu et al. 2022 (GSE159032 / GSE158919), zebrafish hearts before and 3, 7 and 30 days after cryoinjury; the
authors' QC cells and cell types (moslin figshare metadata, from expression), raw counts from the GEO h5 matched by
barcode. Untreated hearts are shown (morphine and IWR-1 units in panel d only). Each OT unit pools the hearts of one
time point per side (Source = earlier, Target = later), at most 10,000 cells per side with LINNAEUS tree leaves first.
ConfidenceOT (unbalanced OT + per-cell gate, M4-E), best preprocessing `ranknm256-midrank|none|scale|cos|pca50`;
scar trees are never an OT input. Cells of different time points come from different animals, so no coupling entry is
an ancestor relation.

**a**, Top, schematic of the units. Bottom, the four injury fibroblast types as % of all cells per time point (all QC
cells of the untreated hearts; `prep/condition_celltype.tsv`): col11a1a, col12a1a and proliferating fibroblasts appear
at 3 dpi, nppc fibroblasts at 7 dpi; all fall by 30 dpi.

**b**, Rejected fraction per cell type, Source (S) and Target (T) side of each untreated unit. Denominator: that type's
cells on that side of the unit; grey = type absent; * fewer than 20 cells. The injury types are rejected as Targets when
they first appear at 3 dpi: col11a1a 1.00, proliferating
0.93, col12a1a 0.75. nppc fibroblasts, which
expand at 7 dpi, are rejected less as 3->7 dpi Targets (0.33). Mirror image on the Source side: types that shrink are rejected as Sources
(col11a1a 0.76 at 3->7 dpi; col12a1a 0.92 and nppc
0.70 at 7->30 dpi). Cardiomyocytes are almost never rejected. Endocardium is rejected heavily as a
Source at Ctrl->3 dpi and 3->7 dpi (ventricle 0.55 / 0.55,
atrium 0.74 / 0.51); so are 3-dpi macrophages
(0.87) and neutrophils (0.77) at 3->7 dpi. Stratified by sequencing depth (post hoc,
`results/app_search_20261117/posthoc_20261130/depth_stratified_contrasts.tsv`, Ctrl->3 dpi): the endocardial Source
rejection is largely a depth effect (atrium 0.93 / 0.93 / 0.70 / 0.30 from the shallowest to the deepest quartile),
col11a1a and proliferating fibroblasts are rejected as Targets in every quartile (0.83-1.00), and col12a1a Target
rejection rises with depth (0.00 / 0.36 / 0.40 / 0.92), which is unexplained. Rejection means no credible
counterpart on the other side; it is not proof of a new lineage, of cell death or of differentiation.

**c**, For the retained target cells of col12a1a and nppc fibroblasts, the share of their incoming retained mass that
comes from each group of source types (retained x retained block). Denominator: all transported mass arriving at the
retained target cells of that type; n = retained target cells (at Ctrl->3 dpi only 3 nppc target cells are retained,
so that bar is not interpretable). Dashed lines: the origin shares published by moslin for these types (Lange et al.
2024, Fig. 4c: 77% of col12a1a mass from epicardial origins, 87% of nppc mass from endocardial origins; moslin fits with
lineage and growth priors, time pairs not stated in the text we could read). Triangles: our share under two origin
definitions. Filled: the candidate-origin set as moslin's Methods were summarised to us (col12a1a: epicardium plus
constitutive, cfd, cxcl12a and proliferating fibroblasts; nppc: endocardium plus spock3 fibroblasts), not verified
verbatim. Open: the epicardium / endocardium clusters only.
- nppc at 3->7 dpi: 0.82 (set) / 0.81 (clusters); agrees with 0.87.
- col12a1a at 3->7 dpi: 0.41 / 0.14; at Ctrl->3 dpi:
  0.93 / 0.06, with
  75% of col12a1a targets rejected.

  The col12a1a comparison depends on whether constitutive fibroblasts count as epicardial origin, and is unresolved.
  At 3->7 dpi much of the col12a1a mass comes from injury fibroblasts already present at 3 dpi.
- logCPM only gives nppc 3->7 dpi 0.84 and col12a1a 0.90 (Ctrl->3, set)
  (`data/c_origin_logcpm.tsv`).

**d**, Left: share of retained mass between equal cell types against its expectation under independence, all 9 units
(untreated, morphine, IWR-1), both configurations (open: calibration flag; 1 of 9 flagged with best preprocessing):
0.59-0.72 vs 0.09-0.15. Right: per injury fibroblast type
(fill colour as in a; edge colour = configuration), Spearman correlation over source types between P(source type | that target type) and the scar-tree relatedness
of the two types within the hearts of the target condition (share of tree clades holding the target type that also hold
the source type, averaged over trees). Untreated units: 0.42-0.69. Trees are within one heart,
so this is consistency with lineage structure, not lineage validation; IWR-1 hearts have no trees.

