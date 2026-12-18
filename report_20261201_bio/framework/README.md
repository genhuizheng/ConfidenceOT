# ConfidenceOT-UOT biological application figures (standard framework), 2026-12-01

Only ConfidenceOT-UOT is shown (user, 2026-12-01: "只用ConfidenceOT-UOT", use ConfidenceOT-UOT only). The BOT / UOT / ConfidenceOT-BOT fits stay on disk, unused.

## Method and data
- **Couplings and gates:** the saved fits. Nothing was refitted.
  - `lineage_validation/app_bio_20261201/10_four_methods.py` (TACC job 1187457);
  - `lineage_validation/cancer_pilots_20261201/02_four_methods.py` (job 1187503).
- **OT preprocessing (production):** `ranknm256-midrank|none|scale|cos|pca50`.
- **Export:** `20_framework_export.py`, TACC job 1187804.
  - One fixed joint UMAP per application: log1p, 2,000 HVG, PCA 50, umap-learn with 15 neighbours, seed 0. Display only.
  - Cells are keyed by dataset index, so a cell shared by two units appears once.
  - Also exported: transitions, links, rejection enrichment, OT-weighted Δ, DEG, QC.
- **GSEA:** `fw_gsea.py`, run locally.
- **Figures:** `fw_sciplex2.py` and `fw_apps.py`, on the shared panel code in `fw_common.py`; captions in `fw_text.py`.

## Output layout
Each `<app>/` folder contains:
- `main_figure.{png,pdf,svg}`
- `panels/`
- `source_data/` (every plotted table, plus all 50 hallmark sets)
- `captions.md`
- `biological_interpretation.md`
- `analysis_manifest.json`
- `supplementary_qc.*`

## Applications

| App | Folder | Shown unit |
|---|---|---|
| sciPlex2 Nutlin-3a | `sciplex2/` | vehicle → 10 µM |
| Kang IFN-β | `kang/` | donor 1488 (8 donors in k, l) |
| LARRY | `larry/` | LK d2 → d4 |
| França 2024, Kuramochi escalation | `franca_escalation/` | 80 → 160 µM (A375 / PC9 in k) |
| França 2024, Kuramochi acute vs adapted | `franca_acute/` | C → P320, pool R1 |
| Watermelon PC9 | `watermelon/` | d7 → d14, rep 1 |

Zebrafish (untreated, morphine and morphine + IWR-1) left this framework on 2026-12-17. Its capped 4,000-cell figures were replaced by the full-cell analysis in `lineage_validation/app_bio_20261201/` (31_-34_, `zf_figure_plot.py`); see that folder's README.md.

## Not done
- **PDX LTL331:** not rebuilt in this framework. Its outputs use other units; the brief marks it optional.
- **Confidence-score distributions:** the refits saved gates only, not per-cell scores. The QC figure shows depth, genes, mitochondrial and ribosomal fractions instead.
