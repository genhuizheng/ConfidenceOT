# Biological applications: code map (cleaned 2026-12-17)

Application figures show ConfidenceOT-UOT only (user rule, 2026-12-01).

Two figure lines are current:
1. **Zebrafish heart regeneration.** Full cells, analysed in this folder (scripts 31_-34_ and `zf_figure_plot.py`).
2. **Framework figures for the other applications.** Built in `report_20261201_bio/` from capped four-method fits.

Every generated table, figure and deck is gitignored. TACC keeps the originals under `$WORK/app_bio_20261201/`.

## 1. Zebrafish, full cells (current)

| Step | Script | Where | TACC job | Output |
|---|---|---|---|---|
| Full-cell inputs (every author cell) | `../app_search_20261117/06_prepare_tacc.py --dataset zebrafish --cap 0 --zebrafish-units treatment` | TACC | 1240893 | `app_search_20261117/full_20261216/zebrafish` |
| ConfidenceOT-UOT, 8 treatment units (untreated, morphine and morphine + IWR-1 time steps, each from the one uninjured Ctrl). Production config l5best plus log-CPM | `31_zebrafish_full_ot.py` (`tacc/full_ot.slurm`) | TACC gh | 1241553 | `zf_full_20261216/` |
| Biological exploration: rejection landscape, census, flows (gate-free comparators refitted only for comparison) | `32_zebrafish_biology.py` (`tacc/biology.slurm`) | TACC | 1245599 | `zf_bio_20261217/` (local copy of the tables) |
| Two stories (fibroblast remodelling, Myelin / Schwann-like cells) and LINNAEUS checks | `33_zebrafish_two_stories.py` (`tacc/two_stories.slurm`) | TACC | 1245809 | `zf_two_stories_20261217/` |
| Fig. 2b embedding | `34_zebrafish_application_figure.py embed` (`tacc/zf_figure_embed.slurm`) | TACC | 1245881 | `fig_zf_application/embed/` |
| Figures | `34_zebrafish_application_figure.py plot` → `zf_figure_plot.py` | local | — | `fig_zf_application/Figure_Zebrafish_{Overview,Biology,S_Rejection}.{png,pdf,svg}`; panel tables in `panel_data/` (map: `PANEL_SOURCES.tsv`) |
| Figure deck (figures only) | `node zf_figure_deck.js <pptx skill dir>` | local | — | `fig_zf_application/Figure_Zebrafish_Application.pptx` |

Results text, figure legends and references: `Figure_Zebrafish_Application_text.md`. It replaces the four ZF_*.md drafts removed below.

`35_zebrafish_main_figure.py` and `tacc/zf_main_embed.slurm` belong to a UMAP-driven redesign of the main figure. Another session started them on 2026-12-17 and they are not yet committed. This cleanup did not touch them.

## 2. Other applications: framework figures (capped fits)

| Step | Script | Output |
|---|---|---|
| Unit fits (prepared units; sciPlex2, Kang, LARRY) | `01_sciplex2.py`, `02_kang.py`, `04_larry.py` | `results/app_bio_20261201/<app>/` |
| Four methods on identical cells (BOT, UOT, ConfidenceOT-BOT, ConfidenceOT-UOT) | `10_four_methods.py` (`tacc/fm.slurm`, `tacc/fm_jobs.txt`), job 1187457. It still lists the zebrafish / IWR-1 jobs, as the record of what was run | `four_methods/<job>/` |
| Cancer pilots (França 2024, Watermelon), four methods | `../cancer_pilots_20261201/02_four_methods.py`, job 1187503 | `results/cancer_pilots_20261201/` |
| Application statistics for panels k and l | `11_sciplex2_story.py`, `14_kang_story.py`, `15_larry_story.py` (`tacc/story.slurm`) | `results/app_bio_20261201/analysis/fig{A_sciplex2,C_kang,D_larry}/` |
| GSEA / PyDESeq2 (not in the TACC venv) | `16_local_gsea.py` | the same analysis folders |
| Framework export: embedding, transitions, links, DEG, QC | `20_framework_export.py` (`tacc/framework.slurm`), job 1187804 | `results/app_bio_20261201/analysis/framework/<app>/` |
| Framework GSEA | `report_20261201_bio/fw_gsea.py` | `framework/<app>/gsea_hallmark.tsv` |
| Figures | `report_20261201_bio/fw_sciplex2.py`; `fw_apps.py kang larry franca_escalation franca_acute watermelon`; shared panels in `fw_common.py`, schematics in `fw_design.py`, captions in `fw_text.py` | `report_20261201_bio/framework/<app>/` |

Shared helpers: `bio_common.py`. NBT style tokens: `nbt_style.py`.

**Capped status.** These fits use capped cell numbers (for example 4,000 cells per side). The user rule of 2026-12-16 says every OT run uses all cells, so each of these applications still has to be rerun in full, as zebrafish was. `CELL_AUDIT_20261216.md` lists the cells used per application and unit.

## 3. Removed on 2026-12-17

The user asked to clear the old application code, results and md files and the old application decks. Tracked files were removed with `git rm`, so git history keeps them. Untracked outputs were deleted; TACC keeps the originals.

**Superseded zebrafish and IWR-1 analysis (capped 4,000 cells per side)**, replaced by the full-cell 31_-34_:
- `03_zebrafish.py`, `05_zebrafish_iwr1.py`, `12_zebrafish_story.py`, `13_iwr1_story.py`;
- `30_zebrafish_gpu_check.py` and `tacc/gpu_check.slurm` (the one-off GPU / blockwise check done before job 1241553);
- the zebrafish() / iwr1() / programme_auroc() framework code in `report_20261201_bio/fw_apps.py`, `fw_design.py` and `fw_text.py`; the zebrafish branch of `fw_gsea.py`; the zebrafish / iwr1 entries and ZF_PROG in `20_framework_export.py`; 12_ and 13_ in `tacc/story.slurm`;
- outputs: `report_20261201_bio/framework/{zebrafish,iwr1}/` and `results/app_bio_20261201/analysis/{figB_zebrafish,figB_iwr1,zebrafish,zebrafish_iwr1,framework/zebrafish,framework/iwr1}/`.

**Zebrafish drafts**, superseded by `Figure_Zebrafish_Application_text.md`:
- `ZF_FIBROBLAST_STORY.md`, `ZF_MYELIN_STORY.md`, `ZF_REPORT1_RESULTS_AUDIT.md`, `ZF_REPORT2_BIOLOGY_STORY.md`.

**Old four-method application figures** (they showed BOT / UOT / ConfidenceOT-BOT next to ConfidenceOT-UOT, against the ConfidenceOT-UOT-only rule):
- `report_20261201_bio/fig{A_sciplex2,B_supp_iwr1,B_zebrafish,C_kang,D_larry,E_franca,F_watermelon}.py` and `FIGURES.md`;
- their renders in `report_20261201_bio/out/`.

**Earlier application reports:**
- `report_20261130_apps/` (Kang, LARRY and zebrafish figures, review, captions, Chinese report, prompts) and its outputs;
- `research_20261201_bio_stories/` (literature and cancer-longitudinal prompts and answers).

**Old application decks and their builders:**
- In `report_20261118/out/`: `ConfidenceOT_bio_20261202_main`, `ConfidenceOT_bio_20261202_more_applications`, `ConfidenceOT_bio_20261202_sciplex2_zebrafish` and `ConfidenceOT_bio_applications_20261202`, each as .pptx and .pdf.
- The `bio_results_package_20261216/` contents. `slides/Progress_report_20261216.pptx` is kept: it was open in PowerPoint at the time and is a progress report, not an application deck.
- The main decks `ConfidenceOT_20261118{,_v2,_v3,_v4}` (.pptx and .pdf), their slide renders (`out/render*`) and the layout-test deck `out_layoutcheck/` (user 2026-12-17). `Progress_report_20261216.pptx` stays.
- Builders: `report_20261118/{build_bio_deck,bio_deck_content,split_bio_deck,two_app_deck,package_bio_results}.py` and `BIO_MAIN_APPLICATIONS_NOTE.md`.

**Kept on purpose:**
- `report_20261118/STORYLINE.md`, `build_deck.py`, `fig_apps.py` and `figstyle.py` (the main-deck builder and the shared style module; the decks themselves were deleted, the code can rebuild them);
- `report_20261118/out/Figure*/` and `Supplementary/` (figure panels, not decks);
- `Progress_report_20261216.pptx`;
- `CELL_AUDIT_20261216.md`.
