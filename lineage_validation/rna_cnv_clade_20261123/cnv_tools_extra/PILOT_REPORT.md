# Additional CNV tools: candidates and pilot (2026-12-01)

User 2026-12-01: find three more expression-only scRNA CNV tools beyond infercnvpy, R inferCNV, CopyKAT, SCEVAN and
CONICSmat, Python first.
- **Requirement.** A tool counts only if it runs on at least one KP-Tracer unit (mouse, reference cells available)
  **and** on Quinn 10k (human A549, no normal cells). Tools that need reference cells are out.
- **Python ports.** The user asked for the re-implementations to be run too ("so few tools"). py-SCEVAN is out
  because it needs known normal cells.
- **Failures.** One straightforward correction per tool; a tool that fails again is DISCARDED.
- **Out of scope.** The five earlier tools were not rerun. No full 15-unit run.

Candidate search: two rounds by ChatGPT Astra (Codex CLI), with a source for every claim; links spot-checked.

## Result

**Two tools pass, and both are Python ports. No independently implemented new tool passed both datasets.**

| Tool | Implementation | KP 3724 | KP 3457 | Quinn 10k | Verdict |
|---|---|---|---|---|---|
| pycopykat 0.2.0 | Python port of CopyKAT 1.2.5 | pass | pass | pass | **SUCCESS** |
| pyinfercnv 0.2.1 | Python port of inferCNV 1.26.0 | pass | pass | pass | **SUCCESS** |
| genomicInstability 1.16.0 | Bioconductor, aREA enrichment of loci blocks | fail | fail | pass | DISCARDED |
| CNVkit import-rna 0.9.14 | Python, gene-level log2 ratios | degenerate | degenerate | pass | DISCARDED |
| infercna (jlaffy 84fb430) | R, Neftel 2019 method | not installed | not installed | not installed | DISCARDED |

Why the three were discarded:
- **genomicInstability (KP).** The first attempt failed because 1.16.0 asserts a base matrix (corrected). The second
  failed on `nullmat`: the release accepts a matrix or NULL, not the index vector the GitHub version documents.
- **CNVkit (KP).** It runs, but the profiles carry no signal: 3457 is 0 for every cell and gene; 3724 has values
  only in [0, 3], with 4,413 of 5,079 genes constant. The log shows NaN arithmetic. The likely cause is that the
  median of 268 or 96 single-cell normals is 0 for most genes.
- **infercna.** The second install failed: its `Remotes` dependency `jlaffy/scalop` needs igraph, clusterProfiler,
  scran, Homo.sapiens and more, and igraph does not compile.

Not done, because each would need a second correction:
- genomicInstability on KP with `nullmat` = the reference cells' expression matrix, or NULL;
- CNVkit on KP without `--normal`, i.e. the cohort-median baseline that Quinn uses.

## Pilot outputs

Coverage is observation cells exported / observation cells in the unit.

| Tool | Unit | Coverage | Features | Wall | Peak RSS | Constant cells / features | Loader |
|---|---|---|---|---|---|---|---|
| pycopykat | KP 3724 | 20,991 / 20,992 | 7,308 bins (220 kb) | 5.1 min | 27.0 GB | 0 / 0 | ok, 30 PCs, var 0.92 |
| pycopykat | KP 3457 | 2,149 / 2,154 | 5,928 | 31 s | 1.6 GB | 0 / 0 | ok, 0.82 |
| pycopykat | Quinn 10k | 3,391 / 8,218 | 12,167 | 2.9 min | 3.6 GB | 0 / 0 | ok, 0.54 |
| pyinfercnv | KP 3724 | 20,992 / 20,992 | 7,535 genes | 22 s | 8.7 GB | 0 / 0 | ok, 0.65 |
| pyinfercnv | KP 3457 | 2,154 / 2,154 | 3,905 | 3 s | 0.8 GB | 0 / 0 | ok, 0.74 |
| pyinfercnv | Quinn 10k | 8,218 / 8,218 | 9,161 | 7 s | 4.3 GB | 0 / 0 | ok, 0.43 |
| genomicInstability | Quinn 10k | 8,218 / 8,218 | 926 loci blocks | 43 s | 6.8 GB | 0 / 0 | ok, 0.87 |
| CNVkit | Quinn 10k | 8,218 / 8,218 | 5,136 genes | 12.5 min | 16.8 GB | 0 / 0 | ok, 0.30 |
| CNVkit | KP 3724 | 20,992 / 20,992 | 5,079 | 32 min | 57.7 GB | 0 / 4,413 | values only 0 to 3 |
| CNVkit | KP 3457 | 2,154 / 2,154 | 1,735 | 3 min | 6.3 GB | 2,154 / 1,735 | all 0 |

Checks behind the table:
- **Values.** Every exported value is finite.
- **Barcodes.** Barcodes are unique, all of them are observation cells of the input unit, and the cnv.f32 size
  matches cells x features.
- **Loader.** "Loader" is `02_run_pair.cnv_coordinates`, the call the RNA + CNV fit makes, run on every output.

Coverage notes:
- **pycopykat** drops exactly the cells R CopyKAT dropped (KP 3724: 1; KP 3457: 5; Quinn 10k: 4,827). Its
  `min_gene_per_cell` = 200: 58% of Quinn 10k cells have fewer than 100 UMI.
- **pyinfercnv** keeps every cell. It has no cell-count filter, whereas R inferCNV's `min_max_counts_per_cell`
  dropped 4,787 cells on Quinn 10k.

## Settings (package defaults unless named)

- **pycopykat.** `id_type` Symbol, genome mm10 / hg20, reference cells as `norm_cell_names` (KP),
  `cell_line = True` (Quinn), seed 1234. Same as the R CopyKAT run.
- **pyinfercnv.** The unit's own gene positions and `cutoff` 0.1, as the R run. HMM off, chrX / Y / M excluded.
  Reference group `ref_normal` (KP) or none: all cells form the baseline (Quinn). 0.2.1 rejects
  `analysis_mode = "samples"`, so the default `subclusters` is used; it only acts in the HMM phase.
- **genomicInstability.** CPM input. Symbols mapped to Entrez ids (Quinn: 19,248 of 32,709 mapped). k 100,
  skip 25, `nullmat` NULL (Quinn).
- **CNVkit.**
  - One counts file per cell, `--min-sample-fraction 0.2` (documented for sparse cohorts), no `--correlations`.
  - Gene resource: hg38 is the table bundled at the v0.9.14 tag. Mouse is the current Ensembl BioMart (GRCm39),
    because the GRCm38 archives are offline.
  - KP reference cells were passed as `--normal`.

## Files

- **Scripts** (`cnv_tools_extra/`):
  - environments: `build_envs.slurm`, `build_envs2.slurm`, `build_envs3.slurm`, `build_envs4.slurm`;
  - runners: `run_extra_tool.R` (infercna, genomicInstability), `run_cnvkit.py`, `run_pyports.py`;
  - `pilot.slurm` and `qc_pilot.py`.
- **TACC outputs:** `v3_grid_rnacnv_20261123/cnv_exports_extra/<tool>/<dataset>/<unit>/`, in the `--cnv-root`
  layout. Failed first attempts are in `attempt1_20261201/`. Logs and `/usr/bin/time` files are in
  `logs/cnv_tools_extra/`.
- **Local QC tables (gitignored):** `results/rna_cnv_clade_20261123/cnv_tools_extra_pilot/`.
