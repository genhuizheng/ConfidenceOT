#!/bin/bash
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 144
#SBATCH -t 02:00:00
#SBATCH -A MCB26031
#SBATCH -J cnvx_env2
# Second build step of the additional CNV-tool candidates (after build_envs.slurm):
#   cnvx_genomicinstability  R 4.5 + Bioconductor genomicInstability 1.16.0 (bioconda, noarch) + org.Mm.eg.db / org.Hs.eg.db
#                            (symbol -> Entrez id: the package's genome tables are keyed by Entrez id)
#   CNVkit mouse gene resource  Ensembl 98 (= GENCODE vM23, the KP positions) BioMart export with the attributes
#                            doc/rna.rst lists, normalised with cnv_gene_info.py -g mm10 ->
#                            cnvx_cnvkit/share/ensembl-gene-info.mm10.e98.tsv; the human resource is CNVkit's bundled
#                            ensembl-gene-info.hg38.tsv (its path is written to the report).
# One straightforward attempt each (user 2026-12-01). No set -e / -u / pipefail (TACC rules).
#   sbatch -o /work/10119/ghzheng/vista/envs/logs/cnvx_env2_%j.out build_envs2.slurm

ROOT=/work/10119/ghzheng/vista/envs
CONDA=${CONDA_EXE_PATH:-/work/10119/ghzheng/vista/miniconda3/bin/conda}
REPORT=$ROOT/cnvx_BUILD_REPORT2.txt
echo "build2 $(date -Iseconds) on $(hostname) $(uname -m)" | tee "$REPORT"

E=$ROOT/cnvx_genomicinstability
[[ -x "$E/bin/R" ]] || "$CONDA" create -y -p "$E" -c conda-forge -c bioconda --override-channels "r-base=4.5" \
    "bioconductor-genomicinstability=1.16.0" bioconductor-org.mm.eg.db bioconductor-org.hs.eg.db r-jsonlite r-matrix \
    || echo "genomicinstability: conda create failed" >> "$REPORT"
"$E/bin/Rscript" -e "for (p in c('genomicInstability','org.Mm.eg.db','org.Hs.eg.db')) { ok <- requireNamespace(p, quietly = TRUE); cat(p, ok, if (ok) as.character(packageVersion(p)) else '', '\n') }" >> "$REPORT" 2>&1

C=$ROOT/cnvx_cnvkit
mkdir -p "$C/share"
Q='<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query><Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="1" datasetConfigVersion="0.6"><Dataset name="mmusculus_gene_ensembl" interface="default"><Attribute name="ensembl_gene_id"/><Attribute name="percentage_gene_gc_content"/><Attribute name="chromosome_name"/><Attribute name="start_position"/><Attribute name="end_position"/><Attribute name="external_gene_name"/><Attribute name="entrezgene_id"/><Attribute name="transcript_length"/><Attribute name="transcript_tsl"/></Dataset></Query>'
M=$C/share/mart_export.mm10.e98.txt
[[ -s "$M" ]] || curl -s --max-time 1800 --data-urlencode "query=$Q" -o "$M" "http://sep2019.archive.ensembl.org/biomart/martservice" \
    || echo "mouse BioMart export failed" >> "$REPORT"
echo "mart rows $(wc -l < "$M" 2> /dev/null), header: $(head -1 "$M" 2> /dev/null)" >> "$REPORT"
"$C/bin/cnv_gene_info.py" "$M" -g mm10 --chromosomes 1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,X,Y \
    -o "$C/share/ensembl-gene-info.mm10.e98.tsv" >> "$REPORT" 2>&1 || echo "cnv_gene_info.py failed" >> "$REPORT"
echo "mm10 resource rows $(wc -l < "$C/share/ensembl-gene-info.mm10.e98.tsv" 2> /dev/null), header: $(head -1 "$C/share/ensembl-gene-info.mm10.e98.tsv" 2> /dev/null)" >> "$REPORT"
H=$("$C/bin/python" -c "import cnvlib, os; print(os.path.join(os.path.dirname(cnvlib.__file__), 'data', 'ensembl-gene-info.hg38.tsv'))" 2> /dev/null)
[[ -f "$H" ]] || H=$(find "$C" -name "ensembl-gene-info.hg38.tsv" 2> /dev/null | head -1)
echo "hg38 resource $H rows $(wc -l < "$H" 2> /dev/null), header: $(head -1 "$H" 2> /dev/null)" >> "$REPORT"
"$C/bin/cnvkit.py" import-rna --help 2>&1 | grep -E "min-sample-fraction|normalize-method|--normal" >> "$REPORT"
cat "$REPORT"
echo "done $(date -Iseconds)"
