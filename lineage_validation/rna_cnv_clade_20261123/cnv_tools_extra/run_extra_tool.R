# One additional CNV tool (R) on one exported unit (cnv_tools/01_export_r_inputs.py: counts.mtx genes x cells, genes.tsv
# gene / chr / start / stop, cells.tsv cell / group / is_reference / barcode), written in the layout 02_run_pair.py
# --cnv-root reads (as cnv_tools/02_run_cnv_tool.R). User 2026-12-01: three more expression-only tools; package defaults
# except where a setting is named below; no imputation, no cell filter of ours.
#
#   Rscript run_extra_tool.R TOOL INPUT_DIR OUT_DIR SPECIES
#     TOOL     infercna | genomicinstability
#     SPECIES  mouse (KP-Tracer) | human (Quinn)
#
# Expression given to both tools: counts per million of each cell (CPM, the UMI analogue of the TPM their examples use).
# A cell with no counts would give NaN and stop the unit (no imputation).
#   infercna            jlaffy/infercna infercna(m = CPM, refCells, window = 100, range = c(-3, 3), noise = 0.1,
#                       center.method = "median", isLog = FALSE: the defaults). Genome: addGenome() from this unit's
#                       own gene positions (symbol, chromosome_name and arm as ordered factors, arm = chromosome as the
#                       package's own mm10 genome does, start / end), chromosomes 1..19 / 1..22, X, Y. refCells =
#                       list(the unit's reference cells) for KP, NULL for Quinn. Profile: t(result) (cells x genes;
#                       (window - 1) / 2 genes lost at the ends of each chromosome, by the package).
#   genomicinstability  Bioconductor genomicInstability inferCNV(expmat = CPM with Entrez gene ids as row names (the
#                       package's genome tables are keyed by Entrez id; symbols mapped with org.Mm.eg.db / org.Hs.eg.db,
#                       unmapped and repeated ids left out, counts recorded), nullmat = the reference cells' column
#                       indices for KP (documented: an index of the cells in expmat considered a diploid reference) or
#                       NULL for Quinn, species, k = 100, skip = 25, min_geneset = 10: the defaults). The package's own
#                       mm10 / hg38 positions place the genes. Profile: t(fit$nes) (cells x loci blocks).
# Written: OUT_DIR/{cnv.f32, cells.tsv (cell, barcode), genes.tsv (feature), coverage.json, provenance.json, SUCCESS};
# FAILED with the reason otherwise. coverage.json also carries the quality checks (finite, constant cells / features).

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) stop("usage: Rscript run_extra_tool.R TOOL INPUT_DIR OUT_DIR SPECIES")
tool <- args[1]; input <- args[2]; out <- args[3]; species <- args[4]
stopifnot(tool %in% c("infercna", "genomicinstability"), species %in% c("mouse", "human"))
if (file.exists(file.path(out, "SUCCESS"))) { cat("done", out, "\n"); quit(status = 0) }
dir.create(out, recursive = TRUE, showWarnings = FALSE)
fail <- function(msg) { writeLines(msg, file.path(out, "FAILED")); stop(msg) }
t0 <- Sys.time()

suppressPackageStartupMessages(library(Matrix))
counts <- as(readMM(file.path(input, "counts.mtx")), "CsparseMatrix")
genes <- read.delim(file.path(input, "genes.tsv"), stringsAsFactors = FALSE)
cells <- read.delim(file.path(input, "cells.tsv"), stringsAsFactors = FALSE)
cells$is_reference <- as.logical(as.character(cells$is_reference))
dimnames(counts) <- list(genes$gene, cells$cell)
ref <- cells$cell[cells$is_reference]
obs <- cells$cell[!cells$is_reference]
# CNVX_NOREF=1 (user 2026-12-01, the second try on KP): no reference given to the tool, as on Quinn; the reference
# cells stay in the matrix as ordinary cells and only observation cells are exported
noref <- Sys.getenv("CNVX_NOREF") == "1"
lib <- colSums(counts)
cat(tool, input, "cells", ncol(counts), "reference", length(ref), "genes", nrow(counts), "zero-count cells", sum(lib == 0), "\n")
cpm <- counts %*% Diagonal(x = 1e6 / lib)                           # NaN columns for a zero-count cell (none expected)
dimnames(cpm) <- dimnames(counts)

call <- list(expression = "CPM"); profile <- NULL
if (tool == "infercna") {
  suppressPackageStartupMessages(library(infercna))
  chrs <- c(if (species == "mouse") as.character(1:19) else as.character(1:22), "X", "Y")
  ch <- sub("^chr", "", genes$chr)
  g <- data.frame(symbol = genes$gene, chromosome_name = ch, start_position = genes$start, end_position = genes$stop,
                  stringsAsFactors = FALSE)
  g <- g[g$chromosome_name %in% chrs, ]
  g$chromosome_name <- factor(g$chromosome_name, levels = chrs[chrs %in% g$chromosome_name])
  g$arm <- g$chromosome_name
  addGenome(genome = g, name = "unit")
  if (exists("useGenome")) try(useGenome("unit"), silent = TRUE)
  m <- as.matrix(cpm[g$symbol, , drop = FALSE])
  refs <- if (length(ref) && !noref) list(normal = ref) else NULL
  call <- c(call, list(window = 100, range = "c(-3, 3)", noise = 0.1, center.method = "median", isLog = FALSE,
                       refCells = if (length(ref)) "one group: the unit's reference cells" else "NULL",
                       genome = "addGenome from the unit's gene positions; arm = chromosome", genes_in_genome = nrow(g),
                       genome_in_use = tryCatch(as.character(currentGenome()), error = function(e) NA)))
  cna <- infercna(m = m, refCells = refs, window = 100, range = c(-3, 3), noise = 0.1, center.method = "median",
                  isLog = FALSE, verbose = TRUE)
  profile <- t(as.matrix(cna))                                       # cells x genes
} else {
  suppressPackageStartupMessages(library(genomicInstability))
  orgdb <- if (species == "mouse") "org.Mm.eg.db" else "org.Hs.eg.db"
  suppressPackageStartupMessages(library(orgdb, character.only = TRUE))
  ez <- suppressMessages(AnnotationDbi::mapIds(get(orgdb), keys = genes$gene, keytype = "SYMBOL", column = "ENTREZID",
                                               multiVals = "first"))
  ok <- !is.na(ez) & !duplicated(ez) & !(ez %in% ez[duplicated(ez)])
  e <- as.matrix(cpm[ok, , drop = FALSE]); rownames(e) <- unname(ez[ok])   # 1.16.0 inferCNV asserts a base matrix
  nullmat <- if (length(ref) && !noref) match(ref, colnames(e)) else NULL
  call <- c(call, list(orgdb = orgdb, symbols = nrow(genes), mapped_unique_entrez = sum(ok),
                       unmapped = sum(is.na(ez)), repeated_entrez = sum(!is.na(ez)) - sum(ok),
                       nullmat = if (length(ref) && !noref) "indices of the unit's reference cells" else "NULL", reference_mode = if (noref) "none (CNVX_NOREF)" else "unit reference",
                       k = 100, skip = 25, min_geneset = 10, version = as.character(packageVersion("genomicInstability"))))
  fit <- genomicInstability::inferCNV(expmat = e, nullmat = nullmat, species = species, k = 100, skip = 25,
                                      min_geneset = 10, verbose = TRUE)
  profile <- t(as.matrix(fit$nes))                                   # cells x loci blocks
  if (is.null(rownames(profile))) rownames(profile) <- colnames(e)
}

if (is.null(profile) || !nrow(profile)) fail(paste(tool, "returned no profile"))
present <- obs[obs %in% rownames(profile)]
bc <- cells$barcode[match(present, cells$cell)]
dup <- bc %in% bc[duplicated(bc)]
keep <- present[!dup]
P <- profile[keep, , drop = FALSE]
if (anyNA(P) || any(!is.finite(P))) fail(sprintf("%s: %d non-finite values in the profile of %d cells", tool,
                                                 sum(!is.finite(P)), sum(rowSums(!is.finite(P)) > 0)))
con <- file(file.path(out, "cnv.f32"), "wb"); writeBin(as.vector(t(P)), con, size = 4); close(con)
write.table(data.frame(cell = keep, barcode = cells$barcode[match(keep, cells$cell)]), file.path(out, "cells.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(feature = colnames(P)), file.path(out, "genes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
csd <- apply(P, 1, sd); fsd <- apply(P, 2, sd)
cov <- list(observation_cells = length(obs), in_profile = length(present), duplicated_barcodes = sum(dup),
            exported = length(keep), dropped_by_tool = length(obs) - length(present), features = ncol(P),
            reference_cells = length(ref), all_finite = TRUE, constant_cells = sum(csd == 0),
            constant_features = sum(fsd == 0), value_min = min(P), value_max = max(P), value_sd = sd(as.vector(P)))
ver <- tryCatch(as.character(packageVersion(c(infercna = "infercna", genomicinstability = "genomicInstability")[[tool]])),
                error = function(e) NA)
jsonlite::write_json(cov, file.path(out, "coverage.json"), auto_unbox = TRUE, pretty = TRUE)
jsonlite::write_json(list(tool = tool, version = ver, species = species, input = input, call = call, R = R.version.string,
                          seconds = as.numeric(difftime(Sys.time(), t0, units = "secs"))),
                     file.path(out, "provenance.json"), auto_unbox = TRUE, pretty = TRUE)
writeLines("ok", file.path(out, "SUCCESS"))
cat(tool, "exported", length(keep), "of", length(obs), "observation cells,", ncol(P), "features\n")
