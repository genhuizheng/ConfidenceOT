#!/usr/bin/env python
"""Build C. elegans gene-set GMTs for the celegans application, in the matrix's own gene names.

Why this exists
---------------
Every other application in app_full_20261220 is scored with MSigDB hallmark. C. elegans cannot be: the
hallmark sets are human/mouse symbols, and against the Packer matrix all 50 of them match ZERO genes
(analysis/celegans/gene_sets_scored.tsv, job 1285304). The alternative of mapping worm genes to human
orthologs and keeping hallmark was checked against the literature and rejected (CELL_AUDIT 7.16): it is
close to unattested in the worm field, only 36.6% of this matrix has any human ortholog, and hallmark's
loss on the way to worm is concentrated exactly where its distinctive content lives.

So this script builds worm-native sets instead, and nothing else changes: the GMTs produced here are fed
to the SAME stage_cells / stage_gsea of 10_application_tables.py, with the same scanpy score_genes and the
same gseapy.prerank (Wilcoxon z ranking, min_size 15, max_size 500, 1000 permutations, seed 0). No new
statistic is defined here. Cross-species pathway scores are not comparable and are not compared.

Sources, all downloaded to reference/worm/ and checksummed in the audit this script writes
-----------------------------------------------------------------------------------------
GSE126954_gene_annotation.csv.gz   the Packer atlas's OWN annotation: WBGene <-> gene_short_name, 20,222
                                   rows, one to one. This is why the identifier conversion is exact rather
                                   than approximate - it is the table the matrix itself was built with.
go-basic.obo                       Gene Ontology, used ONLY for term -> namespace and term -> name, so that
                                   biological_process can be separated from MF and CC.
gprofiler_full_celegans.ENSG.gmt   g:Profiler's maintained C. elegans annotation, GO already propagated up
                                   the ontology. Its HP and REAC sets are themselves projected from human
                                   and are DROPPED here; only GO survives, and of GO only BP.
wormcat_whole_genome_v2_...csv     WormCat 2.0 (Higgins et al., Genetics 221:iyac085, 2022), the curated
                                   worm-specific three-level category annotation.

Two GMTs, because the two stages need different sizes
-----------------------------------------------------
celegans_score_sets.gmt   WormCat Category 1 only. stage_cells runs scanpy score_genes once per set and
                          adds one column per set, so it needs a small, interpretable collection.
celegans_gsea_sets.gmt    GO BP + WormCat Categories 1-3. stage_gsea runs gseapy.prerank, which takes
                          thousands of sets, and applies its own min_size / max_size.

Set names carry their source as a prefix so a reader can never mistake one collection for another:
  GOBP: <term name> (GO:#######)
  WormCat1: <category>        WormCat2: <category>        WormCat3: <category>

Usage
-----
python 29_worm_gene_sets.py --ref <reference/worm dir> --matrix <one celegans input h5ad> --out <dir>
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
from pathlib import Path

import pandas as pd

GOBP = "biological_process"
MIN_GENES = 3            # a set below this cannot be scored by stage_cells anyway (it skips < 3)


def md5(p: Path) -> str:
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def matrix_genes(p: Path) -> list[str]:
    import anndata as ad
    return [str(x) for x in ad.read_h5ad(p, backed="r").var_names]


def obo_namespace(p: Path) -> tuple[dict[str, str], dict[str, str]]:
    """term id -> namespace and term id -> name, read from go-basic.obo. Only [Term] stanzas, and an
    obsolete term is dropped."""
    ns, nm = {}, {}
    cur, c_ns, c_nm, obsolete, in_term = None, None, None, False, False
    def flush():
        if cur and not obsolete and c_ns:
            ns[cur] = c_ns
            nm[cur] = c_nm or cur
    with open(p, encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("["):
                flush()
                cur, c_ns, c_nm, obsolete = None, None, None, False
                in_term = line.startswith("[Term]")
                continue
            if not in_term:
                continue
            if line.startswith("id: "):
                cur = line[4:].strip()
            elif line.startswith("namespace: "):
                c_ns = line[11:].strip()
            elif line.startswith("name: "):
                c_nm = line[6:].strip()
            elif line.startswith("is_obsolete: true"):
                obsolete = True
    flush()
    return ns, nm


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ref", type=Path, required=True, help="reference/worm directory holding the four sources")
    ap.add_argument("--matrix", type=Path, required=True, help="any celegans input h5ad, read for var_names only")
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)

    f_ann = a.ref / "GSE126954_gene_annotation.csv.gz"
    f_obo = a.ref / "go-basic.obo"
    f_gpr = a.ref / "gprofiler_full_celegans.ENSG.gmt"
    f_wct = a.ref / "wormcat_whole_genome_v2_nov-11-2021.csv"
    for f in (f_ann, f_obo, f_gpr, f_wct):
        if not f.exists():
            raise SystemExit(f"missing source: {f}")

    genes = matrix_genes(a.matrix)
    gset = set(genes)
    print(f"matrix genes: {len(genes)}", flush=True)

    # ---- identifier conversion, from the atlas's own annotation. Asserted one-to-one, not assumed.
    ann = pd.read_csv(f_ann)
    ann.columns = ["row", "wbgene", "short"][: ann.shape[1]]
    ann = ann[["wbgene", "short"]].astype(str)
    if ann.short.duplicated().any() or ann.wbgene.duplicated().any():
        raise SystemExit("GSE126954 annotation is not one to one; the conversion would be ambiguous")
    wb2short = dict(zip(ann.wbgene, ann.short))
    short2wb = dict(zip(ann.short, ann.wbgene))
    converted = sum(g in short2wb for g in genes)
    print(f"gene id conversion: {converted}/{len(genes)} ({100 * converted / len(genes):.1f}%)", flush=True)

    # ---- GO BP, from g:Profiler's already-propagated annotation; HP / REAC / WP / MIRNA dropped
    ns, nm = obo_namespace(f_obo)
    gobp, dropped = {}, {}
    with open(f_gpr, encoding="utf-8") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 3:
                continue
            term = p[0]
            src = term.split(":")[0]
            if not term.startswith("GO:"):
                dropped[src] = dropped.get(src, 0) + 1
                continue
            if ns.get(term) != GOBP:
                dropped["GO_not_BP_or_obsolete"] = dropped.get("GO_not_BP_or_obsolete", 0) + 1
                continue
            g = sorted({wb2short[w] for w in p[2:] if w in wb2short} & gset)
            if len(g) >= MIN_GENES:
                gobp[f"GOBP: {nm.get(term, p[1])} ({term})"] = g
    print(f"GO BP sets kept: {len(gobp)}; other sources dropped: {dropped}", flush=True)

    # ---- WormCat, three levels, joined on WBGene (joining on its Sequence ID column would match only the
    # half of our gene names that are sequence names)
    wc = pd.read_csv(f_wct, encoding="utf-8-sig", dtype=str)
    wc.columns = [c.strip() for c in wc.columns]
    wc["short"] = wc["Wormbase ID"].map(wb2short)
    wc = wc[wc.short.isin(gset)]
    wcsets = {}
    for lvl, col in ((1, "Category 1"), (2, "Category 2"), (3, "Category 3")):
        for cat, d in wc.groupby(col):
            g = sorted(set(d.short))
            if len(g) >= MIN_GENES:
                wcsets[f"WormCat{lvl}: {cat}"] = g
    cat1 = {k: v for k, v in wcsets.items() if k.startswith("WormCat1:")}
    print(f"WormCat genes matched: {wc.short.nunique()}; sets: {len(wcsets)} (Cat1 {len(cat1)})", flush=True)

    # ---- write
    def write_gmt(path: Path, sets: dict[str, list[str]], desc: str) -> None:
        with open(path, "w", encoding="utf-8", newline="") as fh:
            for name, g in sorted(sets.items()):
                fh.write("\t".join([name, desc] + g) + "\n")

    f_score = a.out / "celegans_score_sets.gmt"
    f_gsea = a.out / "celegans_gsea_sets.gmt"
    write_gmt(f_score, cat1, "WormCat 2.0 Category 1")
    big = dict(gobp); big.update(wcsets)
    write_gmt(f_gsea, big, "worm-native")

    sizes = pd.Series({k: len(v) for k, v in big.items()})
    in_range = int(((sizes >= 15) & (sizes <= 500)).sum())
    covered = sorted({x for v in big.values() for x in v})
    audit = {
        "built": "29_worm_gene_sets.py",
        "matrix": {"file": str(a.matrix), "genes": len(genes)},
        "sources": {f.name: {"md5": md5(f), "bytes": f.stat().st_size} for f in (f_ann, f_obo, f_gpr, f_wct)},
        "identifier_conversion": {"rule": "GSE126954_gene_annotation.csv.gz, gene_short_name <-> WBGene, asserted one to one",
                                  "converted": converted, "of": len(genes),
                                  "fraction": round(converted / len(genes), 4)},
        "gobp": {"sets": len(gobp), "source": "gprofiler_full_celegans.ENSG.gmt, GO propagated by g:Profiler",
                 "namespace_filter": "go-basic.obo namespace == biological_process, obsolete dropped",
                 "other_sources_dropped": dropped,
                 "note": "HP and REAC for C. elegans are themselves projected from human and are not used"},
        "wormcat": {"file": f_wct.name, "genes_matched": int(wc.short.nunique()),
                    "genes_matched_fraction": round(wc.short.nunique() / len(genes), 4),
                    "sets": len(wcsets), "cat1": len(cat1),
                    "cat2": sum(k.startswith("WormCat2:") for k in wcsets),
                    "cat3": sum(k.startswith("WormCat3:") for k in wcsets)},
        "gmt_for_score_genes": {"file": f_score.name, "sets": len(cat1),
                                "why": "stage_cells adds one column per set, so only Category 1 is used"},
        "gmt_for_prerank": {"file": f_gsea.name, "sets": len(big),
                            "sets_within_prerank_min15_max500": in_range,
                            "genes_covered": len(covered),
                            "genes_covered_fraction": round(len(covered) / len(genes), 4),
                            "size_quartiles": [int(sizes.quantile(q)) for q in (0.25, 0.5, 0.75)],
                            "min": int(sizes.min()), "max": int(sizes.max())},
        "min_genes_per_set": MIN_GENES,
        "not_done": ["no human ortholog mapping", "no hallmark sets", "no comparison of worm scores with the "
                     "hallmark scores of the other applications"],
    }
    (a.out / "celegans_gene_sets_audit.json").write_text(json.dumps(audit, indent=2), encoding="utf-8")
    pd.DataFrame([{"set": k, "genes_in_matrix": len(v)} for k, v in sorted(big.items())]).to_csv(
        a.out / "celegans_gene_sets_sizes.tsv", sep="\t", index=False)
    print(json.dumps({k: audit[k] for k in ("identifier_conversion", "gobp", "wormcat", "gmt_for_score_genes",
                                            "gmt_for_prerank")}, indent=2), flush=True)


if __name__ == "__main__":
    main()
