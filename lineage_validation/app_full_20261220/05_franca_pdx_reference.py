"""The authors' own gene sets for the Franca et al. 2024 PDX application, pulled from the paper's Supplementary
Tables (Nature 41586_2024_7690_MOESM3_ESM.xlsx) and from the published code (github.com/yanailab/drug-resistance).
Nothing here is re-derived or re-thresholded.

    python -I 05_franca_pdx_reference.py --xlsx <41586_2024_7690_MOESM3_ESM.xlsx> --out <reference dir>

Writes, as two-column `set`/`gene` TSVs that 10_application_tables.py reads with --programs:
  franca2024_programs.tsv   AUTHORS_module_A .. AUTHORS_module_F   Supplementary Table 1, the six Kuramochi gene
                            expression modules of the resistance continuum (in vitro-derived; Fig. 4e of the paper
                            tests the PDX clusters against them).
                            AUTHORS_PDX_persistence_cluster_<0-4>   Supplementary Table 7, the markers of the PDX
                            persistence clusters (adjusted P < 0.01, MAST, as deposited).
                            AUTHORS_PDX_resistance_cluster_<5-9>    Supplementary Table 8, the same for the PDX
                            resistance clusters.
                            AUTHORS_PDX_Fig4f_panel / AUTHORS_PDX_EDFig9f_panel   the gene labels of the two PDX
                            panels, copied from pdx_per.R (genes_to_show, lines 459-461 and 528-532). These are
                            display panels, not statistical sets; they are written so a figure can use exactly the
                            authors' genes.
  franca2024_markers.tsv    one column, the union above in panel order, for the marker columns of the cells table.
  franca2024_reference.json the provenance of every set: file, sheet, row count and how it was selected.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd

# pdx_per.R, genes_to_show at line 528 (Fig. 4f bubble plot, persistence and resistance clusters side by side)
FIG4F = ("SOX17", "PAX8", "WT1", "KRT8", "CDKN2A", "IFI6", "IFI27", "IFITM3", "VIM", "CD44", "SMAD3", "DDIT4",
         "CITED2", "SGK1", "PGK1", "PFKP", "ACLY", "SCD", "MBOAT7", "SREBF1", "CTPS1", "TYMS", "GPX4", "STEAP3",
         "FTL", "SOD2", "GGH", "GSTM3", "PRDX1", "CYP1B1", "TXNRD1", "NQO1", "SQSTM1", "NFE2L2")
# pdx_per.R, genes_to_show at line 459 (Extended Data Fig. 9f heat map of the dose-dependent Mfuzz clusters)
EDFIG9F = ("LDHB", "ENO1", "KRT8", "GAPDH", "PARP1", "PEG10", "PCNA", "CRABP2", "LDHA", "CYC1", "HMGCR", "CDK4",
           "XPO1", "XRCC6", "STAT2", "IFI27", "MX1", "JAK1", "PARP14", "NFKBIA", "SOX2", "NPC2", "SQSTM1", "QSOX1",
           "KLF4", "NFE2L2", "PHLDA2", "PLK2", "FTL", "FTH1", "CDKN2A", "DCXR")
# pdx_per.R line 34 / 60 and pdx_adapt.R line 72: the genes the authors plotted on the PDX UMAPs
PDX_FEATUREPLOT = ("NOV", "IFI27", "SOX17", "NDRG1", "KRT8", "RPL37", "VIM", "SOX2", "UXT", "LDHB", "IFI6", "B2M",
                   "STAT1", "SQSTM1", "QSOX1", "CD44", "CRABP1", "GAPDH", "MYC")
# proliferation, so the G1 restriction the authors applied can be seen rather than assumed
CYCLE = ("MKI67", "TOP2A", "CCNB1", "PCNA", "CDK1", "AURKB")


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--xlsx", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    rows, prov = [], []

    # Supplementary Table 1: row 1 title, row 2 the six module names, then one gene column per module
    T1 = pd.read_excel(a.xlsx, sheet_name="Supplementary_Table_1", skiprows=1, dtype=str)
    for col in T1.columns:
        g = [x.strip() for x in T1[col].dropna().tolist() if str(x).strip()]
        name = "AUTHORS_" + str(col).strip().replace(" ", "_")
        rows += [{"set": name, "gene": x} for x in g]
        prov.append({"set": name, "source": "Supplementary Table 1 (Kuramochi gene expression modules)",
                     "column": str(col), "genes": len(g), "selection": "every gene listed in the column"})

    # Supplementary Tables 7 and 8: deposited cluster markers, taken as deposited
    for sheet, tag in (("Supplementary_Table_7", "persistence"), ("Supplementary_Table_8", "resistance")):
        T = pd.read_excel(a.xlsx, sheet_name=sheet, skiprows=1, dtype=str)
        T.columns = [str(c).strip() for c in T.columns]
        T["cluster"] = T["cluster"].astype(str).str.strip()
        for cl, d in T.groupby("cluster"):
            g = sorted(set(d["gene"].astype(str).str.strip()))
            name = f"AUTHORS_PDX_{tag}_cluster_{cl}"
            rows += [{"set": name, "gene": x} for x in g]
            prov.append({"set": name, "source": f"{sheet} (PDX {tag} cluster markers)", "column": "cluster=" + cl,
                         "genes": len(g), "selection": "every marker row deposited for the cluster"})

    for name, panel, src in (("AUTHORS_PDX_Fig4f_panel", FIG4F, "pdx_per.R genes_to_show line 528"),
                             ("AUTHORS_PDX_EDFig9f_panel", EDFIG9F, "pdx_per.R genes_to_show line 459")):
        rows += [{"set": name, "gene": x} for x in panel]
        prov.append({"set": name, "source": "yanailab/drug-resistance " + src, "column": "", "genes": len(panel),
                     "selection": "the gene labels of the published panel, copied"})

    R = pd.DataFrame(rows).drop_duplicates()
    R.to_csv(a.out / "franca2024_programs.tsv", sep="\t", index=False)
    markers, seen = [], set()
    for g in list(FIG4F) + list(EDFIG9F) + list(PDX_FEATUREPLOT) + list(CYCLE):
        if g not in seen:
            seen.add(g); markers.append(g)
    pd.DataFrame({"gene": markers}).to_csv(a.out / "franca2024_markers.tsv", sep="\t", index=False)
    (a.out / "franca2024_reference.json").write_text(json.dumps(
        {"xlsx": str(a.xlsx), "sets": prov, "marker_panel": markers,
         "marker_panel_source": "Fig. 4f and Extended Data Fig. 9f gene labels, the authors' PDX FeaturePlot genes "
                                "(pdx_per.R 34/60, pdx_adapt.R 72) and six proliferation genes added here so the "
                                "authors' G1 restriction is visible"}, indent=1))
    print(R.groupby("set").size().to_string())
    print("markers", len(markers))


if __name__ == "__main__":
    main()
