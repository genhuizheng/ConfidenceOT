"""Post hoc (2026-11-30): every headline application readout with all units and with calibration-flagged units removed
(M4-E, best preprocessing). Reads local copies of the score tables only; flags are reported, never used to filter the
frozen results.

    python -I 12_flag_sensitivity.py --res results/app_search_20261117 --larry results/larry_20261112/score_tacc_20261113 \
        --out results/app_search_20261117/posthoc_20261130
"""
import argparse
import glob
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr


def flags_from_rows(root):
    rows = []
    for f in glob.glob(str(root / "rows/*/*/*/pair_metrics.csv")):
        p = f.replace(os.sep, "/").split("/")
        if not p[-2].startswith("ranknm256-midrank__none__scale__cos__pca50"):
            continue
        t = pd.read_csv(f); t = t[t.method == "M4-E"]
        rows.append({"unit_id": p[-4], "valid": str(t.calibration_m4e_inference_valid.iloc[0]).lower() == "true"})
    return pd.DataFrame(rows).set_index("unit_id").valid


def rng(v):
    v = pd.Series(v).dropna()
    return f"{v.min():.2f}-{v.max():.2f} (n={len(v)})" if len(v) else "none"


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--res", type=Path, required=True); p.add_argument("--larry", type=Path, required=True); p.add_argument("--out", type=Path, required=True)
    a = p.parse_args(); a.out.mkdir(parents=True, exist_ok=True)
    R = a.res / "tacc_ot_20261123"
    fl = pd.read_csv(R / "m4e_flags.tsv", sep="\t")
    fl = fl[fl.config.str.startswith("ranknm")].set_index("unit").calibration_m4e_inference_valid.astype(str).str.lower().eq("true")
    out = []

    def add(ds, readout, allv, validv, note=""):
        out.append({"dataset": ds, "readout": readout, "all_units": allv, "valid_units_only": validv, "note": note})

    # Kang: same-type mass (donor units), source rejection median
    s = pd.read_csv(R / "kang/same_label.tsv", sep="\t"); s = s[(s.method == "M4-E") & (s.config == "l5best")]
    s["valid"] = s.unit_id.map(fl)
    add("kang", "same-type mass (retained block)", rng(s.same_label_mass), rng(s[s.valid].same_label_mass))
    # sciPlex2: dose Spearman per drug
    d = pd.read_csv(R / "sciplex2/dose.tsv", sep="\t"); d = d[(d.method == "M4-E") & (d.config == "l5best")]; d["valid"] = d.unit_id.map(fl)
    for drug, g in d.groupby("drug"):
        gv = g[g.valid]
        add("sciplex2", f"{drug}: Spearman(source rejected, dose)", f"{spearmanr(g.dose, g.source_rejected).correlation:.2f} (n={len(g)})",
            f"{spearmanr(gv.dose, gv.source_rejected).correlation:.2f} (n={len(gv)})" if len(gv) > 2 else f"n={len(gv)}")
    # Schiebinger: Pluripotency AUROC (source) per unit
    sg = pd.read_csv(R / "schiebinger/signatures.tsv", sep="\t")
    sg = sg[(sg.method == "M4-E") & (sg.config == "l5best") & (sg.side == "source") & (sg.signature == "Pluripotency")]; sg["valid"] = sg.unit_id.map(fl)
    add("schiebinger", "source Pluripotency AUROC (rejected higher), per unit", rng(sg.auroc_rejected_higher), rng(sg[sg.valid].auroc_rejected_higher),
        "flagged: " + ", ".join(sg[~sg.valid].unit_id.str.replace("Schiebinger_", "")))
    # C. elegans lineage-compatible mass
    ce = pd.read_csv(R / "celegans/lineage.tsv", sep="\t"); ce = ce[(ce.method == "M4-E") & (ce.config == "l5best")]; ce["valid"] = ce.unit_id.map(fl)
    ce["fold"] = ce.compatible_mass_share / ce.independent_expectation
    add("celegans", "lineage-compatible mass / independent", rng(ce.fold), rng(ce[ce.valid].fold))
    # pancreas, larry_invivo: all valid with best
    for ds in ("pancreas", "larry_invivo"):
        g = pd.read_csv(R / f"{ds}/gates.tsv", sep="\t"); g = g[(g.method == "M4-E") & (g.config == "l5best") & (g.side == "source")]
        if "label" in g:  # 09_score_apps layout; larry_invivo comes from 03_score (one row per side)
            g = g[g.label == "ALL"]
        add(ds, "source rejected share", rng(g.rejected_share), rng(g[g.unit_id.map(fl).fillna(True)].rejected_share))
    # LARRY in vitro
    lf = flags_from_rows(a.larry / "pair_metrics")
    f = pd.read_csv(a.larry / "fate.tsv", sep="\t"); f = f[(f.method == "M4-E") & (f.config == "l5best")]; f["valid"] = f.unit_id.map(lf)
    add("larry_invitro", "Neu vs Mono AUROC", rng(f.neumono_auroc), rng(f[f.valid].neumono_auroc), "flagged: " + ", ".join(f[~f.valid].unit_id))
    c = pd.read_csv(a.larry / "clone_mass.tsv", sep="\t"); c = c[(c.method == "M4-E") & (c.config == "l5best")]; c["valid"] = c.unit_id.map(lf)
    add("larry_invitro", "median m / uniform", rng(c.median_m_over_uniform), rng(c[c.valid].median_m_over_uniform))
    # zebrafish and SPLINTR (flags from their rows)
    for ds in ("zebrafish", "splintr"):
        zf = flags_from_rows(R / "sz_20261130" / ds / "ot_20261123")
        if ds == "zebrafish":
            z = pd.read_csv(R / "sz_20261130/zebrafish/ot_20261123/score/same_label.tsv", sep="\t"); z = z[(z.method == "M4-E") & (z.config == "l5best")]
            z["valid"] = z.unit_id.map(zf)
            add(ds, "same-type mass (retained block)", rng(z.same_label_mass), rng(z[z.valid].same_label_mass), "flagged: " + ", ".join(z[~z.valid].unit_id))
            t = pd.read_csv(R / "sz_20261130/zebrafish/ot_20261123/score/tree_relatedness.tsv", sep="\t")
            t = t[(t.method == "M4-E") & (t.config == "l5best")].dropna(subset=["spearman_coupling_vs_relatedness"]); t["valid"] = t.unit_id.map(zf)
            add(ds, "coupling vs tree relatedness Spearman", rng(t.spearman_coupling_vs_relatedness), rng(t[t.valid].spearman_coupling_vs_relatedness))
        else:
            z = pd.read_csv(R / "sz_20261130/splintr/ot_20261123/score/clone_truth.tsv", sep="\t"); z = z[(z.method == "M4-E") & (z.config == "l5best")]
            z["valid"] = z.unit_id.map(zf)
            add(ds, "AUROC of rejection for 'no sister'", rng(z.auroc_rejection_for_no_sister), rng(z[z.valid].auroc_rejection_for_no_sister),
                "flagged: " + ", ".join(z[~z.valid].unit_id.str.replace("SPLINTR_", "")))
    t = pd.DataFrame(out); t.to_csv(a.out / "flag_sensitivity.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 80)
    print(t.to_string(index=False))


if __name__ == "__main__":
    main()
