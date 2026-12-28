"""Do the C1-era application claims hold on the full-cell rerun? (user 2026-12-28: "开始核对旧结论")

No OT is fitted and no readout is new: every number below is a readout already defined before the C1 results were read,
recomputed with the SAME code on the rerun fits (app_full_20261220; ranknm512-expected|none|scale|cos|pca50, W_full +
min gate, ConfidenceOT-UOT M4-E). Helper functions are imported from the scripts that defined them:
  09 = app_search_20261117/09_score_apps.py (auroc, program = mean log1p CP10k over the genes present, compatible,
       G2M_GENES), 10s = app_search_20261117/10_score_schiebinger_signatures.py (SIGS, quartile readout),
  11 = app_search_20261117/11_posthoc_baselines.py part_depth (within-side quartiles of log total counts; contrasts),
  10t = app_full_20261220/10_application_tables.py (cells / gates of the rerun, cell IDs, load_cells).

Claim -> readout (definition source) -> table:
  kang     myeloid rejected more than lymphoid            rejected share per cell type and side, pooled fit and each
           (C1: pooled CD14 Mono 0.39 / DC 0.29 /          donor fit (09 gates.tsv), and the same within depth
           FCGR3A 0.19 vs T / B / NK <= 0.03; donors)     quartiles (11 'cell_type' contrast)   -> kang_celltype.tsv
           CD4 T rejected cells are ISG-high (8/8 donors)  mean log1p CP10k over HALLMARK_INTERFERON_ALPHA_RESPONSE
                                                           (09 program), rejected vs retained CD4 T cells, per donor
                                                           fit and side, with the 09 AUROC   -> kang_cd4_ifn.tsv
  larry_in barcoded day-2 cells with a target sister       rejected share, with vs without sister among barcoded
           rejected more (C1, LK; survived depth)          source cells, overall and within depth quartiles (11
                                                           'sister' contrast)   -> larry_sister.tsv
  sciplex2 source rejection rises with dose (C1 Spearman   per drug, Spearman over the 7 doses of rejected share vs
           Nutlin 0.86, SAHA 0.54, BMS 0.32, Dex 0.13)     dose, both sides, and target cells per dose (09 dose.tsv)
                                                           -> sciplex2_dose.tsv; source G2M AUROC rejected vs retained,
                                                           overall and within depth quartiles (11) -> sciplex2_g2m.tsv
  schiebinger serum D16 -> iPSC source rejection falls     per pair, side and WOT signature (10s SIGS): rejected share
           with Pluripotency (C1 Q1-Q4 0.98/0.99/0.73/     per within-side score quartile and AUROC (10s)
           0.03); MEF / SASP rejected higher at D12->D16;  -> schiebinger_signatures.tsv; Pluripotency AUROC within
           Trophoblast / Neural target rejection           depth quartiles (11) -> schiebinger_pluri_depth.tsv
  celegans retained mass on lineage-compatible pairs       among annotated lineage names on both sides, share of the
           0.22-0.33 vs independent 0.01-0.02 (C1)         retained x retained mass on compatible pairs vs sum r_p c_q
                                                           over compatible pairs (09 lineage.tsv; the retained block
                                                           rebuilt from potentials.npz as 10t links and summed by
                                                           lineage name) -> celegans_lineage.tsv

    python -I 13_c1_claims_check.py --root $R --gmt $R/reference/h.all.v2025.1.Hs.symbols.gmt \
        --gmx $O/app_search_20261117/data/schiebinger_wot_tutorial/data/gene_sets.gmx --out $R/analysis/c1_claims
"""
from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
QS = ("Q1", "Q2", "Q3", "Q4")


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


S09 = load("s09", HERE.parent / "app_search_20261117" / "09_score_apps.py")
S10 = load("s10", HERE.parent / "app_search_20261117" / "10_score_schiebinger_signatures.py")
T10 = load("t10", HERE / "10_application_tables.py")


def depth_q(tot):
    """11 part_depth: within-side quartiles of log1p total counts (ranked, ties by order)."""
    return pd.qcut(pd.Series(np.log1p(np.asarray(tot, float))).rank(method="first"), 4, labels=list(QS)).to_numpy()


def ctx(root: Path, ds: str):
    cfg = T10.DATASETS[ds]
    return cfg, SimpleNamespace(ot=root / "ot" / cfg["ot"], manifest=root / "inputs" / cfg["manifest"] / "manifest.csv")


def cells_table(root: Path, ds: str) -> pd.DataFrame:
    return pd.read_csv(root / "analysis" / ds / "cells.tsv.gz", sep="\t", dtype={"cell_id": str}, low_memory=False).set_index("cell_id")


# ---------------------------------------------------------------------------------------------------------------- kang
def kang(root: Path, gmt: Path, out: Path) -> None:
    cfg, a = ctx(root, "kang")
    T = cells_table(root, "kang")
    rows = []
    fits = [("pooled", "Kang_ctrl_to_stim_pooled")] + [(u.rsplit("_", 1)[1], u) for u in cfg["groups"][0][1]]
    for fit, u in fits:
        for side, t in (("source", "ctrl"), ("target", "stim")):
            s = T10.unit_side(cfg, a.ot, u, side, t)
            rej = ~s.retained.str.lower().eq("true").to_numpy()
            ct = s.cell_type.to_numpy(); tot = T.loc[s.index, "total_counts"].to_numpy()
            qd = depth_q(tot)
            for v in np.unique(ct):
                m = ct == v
                rows.append({"fit": fit, "unit": u, "side": side, "cell_type": v, "depth_quartile": "all",
                             "cells": int(m.sum()), "rejected_share": float(rej[m].mean())})
                for q in QS:
                    mq = m & (qd == q)
                    if mq.sum():
                        rows.append({"fit": fit, "unit": u, "side": side, "cell_type": v, "depth_quartile": q,
                                     "cells": int(mq.sum()), "rejected_share": float(rej[mq].mean())})
    pd.DataFrame(rows).to_csv(out / "kang_celltype.tsv", sep="\t", index=False)
    # CD4 T IFN-alpha programme, rejected vs retained, per donor fit (program on counts, 09 definition)
    U, _ = T10.load_cells(cfg, a.manifest)
    genes = S09.read_gmt(gmt, ["HALLMARK_INTERFERON_ALPHA_RESPONSE"])["HALLMARK_INTERFERON_ALPHA_RESPONSE"]
    prog, n_present = S09.program(U, genes)
    P = pd.Series(prog, index=U.obs_names)
    rec = []
    for fit, u in fits:
        for side, t in (("source", "ctrl"), ("target", "stim")):
            s = T10.unit_side(cfg, a.ot, u, side, t)
            s = s[s.cell_type == "CD4 T cells"]
            rej = ~s.retained.str.lower().eq("true").to_numpy(); v = P.loc[s.index].to_numpy()
            rec.append({"fit": fit, "unit": u, "side": side, "cd4_cells": len(s), "rejected": int(rej.sum()),
                        "ifn_alpha_rejected_mean": float(v[rej].mean()) if rej.any() else np.nan,
                        "ifn_alpha_retained_mean": float(v[~rej].mean()) if (~rej).any() else np.nan,
                        "auroc_rejected_higher": S09.auroc(v, rej), "genes_present": n_present})
    pd.DataFrame(rec).to_csv(out / "kang_cd4_ifn.tsv", sep="\t", index=False)
    print("kang done", flush=True)


# ---------------------------------------------------------------------------------------------------------------- larry
def larry(root: Path, out: Path) -> None:
    T = cells_table(root, "larry_in")
    C = pd.read_csv(root / "analysis" / "larry_in" / "clones_source_cells.tsv.gz", sep="\t", dtype={"cell_id": str})
    rows = []
    for pair, d in C.groupby("pair", sort=False):
        rej = ~d.retained.to_numpy(bool); qd = depth_q(T.loc[d.cell_id, "total_counts"].to_numpy())
        bc = d.barcoded.to_numpy(bool); sis = d.has_target_sister.to_numpy(bool)
        for grp, gm in (("with_sister", sis), ("without_sister", bc & ~sis), ("not_barcoded", ~bc)):
            for q in ("all",) + QS:
                m = gm & ((qd == q) if q != "all" else True)
                if np.sum(m):
                    rows.append({"pair": pair, "group": grp, "depth_quartile": q, "cells": int(np.sum(m)),
                                 "rejected_share": float(rej[m].mean())})
    pd.DataFrame(rows).to_csv(out / "larry_sister.tsv", sep="\t", index=False)
    print("larry done", flush=True)


# ------------------------------------------------------------------------------------------------------------- sciplex2
def sciplex2(root: Path, out: Path) -> None:
    cfg, a = ctx(root, "sciplex2")
    g = pd.read_csv(root / "analysis" / "sciplex2" / "gates_per_side.tsv", sep="\t")
    g["share"] = g.rejected / g.cells
    rows = []
    for dr in ("Dex", "Nutlin", "SAHA", "BMS"):
        d = g[g.pair.str.startswith(f"{dr}_0-")].copy()
        d["dose"] = d.pair.str.split("-").str[1].astype(float)
        src = d[d.side == "source"].sort_values("dose"); tgt = d[d.side == "target"].sort_values("dose")
        for _, r in src.iterrows():
            rows.append({"drug": dr, "dose": r.dose, "source_rejected": r.share,
                         "target_rejected": float(tgt[tgt.dose == r.dose].share.iloc[0]),
                         "target_cells": int(tgt[tgt.dose == r.dose].cells.iloc[0])})
        rows.append({"drug": dr, "dose": "spearman_over_7_doses",
                     "source_rejected": spearmanr(src.dose, src.share).statistic,
                     "target_rejected": spearmanr(tgt.dose, tgt.share).statistic, "target_cells": np.nan})
    pd.DataFrame(rows).to_csv(out / "sciplex2_dose.tsv", sep="\t", index=False)
    U, _ = T10.load_cells(cfg, a.manifest)
    prog, n_present = S09.program(U, S09.G2M_GENES)
    P = pd.Series(prog, index=U.obs_names)
    tot = pd.Series(np.asarray(U.X.sum(1)).ravel(), index=U.obs_names)
    rec = []
    for key, u, ts, tt in cfg["pairs"]:
        s = T10.unit_side(cfg, a.ot, u, "source", ts)
        rej = ~s.retained.str.lower().eq("true").to_numpy(); v = P.loc[s.index].to_numpy(); qd = depth_q(tot.loc[s.index])
        rec.append({"pair": key, "depth_quartile": "all", "cells": len(v), "rejected_share": float(rej.mean()),
                    "g2m_auroc_rejected_higher": S09.auroc(v, rej), "genes_present": n_present})
        for q in QS:
            m = qd == q
            rec.append({"pair": key, "depth_quartile": q, "cells": int(m.sum()), "rejected_share": float(rej[m].mean()),
                        "g2m_auroc_rejected_higher": S09.auroc(v[m], rej[m]), "genes_present": n_present})
    pd.DataFrame(rec).to_csv(out / "sciplex2_g2m.tsv", sep="\t", index=False)
    print("sciplex2 done", flush=True)


# ---------------------------------------------------------------------------------------------------------- schiebinger
def schiebinger(root: Path, gmx: Path, out: Path) -> None:
    cfg, a = ctx(root, "schiebinger")
    g = pd.read_csv(gmx, sep="\t", header=None, dtype=str)   # parsed exactly as 10s main()
    sets = {g.iloc[0, j]: [x for x in g.iloc[2:, j].dropna().tolist() if x] for j in range(g.shape[1])}
    U, _ = T10.load_cells(cfg, a.manifest)
    sc, present = {}, {}
    for k in S10.SIGS:
        v, n = S09.program(U, sets[k]); sc[k] = pd.Series(v, index=U.obs_names); present[k] = n
    tot = pd.Series(np.asarray(U.X.sum(1)).ravel(), index=U.obs_names)
    rows, drows = [], []
    for key, u, ts, tt in cfg["pairs"]:
        for side, t in (("source", ts), ("target", tt)):
            s = T10.unit_side(cfg, a.ot, u, side, t)
            rj = ~s.retained.str.lower().eq("true").to_numpy()
            for k in S10.SIGS:
                v = sc[k].loc[s.index].to_numpy()
                q = pd.qcut(pd.Series(v).rank(method="first"), 4, labels=list(QS)).to_numpy()
                rec = {"pair": key, "unit": u, "side": side, "signature": k, "cells": len(v), "genes_present": present[k],
                       "rejected_share": float(rj.mean()), "auroc_rejected_higher": S10.auroc(v, rj)}
                for qq in QS:
                    rec[f"rejected_{qq}"] = float(rj[q == qq].mean())
                rows.append(rec)
            v = sc["Pluripotency"].loc[s.index].to_numpy(); qd = depth_q(tot.loc[s.index])
            for qq in QS:
                m = qd == qq
                drows.append({"pair": key, "side": side, "depth_quartile": qq, "cells": int(m.sum()),
                              "rejected_share": float(rj[m].mean()), "pluripotency_auroc_rejected_higher": S10.auroc(v[m], rj[m])})
    pd.DataFrame(rows).to_csv(out / "schiebinger_signatures.tsv", sep="\t", index=False)
    pd.DataFrame(drows).to_csv(out / "schiebinger_pluri_depth.tsv", sep="\t", index=False)
    print("schiebinger done", flush=True)


# ------------------------------------------------------------------------------------------------------------- celegans
def lineage_group_mass(cfg, a, u, ts, tt, threads):
    """Retained x retained coupling of one fit rebuilt from potentials.npz exactly as 10t stage_links (torch CPU,
    float64, block by block), summed by lineage name. The rerun writes flows_<label>.tsv only for label columns with
    2-200 values, so lineage (more names in the larger bins) has no flows table in most units."""
    import torch
    from confidenceot.blockwise import CoordinateCost, _full_precision_matmul, _rebuild
    torch.set_num_threads(threads)
    z = np.load(a.ot / u / "potentials.npz")
    src = T10.unit_side(cfg, a.ot, u, "source", ts).reset_index(drop=True)
    tgt = T10.unit_side(cfg, a.ot, u, "target", tt).reset_index(drop=True)
    sg = src.retained.str.lower().eq("true").to_numpy(); tg = tgt.retained.str.lower().eq("true").to_numpy()
    assert (z["primary_source_gate"] == sg).all() and (z["primary_target_gate"] == tg).all(), (u, "gates")
    res = SimpleNamespace(device="cpu", dtype=str(z["dtype"]), source_weights=z["source_weights"], target_weights=z["target_weights"],
                          block_rows=int(z["block_rows"]), source_gate=z["source_gate"], target_gate=z["target_gate"],
                          rejection_cost=float(z["rejection_cost"]), epsilon=float(z["epsilon"]), log_u=z["log_u"],
                          log_v=z["log_v"], inner_converged=True)
    cost = CoordinateCost(np.asarray(z["X"], np.float64), np.asarray(z["Y"], np.float64), float(z["scale"]))
    torch_, _, blocks, pot = _rebuild(cost, res, None)[:4]
    ls, lt = src.lineage.to_numpy(), tgt.lineage.to_numpy()
    us, ui = np.unique(ls, return_inverse=True); ut, uj = np.unique(lt, return_inverse=True)
    G = np.zeros((len(us), len(ut))); row_act = np.zeros(len(src))
    Tj = np.zeros((len(lt), len(ut))); Tj[np.arange(len(lt)), uj] = 1.0
    Tj *= tg[:, None]
    with _full_precision_matmul(torch_):
        for start, stop in blocks.ranges:
            _, cb = blocks.coupling_block(start, stop, pot.log_u, pot.log_v)
            A = cb.detach().double().numpy() * sg[start:stop, None]
            row_act[start:stop] = (A * tg[None, :]).sum(1)
            np.add.at(G, ui[start:stop], A @ Tj)
    check = float(np.abs(row_act - pd.to_numeric(src.mass_active).to_numpy()).max())
    return pd.DataFrame(G, index=us, columns=ut), check


def celegans(root: Path, out: Path, threads: int) -> None:
    cfg, a = ctx(root, "celegans")
    rows = []
    for key, u, ts, tt in cfg["pairs"]:
        G, check = lineage_group_mass(cfg, a, u, ts, tt, threads)
        total = float(G.values.sum())
        G = G.loc[[x for x in G.index if x != "unannotated"], [y for y in G.columns if y != "unannotated"]]  # both named, as 09
        T = float(G.values.sum())
        if T <= 0:
            rows.append({"pair": key, "unit": u, "status": "no annotated retained mass", "row_mass_check": check}); continue
        r = G.sum(1) / T; c = G.sum(0) / T
        comp = np.array([[S09.compatible(x, y) for y in G.columns] for x in G.index])
        rows.append({"pair": key, "unit": u, "status": "ok", "mass_annotated_block": T / total,
                     "compatible_mass_share": float(G.values[comp].sum() / T),
                     "independent_expectation": float((r.to_numpy()[:, None] * c.to_numpy()[None, :])[comp].sum()),
                     "source_names": int(G.shape[0]), "target_names": int(G.shape[1]),
                     "row_mass_active_max_abs_diff_vs_cells_tsv": check})
        print(rows[-1], flush=True)
    pd.DataFrame(rows).to_csv(out / "celegans_lineage.tsv", sep="\t", index=False)
    print("celegans done", flush=True)


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--root", type=Path, required=True, help="app_full_20261220 on TACC")
    p.add_argument("--gmt", type=Path, required=True, help="MSigDB hallmark, human")
    p.add_argument("--gmx", type=Path, required=True, help="WOT tutorial gene_sets.gmx")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--threads", type=int, default=16)
    p.add_argument("--datasets", nargs="+", default=["sciplex2", "larry_in", "kang", "schiebinger", "celegans"])
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    for ds in a.datasets:
        {"kang": lambda: kang(a.root, a.gmt, a.out), "larry_in": lambda: larry(a.root, a.out),
         "sciplex2": lambda: sciplex2(a.root, a.out), "schiebinger": lambda: schiebinger(a.root, a.gmx, a.out),
         "celegans": lambda: celegans(a.root, a.out, a.threads)}[ds]()
    (a.out / "README.json").write_text(json.dumps({"script": "13_c1_claims_check.py", "datasets": a.datasets}, indent=1))


if __name__ == "__main__":
    main()
