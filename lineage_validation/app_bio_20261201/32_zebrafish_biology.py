"""Zebrafish heart regeneration: biological exploration of the full-cell ConfidenceOT-UOT run (user 2026-12-17), on TACC.

Reads the completed full-cell outputs of 31_zebrafish_full_ot.py (job 1241553, app_bio_20261201/zf_full_20261216) and the
full-cell inputs (app_search_20261117/full_20261216/zebrafish). Nothing is refitted except the two gate-free comparators;
no cell, heart or unit is dropped; no subsampling; M4-R is not rerun; the ConfidenceOT implementation is unchanged.

Stages
    comparators (CUDA env): on the SAME coordinates and cost as the production fit (coords.npz), per configuration and unit,
        UOT  = the ConfidenceOT KL-UOT backbone with every cell open (rejection cost 1e6, so no cell is ever gated)
        BOT  = the balanced (entropic, epsilon 0.1) backbone with every cell open
        both blockwise on the GPU (confidenceot.blockwise, the solver of the production fit), reduced to cell-type x
        cell-type mass with transport_reductions(support='all'). The all-open gate is asserted and recorded.
    analysis (CPU env): every table and exploratory figure below.

Configurations: l5best (ranknm256-midrank|none|scale|cos|pca50) is primary, logcpm (logcpm|none|noscale|sqeuc|pca30) is
the sensitivity analysis; both are always reported, neither is chosen by its result.

Descriptive conventions (declared here, used only to sort rows for reading; every continuous value is in the tables):
  - abundance change between consecutive time points of one treatment: log2 of the ratio of relative abundance with half a
    cell added to every count; 'emerging' >= +1 (or absent -> present), 'declining' <= -1 (or present -> absent),
    'persistent' otherwise.
  - a cell type's rejection is 'high' ('low') on a side when the Wilson 95% interval of its rejected fraction lies entirely
    above (below) the rejected fraction of the whole side; otherwise 'side-level'. Types with < 20 cells on that side are
    'too few cells'.
  - 'single-heart dominated': one heart (library) holds >= 50% of the type's rejected cells on that side.
  - cross-type retained flow screen: source type with >= 20 retained cells, row-normalised share >= 0.10 and observed /
    independent-expectation ratio >= 2.
  Gene programmes are curated zebrafish gene lists (PROGRAMS below; the genes found are written out). Programme scores and
  technical covariates describe cells; they are not used as validation of a rejection decision made from the same RNA.

Outputs (O = app_bio_20261201/zf_bio_20261217): O/comparators/<config>/<unit>/, O/tables/*.tsv, O/figures/*.png|pdf,
O/ANALYSIS_SUMMARY.md.
"""
from __future__ import annotations

import argparse
import json
import subprocess
import time
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
CONFIGS = ("l5best", "logcpm")
CONFIG_ID = {"l5best": "ranknm256-midrank|none|scale|cos|pca50", "logcpm": "logcpm|none|noscale|sqeuc|pca30"}
TREATS = ("untreated", "morphine", "IWR1")
TIMES = ("Ctrl", "3dpi", "7dpi", "30dpi")
STEPS = (("Ctrl", "3dpi"), ("3dpi", "7dpi"), ("7dpi", "30dpi"))
OPEN_C = 1e6
MIN_CELLS = 20
PROGRAMS = {
    "ECM_remodeling": ["col1a1a", "col1a1b", "col1a2", "col5a1", "col5a2a", "col12a1a", "col11a1a", "fn1a", "fn1b",
                       "postnb", "postna", "tnc", "lox", "mmp2", "sparc"],
    "wound_response": ["serpine1", "timp2b", "mmp9", "mmp13a", "hbegfa", "ctgfa", "ccn2a", "thbs1b"],
    "proliferation": ["mki67", "pcna", "mcm2", "mcm5", "mcm6", "top2a", "ccnb1", "cdk1", "stmn1a", "hmgb2a"],
    "inflammation": ["il1b", "tnfa", "cxcl8a", "il6", "nfkbiaa", "acod1", "irg1", "ccl20a.3", "cxcl18b"],
    "CM_border_zone": ["nppa", "nppb", "gata4", "ankrd1a"],
    "Wnt_targets": ["axin2", "lef1", "nkd1", "sp5l", "notum1a", "tcf7"],
    "epicardial_RA": ["aldh1a2", "tcf21", "wt1b", "tbx18"],
    "dissociation_stress": ["fosab", "fosb", "junba", "jun", "egr1", "atf3", "ier2a", "hspa8"],
}
# Library key for the Wnt experiment (Lelek-Greskovic 2022 doctoral thesis, appendix library table; Hu et al. 2022 Methods:
# IWR-1 i.p. vs 0.1% DMSO vehicle). In this object the DMSO hearts carry morphine = Morph, inhib = NULL, i.e. they sit in
# the 'morphine' arm; the IWR-1 hearts match the IWR1 libraries exactly. Every other Morph/NULL heart has no recorded
# vehicle injection.
WNT_KEY = {"3dpi": {"DMSO": ["Hr28"], "IWR1": ["Hr29", "Hr34", "Hr35"]},
           "7dpi": {"DMSO": ["Hr30"], "IWR1": ["Hr31", "Hr32", "Hr33"]}}
KNOWN_MARKERS = ["col12a1a", "col11a1a", "nppc", "cfd", "cxcl12a", "spock3", "mpeg1.1", "frzb", "apnln", "lyve1", "plvapb",
                 "ttn.2", "tcf21", "wt1b", "aldh1a2", "postnb", "fn1b", "col1a1a", "myl7", "vmhc", "myh6", "nppa", "nppb",
                 "mki67", "pcna", "mfap4", "lyz", "mpx", "lck", "cd79a", "kdrl", "fli1a", "cdh5", "acta2", "tagln",
                 "pdgfrb", "mbpa", "elavl3", "fosab"]


def git_commit() -> str:
    try:
        return subprocess.run(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"], capture_output=True,
                              text=True).stdout.strip()
    except Exception:
        return ""


def parse_unit(u: str) -> tuple[str, str, str]:
    p = u.split("_")  # Zebrafish_<treatment>_<from>_to_<to>
    return p[1], p[2], p[4]


def sample_key(treat: str, t: str) -> str:
    return "Ctrl" if t == "Ctrl" else f"{treat}_{t}"


def units(a) -> list[str]:
    return [str(u) for u in pd.read_csv(a.root / "manifest.csv").pair_id]


def wilson(k, n, z: float = 1.959964):
    k = np.asarray(k, float); n = np.asarray(n, float)
    with np.errstate(invalid="ignore", divide="ignore"):
        p = k / n; d = 1 + z * z / n
        c = (p + z * z / (2 * n)) / d; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h


# ------------------------------------------------------------------------------------------------------- comparators
def stage_comparators(a) -> None:
    import torch
    import otdb_common as oc
    from confidenceot import ConfidenceOT
    from confidenceot.blockwise import CoordinateCost, transport_reductions
    if not torch.cuda.is_available():
        raise SystemExit("no CUDA device")
    for key in CONFIGS:
        for u in units(a):
            d = a.zf / key / u; o = a.out / "comparators" / key / u; o.mkdir(parents=True, exist_ok=True)
            if (o / "done.json").exists():
                print("done", key, u, flush=True); continue
            z = np.load(d / "coords.npz")
            cost = CoordinateCost(z["X"].astype(np.float64), z["Y"].astype(np.float64), float(z["scale"]))
            meta = pd.read_csv(d / "cells.tsv.gz", sep="\t", usecols=["side", "Cell_type"], dtype=str, keep_default_na=False)
            cats = sorted(set(meta.Cell_type)); code = {c: k for k, c in enumerate(cats)}
            sg = meta.loc[meta.side == "source", "Cell_type"].map(code).to_numpy()
            tg = meta.loc[meta.side == "target", "Cell_type"].map(code).to_numpy()
            n, m = cost.shape
            assert len(sg) == n and len(tg) == m
            rec, flows, mass = {"unit": u, "config": key, "open_rejection_cost": OPEN_C, "commit": git_commit()}, [], {}
            for name, backbone in (("UOT", "uot"), ("BOT", "balanced")):
                t0 = time.time()
                model = ConfidenceOT(backbone=backbone, variant="exact", rejection_cost=OPEN_C, epsilon=oc.EPSILON,
                                     lambda_a=oc.LAMBDA, lambda_b=oc.LAMBDA, source_rejection_budget=0.95,
                                     target_rejection_budget=0.95, enforce_rejection_budget=False, tolerance=oc.TOL,
                                     device="cuda", cuda_dtype="float64")
                res = model.fit_blockwise(cost)
                red = transport_reductions(cost, res, source_groups=sg, n_source_groups=len(cats), target_groups=tg,
                                           n_target_groups=len(cats), source_points=np.zeros((n, 1)),
                                           target_points=np.zeros((m, 1)), support="all")
                G = red["group_mass"]
                for p_ in range(len(cats)):
                    for q in range(len(cats)):
                        if G[p_, q] > 0:
                            flows.append({"method": name, "source_type": cats[p_], "target_type": cats[q], "mass": G[p_, q]})
                mass[f"{name}_source_mass"] = red["source_mass"]; mass[f"{name}_target_mass"] = red["target_mass"]
                rec[name] = {"backbone": backbone, "all_open": bool(np.all(res.source_gate) and np.all(res.target_gate)),
                             "outer_iterations": int(res.n_outer_iterations), "inner_iterations": int(res.total_inner_iterations),
                             "outer_converged": bool(res.outer_converged), "inner_converged": bool(res.inner_converged),
                             "cycle": bool(res.cycle_detected), "total_mass": float(G.sum()), "seconds": round(time.time() - t0, 1)}
                print(key, u, name, rec[name], flush=True)
                del res, red
                torch.cuda.empty_cache()
            pd.DataFrame(flows).to_csv(o / "flows.tsv", sep="\t", index=False)
            np.savez_compressed(o / "cell_mass.npz", **mass)
            (o / "done.json").write_text(json.dumps(rec, indent=1))


# ---------------------------------------------------------------------------------------------------------- loading
def load_cells(a) -> dict:
    out = {}
    for key in CONFIGS:
        for u in units(a):
            c = pd.read_csv(a.zf / key / u / "cells.tsv.gz", sep="\t", dtype={"orig.ident": str, "Cell_type": str,
                                                                              "time": str, "AV": str, "Cell": str},
                            keep_default_na=False)
            c["retained"] = c.retained.astype(str).str.lower().eq("true")
            for col in ("relative_rejection_margin", "mass_active", "mass_all"):
                c[col] = pd.to_numeric(c[col], errors="coerce")
            out[key, u] = c
    for u in units(a):  # identical cell order in both configurations
        x, y = out["l5best", u], out["logcpm", u]
        assert (x.obs_name.values == y.obs_name.values).all() and (x.side.values == y.side.values).all(), u
    return out


def flow_matrix(df: pd.DataFrame, cats: list[str]) -> np.ndarray:
    code = {c: k for k, c in enumerate(cats)}
    G = np.zeros((len(cats), len(cats)))
    for s, t, m in zip(df.source_type, df.target_type, df.mass):
        G[code[s], code[t]] += float(m)
    return G


# --------------------------------------------------------------------------------------------------------- analysis
def census(a, cells) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict]:
    """One cell population per sample (treatment x time); Ctrl is shared by the three treatments."""
    seen, pops = set(), {}
    for u in units(a):
        treat, t0, t1 = parse_unit(u)
        c = cells["l5best", u]
        for side, t in (("source", t0), ("target", t1)):
            k = sample_key(treat, t)
            if k in seen:
                continue
            seen.add(k)
            pops[k] = c[c.side == side][["orig.ident", "AV", "Cell_type", "Cell"]].assign(sample=k, treatment=(
                "all" if t == "Ctrl" else treat), time=t)
    pool = pd.concat(pops.values(), ignore_index=True)
    types = sorted(pool.Cell_type.unique())
    rows, hearts = [], []
    for k, g in pool.groupby("sample", sort=False):
        N = len(g); H = g["orig.ident"].nunique(); wh = g[g.AV == "Wholeheart"]
        per_heart = g.groupby("orig.ident").Cell_type.value_counts(normalize=True).unstack(fill_value=0.0)
        for ct in types:
            s = g[g.Cell_type == ct]; hc = s["orig.ident"].value_counts()
            hs = per_heart[ct] if ct in per_heart else pd.Series(0.0, index=per_heart.index)
            rows.append({"sample": k, "treatment": g.treatment.iloc[0], "time": g.time.iloc[0], "cell_type": ct,
                         "cells": len(s), "sample_cells": N, "share": len(s) / N, "hearts_total": H,
                         "hearts_with_type": int((hc > 0).sum()), "hearts_with_5plus": int((hc >= 5).sum()),
                         "top_heart": hc.index[0] if len(hc) else "", "top_heart_share_of_type": float(hc.iloc[0] / len(s)) if len(s) else np.nan,
                         "heart_share_median": float(hs.median()), "heart_share_min": float(hs.min()), "heart_share_max": float(hs.max()),
                         "wholeheart_cells": len(wh), "wholeheart_share": float((wh.Cell_type == ct).mean()) if len(wh) else np.nan})
        for h, gh in g.groupby("orig.ident"):
            vc = gh.Cell_type.value_counts()
            for ct in types:
                hearts.append({"sample": k, "treatment": g.treatment.iloc[0], "time": g.time.iloc[0], "heart": h,
                               "AV": ";".join(sorted(gh.AV.unique())), "cell_type": ct, "cells": int(vc.get(ct, 0)),
                               "heart_cells": len(gh), "share": float(vc.get(ct, 0) / len(gh))})
    cen = pd.DataFrame(rows); hrt = pd.DataFrame(hearts)
    # temporal pattern along each treatment's own trajectory
    traj = []
    K = len(types)
    for treat in TREATS:
        seq = [k for k in (["Ctrl"] + [f"{treat}_{t}" for t in TIMES[1:]]) if k in pops]
        for ka, kb in zip(seq[:-1], seq[1:]):
            A = cen[cen["sample"] == ka].set_index("cell_type"); B = cen[cen["sample"] == kb].set_index("cell_type")
            for ct in types:
                na, nb = A.loc[ct, "cells"], B.loc[ct, "cells"]; Na, Nb = A.loc[ct, "sample_cells"], B.loc[ct, "sample_cells"]
                l2 = float(np.log2(((nb + 0.5) / (Nb + 0.5 * K)) / ((na + 0.5) / (Na + 0.5 * K))))
                if na == 0 and nb == 0:
                    pat = "absent"
                elif na == 0:
                    pat = "absent->present"
                elif nb == 0:
                    pat = "present->absent"
                else:
                    pat = "emerging" if l2 >= 1 else ("declining" if l2 <= -1 else "persistent")
                traj.append({"treatment": treat, "from": ka, "to": kb, "cell_type": ct, "cells_from": int(na), "cells_to": int(nb),
                             "share_from": A.loc[ct, "share"], "share_to": B.loc[ct, "share"], "log2_abundance_change": l2,
                             "pattern": pat, "heart_share_range_from": f"{A.loc[ct, 'heart_share_min']:.4f}-{A.loc[ct, 'heart_share_max']:.4f}",
                             "heart_share_range_to": f"{B.loc[ct, 'heart_share_min']:.4f}-{B.loc[ct, 'heart_share_max']:.4f}",
                             "heart_ranges_overlap": bool(A.loc[ct, "heart_share_max"] >= B.loc[ct, "heart_share_min"]
                                                          and B.loc[ct, "heart_share_max"] >= A.loc[ct, "heart_share_min"]),
                             "hearts_with_type_to": int(B.loc[ct, "hearts_with_type"]), "hearts_total_to": int(B.loc[ct, "hearts_total"])})
    return cen, hrt, pd.DataFrame(traj), pops


def rejection_landscape(a, cells) -> pd.DataFrame:
    rows = []
    for (key, u), c in cells.items():
        treat, t0, t1 = parse_unit(u)
        for side, g in c.groupby("side", sort=False):
            N = len(g); rej_side = float((~g.retained).mean()); n_rej_side = int((~g.retained).sum())
            for ct, s in g.groupby("Cell_type"):
                r = ~s.retained; k = int(r.sum()); n = len(s)
                lo, hi = wilson(k, n)
                hc = s["orig.ident"].value_counts(); hr = s.loc[r, "orig.ident"].value_counts()
                mq = s.relative_rejection_margin.quantile([0.1, 0.25, 0.5, 0.75, 0.9]).to_numpy()
                level = ("too few cells" if n < MIN_CELLS else "high" if lo > rej_side else "low" if hi < rej_side else "side-level")
                rows.append({"config": key, "unit": u, "treatment": treat, "step": f"{t0}->{t1}", "side": side,
                             "time": t0 if side == "source" else t1, "cell_type": ct, "cells": n, "rejected": k, "retained": n - k,
                             "rejected_fraction": k / n, "ci_low": float(lo), "ci_high": float(hi), "side_rejected_fraction": rej_side,
                             "rejection_enrichment": (k / n) / rej_side if rej_side > 0 else np.nan, "rejection_level": level,
                             "share_of_side_cells": n / N, "share_of_side_rejected": k / n_rej_side if n_rej_side else np.nan,
                             "retained_mass_coverage": float(s.mass_active.sum() / (n / N)) if n else np.nan,
                             "margin_q10": mq[0], "margin_q25": mq[1], "margin_q50": mq[2], "margin_q75": mq[3], "margin_q90": mq[4],
                             "hearts": int(len(hc)), "top_heart_cells": hc.index[0], "top_heart_share_of_cells": float(hc.iloc[0] / n),
                             "top_heart_rejected": hr.index[0] if len(hr) else "",
                             "top_heart_share_of_rejected": float(hr.iloc[0] / k) if k else np.nan,
                             "single_heart_dominated": bool(k >= 10 and len(hc) >= 2 and hr.iloc[0] / k >= 0.5) if k else False})
    return pd.DataFrame(rows)


def config_comparison(rej: pd.DataFrame, cells) -> pd.DataFrame:
    key = ["unit", "side", "cell_type"]
    x = rej[rej.config == "l5best"].set_index(key); y = rej[rej.config == "logcpm"].set_index(key)
    out = pd.DataFrame({"cells": x.cells, "l5best_rejected_fraction": x.rejected_fraction,
                        "logcpm_rejected_fraction": y.rejected_fraction, "l5best_level": x.rejection_level,
                        "logcpm_level": y.rejection_level, "l5best_enrichment": x.rejection_enrichment,
                        "logcpm_enrichment": y.rejection_enrichment}).reset_index()
    both, l5, lc = [], [], []
    for u, sd, ct in zip(out.unit, out.side, out.cell_type):
        a_, b_ = cells["l5best", u], cells["logcpm", u]
        msk = ((a_.side == sd) & (a_.Cell_type == ct)).to_numpy()
        ra, rb = ~a_.retained.to_numpy()[msk], ~b_.retained.to_numpy()[msk]
        both.append(int((ra & rb).sum())); l5.append(int((ra & ~rb).sum())); lc.append(int((~ra & rb).sum()))
    out["rejected_both"], out["rejected_l5best_only"], out["rejected_logcpm_only"] = both, l5, lc
    out["same_level"] = out.l5best_level == out.logcpm_level
    out["same_side_of_average"] = np.sign(out.l5best_enrichment - 1) == np.sign(out.logcpm_enrichment - 1)
    return out


def joint_table(rej: pd.DataFrame, traj: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (key, u), g in rej.groupby(["config", "unit"]):
        treat, t0, t1 = parse_unit(u)
        T = traj[(traj.treatment == treat) & (traj["from"] == sample_key(treat, t0)) & (traj["to"] == sample_key(treat, t1))].set_index("cell_type")
        S = g[g.side == "source"].set_index("cell_type"); Tg = g[g.side == "target"].set_index("cell_type")
        for ct in T.index:
            pat = T.loc[ct, "pattern"]
            if pat == "absent":
                continue
            sl = S.loc[ct, "rejection_level"] if ct in S.index else "absent"
            tl = Tg.loc[ct, "rejection_level"] if ct in Tg.index else "absent"
            em, de, pe = pat in ("emerging", "absent->present"), pat in ("declining", "present->absent"), pat == "persistent"
            cats = []
            if em and tl == "high": cats.append("1 emerging, target rejected")
            if de and sl == "high": cats.append("2 declining, source rejected")
            if pe and sl == "low" and tl == "low": cats.append("3 persistent, retained")
            if pe and (sl == "high" or tl == "high"): cats.append("4 persistent, rejected")
            if em and tl == "low": cats.append("5 emerging, target retained")
            if de and sl == "low": cats.append("declining, source retained")
            rows.append({"config": key, "unit": u, "treatment": treat, "step": f"{t0}->{t1}", "cell_type": ct, "pattern": pat,
                         "log2_abundance_change": T.loc[ct, "log2_abundance_change"], "cells_source": int(T.loc[ct, "cells_from"]),
                         "cells_target": int(T.loc[ct, "cells_to"]),
                         "source_rejected_fraction": S.loc[ct, "rejected_fraction"] if ct in S.index else np.nan,
                         "source_enrichment": S.loc[ct, "rejection_enrichment"] if ct in S.index else np.nan, "source_level": sl,
                         "target_rejected_fraction": Tg.loc[ct, "rejected_fraction"] if ct in Tg.index else np.nan,
                         "target_enrichment": Tg.loc[ct, "rejection_enrichment"] if ct in Tg.index else np.nan, "target_level": tl,
                         "source_single_heart_dominated": bool(S.loc[ct, "single_heart_dominated"]) if ct in S.index else False,
                         "target_single_heart_dominated": bool(Tg.loc[ct, "single_heart_dominated"]) if ct in Tg.index else False,
                         "categories": "; ".join(cats)})
    return pd.DataFrame(rows)


def flow_tables(a, cells) -> tuple[pd.DataFrame, pd.DataFrame]:
    long, same = [], []
    for key in CONFIGS:
        for u in units(a):
            treat, t0, t1 = parse_unit(u)
            c = cells[key, u]
            cats = sorted(set(c.Cell_type))
            f = pd.read_csv(a.zf / key / u / "flows.tsv", sep="\t")
            mats = {"ConfidenceOT-UOT (retained block)": flow_matrix(f[f.support == "active"], cats),
                    "ConfidenceOT-UOT (all entries)": flow_matrix(f[f.support == "all"], cats)}
            cf = a.out / "comparators" / key / u / "flows.tsv"
            if cf.exists():
                g = pd.read_csv(cf, sep="\t")
                for mth in ("UOT", "BOT"):
                    mats[mth] = flow_matrix(g[g.method == mth], cats)
            src = c[c.side == "source"]; tgt = c[c.side == "target"]
            ns = src.Cell_type.value_counts(); nt = tgt.Cell_type.value_counts()
            nrs = src[src.retained].Cell_type.value_counts(); nrt = tgt[tgt.retained].Cell_type.value_counts()
            for mth, G in mats.items():
                T = G.sum(); R = G.sum(1); C = G.sum(0)
                if T <= 0:
                    continue
                E = np.outer(R, C) / T
                for i, p_ in enumerate(cats):
                    if R[i] <= 0:
                        continue
                    same.append({"config": key, "unit": u, "treatment": treat, "step": f"{t0}->{t1}", "method": mth,
                                 "source_type": p_, "source_cells": int(ns.get(p_, 0)), "source_retained_cells": int(nrs.get(p_, 0)),
                                 "row_mass_share": R[i] / T, "same_type_share": G[i, i] / R[i] if p_ in nt.index else np.nan,
                                 "top_target_type": cats[int(np.argmax(G[i]))], "top_target_share": float(G[i].max() / R[i])})
                    for j, q in enumerate(cats):
                        if G[i, j] <= 0:
                            continue
                        long.append({"config": key, "unit": u, "treatment": treat, "step": f"{t0}->{t1}", "method": mth,
                                     "source_type": p_, "target_type": q, "mass": G[i, j], "share_of_total": G[i, j] / T,
                                     "row_share": G[i, j] / R[i], "column_share": G[i, j] / C[j] if C[j] > 0 else np.nan,
                                     "independent_expectation": E[i, j], "observed_over_independent": G[i, j] / E[i, j],
                                     "source_cells": int(ns.get(p_, 0)), "target_cells": int(nt.get(q, 0)),
                                     "source_retained_cells": int(nrs.get(p_, 0)), "target_retained_cells": int(nrt.get(q, 0))})
    return pd.DataFrame(long), pd.DataFrame(same)


def cross_type_screen(flows: pd.DataFrame) -> pd.DataFrame:
    cot = flows[(flows.method == "ConfidenceOT-UOT (retained block)") & (flows.source_type != flows.target_type)
                & (flows.source_retained_cells >= MIN_CELLS) & (flows.row_share >= 0.10) & (flows.observed_over_independent >= 2)]
    key = ["config", "unit", "source_type", "target_type"]
    other = flows[flows.method.isin(["UOT", "BOT", "ConfidenceOT-UOT (all entries)"])].pivot_table(
        index=key, columns="method", values=["row_share", "observed_over_independent"])
    other.columns = [f"{m}_{v}" for v, m in other.columns]
    return cot.merge(other.reset_index(), on=key, how="left").sort_values(["config", "unit", "row_share"], ascending=[True, True, False])


def programmes(a, cells, pops) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict]:
    """Per-cell programme scores and technical covariates for every unit side (one read of each input h5ad), and
    pooled marker statistics per sample x cell type (each sample counted once)."""
    import anndata as ad
    import scipy.sparse as sp
    man = pd.read_csv(a.root / "manifest.csv").set_index("pair_id")
    per_cell, marker_rows, found = [], [], {}
    seen = set(); gsum = gdet = gcnt = None; genes = None; type_index = {}
    for u in units(a):
        treat, t0, t1 = parse_unit(u)
        for side, t in (("source", t0), ("target", t1)):
            A = ad.read_h5ad(man.loc[u, f"{side}_h5ad"])
            X = sp.csr_matrix(A.X, dtype=np.float32)
            tot = np.asarray(X.sum(1)).ravel(); ng = np.diff(X.indptr)
            var = pd.Index(A.var_names.astype(str))
            if genes is None:
                genes = var
            assert genes.equals(var), "gene order differs between inputs"
            is_int = bool(np.allclose(X.data[: min(100000, X.nnz)], np.round(X.data[: min(100000, X.nnz)])))
            L = sp.diags(1e4 / np.maximum(tot, 1)) @ X; L.data = np.log1p(L.data); L = L.tocsc()
            mito = np.asarray(X[:, np.flatnonzero(var.str.lower().str.startswith("mt-"))].sum(1)).ravel() / np.maximum(tot, 1)
            rec = {"unit": u, "side": side, "order": np.arange(A.n_obs), "log10_counts": np.log10(np.maximum(tot, 1)),
                   "genes_detected": ng, "mito_fraction": mito}
            for pname, gl in PROGRAMS.items():
                idx = [var.get_loc(g) for g in gl if g in var]
                found[pname] = [g for g in gl if g in var]
                rec[pname] = np.asarray(L[:, idx].mean(1)).ravel() if idx else np.full(A.n_obs, np.nan)
            per_cell.append(pd.DataFrame(rec))
            k = sample_key(treat, t)
            if k in seen:
                continue
            seen.add(k)
            ct = A.obs.Cell_type.astype(str).to_numpy()
            assert (ct == cells["l5best", u].loc[cells["l5best", u].side == side, "Cell_type"].to_numpy()).all()
            for c_ in np.unique(ct):
                type_index.setdefault(c_, len(type_index))
            if gsum is None:
                gsum = {}; gdet = {}; gcnt = {}
            Lr = L.tocsr(); D = X.copy(); D.data[:] = 1.0
            for c_ in np.unique(ct):
                msk = ct == c_
                s = np.asarray(Lr[msk].sum(0)).ravel(); dd = np.asarray(D[msk].sum(0)).ravel()
                gsum[c_] = gsum.get(c_, 0) + s; gdet[c_] = gdet.get(c_, 0) + dd; gcnt[c_] = gcnt.get(c_, 0) + int(msk.sum())
                for g in KNOWN_MARKERS:
                    if g in genes:
                        j = genes.get_loc(g)
                        marker_rows.append({"sample": k, "cell_type": c_, "cells": int(msk.sum()), "gene": g,
                                            "mean_lognorm": float(s[j] / msk.sum()), "detection": float(dd[j] / msk.sum())})
            print("programmes", u, side, A.n_obs, "integer counts" if is_int else "NON-INTEGER X", flush=True)
            found["_integer_counts_" + k] = is_int
    pc = pd.concat(per_cell, ignore_index=True)
    total_sum = sum(gsum.values()); total_cnt = sum(gcnt.values())
    top = []
    for c_ in gsum:
        mi = gsum[c_] / gcnt[c_]; mo = (total_sum - gsum[c_]) / max(total_cnt - gcnt[c_], 1); det = gdet[c_] / gcnt[c_]
        score = np.where(det >= 0.25, mi - mo, -np.inf)
        for r, j in enumerate(np.argsort(-score)[:15]):
            top.append({"cell_type": c_, "rank": r + 1, "gene": genes[j], "mean_in_type": float(mi[j]), "mean_outside": float(mo[j]),
                        "detection_in_type": float(det[j]), "cells_pooled": gcnt[c_]})
    return pc, pd.DataFrame(marker_rows), pd.DataFrame(top), found


def auc(x, y) -> float:
    from scipy.stats import rankdata
    x = np.asarray(x, float); y = np.asarray(y, float); x = x[~np.isnan(x)]; y = y[~np.isnan(y)]
    if len(x) == 0 or len(y) == 0:
        return np.nan
    r = rankdata(np.concatenate([x, y]))
    return float((r[: len(x)].sum() - len(x) * (len(x) + 1) / 2) / (len(x) * len(y)))


def retained_vs_rejected(cells, pc: pd.DataFrame) -> pd.DataFrame:
    cols = list(PROGRAMS) + ["log10_counts", "genes_detected", "mito_fraction"]
    rows = []
    for (key, u), c in cells.items():
        for side in ("source", "target"):
            s = c[c.side == side].reset_index(drop=True)
            p = pc[(pc.unit == u) & (pc.side == side)].sort_values("order").reset_index(drop=True)
            assert len(p) == len(s)
            for ct in s.Cell_type.unique():
                m = (s.Cell_type == ct).to_numpy(); ret = m & s.retained.to_numpy(); rej = m & ~s.retained.to_numpy()
                if ret.sum() < 10 or rej.sum() < 10:
                    continue
                for v in cols:
                    xr, xt = p.loc[rej, v].to_numpy(), p.loc[ret, v].to_numpy()
                    rows.append({"config": key, "unit": u, "side": side, "cell_type": ct, "variable": v,
                                 "kind": "technical" if v in ("log10_counts", "genes_detected", "mito_fraction", "dissociation_stress") else "programme",
                                 "rejected_cells": int(rej.sum()), "retained_cells": int(ret.sum()),
                                 "median_rejected": float(np.nanmedian(xr)), "median_retained": float(np.nanmedian(xt)),
                                 "auc_rejected_over_retained": auc(xr, xt)})
    return pd.DataFrame(rows)


def treatment_tables(cen, hrt, rej, flows, pc, cells) -> tuple[pd.DataFrame, ...]:
    comp = []
    for t in TIMES[1:]:
        for ct in sorted(cen.cell_type.unique()):
            row = {"time": t, "cell_type": ct}
            for tr in TREATS:
                x = cen[(cen["sample"] == f"{tr}_{t}") & (cen.cell_type == ct)]
                if len(x):
                    x = x.iloc[0]
                    row.update({f"{tr}_cells": int(x.cells), f"{tr}_share": x.share, f"{tr}_wholeheart_share": x.wholeheart_share,
                                f"{tr}_heart_share_median": x.heart_share_median,
                                f"{tr}_heart_share_range": f"{x.heart_share_min:.4f}-{x.heart_share_max:.4f}",
                                f"{tr}_hearts": f"{int(x.hearts_with_type)}/{int(x.hearts_total)}"})
            comp.append(row)
    rj = []
    for key in CONFIGS:
        for t0, t1 in STEPS:
            g = rej[(rej.config == key) & (rej.step == f"{t0}->{t1}")]
            for (sd, ct), s in g.groupby(["side", "cell_type"]):
                row = {"config": key, "step": f"{t0}->{t1}", "side": sd, "cell_type": ct}
                for tr in TREATS:
                    x = s[s.treatment == tr]
                    if len(x):
                        x = x.iloc[0]
                        row.update({f"{tr}_cells": int(x.cells), f"{tr}_rejected_fraction": x.rejected_fraction,
                                    f"{tr}_ci": f"{x.ci_low:.3f}-{x.ci_high:.3f}", f"{tr}_level": x.rejection_level,
                                    f"{tr}_side_rejected_fraction": x.side_rejected_fraction})
                rj.append(row)
    fl = []
    cot = flows[flows.method == "ConfidenceOT-UOT (retained block)"]
    for key in CONFIGS:
        for t0, t1 in STEPS:
            g = cot[(cot.config == key) & (cot.step == f"{t0}->{t1}")]
            piv = g.pivot_table(index=["source_type", "target_type"], columns="treatment", values=["row_share", "observed_over_independent"])
            piv.columns = [f"{tr}_{v}" for v, tr in piv.columns]
            piv = piv.reset_index(); rs = [c for c in piv.columns if c.endswith("_row_share")]
            piv = piv[piv[rs].max(axis=1) >= 0.05]
            fl.append(piv.assign(config=key, step=f"{t0}->{t1}"))
    fl = pd.concat(fl, ignore_index=True) if fl else pd.DataFrame()
    pr = []
    meta = []
    seen = set()
    for (key, u), c in cells.items():
        if key != "l5best":
            continue
        treat, t0, t1 = parse_unit(u)
        for side, t in (("source", t0), ("target", t1)):
            k = sample_key(treat, t)
            if k in seen:
                continue
            seen.add(k)
            s = c[c.side == side].reset_index(drop=True)
            p = pc[(pc.unit == u) & (pc.side == side)].sort_values("order").reset_index(drop=True)
            meta.append(pd.concat([s[["orig.ident", "Cell_type"]], p[list(PROGRAMS)]], axis=1).assign(sample=k, time=t,
                                                                                                    treatment="all" if t == "Ctrl" else treat))
    allp = pd.concat(meta, ignore_index=True)
    for (k, ct), g in allp.groupby(["sample", "Cell_type"]):
        hm = g.groupby("orig.ident")[list(PROGRAMS)].median()
        for v in PROGRAMS:
            pr.append({"sample": k, "treatment": g.treatment.iloc[0], "time": g.time.iloc[0], "cell_type": ct, "programme": v,
                       "cells": len(g), "median": float(g[v].median()), "mean": float(g[v].mean()),
                       "heart_median_min": float(hm[v].min()), "heart_median_max": float(hm[v].max()), "hearts": len(hm)})
    return pd.DataFrame(comp), pd.DataFrame(rj), fl, pd.DataFrame(pr)


def vehicle_matched(cells, hrt: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """IWR-1 hearts vs the DMSO vehicle heart at the same time point: composition per heart, and rejected fraction per heart
    x cell type on each side where the heart occurs (IWR-1 hearts in the IWR1 units, the DMSO heart in the morphine units;
    the partner populations of those units differ, which the table records)."""
    comp, rows = [], []
    for t, grp in WNT_KEY.items():
        for arm, hs in grp.items():
            h = hrt[hrt.heart.isin(hs) & (hrt.time == t)]
            for _, r in h.iterrows():
                comp.append({"time": t, "arm": arm, "heart": r.heart, "sample": r["sample"], "cell_type": r.cell_type,
                             "cells": r.cells, "heart_cells": r.heart_cells, "share": r.share})
    for (key, u), c in cells.items():
        treat, t0, t1 = parse_unit(u)
        for side, t in (("source", t0), ("target", t1)):
            if t not in WNT_KEY:
                continue
            arms = {h: arm for arm, hs in WNT_KEY[t].items() for h in hs}
            s = c[(c.side == side) & c["orig.ident"].isin(arms)]
            for (h, ct), g in s.groupby(["orig.ident", "Cell_type"]):
                k = int((~g.retained).sum())
                rows.append({"config": key, "unit": u, "step": f"{t0}->{t1}", "side": side, "time": t, "arm": arms[h], "heart": h,
                             "cell_type": ct, "cells": len(g), "rejected": k, "rejected_fraction": k / len(g),
                             "unit_side_rejected_fraction": float((~c[c.side == side].retained).mean())})
    return pd.DataFrame(comp), pd.DataFrame(rows)


# ---------------------------------------------------------------------------------------------------------- figures
def figures(a, cen, rej, flows, joint) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 7, "font.family": "DejaVu Sans", "pdf.fonttype": 42, "axes.linewidth": 0.6,
                         "text.color": "#222222", "axes.labelcolor": "#222222", "xtick.color": "#222222", "ytick.color": "#222222"})
    fd = a.out / "figures"; fd.mkdir(parents=True, exist_ok=True)

    def save(fig, name):
        fig.savefig(fd / f"{name}.png", dpi=250, bbox_inches="tight"); fig.savefig(fd / f"{name}.pdf", bbox_inches="tight"); plt.close(fig)

    types = sorted(cen.cell_type.unique())
    for tr in TREATS:
        cols = [k for k in (["Ctrl"] + [f"{tr}_{t}" for t in TIMES[1:]]) if k in set(cen["sample"])]
        M = np.array([[cen[(cen["sample"] == k) & (cen.cell_type == ct)].share.iloc[0] for k in cols] for ct in types])
        fig, ax = plt.subplots(figsize=(0.55 * len(cols) + 2.2, 0.17 * len(types) + 0.8))
        im = ax.imshow(np.log10(M + 1e-4), cmap="Blues", aspect="auto", vmin=-4, vmax=0)
        for i in range(len(types)):
            for j in range(len(cols)):
                ax.text(j, i, f"{100 * M[i, j]:.1f}", ha="center", va="center", fontsize=5.5, color="black" if M[i, j] < 0.05 else "white")
        ax.set_xticks(range(len(cols)), [k.replace(f"{tr}_", "") for k in cols]); ax.set_yticks(range(len(types)), types)
        ax.set_title(f"Cell-type share (%), {tr} trajectory, all cells")
        fig.colorbar(im, ax=ax, label="log10 share", shrink=0.5)
        save(fig, f"census_{tr}")
    for key in CONFIGS:
        for tr in TREATS:
            g = rej[(rej.config == key) & (rej.treatment == tr)]
            cols = [(st, sd) for st in [f"{x}->{y}" for x, y in STEPS] for sd in ("source", "target") if len(g[(g.step == st) & (g.side == sd)])]
            M = np.full((len(types), len(cols)), np.nan)
            for j, (st, sd) in enumerate(cols):
                s = g[(g.step == st) & (g.side == sd)].set_index("cell_type")
                for i, ct in enumerate(types):
                    if ct in s.index and s.loc[ct, "cells"] >= MIN_CELLS:
                        M[i, j] = s.loc[ct, "rejected_fraction"]
            fig, ax = plt.subplots(figsize=(0.6 * len(cols) + 2.2, 0.17 * len(types) + 0.9))
            im = ax.imshow(M, cmap="Reds", vmin=0, vmax=1, aspect="auto")
            for i in range(len(types)):
                for j in range(len(cols)):
                    if not np.isnan(M[i, j]):
                        ax.text(j, i, f"{M[i, j]:.2f}", ha="center", va="center", fontsize=5.5, color="black" if M[i, j] < 0.6 else "white")
            ax.set_xticks(range(len(cols)), [f"{st}\n{sd}" for st, sd in cols], fontsize=6); ax.set_yticks(range(len(types)), types)
            ax.set_title(f"Rejected fraction, {tr}, {key} (blank: < {MIN_CELLS} cells)")
            fig.colorbar(im, ax=ax, label="rejected fraction", shrink=0.5)
            save(fig, f"rejection_{tr}_{key}")
    for key in CONFIGS:
        for t0, t1 in STEPS:
            u = f"Zebrafish_untreated_{t0}_to_{t1}"
            g = joint[(joint.config == key) & (joint.unit == u)]
            fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.4))
            for ax, sd in zip(axs, ("source", "target")):
                ok = (g[f"cells_{sd}"] >= MIN_CELLS) & g[f"{sd}_enrichment"].notna()
                yv = np.log2(np.clip(g[f"{sd}_enrichment"].astype(float), 1 / 16, None))  # zero rejection drawn at the floor
                ax.scatter(g.log2_abundance_change[ok], yv[ok], s=12, color="#2C6E9B")
                for i, r in g[ok].iterrows():
                    ax.annotate(r.cell_type, (r.log2_abundance_change, yv[i]), fontsize=5, color="#222222")
                ax.axhline(0, ls="--", lw=0.5, color="#555555"); ax.axvline(0, ls="--", lw=0.5, color="#555555")
                ax.set_xlabel(f"log2 abundance change {t0} -> {t1}"); ax.set_ylabel(f"log2 {sd} rejection enrichment")
                ax.set_title(f"untreated {t0}->{t1}, {sd} side, {key}")
            save(fig, f"joint_untreated_{t0}_{t1}_{key}")
        for t0, t1 in STEPS:
            u = f"Zebrafish_untreated_{t0}_to_{t1}"
            g = flows[(flows.config == key) & (flows.unit == u) & (flows.method == "ConfidenceOT-UOT (retained block)")]
            if not len(g):
                continue
            src = sorted(g[g.source_retained_cells >= MIN_CELLS].source_type.unique()); tgt = sorted(g.target_type.unique())
            for val, cmap, name, lab in (("row_share", "Purples", "flow_rowshare", "share of the source type's retained mass"),
                                         ("observed_over_independent", "RdBu_r", "flow_ratio", "log2 observed / independent")):
                M = np.full((len(src), len(tgt)), np.nan)
                for _, r in g.iterrows():
                    if r.source_type in src:
                        M[src.index(r.source_type), tgt.index(r.target_type)] = r[val]
                if val == "observed_over_independent":
                    M = np.log2(M); vmin, vmax = -4, 4
                else:
                    vmin, vmax = 0, 1
                fig, ax = plt.subplots(figsize=(0.2 * len(tgt) + 2.4, 0.2 * len(src) + 1.6))
                im = ax.imshow(M, cmap=cmap, vmin=vmin, vmax=vmax, aspect="auto")
                ax.set_xticks(range(len(tgt)), tgt, rotation=90, fontsize=5.5); ax.set_yticks(range(len(src)), src, fontsize=5.5)
                ax.set_xlabel(f"target type ({t1})"); ax.set_ylabel(f"source type ({t0}), >= {MIN_CELLS} retained cells")
                ax.set_title(f"ConfidenceOT-UOT retained block, untreated {t0}->{t1}, {key}")
                fig.colorbar(im, ax=ax, label=lab, shrink=0.5)
                save(fig, f"{name}_untreated_{t0}_{t1}_{key}")


def md(df: pd.DataFrame, n: int = 40) -> str:
    df = df.head(n)
    try:
        return df.to_markdown(index=False, floatfmt=".3f")
    except ImportError:
        return "```\n" + df.to_string(index=False) + "\n```"


def stage_analysis(a) -> None:
    td = a.out / "tables"; td.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    cells = load_cells(a)
    cen, hrt, traj, pops = census(a, cells)
    cen.to_csv(td / "census.tsv", sep="\t", index=False); hrt.to_csv(td / "census_per_heart.tsv", sep="\t", index=False)
    traj.to_csv(td / "temporal_patterns.tsv", sep="\t", index=False)
    print("census", round(time.time() - t0), "s", flush=True)
    rej = rejection_landscape(a, cells); rej.to_csv(td / "rejection_landscape.tsv", sep="\t", index=False)
    cmpc = config_comparison(rej, cells); cmpc.to_csv(td / "config_comparison_celltype.tsv", sep="\t", index=False)
    joint = joint_table(rej, traj); joint.to_csv(td / "joint_dynamics_correspondence.tsv", sep="\t", index=False)
    print("rejection", round(time.time() - t0), "s", flush=True)
    flows, same = flow_tables(a, cells)
    flows.to_csv(td / "flows_all_methods.tsv.gz", sep="\t", index=False); same.to_csv(td / "flows_same_type_share.tsv", sep="\t", index=False)
    screen = cross_type_screen(flows); screen.to_csv(td / "cross_type_retained_flows.tsv", sep="\t", index=False)
    print("flows", round(time.time() - t0), "s", flush=True)
    pc, mk, top, found = programmes(a, cells, pops)
    pc.to_csv(td / "per_cell_programmes.tsv.gz", sep="\t", index=False); mk.to_csv(td / "known_markers.tsv", sep="\t", index=False)
    top.to_csv(td / "top_markers.tsv", sep="\t", index=False)
    (td / "programme_genes_found.json").write_text(json.dumps(found, indent=1))
    rvr = retained_vs_rejected(cells, pc); rvr.to_csv(td / "retained_vs_rejected_programmes.tsv", sep="\t", index=False)
    print("programmes", round(time.time() - t0), "s", flush=True)
    comp, trej, tflow, tprog = treatment_tables(cen, hrt, rej, flows, pc, cells)
    comp.to_csv(td / "treatment_composition.tsv", sep="\t", index=False); trej.to_csv(td / "treatment_rejection.tsv", sep="\t", index=False)
    tflow.to_csv(td / "treatment_flows.tsv", sep="\t", index=False); tprog.to_csv(td / "treatment_programmes.tsv", sep="\t", index=False)
    vc, vr = vehicle_matched(cells, hrt)
    vc.to_csv(td / "vehicle_matched_composition.tsv", sep="\t", index=False); vr.to_csv(td / "vehicle_matched_rejection.tsv", sep="\t", index=False)
    figures(a, cen, rej, flows, joint)
    print("figures", round(time.time() - t0), "s", flush=True)
    comp_status = {}
    for key in CONFIGS:
        for u in units(a):
            f = a.out / "comparators" / key / u / "done.json"
            comp_status[f"{key} {u}"] = json.loads(f.read_text()) if f.exists() else "missing"
    (td / "comparator_status.json").write_text(json.dumps(comp_status, indent=1))
    lines = [f"# Zebrafish biological exploration: analysis summary (commit {git_commit()})", "",
             "Generated by 32_zebrafish_biology.py analysis. Every table in tables/; this file only lists sorted excerpts.", ""]
    lines += ["## Joint dynamics x correspondence, l5best, rows with a category", "",
              md(joint[(joint.config == "l5best") & (joint.categories != "")].sort_values(["unit", "categories"]), 200), ""]
    lines += ["## Cross-type retained flows (screen), l5best", "", md(screen[screen.config == "l5best"], 80), ""]
    lines += ["## Config agreement per cell type: rows where the level differs", "",
              md(cmpc[~cmpc.same_level & (cmpc.cells >= MIN_CELLS)], 120), ""]
    lines += ["## Comparator fits", "", "```", json.dumps(comp_status, indent=1)[:6000], "```"]
    (a.out / "ANALYSIS_SUMMARY.md").write_text("\n".join(lines))
    print("all done", round(time.time() - t0), "s", flush=True)


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("stage", choices=("comparators", "analysis"))
    p.add_argument("--root", type=Path, required=True, help="full-cell zebrafish inputs (manifest.csv)")
    p.add_argument("--zf", type=Path, required=True, help="31_zebrafish_full_ot.py output (zf_full_20261216)")
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args(); a.out.mkdir(parents=True, exist_ok=True)
    {"comparators": stage_comparators, "analysis": stage_analysis}[a.stage](a)


if __name__ == "__main__":
    main()
