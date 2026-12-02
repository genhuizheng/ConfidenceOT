"""Cancer pilots: biology of the four-method fits (02_). Runs where the fits are (TACC); GSEA on the DE tables is local.

Per pair and method: cells / mass retained; for the gated methods the rejected share per state.
States (from RNA, same for every method): cell-cycle phase (Tirosh lists, scanpy score_genes_cell_cycle, seed 0); hallmark
programme scores (mean log1p CP10k) for E2F, G2M, P53, EMT, OXPHOS, TNFA-NFKB, IFN-alpha, MYC V1, hypoxia, ROS.
DE: rejected vs retained (ConfidenceOT-UOT), Wilcoxon z on log1p CP10k, per side when >= 20 cells in both groups.
Independent evidence used only for scoring:
  watermelon  expressed lineage barcode: per source cell, its clone's share at the source and target time (same replicate)
              -> log2 clone expansion; mass on same-clone target cells / clone's target share (sister enrichment);
              day 14 mCherry gate (high = label retained = non-cycling history, low = cycling history) of target cells.
  kuramochi   condition (acute P vs adapted A, 10 vs 320 uM) and replicate pool; no cell-level validation exists.
  cll         patient and day; light-chain-defined CLL cells only.
Outputs: <root>/analysis/*.tsv, de_*.tsv.gz
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

REPO = Path(os.environ.get("CONFIDENCEOT_REPO", Path(__file__).resolve().parents[2]))
ROOT = Path(os.environ.get("CANCER_PILOT_ROOT", REPO / "results/cancer_pilots_20261201"))
GMT = Path(os.environ.get("APP_BIO_GMT", REPO / "results/reference")) / "msigdb_human/h.all.v2025.1.Hs.symbols.gmt"
METHODS = ["BOT", "UOT", "ConfidenceOT-BOT", "ConfidenceOT-UOT"]
SETS = ["E2F_TARGETS", "G2M_CHECKPOINT", "P53_PATHWAY", "EPITHELIAL_MESENCHYMAL_TRANSITION", "OXIDATIVE_PHOSPHORYLATION",
        "TNFA_SIGNALING_VIA_NFKB", "INTERFERON_ALPHA_RESPONSE", "MYC_TARGETS_V1", "HYPOXIA", "REACTIVE_OXYGEN_SPECIES_PATHWAY"]
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "app_bio_20261201"))
sys.path.insert(0, str(Path(os.environ.get("APP_BIO_CODE", Path(__file__).resolve().parents[1] / "app_bio_20261201"))))


def lognorm(A):
    X = A.X.tocsr().astype(np.float64); tot = np.asarray(X.sum(1)).ravel()
    L = sp.diags(1e4 / np.maximum(tot, 1)) @ X; L.data = np.log1p(L.data)
    return L.tocsr(), tot


def main():
    import anndata as ad
    from sklearn.metrics import roc_auc_score
    s01 = __import__("importlib").import_module("01_sciplex2")
    import bio_common as bc
    hall = bc.read_gmt(GMT)
    out = ROOT / "analysis"; out.mkdir(parents=True, exist_ok=True)
    cache = {}
    summ, states, prog, clone, gate, authors, flows = [], [], [], [], [], [], []
    for d in sorted((ROOT / "four_methods").glob("*/fit.json")):
        info = json.loads(d.read_text()); job = info["job"]; fdir = d.parent
        if info["file"] not in cache:
            cache[info["file"]] = ad.read_h5ad(ROOT / "h5ad" / info["file"])
        A = cache[info["file"]]
        cells = pd.read_csv(fdir / "cells.tsv.gz", sep="\t", dtype={"cell": str})
        S = A[cells[cells.side == "source"].cell.to_numpy()].copy(); T = A[cells[cells.side == "target"].cell.to_numpy()].copy()
        z = np.load(fdir / "couplings.npz")
        ps, _, _ = s01.phase(S); pt, _, _ = s01.phase(T)
        Ls, tot_s = lognorm(S); Lt, tot_t = lognorm(T)
        sc_s = {k: bc.score(Ls, S.var_names, hall[f"HALLMARK_{k}"]) for k in SETS}
        sc_t = {k: bc.score(Lt, T.var_names, hall[f"HALLMARK_{k}"]) for k in SETS}
        for side, ph in (("source", ps), ("target", pt)):
            for p in ("G1", "S", "G2M"):
                states.append({"job": job, "side": side, "state": p, "cells": int((ph == p).sum()), "share": float((ph == p).mean())})
        fits = {}
        for m in METHODS:
            if f"{m}__coupling" not in z:
                continue
            P = z[f"{m}__coupling"].astype(np.float64)
            sg = z[f"{m}__source_gate"] if f"{m}__source_gate" in z else np.ones(P.shape[0], bool)
            tg = z[f"{m}__target_gate"] if f"{m}__target_gate" in z else np.ones(P.shape[1], bool)
            P[~sg] = 0; P[:, ~tg] = 0; fits[m] = (P, sg, tg)
            rec = {"job": job, "method": m, "source_cells": P.shape[0], "target_cells": P.shape[1], "transported_mass": P.sum(),
                   "source_retained": sg.mean(), "target_retained": tg.mean()}
            cs, ct = ps != "G1", pt != "G1"
            for an, am in (("cyc", cs), ("noncyc", ~cs)):
                o = P[am].sum()
                rec[f"{an}_source_retained"] = float(sg[am].mean()) if am.any() else np.nan
                rec[f"{an}_to_noncyc"] = P[np.ix_(am, ~ct)].sum() / o if o > 0 else np.nan
            rec["target_noncycling_share"] = float((~ct).mean()); rec["source_cycling_share"] = float(cs.mean())
            summ.append(rec)
        if "ConfidenceOT-UOT" in fits:
            _, sg, tg = fits["ConfidenceOT-UOT"]
            for side, A_, rej, L, sc_, tot in (("source", S, ~sg, Ls, sc_s, tot_s), ("target", T, ~tg, Lt, sc_t, tot_t)):
                rec = {"job": job, "side": side, "cells": len(rej), "rejected": int(rej.sum())}
                if 0 < rej.sum() < len(rej):
                    rec["depth_auroc"] = roc_auc_score(rej, tot)
                    for k in SETS:
                        rec[f"{k}_auroc"] = roc_auc_score(rej, sc_[k])
                prog.append(rec)
                if rej.sum() >= 20 and (~rej).sum() >= 20:
                    de = bc.wilcoxon_rank(L, A_.var_names, rej)
                    de.to_csv(out / f"de_{job}_{side}.tsv.gz", sep="\t")
        # authors' labels (França: continuum state S1-S5 / Seurat clusters of G1 cells; CLL: our light-chain state). RNA-derived,
        # used to name states, not as validation.
        lab = next((c for c in ("author_state_g1", "author_cluster_g1", "cell_state") if c in S.obs), None)
        if lab is not None:
            ls_, lt_ = S.obs[lab].astype(str).to_numpy(), T.obs[lab].astype(str).to_numpy()
            for m, (P, sg, tg) in fits.items():
                for side, labs, g in (("source", ls_, sg), ("target", lt_, tg)):
                    for v in np.unique(labs):
                        mm = labs == v
                        authors.append({"job": job, "method": m, "side": side, "label_column": lab, "label": v, "cells": int(mm.sum()),
                                        "retained": float(g[mm].mean())})
                for a in np.unique(ls_):
                    o = P[ls_ == a].sum()
                    for b in np.unique(lt_):
                        flows.append({"job": job, "method": m, "source_label": a, "target_label": b,
                                      "share_of_source_label_mass": float(P[np.ix_(ls_ == a, lt_ == b)].sum() / o) if o > 0 else np.nan,
                                      "target_label_cell_share": float((lt_ == b).mean())})
        # lineage validation (watermelon)
        if job.startswith("wm_"):
            cl_s = S.obs.lineage_barcode.astype(str).to_numpy(); cl_t = T.obs.lineage_barcode.astype(str).to_numpy()
            ok_s = ~pd.Series(cl_s).isin(["nan", "NA", "None"]).to_numpy(); ok_t = ~pd.Series(cl_t).isin(["nan", "NA", "None"]).to_numpy()
            fs_ = pd.Series(cl_s[ok_s]).value_counts(normalize=True); ft = pd.Series(cl_t[ok_t]).value_counts(normalize=True)
            for m, (P, sg, tg) in fits.items():
                rows = []
                for i in np.flatnonzero(ok_s):
                    c = cl_s[i]; sis = ok_t & (cl_t == c)
                    expn = np.log2((ft.get(c, 0) + 1e-4) / fs_.get(c))
                    rm = P[i].sum()
                    enr = (P[i, sis].sum() / rm) / ft.get(c) if (rm > 0 and ft.get(c, 0) > 0) else np.nan
                    rows.append((sg[i], expn, enr, ft.get(c, 0) > 0))
                r = pd.DataFrame(rows, columns=["retained", "log2_expansion", "sister_enrichment", "clone_seen_at_target"])
                rec = {"job": job, "method": m, "barcoded_source": int(ok_s.sum()), "barcoded_target": int(ok_t.sum()),
                       "clones_seen_at_target": float(r.clone_seen_at_target.mean()),
                       "sister_enrichment_median": float(r.sister_enrichment.median()), "sister_enrichment_mean": float(r.sister_enrichment.mean())}
                if m.startswith("ConfidenceOT") and r.retained.nunique() == 2:
                    rec["expansion_retained_median"] = float(r[r.retained].log2_expansion.median())
                    rec["expansion_rejected_median"] = float(r[~r.retained].log2_expansion.median())
                    rec["clone_seen_retained"] = float(r[r.retained].clone_seen_at_target.mean())
                    rec["clone_seen_rejected"] = float(r[~r.retained].clone_seen_at_target.mean())
                    rec["auroc_rejected_lower_expansion"] = float(roc_auc_score(~r.retained, -r.log2_expansion))
                clone.append(rec)
            if "d14" in job:
                gt = T.obs.sample_type.astype(str).to_numpy()
                for m, (P, sg, tg) in fits.items():
                    for gname in ("14_high", "14_med", "14_low"):
                        mm = gt == gname
                        gate.append({"job": job, "method": m, "gate": gname, "cells": int(mm.sum()), "retained": float(tg[mm].mean()),
                                     "incoming_mass_share": float(P[:, mm].sum() / P.sum()), "cell_share": float(mm.mean())})
        print("done", job, flush=True)
    for name, t in (("summary", summ), ("phase", states), ("programmes", prog), ("clones", clone), ("d14_gates", gate), ("author_labels", authors), ("label_flows", flows)):
        pd.DataFrame(t).to_csv(out / f"{name}.tsv", sep="\t", index=False)
    print("wrote", out)


if __name__ == "__main__":
    main()
