"""Metastasis-cell clade overlap (user 2026-12-03: "就看clade overlap，现在改成metastasis的cell clade overlap"), read-only on
finished v3-grid rows; the frozen protocol's correct-group weight (lineage_validation/VALIDATION_PROTOCOL.md §8.1) with
the CRISPR clade as the group.

    python growth_confidenceot_20261203/30_met_cell_overlap.py --arm baseline=ROOT --arm A=ROOT ... \
        --bundles CRISPR_BUNDLES --clades CELLS_TSV_GZ --out OUT [--units U ...] [--stdout]

Units, configurations, clades, cell gates and couplings exactly as 10_score_arms.py (its load / clade_of / CONFIGS are
imported, not copied): the 49 bundle units, l5best and logcpm_pca, M4-E.

Per metastasis (target) cell j with a clade (J; minor / unassigned = no clade, not in J):
    w_j = sum_{i retained, clade(i) = clade(j)} P_ij / sum_{i retained} P_ij
the share of j's incoming coupling mass that comes from retained primary (source) cells of its own clade. A source cell
without a clade counts as another clade (as in 10_). A retained j that receives no mass gets w_j = 0 and is counted.
    met_cell_overlap      COND = mean of w_j over the retained cells of J (each metastasis cell weighs the same)
    met_cell_overlap_e2e  E2E  = sum of w_j over the retained cells of J / |J| (a rejected metastasis cell scores 0)
Reported with |J|, retained |J_R|, zero-mass cells, and the mass-weighted same_clade of 10_ for continuity.
No chance baseline (user 2026-11-23). Writes OUT/met_cell_overlap.tsv; refuses to overwrite.
"""

from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import importlib.util
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("score_arms_10", REPO / "lineage_validation" / "rna_cnv_clade_20261123" / "10_score_arms.py")
S10 = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(S10)


def met_cell_overlap(g: pd.DataFrame, P: np.ndarray, sid, tid, cs_of: np.ndarray, ct_of: np.ndarray) -> dict:
    gs = g[g.side == "source"].drop_duplicates("observation_id").set_index("observation_id")
    gt = g[g.side == "target"].drop_duplicates("observation_id").set_index("observation_id")
    s = gs.retained.reindex(sid).fillna(False).to_numpy(bool); t = gt.retained.reindex(tid).fillna(False).to_numpy(bool)
    J = np.array([bool(c) for c in ct_of])
    rec = {"n_met_clade": int(J.sum()), "n_met_clade_retained": int((J & t).sum()),
           "source_retained": float(s.mean()), "target_retained": float(t.mean())}
    if not J.any():
        return rec | {"status": "no metastasis cell with a clade"}
    JR = np.flatnonzero(J & t)
    if not len(JR) or not s.any():
        return rec | {"status": "no retained metastasis cell with a clade" if not len(JR) else "no retained source",
                      "met_cell_overlap_e2e": 0.0}
    Ps = P[s][:, JR]; cs = cs_of[s]; ct = ct_of[JR]
    col = Ps.sum(axis=0)
    same = np.array([Ps[cs == ct[k], k].sum() for k in range(len(JR))])
    w = np.divide(same, col, out=np.zeros_like(same), where=col > 0)
    return rec | {"status": "ok", "n_met_zero_mass": int((col <= 0).sum()),
                  "met_cell_overlap": float(w.mean()), "met_cell_overlap_e2e": float(w.sum() / J.sum())}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--arm", action="append", required=True, help="NAME=ROOT (a v3-grid root with rows/)")
    ap.add_argument("--bundles", type=Path, required=True)
    ap.add_argument("--clades", type=Path, required=True)
    ap.add_argument("--out", type=Path)
    ap.add_argument("--units", nargs="*", default=None, help="only these bundle units (tests)")
    ap.add_argument("--stdout", action="store_true", help="print the table, write nothing (tests)")
    a = ap.parse_args()
    if not a.stdout:
        if a.out is None:
            raise SystemExit("--out or --stdout")
        if (a.out / "met_cell_overlap.tsv").exists():
            raise SystemExit(f"{a.out}/met_cell_overlap.tsv exists; not overwritten")
    arms = dict(x.split("=", 1) for x in a.arm)
    c = pd.read_csv(a.clades, sep="\t", usecols=["cell", "family", "clade"], dtype=str)
    ok = ~c.clade.fillna("").isin(S10.NO_CLADE)
    kp_map = dict(zip(c.cell[ok], c.family[ok] + "/" + c.clade[ok]))
    rows = []
    for f in sorted(a.bundles.glob("*.pkl")):
        u = f.stem
        if a.units and u not in a.units:
            continue
        b = pickle.load(open(f, "rb"))
        for cname, (key, cid) in S10.CONFIGS.items():
            for arm, root in arms.items():
                d = Path(root) / "rows" / u / key / cid
                base = {"unit": u, "dataset": b["dataset"], "level": u.split("__")[0], "mouse": str(b["mouse"]),
                        "config": cname, "arm": arm}
                if not (d / "coupling_m4e.npz").exists():
                    rows.append(base | {"status": "missing"}); continue
                g, P, sid, tid = S10.load(d)
                cs, ct = S10.clade_of(b, kp_map, sid, "source"), S10.clade_of(b, kp_map, tid, "target")
                m = S10.same_clade(g, P, sid, tid, cs, ct)
                rows.append(base | met_cell_overlap(g, P, sid, tid, cs, ct) | {"same_clade_mass": m.get("same_clade", np.nan)})
        print(u, flush=True, file=sys.stderr)
    t = pd.DataFrame(rows)
    if a.stdout:
        with pd.option_context("display.width", 250, "display.max_columns", 30):
            print(t.drop(columns=["dataset", "mouse"]).to_string(index=False))
        return
    a.out.mkdir(parents=True, exist_ok=True)
    t.to_csv(a.out / "met_cell_overlap.tsv", sep="\t", index=False)
    print(f"{len(t)} rows -> {a.out}/met_cell_overlap.tsv")


if __name__ == "__main__":
    main()
