"""Read-only diagnosis of the Mass-F1 difference between ConfidenceOT-UOT and ConfidenceOT-BOT (user 2026-12-21).
No refit, no renormalisation, no new metric; Mass-F1 as defined for Phase 2 (p2_mass_f1.py).

    python p2_massf1_diag.py --out P2/out_v1 --dest P2/out_v1/massf1_diag

Per fit (M4-E, cases with shared populations: all_shared, population_lost, population_emerged), from stored files only:
  truth        WORKLIST 'truth' (population_truth.tsv: side, observation_id, group, should_reject)
  gate         cell_confidence.csv.gz, method M4-E (retained); the effective rule of unified_metrics (either side retains
               nothing -> the effective coupling is empty) is applied: then no cell counts as retained
  coupling     group_mass_m4e_block.tsv: the retained x retained block as group x group mass (common scale a_i = 1/n,
               b_j = 1/m), the matrix Mass-F1 was computed from
Quantities (S = shared populations; a_i = 1/n, b_j = 1/m):
  retained mass per side        R_S = sum of a_i over retained source cells, R_T likewise (all populations)
  A_g, B_g / A_g^r, B_g^r       group mass of all cells / of the retained cells
  M*, M*_ret                    sum_S min(A_g, B_g), sum_S min(A_g^r, B_g^r)
  out_g, in_g, m_g              block row sum of source group g, column sum into target group g, diagonal
  M_eff, TP_m                   block total, sum_S min(m_g, A_g, B_g)
  Mass precision = TP_m / M_eff, Mass recall = TP_m / M*, Mass-F1 = 2 TP_m / (M_eff + M*)
  FN_m = M* - TP_m = gate + relaxation + cross-group (exact, summed over S):
    gate         min(A_g, B_g) - min(A_g^r, B_g^r)
    relaxation   min(A_g^r, B_g^r) - min(A_g^r, B_g^r, out_g, in_g)
    cross-group  min(A_g^r, B_g^r, out_g, in_g) - min(m_g, A_g, B_g)
  FP_m = M_eff - TP_m = off-diagonal block mass + diagonal mass above min(A_g, B_g)
Checks: M_eff, TP_m, M*, Mass-F1 equal massf1/MASSF1_per_fit.tsv; the parts sum to FN_m and FP_m.
--full (user 2026-12-21, same day): read the stored full M4-E coupling (coupling_m4e.npz; rows / columns in the order of
cell_confidence.csv.gz, checked: the retained x retained sub-block sums to the stored block total) to split the
relaxation term into
    UOT relaxation      min(A_g^r, B_g^r) - min(A_g^r, B_g^r, outF_g, inF_g)    retained cells' total transported mass
                                                                                   (to all partners) short of capacity
    to rejected cells   min(A_g^r, B_g^r, outF_g, inF_g) - min(A_g^r, B_g^r, out_g, in_g)   mass moved, but to / from
                                                                                   rejected partners (outside the block)
with outF_g / inF_g the full-coupling row / column sums of the retained group-g cells.
Writes MASSF1_DIAG_per_fit.tsv and MASSF1_DIAG_by_case_level.tsv (mean +- s.d. over replicates, per backbone).
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

CASES = ("all_shared", "population_lost", "population_emerged")
BACKBONE = {"cot_uot": "ConfidenceOT-UOT", "cot_bot": "ConfidenceOT-BOT"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--dest", type=Path, required=True)
    ap.add_argument("--full", action="store_true")
    a = ap.parse_args()
    wl = pd.read_csv(a.out / "WORKLIST.tsv", sep="\t")
    ref = pd.read_csv(a.out / "massf1" / "MASSF1_per_fit.tsv", sep="\t").set_index(["method", "level", "replicate", "case"])
    rows = []
    for r in wl[wl.kind.isin(BACKBONE) & wl.biological_case.isin(CASES)].itertuples():
        d = a.out / "rows" / f"{r.level}__rep{int(r.replicate)}__{r.biological_case}" / r.kind
        method = BACKBONE[r.kind]
        tr = pd.read_csv(r.truth, sep="\t")[["side", "observation_id", "group", "should_reject"]]
        cc = pd.read_csv(d / "cell_confidence.csv.gz")
        cc = cc[cc.method == "M4-E"][["side", "observation_id", "retained"]]
        c = tr.merge(cc, on=["side", "observation_id"], how="left", validate="one_to_one")
        if a.full:   # per-cell full-coupling row / column sums, in cell_confidence order
            P = np.load(d / "coupling_m4e.npz")["coupling"].astype(np.float64)
            cs_, ct_ = cc[cc.side == "source"], cc[cc.side == "target"]
            assert P.shape == (len(cs_), len(ct_)), d
            flow = pd.concat([pd.DataFrame({"side": "source", "observation_id": cs_.observation_id.to_numpy(),
                                            "flow": P.sum(axis=1)}),
                              pd.DataFrame({"side": "target", "observation_id": ct_.observation_id.to_numpy(),
                                            "flow": P.sum(axis=0)})])
            c = c.merge(flow, on=["side", "observation_id"], how="left", validate="one_to_one")
            blk_chk = P[np.ix_(cs_.retained.astype(bool).to_numpy(), ct_.retained.astype(bool).to_numpy())].sum()
        assert c.retained.notna().all(), d
        c["retained"] = c.retained.astype(bool)
        empty = not c[c.side == "source"].retained.any() or not c[c.side == "target"].retained.any()
        if empty:
            c["retained"] = False
        n = {s: int((c.side == s).sum()) for s in ("source", "target")}
        c["w"] = np.where(c.side == "source", 1 / n["source"], 1 / n["target"])
        mass = c.groupby(["side", "group"]).w.sum().unstack(0).fillna(0.0)
        rmass = c[c.retained].groupby(["side", "group"]).w.sum().unstack(0).reindex(mass.index).fillna(0.0)
        for s in ("source", "target"):
            if s not in rmass:
                rmass[s] = 0.0
        sh_s = set(c[(c.side == "source") & ~c.should_reject.astype(bool)].group)
        sh_t = set(c[(c.side == "target") & ~c.should_reject.astype(bool)].group)
        S = sorted(sh_s & sh_t)
        M = pd.read_csv(d / "group_mass_m4e_block.tsv", sep="\t", index_col=0)
        out_g = M.sum(axis=1); in_g = M.sum(axis=0)
        if a.full:
            assert empty or abs(blk_chk - M.to_numpy().sum()) < 1e-6, (d, blk_chk, M.to_numpy().sum())
            fl = c[c.retained].groupby(["side", "group"]).flow.sum().unstack(0)
        gate = relax = cross = tp = mstar = mstar_r = diag_excess = diag_total = 0.0
        relax_full = to_rej = 0.0
        for g in S:
            A, B = mass.loc[g, "source"], mass.loc[g, "target"]
            Ar, Br = rmass.loc[g, "source"], rmass.loc[g, "target"]
            o = float(out_g.get(g, 0.0)); i_ = float(in_g.get(g, 0.0))
            mg = float(M.loc[g, g]) if g in M.index and g in M.columns else 0.0
            cap, cap_r = min(A, B), min(Ar, Br)
            moved = min(cap_r, o, i_)
            t = min(mg, A, B)
            gate += cap - cap_r; relax += cap_r - moved; cross += moved - t
            if a.full:
                oF = float(fl.loc[g, "source"]) if g in fl.index and "source" in fl and pd.notna(fl.loc[g, "source"]) else 0.0
                iF = float(fl.loc[g, "target"]) if g in fl.index and "target" in fl and pd.notna(fl.loc[g, "target"]) else 0.0
                movedF = min(cap_r, oF, iF)
                relax_full += cap_r - movedF; to_rej += movedF - moved
            tp += t; mstar += cap; mstar_r += cap_r
            diag_excess += mg - t; diag_total += mg
        m_eff = float(M.to_numpy().sum())
        offdiag = m_eff - diag_total
        fn, fp = mstar - tp, m_eff - tp
        assert abs((gate + relax + cross) - fn) < 1e-12 and abs((offdiag + diag_excess) - fp) < 1e-9
        k = (method, r.level, int(r.replicate), r.biological_case)
        q = ref.loc[k]
        assert abs(q.M_eff - m_eff) < 1e-12 and abs(q.TP_m - tp) < 1e-12 and abs(q.M_star - mstar) < 1e-12, k
        den = m_eff + mstar
        rows.append({"method": method, "level": r.level, "replicate": int(r.replicate), "case": r.biological_case,
                     "effective_coupling_empty": empty,
                     "retained_mass_source": float(c[(c.side == "source") & c.retained].w.sum()),
                     "retained_mass_target": float(c[(c.side == "target") & c.retained].w.sum()),
                     "M_star": mstar, "M_star_retained": mstar_r, "M_eff": m_eff, "correct_mass_uncapped": diag_total,
                     "TP_m": tp, "FN_m": fn, "FP_m": fp,
                     "FN_gate": gate, "FN_relaxation": relax, "FN_crossgroup": cross,
                     "FN_relaxation_uot": relax_full if a.full else np.nan,
                     "FN_to_rejected_cells": to_rej if a.full else np.nan,
                     "FP_offdiagonal": offdiag, "FP_diag_above_capacity": diag_excess,
                     "mass_precision": tp / m_eff if m_eff > 0 else np.nan,
                     "mass_recall": tp / mstar if mstar > 0 else np.nan,
                     "mass_f1": 2 * tp / den if den > 0 else np.nan})
        assert np.isclose(rows[-1]["mass_f1"], q.mass_f1, atol=1e-12, equal_nan=True), k
    t = pd.DataFrame(rows)
    a.dest.mkdir(parents=True, exist_ok=False)
    t.to_csv(a.dest / "MASSF1_DIAG_per_fit.tsv", sep="\t", index=False)
    if a.full:
        assert np.allclose(t.FN_relaxation_uot + t.FN_to_rejected_cells, t.FN_relaxation, atol=1e-9)
    cols = ["retained_mass_source", "retained_mass_target", "M_star", "M_star_retained", "M_eff", "TP_m", "FN_gate",
            "FN_relaxation", "FN_relaxation_uot", "FN_to_rejected_cells", "FN_crossgroup", "FP_offdiagonal", "FP_diag_above_capacity", "mass_precision", "mass_recall",
            "mass_f1"]
    g = t.groupby(["case", "level", "method"])[cols]
    s = g.mean().add_suffix("_mean").join(g.std().add_suffix("_sd")).reset_index()
    s.to_csv(a.dest / "MASSF1_DIAG_by_case_level.tsv", sep="\t", index=False)
    print(f"{len(t)} fits; empty effective couplings {int(t.effective_coupling_empty.sum())}; "
          f"all checks passed -> {a.dest}")


if __name__ == "__main__":
    main()
