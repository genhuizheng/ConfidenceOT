"""Swap-symmetric MNN gate criteria, read-only (user 2026-12-18). No fit, no truth in any decision.

    python gate_sym_analysis.py RES

The production gate (run_local_benchmark.py mnncovlocal) opens when ref > dis and obs > dis, where obs (credible-MNN
coverage, min over the two sides) is symmetric and ref / dis (random halves / KMeans(2) halves) come from the SOURCE
only. job 1249442 (b_gate.py) recorded the gate on (X, Y) and on the swapped pair (Y, X) in both the production
coordinates C (prod, prod_sw) and the side-weighted embedding E_w (B, B_sw), so the target-side references are known.
Criteria, each for C and for E_w:
  src    production: ref_s, dis_s                       (asymmetric)
  tgt    the swapped production gate: ref_t, dis_t       (asymmetric)
  min    ref = min(ref_s, ref_t), dis = min(dis_s, dis_t)
  mean   ref = mean, dis = mean
  max    ref = max, dis = max
obs = the mean of the two orientations' obs (they agree up to MNN ties; the largest gap is reported).
Outcomes are read from existing fits only:
  C   : decision_envelope.tsv forced ON / OFF on the production coordinates (L5, S25, T25, every unit both states)
  E_w : W_full fits (job 1249445) exist only in the state the E_w source-only gate chose; the opposite state is listed
        as missing (the fits to add, if any)
Writes RES/gatesym_decisions.tsv (unit x space x criterion), RES/gatesym_open.tsv (open counts per level x case x cfg),
RES/gatesym_outcomes.tsv and RES/gatesym_missing.tsv.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

CRIT = ("src", "tgt", "min", "mean", "max")
CASE = {"all_shared": "Case1_all_shared", "population_lost": "Case2_source_unmatched",
        "population_emerged": "Case2_target_unmatched", "populations_disjoint": "Case3_none_shared"}


def decisions(u: pd.DataFrame) -> pd.DataFrame:
    out = []
    for space, a, b in (("C", "prod", "prod_sw"), ("E_w", "B", "B_sw")):
        obs = (u[f"{a}_obs"] + u[f"{b}_obs"]) / 2
        gap = (u[f"{a}_obs"] - u[f"{b}_obs"]).abs()
        rs, rt, ds, dt = u[f"{a}_ref"], u[f"{b}_ref"], u[f"{a}_dis"], u[f"{b}_dis"]
        for c in CRIT:
            if c == "src":
                ref, dis, o = rs, ds, u[f"{a}_obs"]
            elif c == "tgt":
                ref, dis, o = rt, dt, u[f"{b}_obs"]
            else:
                f = {"min": np.minimum, "max": np.maximum, "mean": lambda x, y: (x + y) / 2}[c]
                ref, dis, o = f(rs, rt), f(ds, dt), obs
            w = ((ref > dis) & (o > dis)).astype(int)
            d = u[["lv", "rep", "case", "cfg"]].copy()
            d["space"] = space; d["crit"] = c; d["open"] = w.to_numpy(); d["obs"] = o.to_numpy()
            d["ref"] = ref.to_numpy(); d["dis"] = dis.to_numpy(); d["margin"] = (o - dis).to_numpy(); d["obs_gap"] = gap.to_numpy()
            out.append(d)
    return pd.concat(out, ignore_index=True)


def main(res: Path) -> None:
    u = pd.read_csv(res / "bgate_units.tsv", sep="\t")
    assert ((u.prod_w > 0).astype(int) == ((u.prod_ref > u.prod_dis) & (u.prod_obs > u.prod_dis)).astype(int)).all()
    d = decisions(u)
    d.to_csv(res / "gatesym_decisions.tsv", sep="\t", index=False)
    print("largest obs gap between orientations:", round(float(d.obs_gap.max()), 4))
    piv = d.pivot_table(index=["lv", "case", "cfg"], columns=["space", "crit"], values="open", aggfunc="sum", sort=False)
    piv.to_csv(res / "gatesym_open.tsv", sep="\t")
    # outcomes
    d["case_full"] = d.case.map(CASE)
    env = pd.read_csv(res / "decision_envelope.tsv", sep="\t")
    env = env[env.state.isin(["on", "off"])].copy()
    env["pref"] = env.source.astype(str).map({"grid": 0, "1248612": 1, "1246710": 2}).fillna(3)
    env = env.assign(has_cmr=env.cmr.notna()).sort_values(["has_cmr", "pref"], ascending=[False, True])
    env = env.drop_duplicates(["lv", "rep", "case", "cfg", "state"])
    rf = pd.read_csv(res / "repfit_units.tsv", sep="\t")
    wf = rf[rf.arm == "W_full"].copy(); wf["state"] = np.where(wf.gate_w > 0, "on", "off")
    keys = ["lv", "rep", "case", "cfg", "state"]
    cols = ["f1_eff", "frr_shared_pos_side", "frr_other", "frr_src_eff", "frr_tgt_eff", "rec_src_eff", "rec_tgt_eff",
            "asserted_mass", "false_asserted_mass", "cmr"]
    outc, missing = [], []
    for r in d[d.lv.isin(["L5", "S25", "T25"])].itertuples():
        st = "on" if r.open else "off"
        src = env if r.space == "C" else wf
        hit = src[(src.lv == r.lv) & (src.rep == r.rep) & (src.case == r.case_full) & (src.cfg == r.cfg) & (src.state == st)]
        row = {"lv": r.lv, "rep": r.rep, "case": r.case_full, "cfg": r.cfg, "space": r.space, "crit": r.crit, "state": st}
        if hit.empty:
            missing.append(row); row["available"] = False
        else:
            h = hit.iloc[0]; row["available"] = True; row |= {c: h.get(c) for c in cols}
        outc.append(row)
    o = pd.DataFrame(outc); o.to_csv(res / "gatesym_outcomes.tsv", sep="\t", index=False)
    m = pd.DataFrame(missing).drop_duplicates(keys) if missing else pd.DataFrame(columns=keys)
    m.to_csv(res / "gatesym_missing.tsv", sep="\t", index=False)
    with pd.option_context("display.width", 300, "display.max_rows", 500, "display.max_columns", 40):
        print(piv.to_string())
        print("\nmissing E_w fits (unit x state):", len(m))
        print(m.groupby(["lv", "case", "cfg", "state"]).size().to_string() if len(m) else "")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
