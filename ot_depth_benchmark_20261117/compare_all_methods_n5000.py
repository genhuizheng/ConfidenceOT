"""All methods, all scenarios, L0-L5 on Splatter N = 5,000 (user request 2026-11-30): numerical tables first, flags second.

    python ot_depth_benchmark_20261117/compare_all_methods_n5000.py

Methods: exact BOT, BOT (entropic), UOT (entropic), ConfidenceOT-BOT, ConfidenceOT-UOT (cost family C1, the N = 5,000
S1 run: L0-L5, 3 simulations; C1 gates equal the v3 grid's) and WOT, moscot balanced / unbalanced / temporal,
CINEMA-OT tutorial / default, CINEMA-OTW (each with its authors' preprocessing and settings, the 60 v3 units: L1-L5 only,
L0 was not run for them). Mean ± SD over replicates.

Two categories, kept apart:
A. Population correspondence (matching quality)
   correct_share   correct-group mass / the method's transported mass on its support (couplings: the whole coupling;
                   ConfidenceOT: retained x retained). Undefined in the disjoint scenario (no correct partner exists).
   mass            total transported mass relative to the uniform total 1 (balanced plans 1; WOT's transport map is not
                   normalised to a total, so n/a).
   wrong_mass      different-group mass relative to the uniform total (couplings: (1 - correct_share) x mass;
                   ConfidenceOT: false asserted mass). The disjoint readout.
B. Population-ground-truth rejection F1 (f1_by_scenario_n5000.py; PLAN definition, effective readout): source F1 /
   target F1 on the side(s) holding unmatched populations, FRR on sides without. Only methods that output a rejection
   decision have it (the two ConfidenceOT versions). Methods without one are "no rejection output", not F1 = 0.
Flags (secondary): moscot's own converged flag; numerical failure (NaN / Inf from the author's solver, row missing);
population-level marginal deviation of balanced couplings (max |group row or column mass - group share| / share, from the
saved group x group transitions; per-cell marginals were not stored); CINEMA-OT fallback rows and those at its cap.
Writes n5000_tacc_20261130/tables/COMPARE_ALL.md and COMPARE_ALL_long.tsv.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import summarize_n5000 as sm  # noqa: E402
import f1_by_scenario_n5000 as fs  # noqa: E402

R, TAB = sm.R, sm.TAB
LV = sm.LV_ALL      # L0-L6 (L6 and the external L0 rows exist only in the L0-L6 results folder)
LVS = sm.LV_LABEL
SCEN = {"all_shared": "All shared", "population_lost": "Source unmatched", "population_emerged": "Target unmatched",
        "populations_disjoint": "Both sides unmatched"}
EXTCASE = {"Case1_all_shared": "all_shared", "Case2_source_unmatched": "population_lost",
           "Case2_target_unmatched": "population_emerged", "Case3_none_shared": "populations_disjoint"}
INTERNAL = {"emd": "Exact BOT", "sinkhorn": "BOT (entropic)", "uot": "UOT (entropic)", "confidenceot_bot": "ConfidenceOT-BOT",
            "confidenceot": "ConfidenceOT-UOT"}
EXTERNAL = {"wot": "WOT", "moscot_bal": "moscot balanced", "moscot_unbal": "moscot unbalanced", "moscot_temporal": "moscot temporal",
            "cinemaot_tutorial": "CINEMA-OT tutorial", "cinemaot_default": "CINEMA-OT default", "cinemaotw": "CINEMA-OTW"}
ORDER = list(INTERNAL.values()) + list(EXTERNAL.values())
GATED = ("confidenceot", "confidenceot_bot")
BALANCED_EXT = ("moscot_bal", "moscot_temporal", "cinemaot_tutorial", "cinemaot_default")


def internal() -> pd.DataFrame:
    m = pd.read_csv(R / "METRICS_n5000.tsv", sep="\t", low_memory=False)
    x = m[(m.stage == "s1") & (m.cost == "C1") & m.solver.isin(list(INTERNAL)) & m.level.isin(LV)].copy()
    g = x.solver.isin(GATED)
    x["correct_share"] = np.where(g, 1 - x.false_asserted_share, x.correct_mass)
    x["mass"] = x.transported_mass
    x["wrong_mass"] = np.where(g, np.where(x.asserted_mass > 0, x.asserted_mass * x.false_asserted_share, 0.0),
                               (1 - x.correct_mass) * x.transported_mass)
    x.loc[x.case == "populations_disjoint", "correct_share"] = np.nan
    x["method"] = x.solver.map(INTERNAL)
    x["flag"] = ""
    return x[["level", "case", "replicate", "method", "correct_share", "mass", "wrong_mass", "flag"]]


def ext_marginals(proportions: pd.DataFrame) -> pd.DataFrame:
    """Population-level marginal deviation of each external coupling from its saved group x group transitions."""
    rows = []
    for f in sorted((R / "splatter_ext" / "rows").glob("*/transitions.tsv")):
        t = pd.read_csv(f, sep="\t")
        if t.empty or "mass" not in t:
            continue
        meth = f.parent.name.rsplit("__", 1)[1]
        lv, rep = f.parent.name.split("__")[0], int(f.parent.name.split("__")[1].replace("rep", ""))
        tot = t.mass.sum()
        a = t.groupby("source_group").mass.sum() / tot; b = t.groupby("target_group").mass.sum() / tot
        rows.append({"unit": f.parent.name.rsplit("__", 1)[0], "method": meth, "level": lv, "replicate": rep, "a": a.to_dict(), "b": b.to_dict()})
    return pd.DataFrame(rows)


def external(us: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    e = pd.read_csv(R / "METRICS_ext.tsv", sep="\t", low_memory=False)
    e = e[e.solver.isna() | (e.solver == e.method)].copy()
    e["case"] = e.case.map(EXTCASE)
    e["correct_share"] = e.correct_mass
    e.loc[e.case == "populations_disjoint", "correct_share"] = np.nan
    e["mass"] = np.where(e.method == "wot", np.nan, e.transported_mass)
    e["wrong_mass"] = np.where(e.method == "wot", 1 - e.correct_mass, (1 - e.correct_mass) * e.transported_mass)
    e.loc[e.method == "cinemaotw", ["correct_share", "mass", "wrong_mass"]] = np.nan   # weights, no coupling stored
    e["flag"] = np.where(e.converged.astype(str) == "False", "not converged (moscot flag)", "")
    if "substitution_cap_reached" in e:   # CINEMA-OT fallback at its iteration cap: a result, flagged (user 2026-12-17)
        cap = e.substitution_cap_reached.astype(str) == "True"
        e.loc[cap, "flag"] = [(f + "; " if f else "") + "fallback solver at its iteration cap" for f in e.loc[cap, "flag"]]
    # a balanced plan must carry the uniform total 1; a plan far from it did not meet its marginals (e.g. the CINEMA-OT
    # fallback stopped at its cap with mass ~1e-7, or the package's own plan summing to ~3e3): kept, flagged
    off = e.method.isin(BALANCED_EXT) & ((e.transported_mass - 1).abs() > 1e-3)
    e.loc[off, "flag"] = [(f + "; " if f else "") + f"transported mass {mm:.3g} (marginals not met)"
                          for f, mm in zip(e.loc[off, "flag"], e.loc[off, "transported_mass"])]
    # population-level marginal check for balanced couplings, against the group shares of the same unit
    t = pd.read_csv(R / "TRANSITIONS_n5000.tsv", sep="\t", low_memory=False)
    ind = t[(t.stage == "s1") & (t.solver == "independent") & (t.cost == "C1")]
    share = {}
    for (lv, case, rep), d in ind.groupby(["level", "case", "replicate"]):
        a = d.groupby("source_group").mass.sum(); b = d.groupby("target_group").mass.sum()
        share[(lv, case, rep)] = (a / a.sum(), b / b.sum())
    dev = []
    for _, r in e[e.method.isin(BALANCED_EXT)].iterrows():
        f = R / "splatter_ext" / "rows" / f"{r.unit}__{r.method}" / "transitions.tsv"
        if not f.exists() or (r.level, r.case, r.replicate) not in share:
            continue
        tr = pd.read_csv(f, sep="\t"); tot = tr.mass.sum()
        a = tr.groupby("source_group").mass.sum() / tot; b = tr.groupby("target_group").mass.sum() / tot
        sa, sb = share[(r.level, r.case, r.replicate)]
        da = ((a.reindex(sa.index, fill_value=0) - sa).abs() / sa[sa > 0]).max()
        db = ((b.reindex(sb.index, fill_value=0) - sb).abs() / sb[sb > 0]).max()
        dev.append({"level": r.level, "case": r.case, "replicate": r.replicate, "method": r.method, "marginal_dev": float(max(da, db))})
    dev = pd.DataFrame(dev)
    # a balanced plan cannot carry more same-group mass than sum_g min(a_g, b_g); above it, the marginals were not met
    cap = {k: pd.concat([sa, sb], axis=1).min(1).sum() for k, (sa, sb) in share.items()}
    for i, r in e[e.method.isin(BALANCED_EXT)].iterrows():
        c_ = cap.get((r.level, r.case, r.replicate))
        if c_ is not None and pd.notna(r.correct_share) and r.correct_share > c_ + 1e-3:
            e.loc[i, "flag"] = (e.loc[i, "flag"] + "; " if e.loc[i, "flag"] else "") +                 f"correct share above the balanced ceiling {c_:.3f} (marginals not met)"
    # rows that never produced output (a level the method was run on, unit without a result): listed, never dropped
    have = set(zip(e.method, e.level, e.case, e.replicate))
    ran = set(zip(e.method, e.level))
    miss = []
    for meth in EXTERNAL:
        for lv in LV:
            if (meth, lv) not in ran:
                continue
            for rep in (1, 2, 3):
                for case in SCEN:
                    if (meth, lv, case, rep) not in have:
                        miss.append({"level": lv, "case": case, "replicate": rep, "method": meth, "correct_share": np.nan,
                                     "mass": np.nan, "wrong_mass": np.nan, "flag": "numerical failure: no result (did not finish)"})
    e = pd.concat([e, pd.DataFrame(miss)], ignore_index=True)
    e["method"] = e.method.map(EXTERNAL)
    return e[["level", "case", "replicate", "method", "correct_share", "mass", "wrong_mass", "flag"]], dev


def ms(v: pd.Series) -> str:
    v = v.dropna()
    if v.empty:
        return "n/a"
    return f"{v.mean():.3f} ± {v.std():.3f}" if v.size > 1 else f"{v.mean():.3f}"


def main():
    t = pd.read_csv(R / "TRANSITIONS_n5000.tsv", sep="\t", low_memory=False)
    us = sm.unmatched_share(t)
    a = pd.concat([internal(), external(us)[0]], ignore_index=True)
    _, dev = external(us)
    a.to_csv(TAB / "COMPARE_ALL_long.tsv", sep="\t", index=False)
    f1 = pd.read_csv(TAB / "F1_BY_SCENARIO_per_fit.tsv", sep="\t")
    f1 = f1[f1.cost == "C1"]

    L = ["# All methods x scenarios x L0-L5 (Splatter N = 5,000; mean ± SD over 3 simulations)", "",
         "Generated by `compare_all_methods_n5000.py` (definitions in its docstring). Internal methods use cost family C1; "
         "external methods use their authors' preprocessing and settings and were run on L1-L5 only (L0: not run). "
         "Category A is matching quality; category B is rejection F1, which exists only for methods that output a "
         "rejection decision.", ""]
    best = []
    for case, title in SCEN.items():
        L += [f"## {title}", ""]
        quants = ([("correct_share", "A. Correct share on the method's support (higher is better)")] if case != "populations_disjoint" else []) + \
                 [("mass", "A. Transported mass (share of the uniform total)"),
                  ("wrong_mass", "A. Wrong-group mass (share of the uniform total; lower is better)")]
        for q, qt in quants:
            L += [f"**{qt}**", "", "| Method | " + " | ".join(LVS[v] for v in LV) + " |", "|---|" + "---|" * len(LV)]
            d = a[a.case == case]
            for meth in ORDER:
                e = d[d.method == meth]
                cells = []
                for v in LV:
                    x = e[e.level == v]
                    if x.empty:
                        cells.append("not run" if meth in EXTERNAL.values() and v == "L0_matched" else "n/a")
                    elif x[q].isna().all() and x.flag.str.startswith("numerical failure").any():
                        cells.append("numerical failure")
                    else:
                        s = ms(x[q]); nf = x.flag.str.startswith("numerical failure").sum()
                        cells.append(s + (f" ({nf}/3 failed)" if nf else ""))
                L.append(f"| {meth} | " + " | ".join(cells) + " |")
            L.append("")
            if q in ("correct_share", "wrong_mass"):
                # rows whose balanced marginals were not met (above the balanced ceiling) do not compete for "best"
                ok = ~d.flag.str.contains("above the balanced ceiling", na=False)
                g = d[ok].groupby(["level", "method"])[q].mean().dropna().reset_index()
                for v in LV:
                    gv = g[g.level == v]
                    if gv.empty:
                        continue
                    r = gv.loc[gv[q].idxmax()] if q == "correct_share" else gv.loc[gv[q].idxmin()]
                    top = gv[(gv[q] - r[q]).abs() < 0.005].method.tolist()
                    best.append({"scenario": title, "category": "A " + q, "level": LVS[v], "best": ", ".join(top), "value": round(r[q], 3)})
        # category B: rejection F1 (ConfidenceOT versions only)
        cols = {"all_shared": [("frr_source", "FRR source"), ("frr_target", "FRR target")],
                "population_lost": [("f1_source", "F1 source"), ("frr_target", "FRR target")],
                "population_emerged": [("f1_target", "F1 target"), ("frr_source", "FRR source")],
                "populations_disjoint": [("f1_source", "F1 source"), ("f1_target", "F1 target")]}[case]
        L += ["**B. Rejection (population ground truth)**", "", "| Method | Readout | " + " | ".join(LVS[v] for v in LV) + " |",
              "|---|---|" + "---|" * len(LV)]
        d = f1[f1.case == case]
        for meth in ("ConfidenceOT-BOT", "ConfidenceOT-UOT"):
            for c, lab in cols:
                e = d[d.method == meth]
                L.append(f"| {meth} | {lab} | " + " | ".join(ms(e[e.level == v][c]) for v in LV) + " |")
        L.append("| Exact BOT, BOT, UOT, WOT, moscot (3), CINEMA-OT (2) | — | " + " | ".join(["no rejection output"] * len(LV)) + " |")
        L.append("| CINEMA-OTW | — | " + " | ".join(["n/a (per-cell weights not stored)"] * len(LV)) + " |")
        L.append("")
        for v in LV:
            for c, lab in cols:
                if not c.startswith("f1"):
                    continue
                e = d[d.level == v].groupby("method")[c].mean()
                if e.notna().any():
                    top = e[(e - e.max()).abs() < 0.005].index.tolist()
                    best.append({"scenario": title, "category": "B " + lab, "level": LVS[v], "best": ", ".join(top), "value": round(e.max(), 3)})
    b = pd.DataFrame(best)
    b.to_csv(TAB / "COMPARE_ALL_best.tsv", sep="\t", index=False)
    L += ["## Best method per scenario and level", "",
          "Highest correct share / lowest wrong-group mass / highest F1; methods within 0.005 of the best are listed together; "
          "rows above the balanced ceiling (marginals not met) are excluded. "
          "A higher correct share at a lower transported mass (moscot unbalanced, UOT) means the method matched less mass, "
          "so read it with the mass table.", "",
          "| Scenario | Category | " + " | ".join(LVS[v] for v in LV) + " |", "|---|---|" + "---|" * len(LV)]
    for (s, c), d in b.groupby(["scenario", "category"], sort=False):
        d = d.set_index("level")
        L.append(f"| {s} | {c} | " + " | ".join((f"{d.loc[LVS[v], 'best']} ({d.loc[LVS[v], 'value']:.3f})" if LVS[v] in d.index else "—") for v in LV) + " |")
    # flags
    L += ["", "## Flags (secondary)", ""]
    fl = a[a.flag != ""].assign(flag=lambda d: d.flag.str.replace(r"ceiling [0-9.]+", "ceiling", regex=True)).groupby(["method", "flag"]).size().reset_index(name="rows")
    for _, r in fl.iterrows():
        L.append(f"- {r.method}: {r.flag}, {r.rows} rows")
    if not dev.empty:
        dd = dev.groupby("method").marginal_dev.agg(["median", "max"])
        for mth, r in dd.iterrows():
            L.append(f"- {EXTERNAL[mth]}: population-level marginal deviation median {r['median']:.2e}, max {r['max']:.2e}")
    ex = pd.read_csv(R / "METRICS_ext.tsv", sep="\t", low_memory=False)
    ex = ex[ex.solver.isna() | (ex.solver == ex.method)]
    sub = ex.solver_substitution.astype(str) == "True"
    L.append(f"- CINEMA-OT rows whose package Sinkhorn returned NaN and were fitted by the declared fallback: {int(sub.sum())} "
             f"({', '.join(f'{k} {v}' for k, v in ex[sub].method.value_counts().items()) or 'none'}); at the fallback's "
             f"iteration cap: {int((ex.get('substitution_cap_reached', pd.Series(dtype=str)).astype(str) == 'True').sum())}.")
    (TAB / "COMPARE_ALL.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L[-12:]))


if __name__ == "__main__":
    main()
