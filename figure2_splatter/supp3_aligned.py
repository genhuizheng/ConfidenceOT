"""Supplementary Figure 3: ConfidenceOT solver-parameter sensitivity (user 2026-12-23). Called by fig2_set_20261223.py
with --aligned; plotting and table assembly only.

Arms (same preprocessing, W_full + min MNN gate, M4-E, calibration procedure; N = 5000, replicates 101-103):
  ConfidenceOT-BOT default          eps 0.1                       (Phase 2, EFF_per_fit)
  ConfidenceOT-UOT default          eps 0.1, lambda 1             (Phase 2, EFF_per_fit)
  ConfidenceOT-BOT moscot-aligned   eps 1e-3 mean(C)              (p2_aligned.py rows, tolerance 1e-3)
  ConfidenceOT-UOT moscot-aligned   eps 1e-2 mean(C), lambda 0.19 mean(C)
Readouts per fit, from each row's unified_per_fit.tsv (the frozen unified evaluator):
  FRR (Case 1, pooled over both sides), Rejection F1 per side (effective rule), Matching accuracy = TP_m / M_eval with
  TP_m = cmr_numerator (sum_S min(M_gg, A_g, B_g) on the retained x retained block) and M_eval =
  transported_mass_common_scale (the block's mass; 0 -> N/A).
The same per-row reader is first run on the Phase 2 default rows and must reproduce EFF_per_fit exactly.
  a Case 1 FRR  b Case 2a lost F1 (source)  c Case 2b emerged F1 (target)  d / e Case 3 source / target F1
  f-h Matching accuracy, Case 1 / 2a / 2b; all 12 settings; mean +- s.d.; dots = replicates.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

ARMS = ["ConfidenceOT-BOT default", "ConfidenceOT-UOT default",
        "ConfidenceOT-BOT moscot-aligned", "ConfidenceOT-UOT moscot-aligned"]
COLOURS = {"ConfidenceOT-BOT default": "#C0392B", "ConfidenceOT-UOT default": "#C0392B",
           "ConfidenceOT-BOT moscot-aligned": "#5B2C6F", "ConfidenceOT-UOT moscot-aligned": "#5B2C6F"}
HATCHED = {"ConfidenceOT-BOT default", "ConfidenceOT-BOT moscot-aligned"}
KIND_OF = {"cot_bot": "BOT", "cot_uot": "UOT"}


def read_rows(rows: Path, kinds=("cot_bot", "cot_uot")) -> pd.DataFrame:
    out = []
    for d in sorted(rows.glob("*/cot_*")):
        if d.name not in kinds:
            continue
        lv, rep, case = d.parent.name.split("__")
        rec = {"level": lv, "replicate": int(rep.replace("rep", "")), "case": case, "kind": d.name,
               "status": "DONE" if (d / "DONE").exists() else next((f for f in ("FAILED", "ERROR", "TIMEOUT")
                                                                   if (d / f).exists()), "missing")}
        if (d / "aligned.json").exists():
            a = json.loads((d / "aligned.json").read_text())
            rec |= {"epsilon": a["epsilon"], "lambda": a["lambda"], "tolerance": a["tolerance"], "device": a["device"],
                    "cost_mean": a["cost_mean"], "cost_median_rel_diff": a.get("cost_median_rel_diff")}
        if rec["status"] == "DONE":
            u = pd.read_csv(d / "unified_per_fit.tsv", sep="\t")
            u = u[u.method.str.contains("M4-R") == False]                                   # noqa: E712
            f1 = u[u.metric == "F1"].set_index("side"); cmr = u[u.metric == "CMR"].iloc[0]
            for s in ("source", "target"):
                rec |= {f"rejection_f1_{s}": f1.loc[s, "f1"], f"frr_{s}": f1.loc[s, "frr"],
                        f"fp_{s}": f1.loc[s, "fp"], f"tn_{s}": f1.loc[s, "tn"]}
            neg = rec["fp_source"] + rec["tn_source"] + rec["fp_target"] + rec["tn_target"]
            rec["frr_pooled"] = (rec["fp_source"] + rec["fp_target"]) / neg if neg else np.nan
            m = float(cmr.transported_mass_common_scale)
            rec |= {"TP_m": float(cmr.cmr_numerator), "M_eval": m,
                    "matching_accuracy": float(cmr.cmr_numerator) / m if m > 0 else np.nan}
            pm = pd.read_csv(d / "pair_metrics.csv"); pm = pm[pm.method == "M4-E"].iloc[0]
            rec |= {"outer_converged": bool(pm.outer_converged), "inner_converged": bool(pm.inner_converged),
                    "calibration_m4e_inference_valid": bool(pm.calibration_m4e_inference_valid),
                    "rejection_cost": json.loads((d / "run.json").read_text())["rejection_cost"]}
        out.append(rec)
    return pd.DataFrame(out)


def validate_reader(default_rows: Path, eff: pd.DataFrame) -> None:
    """The reader on the Phase 2 default rows must reproduce the frozen EFF_per_fit values."""
    t = read_rows(default_rows)
    assert len(t) == 288 and (t.status == "DONE").all()
    t["method"] = t.kind.map({"cot_bot": "ConfidenceOT-BOT", "cot_uot": "ConfidenceOT-UOT"})
    m = t.merge(eff, on=["level", "replicate", "case", "method"], suffixes=("", "_eff"), validate="one_to_one")
    for a, b in (("frr_pooled", "frr_pooled_eff"), ("rejection_f1_source", "rejection_f1_source_eff"),
                 ("rejection_f1_target", "rejection_f1_target_eff"), ("matching_accuracy", "mass_precision")):
        x, y = m[a].astype(float), m[b].astype(float)
        assert ((x.isna() == y.isna()) & ((x - y).abs().fillna(0) < 1e-12)).all(), a


def per_fit(eff_dir: Path, default_rows: Path, aligned_rows: Path) -> pd.DataFrame:
    eff = pd.read_csv(eff_dir / "EFF_per_fit.tsv", sep="\t")
    validate_reader(default_rows, eff)
    d = eff[eff.method.isin(["ConfidenceOT-BOT", "ConfidenceOT-UOT"])].copy()
    d["arm"] = d.method + " default"
    # Supplementary Figure 3's Matching accuracy is the capacity-adjusted TP_m / M_eval (EFF mass_precision), not the
    # uncapped EFF matching_accuracy column
    d = d.drop(columns="matching_accuracy").rename(columns={"mass_precision": "matching_accuracy"})
    d["status"] = "DONE"; d["epsilon"] = 0.1; d["lambda"] = np.where(d.method == "ConfidenceOT-UOT", 1.0, np.nan)
    d["tolerance"] = 1e-4
    al = read_rows(aligned_rows)
    al["arm"] = al.kind.map({"cot_bot": "ConfidenceOT-BOT moscot-aligned", "cot_uot": "ConfidenceOT-UOT moscot-aligned"})
    cols = ["arm", "level", "replicate", "case", "status", "epsilon", "lambda", "tolerance", "frr_pooled",
            "rejection_f1_source", "rejection_f1_target", "matching_accuracy"]
    extra = [c for c in al.columns if c not in cols]
    return pd.concat([d[cols], al.reindex(columns=cols + extra)], ignore_index=True)


READOUTS = [("all_shared", "frr_pooled", "Case 1, fully shared populations: false rejection rate (both sides)", "FRR"),
            ("population_lost", "rejection_f1_source", "Case 2a, population lost: Rejection F1 (source)", "Rejection F1"),
            ("population_emerged", "rejection_f1_target", "Case 2b, population emerged: Rejection F1 (target)",
             "Rejection F1"),
            ("populations_disjoint", "rejection_f1_source", "Case 3, completely disjoint: Rejection F1 (source)",
             "Rejection F1"),
            ("populations_disjoint", "rejection_f1_target", "Case 3, completely disjoint: Rejection F1 (target)",
             "Rejection F1"),
            ("all_shared", "matching_accuracy", "Case 1: Matching accuracy (mass-based, capacity-adjusted)", "Accuracy"),
            ("population_lost", "matching_accuracy", "Case 2a: Matching accuracy (mass-based, capacity-adjusted)",
             "Accuracy"),
            ("population_emerged", "matching_accuracy", "Case 2b: Matching accuracy (mass-based, capacity-adjusted)",
             "Accuracy")]


def summary(P: pd.DataFrame, case: str, col: str) -> pd.DataFrame:
    rows = []
    for (arm, lv), g in P[P.case == case].groupby(["arm", "level"]):
        v = g.sort_values("replicate")[col].astype(float)
        ok = v.notna()
        rows.append({"method": arm, "level": lv, "replicates": len(g), "done": int((g.status == "DONE").sum()),
                     "defined_replicates": int(ok.sum()), "mean_defined": v[ok].mean() if ok.any() else np.nan,
                     "sd_defined": v[ok].std() if ok.sum() >= 2 else np.nan, "values": list(v.to_numpy())})
    return pd.DataFrame(rows).set_index(["level", "method"])


def draw(fs, f2, OUT: Path, SRC: Path, eff_dir: Path, default_rows: Path, aligned_rows: Path) -> None:
    P = per_fit(eff_dir, default_rows, aligned_rows)
    P.to_csv(SRC / "SuppFig3_parameter_sensitivity_per_fit.tsv", sep="\t", index=False)
    PH, key_h = 1.08, 0.42
    H = key_h + 0.10 + len(READOUTS) * PH + 0.10
    sh = fs.Sheet(7.2, H, "SupplementaryFigure3_parameter_sensitivity")
    kax = sh.ax(0, H - key_h - 0.02, 7.2, key_h); kax.set_xlim(0, 7.2); kax.set_ylim(0, key_h); fs.blank(kax)
    for i, arm in enumerate(ARMS):
        x = 0.30 + i * 1.72
        kax.add_patch(Rectangle(
            (x, key_h - 0.20), 0.18, 0.10, fc="white" if arm in HATCHED else COLOURS[arm], ec=COLOURS[arm], lw=0.6,
            hatch="//////" if arm in HATCHED else None))
        kax.text(x + 0.24, key_h - 0.15, arm.replace("ConfidenceOT-", "CoT-"), fontsize=fs.FS_LEGEND, va="center",
                 color=fs.INK)
    kax.errorbar(0.39, 0.10, yerr=0.05, color=fs.INK, lw=0.45, capsize=0.8)
    kax.text(0.54, 0.10, "mean ± s.d. over defined replicates", fontsize=fs.FS_LEGEND, va="center", color=fs.INK)
    kax.plot(3.2, 0.10, marker="o", ms=1.6, mfc=fs.INK, mec="none", ls="none")
    kax.text(3.27, 0.10, "replicate", fontsize=fs.FS_LEGEND, va="center", color=fs.INK)
    kax.plot(4.3, 0.10, marker="x", ms=2.6, mew=0.7, color=fs.INK, ls="none")
    kax.text(4.4, 0.10, "N/A or not run in every replicate", fontsize=fs.FS_LEGEND, va="center", color=fs.INK)
    y = H - key_h - 0.15
    nm, gw = len(ARMS), 0.80
    w = gw / nm
    summ = []
    for letter, (case, col, title, ylab) in zip("abcdefgh", READOUTS):
        y -= PH
        d = summary(P, case, col)
        summ.append(d.reset_index().assign(readout=title, column=col, case=case).drop(columns="values"))
        sh.panel(letter, 0.0, y, 7.2, y + PH, title)
        ax = sh.ax(0.50, y + 0.26, 6.62, PH - 0.46); fs.tidy(ax)
        for i, lv in enumerate(f2.LV):
            for j, arm in enumerate(ARMS):
                x = i + (j - (nm - 1) / 2) * w
                if (lv, arm) not in d.index or d.loc[(lv, arm)].defined_replicates == 0:
                    ax.plot(x, 0.035, marker="x", ms=2.6, mew=0.7, color=COLOURS[arm], ls="none", clip_on=False)
                    continue
                r = d.loc[(lv, arm)]
                hat = arm in HATCHED
                ax.bar(x, r.mean_defined, w * 0.92, color="white" if hat else COLOURS[arm], edgecolor=COLOURS[arm],
                       lw=0.6, hatch="//////" if hat else None, zorder=2)
                if pd.notna(r.sd_defined) and r.sd_defined > 0:
                    ax.errorbar(x, r.mean_defined, yerr=r.sd_defined, color=fs.INK, lw=0.45, capsize=0.8, zorder=3)
                vals = [v for v in r["values"] if pd.notna(v)]
                ax.plot([x] * len(vals), vals, ls="none", marker="o", ms=1.1, mfc=fs.INK, mec="none", zorder=4,
                        clip_on=False)
        ax.set_xticks(range(len(f2.LV))); ax.set_xticklabels([f2.LVS[v] for v in f2.LV], fontsize=fs.FS_TICK - 0.8)
        ax.set_xlim(-0.5, len(f2.LV) - 0.5); ax.set_ylim(0, 1.05); ax.set_yticks(np.linspace(0, 1, 5))
        ax.set_ylabel(ylab, labelpad=2)
        for i in range(1, len(f2.LV)):
            major = i == 6 or f2.LV[i] == "L6_cells0p75_target"
            ax.axvline(i - 0.5, color=fs.INK if major else fs.GUIDE, lw=0.6 if major else 0.5, zorder=0)
    pd.concat(summ).to_csv(SRC / "SuppFig3_parameter_sensitivity_summary.tsv", sep="\t", index=False)
    sh.save(OUT)
