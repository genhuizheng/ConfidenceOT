"""Phase 2 benchmark (PLAN_CONFIG_SELECTION_AND_BENCHMARK_20261219.md, Step 2; user 2026-12-20) on the evaluation
replicates eval1-3 (labels rep101-103): 12 levels x 4 cases x 3 = 144 units, 11 method configurations.

    python p2_run.py worklist --data DATA --out OUT [--units L5_batch_perturb_imbalance:101:population_emerged ...]
    python p2_run.py run --out OUT --procs 36 --fit-workers 4 [--shard i --nshards n] [--kinds ...]

Row kinds (one row = one unit x kind):
  cot_uot / cot_bot  ConfidenceOT, UOT / balanced backbone, on the selected preprocessing only:
                     ranknm512-expected|none|scale|cos|pca50 + W_full + symmetric min MNN gate + local MNN correction +
                     within-side calibration = wfull_min_rerun.run_task (job 1249708, approved 2026-12-18), unchanged;
                     the balanced backbone through V3_BACKBONE=balanced (02_run_pair --backbone balanced). Saves gates,
                     the M4-E coupling, unified rows and groups.
  classical          Exact BOT (ot.emd), Entropic BOT (sinkhorn_log), Entropic UOT (log-domain KL-UOT), on the standard
                     preprocessing C2 of PLAN.md (normalize_total 1e4, log1p, 2,000 HVG seurat joint, scale max 10,
                     PCA 50 arpack seed 20260925 + manifest index, squared Euclidean / median pair cost):
                     otdb_common.coordinates(..., "C2") / cost_matrix / solve_all, exactly the S1 C2 path. No ConfidenceOT
                     preprocessing, weighting or MNN correction.
  moscot_bal, moscot_temporal, moscot_unbal, cinemaot_tutorial, cinemaot_default, wot
                     native pipelines (run_external.py functions, authors' preprocessing and settings), run in their own
                     environments by p2_native.py; per-cell mass on the common scale (WOT: pi / n).
Scoring (unified_metrics.py, frozen): ConfidenceOT effective F1 + CMR on the retained x retained block; every other
method r < 0.5 + CMR on the whole coupling. Per row: unified_per_fit.tsv, unified_groups.tsv, per-cell table, record.json,
then DONE; FAILED / ERROR / TIMEOUT are kept and listed by p2_collect.py.
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")

import argparse
import json
import subprocess
import sys
import time
import traceback
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
for p in (BENCH, BENCH / "gate_diagnosis_20261218", BENCH / "config_selection_20261219"):
    sys.path.insert(0, str(p))

SELECTED = "ranknm512-expected|none|scale|cos|pca50"
LEVELS = ["L0_matched", "L1_depth", "L2_depth_dropout", "L3_batch", "L4_batch_perturb", "L5_batch_perturb_imbalance"] + \
         [f"L6_cells{f}_{s}" for s in ("source", "target") for f in ("0p75", "0p5", "0p25")]
REPS = (101, 102, 103)
CASES = {"all_shared": "Case1_all_shared", "population_lost": "Case2_source_unmatched",
         "population_emerged": "Case2_target_unmatched", "populations_disjoint": "Case3_none_shared"}
NATIVE = ("moscot_bal", "moscot_temporal", "moscot_unbal", "cinemaot_tutorial", "cinemaot_default", "wot")
KINDS = ("cinemaot_tutorial", "classical", "wot", "cot_uot", "cot_bot", "cinemaot_default", "moscot_temporal",
         "moscot_bal", "moscot_unbal")                       # rough cost order (slowest first) for strided sharding
ENVS = {"moscot": "/scratch/10119/ghzheng/OT_project/envs/otdb_moscot/bin/python",
        "wot": "/scratch/10119/ghzheng/OT_project/envs/otdb_wot/bin/python",
        "otbench": "/scratch/10119/ghzheng/OT_project/envs/otdb_otbench/bin/python"}
ENVS = {k: os.environ.get(f"P2_ENV_{k.upper()}", v) for k, v in ENVS.items()}   # local smoke test only
ENV_OF = {"moscot_bal": "moscot", "moscot_temporal": "moscot", "moscot_unbal": "moscot", "wot": "wot",
          "cinemaot_tutorial": "otbench", "cinemaot_default": "otbench"}
NAME = {("cot_uot", "M4-E"): "ConfidenceOT-UOT", ("cot_bot", "M4-E"): "ConfidenceOT-BOT",
        ("cot_uot", "M4-R"): "ConfidenceOT-UOT (M4-R, diagnostic)", ("cot_bot", "M4-R"): "ConfidenceOT-BOT (M4-R, diagnostic)",
        ("classical", "emd"): "Exact BOT", ("classical", "sinkhorn"): "Entropic BOT", ("classical", "uot"): "Entropic UOT",
        ("moscot_bal", ""): "moscot balanced", ("moscot_temporal", ""): "moscot temporal",
        ("moscot_unbal", ""): "moscot unbalanced", ("cinemaot_tutorial", ""): "CINEMA-OT tutorial",
        ("cinemaot_default", ""): "CINEMA-OT default", ("wot", ""): "WOT"}
BALANCED = {"Exact BOT", "Entropic BOT", "moscot balanced", "moscot temporal", "CINEMA-OT tutorial", "CINEMA-OT default"}
NATIVE_TIMEOUT = 12 * 3600       # a native row that runs longer is recorded as "did not finish (12 h)", as before


# ---------------------------------------------------------------------------------------------------------- worklist
def worklist(data: Path, out: Path, units: list[str] | None, reps=REPS, l6_data: Path | None = None) -> None:
    """--units LEVEL:REP:CASE restricts the units (the pre-submission check runs selection units, --reps 1, with the
    L6 folders under --l6-data); the evaluation worklist uses every unit of eval1-3 (labels 101-103)."""
    want = None if not units else {tuple(u.split(":")) for u in units}
    rows = []
    for kind in KINDS:
        for level in LEVELS:
            for rep in reps:
                if want is not None and not any(level == u[0] and str(rep) == u[1] for u in want):
                    continue
                root = l6_data if (l6_data is not None and level.startswith("L6")) else data
                man = root / "conditions" / "N5000" / f"rep{rep}" / level / "manifest.csv"
                m = pd.read_csv(man)
                assert sorted(m.biological_case) == sorted(CASES), (man, m.biological_case.tolist())
                for i, (pid, bc) in enumerate(zip(m.pair_id, m.biological_case)):
                    if want is not None and (level, str(rep), bc) not in want:
                        continue
                    unit = f"{level}__rep{rep}__{bc}"
                    rows.append({"kind": kind, "level": level, "replicate": rep, "pair_id": pid, "biological_case": bc,
                                 "case": CASES[bc], "manifest": str(man), "index": i,
                                 "config_id": SELECTED if kind.startswith("cot") else "C2" if kind == "classical" else "native",
                                 "truth": str(man.parent / pid / "truth" / "population_truth.tsv"),
                                 "source": m.source_h5ad.iloc[i], "target": m.target_h5ad.iloc[i],
                                 "out": str(out / "rows" / unit / kind)})
    out.mkdir(parents=True, exist_ok=False)
    w = pd.DataFrame(rows)
    assert w.out.is_unique
    w.to_csv(out / "WORKLIST.tsv", sep="\t", index=False)
    (out / "FROZEN_CONFIG.json").write_text(json.dumps({
        "plan": "PLAN_CONFIG_SELECTION_AND_BENCHMARK_20261219.md Step 2 (user 2026-12-20)", "data": str(data),
        "confidenceot": {"config": SELECTED, "fit": "wfull_min_rerun.run_task (W_full + symmetric min gate + local "
                         "correction + within-side calibration)", "backbones": ["uot", "balanced"]},
        "classical": "C2 standard preprocessing (otdb_common.c2_coordinates), solvers emd / sinkhorn_log / KL-UOT",
        "native": list(NATIVE), "metrics": "unified_metrics.py (effective F1 for ConfidenceOT, r < 0.5 otherwise; CMR)",
        "rows": len(w), "units": int(w.drop_duplicates(["level", "replicate", "biological_case"]).shape[0])}, indent=1))
    print(len(w), "rows")


# -------------------------------------------------------------------------------------------------------------- rows
def truth_frames(S, T, truth_path):
    truth = pd.read_csv(truth_path, sep="\t").set_index(["side", "observation_id"])
    out = []
    for side, A in (("source", S), ("target", T)):
        t = truth.loc[[(side, x) for x in A.obs_names]]
        assert (t.group.astype(str).to_numpy() == A.obs.group.astype(str).to_numpy()).all()
        out.append(pd.DataFrame({"observation_id": list(A.obs_names), "group": A.obs.group.astype(str).to_numpy(),
                                 "should_reject": t.should_reject.to_numpy(bool)}))
    return out


def group_mass(Pc, gs, gt) -> pd.DataFrame:
    return pd.DataFrame(Pc, index=gs, columns=gt).T.groupby(level=0).sum().T.groupby(level=0).sum()


def score_mass(row, method, src, tgt, Pc_or_M, out, tag, extra) -> tuple[list[dict], pd.DataFrame, pd.DataFrame]:
    """Gate-free method: per-cell relative mass r (common scale), rejected = r < 0.5; CMR on the whole coupling."""
    import unified_metrics as um
    key = {"level": row["level"], "replicate": int(row["replicate"]), "case": um.case_key(row["case"]),
           "pair_id": row["pair_id"], "config_id": row["config_id"], "kind": row["kind"], "method": method,
           "decision": "r < 0.5", "mass_support": "whole coupling"}
    r, g = um.evaluate(row["case"], src, tgt, Pc_or_M, key, gated=False)
    r = [x | extra for x in r]
    cells = pd.concat([src.assign(side="source"), tgt.assign(side="target")], ignore_index=True).assign(method=method)
    return r, g.assign(method=method) if len(g) else g, cells


def flags_for(method, total, cs_row, ceiling, extra) -> str:
    """The Figure 2 flags (compare_all_methods_n5000.py), unchanged: moscot's converged flag; a balanced plan whose
    total is not 1 (|total - 1| > 1e-3) or whose correct-group mass share is above sum_g min(a_g, b_g) + 1e-3
    (marginals not met); the CINEMA-OT fallback at its iteration cap (kept, flagged)."""
    f = []
    if str(extra.get("converged", True)) == "False":
        f.append("not converged (moscot flag)")
    if str(extra.get("substitution_cap_reached", False)) == "True":
        f.append("fallback solver at its iteration cap")
    if method in BALANCED and np.isfinite(total) and abs(total - 1) > 1e-3:
        f.append(f"transported mass {total:.3g} (marginals not met)")
    if method in BALANCED and np.isfinite(cs_row) and cs_row > ceiling + 1e-3:
        f.append(f"correct share above the balanced ceiling {ceiling:.3f} (marginals not met)")
    return "; ".join(f)


def mass_rows(row, method, P, src, tgt, out, extra):
    """P on the common scale (a_i = 1/n, b_j = 1/m)."""
    n, m = P.shape
    src = src.assign(mass=P.sum(1) * n); tgt = tgt.assign(mass=P.sum(0) * m)
    src["rejected"] = src.mass < 0.5; tgt["rejected"] = tgt.mass < 0.5
    M = group_mass(P, src.group.to_numpy(), tgt.group.to_numpy())
    total = float(P.sum())
    same = float(sum(M.loc[g, g] for g in M.index if g in M.columns))
    a = src.group.value_counts(normalize=True); b = tgt.group.value_counts(normalize=True)
    ceiling = float(pd.concat([a, b], axis=1).fillna(0).min(1).sum())
    fl = flags_for(method, total, same / total if total > 0 else np.nan, ceiling, extra)
    ext = {"transported_mass_total": total, "correct_share": same / total if total > 0 else np.nan,
           "balanced_ceiling": ceiling, "flag": fl}
    r, g, cells = score_mass(row, method, src, tgt, M, out, method, ext)
    return r, g, cells, M


def run_cot(row: dict, fit_workers: int) -> None:
    import wfull_min_rerun as wm
    os.environ["V3_BACKBONE"] = "balanced" if row["kind"] == "cot_bot" else "uot"
    wm.run_task(row, fit_workers)
    out = Path(row["out"])
    if (out / "DONE").exists():
        u = pd.read_csv(out / "unified_per_fit.tsv", sep="\t")
        u.insert(0, "kind", row["kind"])
        u["method"] = [NAME[(row["kind"], x)] for x in u.method]
        u["flag"] = ""
        u.to_csv(out / "unified_per_fit.tsv", sep="\t", index=False)
        g = pd.read_csv(out / "unified_groups.tsv", sep="\t")
        if "method" in g:
            g["method"] = [NAME[(row["kind"], x)] for x in g.method]
        g.to_csv(out / "unified_groups.tsv", sep="\t", index=False)
        rec = json.loads((out / "record.json").read_text()); rec["backbone_env"] = os.environ["V3_BACKBONE"]
        (out / "record.json").write_text(json.dumps(rec, indent=1, default=float))


def run_classical(row: dict) -> None:
    import anndata as ad
    import otdb_common as oc
    out = Path(row["out"]); t0 = time.perf_counter()
    S, T = ad.read_h5ad(row["source"]), ad.read_h5ad(row["target"])
    src, tgt = truth_frames(S, T, row["truth"])
    i = int(row["index"])
    X, Y, _, cos = oc.coordinates(S, T, 20260925 + i, "C2")
    C, Xc, Yc, scale, rng = oc.cost_matrix(X, Y, cos, i)
    rec = {"cost": "C2", "pca_seed": 20260925 + i, "median_scale": float(scale), "n_source": len(X), "n_target": len(Y),
           "seconds_embed": round(time.perf_counter() - t0, 1), "solvers": {}}
    rows, groups, cells, ok = [], [], [], True
    for s in ("emd", "sinkhorn", "uot"):
        t1 = time.perf_counter()
        res = oc.solve_all(C, solvers=(s,))[s]
        method = NAME[("classical", s)]
        info = {"seconds": round(time.perf_counter() - t1, 1)}
        if "error" in res or not np.isfinite(res["coupling"]).all():
            info["error"] = res.get("error", "non-finite coupling"); ok = False
            rows.append({"level": row["level"], "replicate": int(row["replicate"]), "case": row["case"], "kind": "classical",
                         "method": method, "status": "failed: " + info["error"], "flag": "numerical failure"})
        else:
            info["marginal_error"] = res.get("marginal_error", np.nan)
            r, g, c, M = mass_rows(row, method, np.asarray(res["coupling"], np.float64), src, tgt, out, {})
            rows += r; groups.append(g); cells.append(c)
            M.to_csv(out / f"group_mass_{s}.tsv", sep="\t")
        rec["solvers"][s] = info
    write_outputs(out, rows, groups, cells, rec, ok)


def run_native(row: dict) -> None:
    out = Path(row["out"]); t0 = time.perf_counter()
    kind = row["kind"]
    cmd = [ENVS[ENV_OF[kind]], "-I", str(HERE / "p2_native.py"), "--kind", kind, "--source", row["source"],
           "--target", row["target"], "--truth", row["truth"], "--out", str(out)]
    env = {**os.environ, "PYTHONNOUSERSITE": "1"}
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, env=env, timeout=NATIVE_TIMEOUT)
        (out / "native.log").write_text((r.stdout + r.stderr)[-20000:])
        code = r.returncode
    except subprocess.TimeoutExpired:
        (out / "TIMEOUT").write_text(json.dumps({"seconds": NATIVE_TIMEOUT}))
        return
    if code != 0 or not (out / "cell_mass.tsv.gz").exists():
        (out / "FAILED").write_text(json.dumps({"exit": code}))
        return
    import anndata as ad
    S, T = ad.read_h5ad(row["source"], backed="r"), ad.read_h5ad(row["target"], backed="r")
    src, tgt = truth_frames(S, T, row["truth"])
    cm = pd.read_csv(out / "cell_mass.tsv.gz", sep="\t")
    for side, d in (("source", src), ("target", tgt)):
        c = cm[cm.side == side]
        assert list(c.observation_id) == list(d.observation_id)
        d["mass"] = c.mass.to_numpy(float); d["rejected"] = d.mass < 0.5
    M = pd.read_csv(out / "group_mass_common.tsv", sep="\t", index_col=0)
    M.columns = M.columns.astype(str); M.index = M.index.astype(str)
    extra = json.loads((out / "native.json").read_text())
    method = NAME[(kind, "")]
    total = float(M.values.sum())
    same = float(sum(M.loc[g, g] for g in M.index if g in M.columns))
    a = src.group.value_counts(normalize=True); b = tgt.group.value_counts(normalize=True)
    ceiling = float(pd.concat([a, b], axis=1).fillna(0).min(1).sum())
    fl = flags_for(method, total, same / total if total > 0 else np.nan, ceiling, extra)
    ext = {"transported_mass_total": total, "correct_share": same / total if total > 0 else np.nan, "balanced_ceiling": ceiling,
           "flag": fl}
    r, g, c = score_mass(row, method, src, tgt, M, out, method, ext)
    rec = {"native": extra, "seconds_total": round(time.perf_counter() - t0, 1)}
    write_outputs(out, r, [g], [c], rec, True, cell_file=False)


def write_outputs(out, rows, groups, cells, rec, ok, cell_file=True):
    pd.DataFrame(rows).to_csv(out / "unified_per_fit.tsv", sep="\t", index=False)
    g = [x for x in groups if len(x)]
    if g:
        pd.concat(g, ignore_index=True).to_csv(out / "unified_groups.tsv", sep="\t", index=False)
    if cell_file and cells:
        pd.concat(cells, ignore_index=True).to_csv(out / "cell_mass.tsv.gz", sep="\t", index=False)
    (out / "record.json").write_text(json.dumps(rec, indent=1, default=float))
    (out / ("DONE" if ok else "FAILED")).write_text(json.dumps({"ok": ok}))


def run_task(row: dict, fit_workers: int) -> None:
    out = Path(row["out"])
    if any((out / f).exists() for f in ("DONE", "FAILED", "TIMEOUT")):
        return
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()
    if row["kind"].startswith("cot"):
        run_cot(row, fit_workers)
    elif row["kind"] == "classical":
        run_classical(row)
    else:
        run_native(row)
    (out / "seconds.txt").write_text(f"{time.perf_counter() - t0:.1f}\n")


def _one(args):
    row, fw = args
    try:
        run_task(row, fw)
    except Exception:
        out = Path(row["out"]); out.mkdir(parents=True, exist_ok=True)
        (out / "ERROR").write_text(traceback.format_exc())


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("stage", choices=("worklist", "run"))
    p.add_argument("--data", type=Path)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--units", nargs="*")
    p.add_argument("--procs", type=int, default=36)
    p.add_argument("--fit-workers", type=int, default=4)
    p.add_argument("--shard", type=int, default=0)
    p.add_argument("--nshards", type=int, default=1)
    p.add_argument("--kinds", nargs="*")
    p.add_argument("--reps", type=int, nargs="*", default=list(REPS))
    p.add_argument("--l6-data", type=Path)
    a = p.parse_args()
    if a.stage == "worklist":
        worklist(a.data, a.out, a.units, tuple(a.reps), a.l6_data); return
    from multiprocessing import get_context
    rows = pd.read_csv(a.out / "WORKLIST.tsv", sep="\t").to_dict("records")[a.shard::a.nshards]
    if a.kinds:
        rows = [r for r in rows if r["kind"] in set(a.kinds)]
    rows = [r for r in rows if not any((Path(r["out"]) / f).exists() for f in ("DONE", "FAILED", "TIMEOUT"))]
    print(f"shard {a.shard}/{a.nshards}: {len(rows)} rows to run", flush=True)
    with get_context("spawn").Pool(a.procs, maxtasksperchild=4) as pool:
        for _ in pool.imap_unordered(_one, [(r, a.fit_workers) for r in rows]):
            pass
    print("done", sum((Path(r["out"]) / "DONE").exists() for r in rows), "of", len(rows), flush=True)


if __name__ == "__main__":
    main()
