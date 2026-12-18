"""Gate-only test of a size-comparable observed-vs-null credible-MNN statistic (user 2026-12-18, option 3). No fit, no
production change; the production OT coordinates C, cell order and the MNN procedure (k = 20, 3-round credible
refinement) are frozen; X / Y / cell-id fingerprints asserted equal to stage 1 (job 1248320) before anything is computed.

    python gate_null.py worklist --out OUT --stage1 STAGE1_OUT
    python gate_null.py run --out OUT --procs 36

Statistic (per side Z in {source, target}, R = 5 label-blind draws each):
  sizes (a, b) = (floor(f nS), floor(f nT)), f = nZ / (nS + nT), so a + b <= nZ and a : b = nS : nT;
  observed  O_Z = CMNN(a random source cells, b random target cells)
  null      N_Z = CMNN(two disjoint random parts of side Z of sizes a and b)  (no batch, everything shared, the SAME
            sizes and the SAME imbalance as the observed comparison, so the k = 20 radii / density mismatch is in both)
  CMNN = the production credible-MNN refinement; recorded: covered share of each set and their min, at the production
  threshold (t = 1 x min of the two cells' 20th same-side radius) and, after the same final shift, at t = 1.5, 2, 3, 4
  (coverage profile; no t is selected). Ratio rho_Z(t) = O_Z(t) / N_Z(t).
Also the full-size production pair (a, b) = (nS, nT) profile. No group label, no clustering, no outcome is used.
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")

import argparse
import json
import sys
import time
import traceback
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gate_diag as gd  # noqa: E402
import fixed_cost as fc  # noqa: E402
import decision_diag as dd  # noqa: E402

TS = (1.0, 1.5, 2.0, 3.0, 4.0)
R = 5


def profile(A, B) -> dict:
    c = fc.credible(A, B)
    if c is None:
        return {"pairs": 0} | {f"t{t}": {"cov_a": 0.0, "cov_b": 0.0, "min": 0.0} for t in TS}
    D = B[c["j"]] - A[c["i"]]
    thr = np.minimum(c["ra"][c["i"]], c["rb"][c["j"]])
    # the shift that defined production's final credible set (production updates the shift after its last test)
    shift = np.median(D, axis=0)
    for _ in range(3):
        ok = np.linalg.norm(D - shift, axis=1) < thr
        if ok.sum() < 5:
            break
        used = shift; shift = np.median(D[ok], axis=0)
    else:  # no break: the last test used the shift before the final update
        shift = used
    u = np.linalg.norm(D - shift, axis=1) / thr
    assert np.array_equal(u < 1, c["ok"])
    o = {"pairs": int(len(u)), "u_median": float(np.median(u)), "credible_pairs": int(c["ok"].sum()), "obs_production": c["obs"]}
    for t in TS:
        m = u < t
        ca, cb = len(set(c["i"][m])) / len(A), len(set(c["j"][m])) / len(B)
        o[f"t{t}"] = {"cov_a": ca, "cov_b": cb, "min": min(ca, cb)}
    return o


def run_task(row: dict) -> None:
    out = Path(row["out"])
    if (out / "DONE").exists():
        return
    out.mkdir(parents=True, exist_ok=True)
    import anndata as ad
    import v3_common as v3
    man = pd.read_csv(row["manifest"]); i = int(row["index"]); r = man.iloc[i]
    assert str(r.pair_id) == row["pair_id"]
    S, T = ad.read_h5ad(r.source_h5ad), ad.read_h5ad(r.target_h5ad)
    t0 = time.perf_counter()
    X, Y, cos = gd.coordinates(row["config_id"], S, T, 20260925 + i, v3)
    rec = {k: row[k] for k in ("level", "replicate", "case", "pair_id", "config_id")} | {"n_source": len(X), "n_target": len(Y)}
    checks = {"X": fc.sha(X) == row["exp_X_sha"], "Y": fc.sha(Y) == row["exp_Y_sha"],
              "src_ids": dd.ids_sha(S.obs_names) == row["exp_src_ids"], "tgt_ids": dd.ids_sha(T.obs_names) == row["exp_tgt_ids"]}
    rec["frozen_checks"] = checks
    if not all(checks.values()):
        (out / "INVALID").write_text(json.dumps(checks)); (out / "record.json").write_text(json.dumps(rec, default=float))
        (out / "DONE").write_text(""); return
    nS, nT = len(X), len(Y)
    rec["full"] = profile(X, Y)
    for side, Z in (("source", X), ("target", Y)):
        f = len(Z) / (nS + nT); a, b = int(f * nS), int(f * nT)
        draws = []
        for d in range(R):
            rng = np.random.default_rng(700 + 10 * d + (0 if side == "source" else 1))
            xs = np.sort(rng.choice(nS, a, replace=False)); ys = np.sort(rng.choice(nT, b, replace=False))
            p = rng.permutation(len(Z))
            draws.append({"obs": profile(X[xs], Y[ys]), "null": profile(Z[p[:a]], Z[p[a:a + b]])})
        rec[f"matched_{side}"] = {"a": a, "b": b, "draws": draws}
    (out / "record.json").write_text(json.dumps(rec, indent=1, default=float))
    (out / "DONE").write_text(json.dumps({"seconds": round(time.perf_counter() - t0, 1)}))


def worklist(out: Path, stage1: Path) -> None:
    rows = []
    for level in dd.LEVELS:
        for rep in (1, 2, 3):
            root = gd.L5_ROOT if level.startswith("L5") else gd.L6_ROOT
            man = f"{root}/rep{rep}/{level}/manifest.csv"; m = pd.read_csv(man)
            for i, (pid, bc) in enumerate(zip(m.pair_id, m.biological_case)):
                for cid in gd.CONFIGS:
                    s1 = json.loads((stage1 / "rows" / f"{level}__rep{rep}__{bc}" / cid.replace("|", "__") / "record.json").read_text())
                    rows.append({"level": level, "replicate": rep, "pair_id": pid, "manifest": man, "index": i, "config_id": cid,
                                 "case": dd.CASES[bc], "exp_X_sha": s1["base_X_sha"], "exp_Y_sha": s1["base_Y_sha"],
                                 "exp_src_ids": s1["source_ids_sha"], "exp_tgt_ids": s1["target_ids_sha"],
                                 "out": str(out / "rows" / f"{level}__rep{rep}__{bc}" / cid.replace("|", "__"))})
    out.mkdir(parents=True, exist_ok=False)
    pd.DataFrame(rows).to_csv(out / "WORKLIST.tsv", sep="\t", index=False)
    print(len(rows), "units")


def _one(row):
    try:
        run_task(row)
    except Exception:
        out = Path(row["out"]); out.mkdir(parents=True, exist_ok=True)
        (out / "ERROR").write_text(traceback.format_exc())


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("stage", choices=("worklist", "run"))
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--stage1", type=Path)
    p.add_argument("--procs", type=int, default=36)
    a = p.parse_args()
    if a.stage == "worklist":
        worklist(a.out, a.stage1); return
    from multiprocessing import get_context
    rows = [r for r in pd.read_csv(a.out / "WORKLIST.tsv", sep="\t").to_dict("records") if not (Path(r["out"]) / "DONE").exists()]
    with get_context("spawn").Pool(a.procs, maxtasksperchild=2) as pool:
        for _ in pool.imap_unordered(_one, rows):
            pass
    print("done", sum((Path(r["out"]) / "DONE").exists() for r in rows), "of", len(rows))


if __name__ == "__main__":
    main()
