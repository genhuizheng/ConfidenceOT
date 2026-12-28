"""Geometry check of the moscot-aligned GPU run (user 2026-12-28). Read-only on Phase 2; no OT parameter changes.

    python p2_geom.py dump    --units UNITS.tsv --out DIR --tag P|G        (in the Phase 2 env = P, or the GPU env = G)
    python p2_geom.py compare --p DIR_P --g DIR_G --out DIR
    python p2_geom.py fit     --coords DIR_P --rows OUT_ROWS --units UNITS.tsv [--kinds cot_bot cot_uot] --device cuda

dump: per unit, the ConfidenceOT geometry exactly as wfull_min_rerun.run_task builds it (gd.coordinates for the cosine
  flag, rep_balance.weighted_coordinates -> XE, YE; gate_copy both orientations; ref / dis minima; open; local_shift or
  the global fallback -> Yf), saved with the gate records. In the Phase 2 env the coordinates are checked against the
  stored Phase 2 record (E_X_sha, E_Y_sha, open, anchors): equal means they ARE the frozen Phase 2 coordinates (Phase 2
  did not store coordinates, only their hashes).
compare: P vs G per unit: weighted coordinates before the MNN correction (XE, YE); the MNN evidence (anchor count, anchor
  target-cell overlap, shift); the correction itself (YE - Yf) and the corrected target (Yf); the full cost matrix as
  02_run_pair builds it (coordinates written as float32 by v3.fit, unit rows, squared Euclidean / median_pair_scale with
  rng seed 20260925 + 104729 x index): max |dC|, relative Frobenius norm, cost scale, and the per-cell nearest
  cross-side neighbour agreement.
fit: the unchanged p2_aligned path (moscot-aligned eps / lambda / tolerance 1e-3, run_task, unified scoring) with the
  frozen Phase 2 geometry injected (weighted_coordinates, gate_copy, local_shift return the P-env dump), so only the
  geometry source differs from the GPU-env fit.
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import json
import sys
import traceback
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import p2_run  # noqa: E402,F401  (path setup)


def unit_rows(units: Path, worklist: Path) -> list[dict]:
    u = pd.read_csv(units, sep="\t")
    w = pd.read_csv(worklist, sep="\t")
    w = w[w.kind == "cot_uot"]
    rows = []
    for _, r in u.iterrows():
        lv, rep, case = r.unit.split("__")
        m = w[(w.level == lv) & (w.replicate == int(rep[3:])) & (w.biological_case == case)]
        assert len(m) == 1, r.unit
        rows.append(dict(m.iloc[0]) | {"unit": r.unit})
    return rows


def geometry(row: dict) -> dict:
    import anndata as ad
    import gate_diag as gd
    import rep_balance as rbl
    import v3_common as v3
    man = pd.read_csv(row["manifest"]); i = int(row["index"]); r = man.iloc[i]
    S, T = ad.read_h5ad(r.source_h5ad), ad.read_h5ad(r.target_h5ad)
    seed = 20260925 + i
    _, _, cos = gd.coordinates(row["config_id"], S, T, seed, v3)
    XE, YE = rbl.weighted_coordinates(row["config_id"], S, T, seed, v3)
    shift, anchors, gf = gd.gate_copy(XE, YE)
    _, _, gs = gd.gate_copy(YE, XE)
    ref, dis = min(gf["ref"], gs["ref"]), min(gf["dis"], gs["dis"])
    is_open = bool(ref > dis and gf["obs"] > dis)
    fallback = None
    if is_open:
        fallback = anchors is None or len(anchors[0]) < 5
        Yf = YE - np.broadcast_to(np.asarray(shift, YE.dtype), YE.shape) if fallback else gd.local_shift(YE, shift, anchors)
    else:
        Yf = YE.copy()
    return {"XE": XE, "YE": YE, "Yf": Yf, "shift": np.asarray(shift), "anchors": anchors, "gf": gf, "gs": gs,
            "cos": bool(cos), "open": is_open, "global_fallback": fallback, "index": i}


def dump(units: Path, out: Path, tag: str, p2: Path) -> None:
    import fixed_cost as fc
    out.mkdir(parents=True, exist_ok=True)
    rows = unit_rows(units, p2 / "out_v1" / "WORKLIST.tsv")
    recs = []
    for row in rows:
        try:
            g = geometry(row)
            st = json.loads((Path(row["out"]) / "record.json").read_text())
            a = g["anchors"]
            np.savez(out / f"{row['unit']}.npz", XE=g["XE"], YE=g["YE"], Yf=g["Yf"], shift=g["shift"],
                     anchors_j=a[0] if a is not None else np.zeros(0, int),
                     anchors_D=a[1] if a is not None else np.zeros((0, g["XE"].shape[1])),
                     anchors_h=np.array([a[2] if a is not None else np.nan]), has_anchors=np.array([a is not None]))
            meta = {"gf": g["gf"], "gs": g["gs"], "cos": g["cos"], "open": g["open"],
                    "global_fallback": g["global_fallback"], "index": g["index"],
                    "dtype_XE": str(g["XE"].dtype), "dtype_Yf": str(g["Yf"].dtype)}
            (out / f"{row['unit']}.json").write_text(json.dumps(meta, indent=1, default=float))
            rec = {"unit": row["unit"], "tag": tag, "E_X_sha_equal_stored": fc.sha(g["XE"]) == st["E_X_sha"],
                   "E_Y_sha_equal_stored": fc.sha(g["YE"]) == st["E_Y_sha"], "open": g["open"],
                   "open_stored": st["open"], "anchors": 0 if a is None else int(len(a[0])),
                   "anchors_stored": st["anchors"],
                   "disp_norm_median": float(np.median(np.linalg.norm(g["YE"] - g["Yf"], axis=1))),
                   "disp_norm_median_stored": st["disp_norm_median"]}
        except Exception:
            rec = {"unit": row["unit"], "tag": tag, "error": traceback.format_exc()[-800:]}
        recs.append(rec)
        print(rec, flush=True)
    pd.DataFrame(recs).to_csv(out / f"DUMP_{tag}__{units.stem}.tsv", sep="\t", index=False)


def cost(X, Y, cos, index):
    from confidenceot.preprocessing import median_pair_scale
    X = np.asarray(X, np.float32).astype(np.float64); Y = np.asarray(Y, np.float32).astype(np.float64)
    if cos:
        X /= np.linalg.norm(X, axis=1, keepdims=True); Y /= np.linalg.norm(Y, axis=1, keepdims=True)
    scale = median_pair_scale(X, Y, rng=np.random.default_rng(20260925 + index * 104729))
    C = (X ** 2).sum(1)[:, None] + (Y ** 2).sum(1)[None, :] - 2 * X @ Y.T
    np.maximum(C, 0, out=C)
    return C / scale, float(scale)


def compare(dp: Path, dg: Path, out: Path, p2: Path) -> None:
    out.mkdir(parents=True, exist_ok=True)
    recs = []
    for f in sorted(dp.glob("*.npz")):
        unit = f.stem
        if not (dg / f.name).exists():
            continue
        a, b = np.load(f), np.load(dg / f.name)
        ma, mb = json.loads((dp / f"{unit}.json").read_text()), json.loads((dg / f"{unit}.json").read_text())
        rel = lambda x, y: float(np.linalg.norm(x - y) / max(np.linalg.norm(x), 1e-300))  # noqa: E731
        ja, jb = set(a["anchors_j"].tolist()), set(b["anchors_j"].tolist())
        Ca, sa = cost(a["XE"], a["Yf"], ma["cos"], ma["index"])
        Cb, sb = cost(b["XE"], b["Yf"], mb["cos"], mb["index"])
        dC = np.abs(Ca - Cb)
        st = json.loads((p2 / "out_v1" / "rows" / unit / "cot_uot" / "run.json").read_text())
        recs.append({
            "unit": unit, "open_P": ma["open"], "open_G": mb["open"],
            "XE_max_abs": float(np.abs(a["XE"] - b["XE"]).max()), "XE_rel": rel(a["XE"], b["XE"]),
            "YE_max_abs": float(np.abs(a["YE"] - b["YE"]).max()), "YE_rel": rel(a["YE"], b["YE"]),
            "anchors_P": len(ja), "anchors_G": len(jb), "anchor_cells_shared": len(ja & jb),
            "anchor_jaccard": len(ja & jb) / max(len(ja | jb), 1),
            "shift_rel": rel(a["shift"], b["shift"]),
            "correction_rel": rel(a["YE"] - a["Yf"], b["YE"] - b["Yf"]),
            "correction_max_abs": float(np.abs((a["YE"] - a["Yf"]) - (b["YE"] - b["Yf"])).max()),
            "Yf_max_abs": float(np.abs(a["Yf"] - b["Yf"]).max()), "Yf_rel": rel(a["Yf"], b["Yf"]),
            "scale_P": sa, "scale_G": sb, "scale_stored": float(st["cost_scale"]),
            "cost_max_abs": float(dC.max()), "cost_rel_frobenius": rel(Ca, Cb), "cost_mean_abs": float(dC.mean()),
            "cost_median_P": float(np.median(Ca)), "cost_median_G": float(np.median(Cb)),
            "cost_median_stored": float(st["cost_median"]),
            "nn_source_agree": float(np.mean(Ca.argmin(1) == Cb.argmin(1))),
            "nn_target_agree": float(np.mean(Ca.argmin(0) == Cb.argmin(0)))})
        print(recs[-1], flush=True)
    t = pd.DataFrame(recs)
    t.to_csv(out / "GEOMETRY_COMPARE.tsv", sep="\t", index=False)


# ------------------------------------------------------------------------------------------- fit on frozen geometry
FROZEN: dict = {}


def inject():
    import gate_diag as gd
    import rep_balance as rbl

    def weighted_coordinates(cid, S, T, seed, v3):
        return FROZEN["XE"].copy(), FROZEN["YE"].copy()

    def gate_copy(X, Y):
        if X.shape == FROZEN["XE"].shape and np.array_equal(X, FROZEN["XE"]):
            return FROZEN["shift"].copy(), FROZEN["anchors"], dict(FROZEN["gf"])
        return None, None, dict(FROZEN["gs"])

    def local_shift(Y, shift, anchors):
        return FROZEN["Yf"].copy()
    rbl.weighted_coordinates = weighted_coordinates
    gd.gate_copy = gate_copy
    gd.local_shift = local_shift


def load_frozen(dp: Path, unit: str) -> None:
    a = np.load(dp / f"{unit}.npz"); m = json.loads((dp / f"{unit}.json").read_text())
    FROZEN.clear()
    FROZEN.update(XE=a["XE"], YE=a["YE"], Yf=a["Yf"], shift=a["shift"], gf=m["gf"], gs=m["gs"],
                  anchors=(a["anchors_j"], a["anchors_D"], float(a["anchors_h"][0])) if bool(a["has_anchors"][0]) else None)


def fit(dp: Path, rows_out: Path, units: Path, kinds, device: str, p2: Path) -> None:
    import p2_aligned as pa
    dump_p = pd.concat([pd.read_csv(f, sep="\t") for f in sorted(dp.glob("DUMP_P__*.tsv"))]).set_index("unit")
    pa.DEVICE["value"] = device
    pa.patch_fit_args()
    inject()
    w = pd.read_csv(p2 / "out_aligned_v1" / "WORKLIST.tsv", sep="\t")
    for u in pd.read_csv(units, sep="\t").unit:
        d = dump_p.loc[u]
        assert d.E_X_sha_equal_stored and d.E_Y_sha_equal_stored and d.open == d.open_stored \
            and d.anchors == d.anchors_stored, f"{u}: the P-env dump is not the frozen Phase 2 geometry"
        load_frozen(dp, u)
        lv, rep, case = u.split("__")
        for kind in kinds:
            r = w[(w.level == lv) & (w.replicate == int(rep[3:])) & (w.biological_case == case) & (w.kind == kind)]
            assert len(r) == 1, (u, kind)
            row = dict(r.iloc[0]) | {"out": str(rows_out / u / kind)}
            out = Path(row["out"])
            if (out / "DONE").exists():
                continue
            if (out / "ERROR").exists():                       # keep the earlier stop for the record
                (out / "ERROR").rename(out / "ERROR_geometry_check_20261224")
            try:
                pa.run_row(row, 4)
                info = json.loads((out / "aligned.json").read_text())
                info["geometry"] = "frozen Phase 2 coordinates (P-env dump, E_X_sha / E_Y_sha equal the stored record)"
                (out / "aligned.json").write_text(json.dumps(info, indent=1))
            except Exception:
                out.mkdir(parents=True, exist_ok=True)
                (out / "ERROR").write_text(traceback.format_exc())
            print(u, kind, "DONE" if (out / "DONE").exists() else "not done", flush=True)


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("stage", choices=("dump", "compare", "fit"))
    p.add_argument("--p2", type=Path, default=Path("/scratch/10119/ghzheng/OT_project/ot_depth_benchmark_20261117/phase2_eval_20261220"))
    p.add_argument("--units", type=Path); p.add_argument("--out", type=Path); p.add_argument("--tag")
    p.add_argument("--p", type=Path); p.add_argument("--g", type=Path)
    p.add_argument("--coords", type=Path); p.add_argument("--rows", type=Path)
    p.add_argument("--kinds", nargs="*", default=["cot_bot", "cot_uot"]); p.add_argument("--device", default="cuda")
    a = p.parse_args()
    if a.stage == "dump":
        dump(a.units, a.out, a.tag, a.p2)
    elif a.stage == "compare":
        compare(a.p, a.g, a.out, a.p2)
    else:
        fit(a.coords, a.rows, a.units, a.kinds, a.device, a.p2)


if __name__ == "__main__":
    main()
