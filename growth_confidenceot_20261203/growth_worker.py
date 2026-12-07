"""Growth-aware ConfidenceOT (A-D, growth_confidenceot.py) on the CRISPR lineage units, as a v3-grid worker on TACC.

User 2026-12-03: run A-D on the CRISPR lineage units only (KP-Tracer + Quinn, the lineage factorial's UNITS.tsv, 113
units), keys l5best (ranknm256-midrank|none, config scale|cos|pca50) and logcpm_pca (logcpm|none, noscale|sqeuc|pca30);
WOT's own gene lists ('Cell.cycle', 'Apoptosis' of the WOT tutorial's gene_sets.gmx); WOT's package defaults for the
birth / death curves; dt = 1 (the snapshot units have no real time, so g = exp(beta - delta) with the curves' own unit).

Nothing in src/, realdata_benchmark/ or cancer_metastasis/ is edited. This file:
  - imports realdata_benchmark/v3_grid/worker.py and runs its main() (worklist, claims, slots, markers unchanged), with
    worker.run_row replaced by run_row() below;
  - loads cancer_metastasis/02_run_pair.py privately and replaces the name ConfidenceOT in that module only by
    GrowthCOT. The calibration (confidenceot.calibration, its own ConfidenceOT) is untouched, so the rejection cost is
    the production one in every arm.

    --mode abc   the worklist root (e.g. $base/baseline) gets the production fit unchanged (GrowthCOT.fit returns the
                 baseline result: a sanity check against the 2026-11-23 rna rows). On the M4-E fit it also runs, on the
                 same cost and rejection cost:
                   A  fit_A(cost, g)                 growth prior in the source marginal
                   B  fit_B(cost, g, rounds=2)       WOT's growth iterations (3 fits in all, shrink 1)
                   C  fit_C(cost, g)                 production gate, growth only in the refit on the retained endpoints
                 written to $base/{A,B,C}/rows/<unit>/<key>/<config>/ in the layout 10_score_arms.py and
                 20_cot_clade_flow.py read (cell_confidence.csv.gz, coupling_m4e.npz) plus growth.npz / growth.json.
    --mode d     the worklist root (e.g. $base/D): the proliferation and apoptosis scores regressed out of the corrected
                 joint coordinates (regress_out, no cell removed) before the fit; the within-side null calibrates the
                 new cost; every fit (M4-E and M4-R) takes g in the source marginal. Output in the standard v3 layout.

Growth per unit: counts of source + target together -> log1p(counts per 10,000) -> WOT mean_z_score of each set
(signature_score: z over the unit's cells, zero-sd genes 0, clip +-5, mean) -> beta = WOT_BIRTH(Cell.cycle),
delta = WOT_DEATH(Apoptosis) -> g = exp(beta - delta), source cells only. Symbols are matched case-insensitively (WOT's
lists are mouse symbols; Quinn is human). A set with fewer than 5 matched genes fails the row (reported, not patched).
Per row OUT/growth_cells.csv.gz keeps every cell's scores, rates and g; growth.json the matched gene counts.

    python growth_confidenceot_20261203/growth_worker.py --mode abc|d --gene-sets FILE [worker.py arguments]
"""

from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import importlib.util
import json
import shutil
import sys
import time
import traceback
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
sys.path[:0] = [str(REPO / "realdata_benchmark" / "v3_grid"), str(HERE), str(REPO / "src")]

import worker as W  # noqa: E402  (imports v3_common, sets its sys.path)
import growth_confidenceot as G  # noqa: E402
from confidenceot import ConfidenceOT  # noqa: E402

v3 = W.v3
MODE: str | None = None
SETS: dict[str, list[str]] = {}
PROLIF, APOP = "Cell.cycle", "Apoptosis"
CUR: dict = {}          # the configuration being fitted: g, ids, the arm directories
B_ROUNDS, B_SHRINK = 2, 1.0
ARMS = ("A", "B", "C")


# ---------------------------------------------------------------- gene sets
def read_gene_sets(path: Path) -> dict[str, list[str]]:
    """GMX (one set per column: name, description, genes) or GMT (one set per line: name, description, genes)."""
    out: dict[str, list[str]] = {}
    if path.suffix.lower() == ".gmt":
        for line in path.read_text().splitlines():
            f = line.rstrip("\n").split("\t")
            if len(f) > 2:
                out[f[0]] = [g for g in f[2:] if g]
        return out
    t = pd.read_csv(path, sep="\t", header=None, dtype=str, keep_default_na=False)
    for j in range(t.shape[1]):
        col = [x.strip() for x in t.iloc[:, j].tolist()]
        if col[0]:
            out[col[0]] = [g for g in col[2:] if g]
    return out


# ---------------------------------------------------------------- growth of one unit
def unit_growth(S, T) -> tuple[pd.DataFrame, dict]:
    """Scores, rates and g for every cell of the unit (source and target scored together, g used for the source)."""
    import scipy.sparse as sp
    genes = np.asarray(S.var_names.astype(str))
    if not np.array_equal(genes, np.asarray(T.var_names.astype(str))):
        raise SystemExit("source and target genes differ; the scores need one gene axis")
    X = sp.vstack([sp.csr_matrix(S.X), sp.csr_matrix(T.X)], format="csr").astype(np.float64)
    depth = np.asarray(X.sum(axis=1)).ravel()
    if np.any(depth <= 0):
        raise SystemExit(f"{int((depth <= 0).sum())} cells with zero counts")
    # Gene-set matching is by symbol. Quinn's loaded sides carry Ensembl ids as var_names and the symbol in
    # var['gene_symbol'] (2026-12-06: every Quinn row had failed with 0 genes matched); KP's var_names are symbols.
    sym = genes
    if "gene_symbol" in S.var.columns:
        sym = np.asarray(S.var["gene_symbol"].astype(str)).astype(str)
        if not np.array_equal(sym, np.asarray(T.var["gene_symbol"].astype(str)).astype(str)):
            raise SystemExit("source and target gene symbols differ")
    up = np.char.upper(sym.astype(str))
    rec, cols = {"gene_key": "var.gene_symbol" if sym is not genes else "var_names"}, {}
    for name in (PROLIF, APOP):
        want = {g.upper() for g in SETS[name]}
        idx = np.flatnonzero(np.isin(up, list(want)))
        rec[f"{name}_genes_in_set"] = len(want); rec[f"{name}_genes_matched"] = int(len(idx))
        sub = X[:, idx].toarray() if len(idx) else np.zeros((X.shape[0], 0))
        log = np.log1p(sub / depth[:, None] * 1e4)
        cols[name] = G.signature_score(log, list(up[idx]), list(up[idx]))  # raises below 5 genes
    beta, delta = G.WOT_BIRTH(cols[PROLIF]), G.WOT_DEATH(cols[APOP])
    n = S.n_obs
    side = np.r_[np.repeat("source", n), np.repeat("target", T.n_obs)]
    ids = np.r_[np.asarray(S.obs_names.astype(str)), np.asarray(T.obs_names.astype(str))]
    cells = pd.DataFrame({"side": side, "observation_id": ids, "proliferation_score": cols[PROLIF],
                          "apoptosis_score": cols[APOP], "beta": beta, "delta": delta, "g": np.exp(beta - delta)})
    g = cells.g.to_numpy()[:n]
    rec |= {"dt": 1.0, "normalisation": "log1p(counts per 10,000)", "g_source_min": float(g.min()),
            "g_source_median": float(np.median(g)), "g_source_max": float(g.max()),
            "corr_prolif_apop": float(np.corrcoef(cols[PROLIF], cols[APOP])[0, 1])}
    return cells, rec


# ---------------------------------------------------------------- the patched estimator
class _Base:
    """The GrowthCOT instance seen through ConfidenceOT.fit (no growth hook): fit_A / fit_B / fit_C call .fit on it;
    the last full result is kept for the cell table (decision_cost)."""

    def __init__(self, m):
        self.m, self.last = m, None

    def __getattr__(self, name):
        return getattr(self.m, name)

    def fit(self, cost, **kw):
        self.last = ConfidenceOT.fit(self.m, cost, **kw)
        return self.last


def _cells(result, gate_s, gate_t, src_ids, tgt_ids) -> pd.DataFrame:
    rows = []
    for side, ids, gate, conf in (("source", src_ids, gate_s, result.source_confidence),
                                  ("target", tgt_ids, gate_t, result.target_confidence)):
        rows.append(pd.DataFrame({"method": "M4-E", "side": side, "observation_id": ids, "retained": gate, "rejected": ~gate,
                                  "decision_cost": conf.decision_cost}))
    return pd.concat(rows, ignore_index=True)


def _write_arm(d: Path, fit: G.GrowthFit, result, extra: dict) -> None:
    shutil.rmtree(d, ignore_errors=True); d.mkdir(parents=True)
    src, tgt = CUR["source_ids"], CUR["target_ids"]
    P = np.asarray(fit.coupling)
    if P.shape != (len(src), len(tgt)):
        raise SystemExit(f"arm coupling {P.shape} vs cells {len(src)} x {len(tgt)}")
    _cells(result, np.asarray(fit.source_gate, bool), np.asarray(fit.target_gate, bool), src, tgt).to_csv(
        d / "cell_confidence.csv.gz", index=False, compression="gzip")
    np.savez_compressed(d / "coupling_m4e.npz", coupling=P.astype(np.float32), source_ids=np.asarray(src, dtype=str),
                        target_ids=np.asarray(tgt, dtype=str), total_mass_float64=np.float64(P.sum()))
    hist = np.array(fit.history if fit.approach == "B_learned" else [], dtype=np.float64)
    np.savez_compressed(d / "growth.npz", source_growth=np.asarray(fit.source_growth, np.float64), b_history=hist)
    (d / "growth.json").write_text(json.dumps({"approach": fit.approach, "source_rejected": float(1 - np.mean(fit.source_gate)),
                                               "target_rejected": float(1 - np.mean(fit.target_gate)),
                                               "transported_mass": float(P.sum())} | extra, default=float, indent=1))


class GrowthCOT(ConfidenceOT):
    """ConfidenceOT as 02_run_pair builds it. Mode abc: fit() returns the production result; on the exact variant it
    also fits A, B and C and writes them (to OUT dirs with the suffix .partial; run_row renames them after it has
    checked the cell order). Mode d: every fit takes the growth marginal."""

    def fit(self, cost_matrix, **kw):
        g = CUR.get("g")
        if g is None:
            raise SystemExit("GrowthCOT.fit outside a growth row")
        cost = np.asarray(cost_matrix)
        if cost.shape != (len(CUR["source_ids"]), len(CUR["target_ids"])):
            raise SystemExit(f"cost {cost.shape} vs the unit's cells {len(CUR['source_ids'])} x {len(CUR['target_ids'])}: "
                             "the cell order cannot be taken from the unit")
        if MODE == "d":
            if kw.get("source_weights") is not None:
                raise SystemExit("02_run_pair passed its own source_weights")
            return super().fit(cost, **(kw | {"source_weights": g}))
        result = super().fit(cost, **kw)
        if self.variant == "exact":
            for arm in ARMS:
                d = CUR["arm_dirs"][arm].with_name(CUR["arm_dirs"][arm].name + ".partial")
                started = time.perf_counter()
                try:
                    base = _Base(self)
                    if arm == "A":
                        f = G.fit_A(base, cost, g); res = base.last; extra = {}
                    elif arm == "B":
                        f = G.fit_B(base, cost, g, rounds=B_ROUNDS, shrink=B_SHRINK); res = base.last
                        extra = {"rounds": B_ROUNDS, "shrink": B_SHRINK,
                                 "corr_log_g_round_vs_prior": [float(np.corrcoef(np.log(h), np.log(f.history[0]))[0, 1])
                                                               for h in f.history[1:]]}
                    else:
                        f = G.fit_C(base, cost, g); res = f.history[0]
                        extra = {"gate": "production (stage 1 of fit_C)"}
                    _write_arm(d, f, res, extra | {"rejection_cost": self.rejection_cost,
                                                   "seconds": round(time.perf_counter() - started, 1)})
                    CUR["arm_ok"][arm] = True
                except Exception:
                    shutil.rmtree(d, ignore_errors=True); d.mkdir(parents=True, exist_ok=True)
                    (d / "error.txt").write_text(traceback.format_exc()); CUR["arm_ok"][arm] = False
        return result


def load_run_pair():
    spec = importlib.util.spec_from_file_location("run_pair_02_growth", REPO / "cancer_metastasis" / "02_run_pair.py")
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    if mod.ConfidenceOT is not ConfidenceOT:
        raise SystemExit("02_run_pair's ConfidenceOT is not confidenceot.ConfidenceOT")
    mod.ConfidenceOT = GrowthCOT
    return mod


# ---------------------------------------------------------------- one worklist row
def run_row(row: pd.Series, inputs, args: list[str], out: Path, work: Path) -> tuple[int, dict]:
    v = inputs.get(row)
    spec = json.loads(row.spec)
    obs = {"source": v["S"].obs.copy(), "target": v["T"].obs.copy()}
    cells, grec = unit_growth(v["S"], v["T"])
    cells.to_csv(out / "growth_cells.csv.gz", index=False, compression="gzip")
    (out / "growth.json").write_text(json.dumps(grec | {"mode": MODE, "gene_sets": {"proliferation": PROLIF, "apoptosis": APOP},
                                                        "birth": G.WOT_BIRTH.__dict__, "death": G.WOT_DEATH.__dict__},
                                                default=float, indent=1))
    g = G._norm(cells.g.to_numpy()[:v["S"].n_obs])
    src_ids = np.asarray(v["S"].obs_names.astype(str)); tgt_ids = np.asarray(v["T"].obs_names.astype(str))
    root = out.parents[2]
    rec = {"configs": {}, "failed": [], "arms_failed": [], "growth": grec}
    t0 = time.perf_counter()
    for cid, X, Y, cos, diag in v3.representations(spec, v["S"], v["T"], v["seed"]):
        d = out / cid.replace("|", "__")
        if (d / "DONE").exists() or (W.ONLY and cid not in W.ONLY):
            continue
        started = time.perf_counter()
        if MODE == "d":
            sc = cells[["proliferation_score", "apoptosis_score"]].to_numpy()
            R = G.regress_out(np.r_[X, Y], sc)
            X, Y = R[:len(X)], R[len(X):]
            diag = diag | {"growth_regressed_out": "proliferation_score, apoptosis_score (joint least squares, intercept)"}
        arm_dirs = {a: root.parent / a / "rows" / out.parent.name / out.name / d.name for a in ARMS}
        CUR.clear(); CUR.update(g=g, source_ids=src_ids, target_ids=tgt_ids, arm_dirs=arm_dirs, arm_ok={})
        try:
            code, log, run = v3.fit(X, Y, cos, obs, v["manifest"], v["index"], args, work)
        finally:
            ok = dict(CUR.get("arm_ok", {})); CUR.clear()
        if code != 0 or run is None:
            d.mkdir(parents=True, exist_ok=True); (d / "fit.log").write_text(log[-20000:])
            rec["failed"].append(cid); shutil.rmtree(work, ignore_errors=True)
            for a in ARMS:
                shutil.rmtree(arm_dirs[a].with_name(arm_dirs[a].name + ".partial"), ignore_errors=True)
            continue
        cc = pd.read_csv(run / "cell_confidence.csv", dtype={"observation_id": str})
        e = cc[cc.method == "M4-E"]
        order_ok = (np.array_equal(e[e.side == "source"].observation_id.to_numpy(), src_ids)
                    and np.array_equal(e[e.side == "target"].observation_id.to_numpy(), tgt_ids))
        d.mkdir(parents=True, exist_ok=True)
        cc.to_csv(d / "cell_confidence.csv.gz", index=False, compression="gzip")
        for f in ("pair_metrics.csv", "run.json"):
            shutil.copy2(run / f, d / f)
        (d / "diag.json").write_text(json.dumps(diag, default=float))
        W.save_couplings(run, d)
        shutil.rmtree(work, ignore_errors=True)
        if MODE == "abc":
            for a in ARMS:
                part = arm_dirs[a].with_name(arm_dirs[a].name + ".partial")
                if not order_ok:
                    shutil.rmtree(part, ignore_errors=True)
                    rec["arms_failed"].append(f"{a}:{cid}:cell order of 02_run_pair differs from the unit's")
                    continue
                if not ok.get(a):
                    rec["arms_failed"].append(f"{a}:{cid}")
                    shutil.rmtree(arm_dirs[a], ignore_errors=True); part.rename(arm_dirs[a]); continue
                shutil.rmtree(arm_dirs[a], ignore_errors=True); arm_dirs[a].parent.mkdir(parents=True, exist_ok=True)
                part.rename(arm_dirs[a]); (arm_dirs[a] / "DONE").write_text("")
        elif not order_ok:
            rec["failed"].append(f"{cid}: cell order of 02_run_pair differs from the unit's (g misassigned)")
            (d / "WRONG_ORDER").write_text(""); continue
        rec["configs"][cid] = round(time.perf_counter() - started, 1)
        (d / "DONE").write_text("")
    rec["row_seconds"] = round(time.perf_counter() - t0, 1)
    return (0 if not rec["failed"] and not rec["arms_failed"] else 1), rec


def main() -> None:
    global MODE, SETS
    p = argparse.ArgumentParser(add_help=False)
    p.add_argument("--mode", choices=("abc", "d"), required=True)
    p.add_argument("--gene-sets", type=Path, required=True, help="WOT tutorial data/gene_sets.gmx (or a GMT)")
    a, rest = p.parse_known_args()
    MODE = a.mode
    SETS = read_gene_sets(a.gene_sets)
    for name in (PROLIF, APOP):
        if name not in SETS:
            raise SystemExit(f"{a.gene_sets} has no set {name!r} (sets: {sorted(SETS)[:20]})")
    v3._RUN_PAIR = load_run_pair()
    W.run_row = run_row
    sys.argv = [sys.argv[0], *rest]
    W.main()


if __name__ == "__main__":
    main()
