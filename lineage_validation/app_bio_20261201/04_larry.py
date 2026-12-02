"""LARRY in vitro (Weinreb et al. 2020): to what extent does the day-2 transcriptional state predict neutrophil vs
monocyte fate measured by clonal barcodes, which genes carry that early bias, and does OT (or ConfidenceOT's gate) add
anything to a plain nearest-neighbour reading of the same state?

Truth (independent of the RNA of the day-2 cell): a day-2 cell's clone and the Neu / Mono composition of its sisters at
the target day (clones with >= 2 Neu + Mono sisters; Neu-majority > 0.5, Mono-majority < 0.5, ties dropped).
  truth programme  Wilcoxon (log1p CP10k) of day-2 cells in Neu- vs Mono-majority clones, all such day-2 cells (gate
                   ignored): the early fate-bias genes.
  OT programme     the same test splitting the scored cells (03_score per_cell rows) by the coupling's predicted Neu share
                   (above / below its median); kNN programme: the same split by the kNN-50 Neu share in the OT's own
                   coordinates. Agreement with the truth programme: Spearman over genes of z, and overlap of the top 50
                   genes each way.
  gate             fate composition of rejected vs retained day-2 cells with a clonal fate (does the gate select a fate?).
  markers          canonical early neutrophil (Elane, Mpo, Prtn3, Ctsg, Cebpe) and monocyte (Irf8, Ly86, Csf1r, Klf4, Ctss)
                   genes in the truth programme.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import bio_common as bc  # noqa: E402

UNITS = ["LARRY_LK_d2_to_d4", "LARRY_LSK_d2_to_d6", "LARRY_LSK_d2_to_d4", "LARRY_LK_d2_to_d6"]
NEU = ["Elane", "Mpo", "Prtn3", "Ctsg", "Cebpe", "Ms4a3", "Fcnb"]
MONO = ["Irf8", "Ly86", "Csf1r", "Klf4", "Ctss", "Cx3cr1", "F13a1"]


def main():
    from scipy.stats import spearmanr
    out = bc.OUT / "larry"; out.mkdir(parents=True, exist_ok=True)
    pc_all = pd.read_csv(bc.REPO / "results/larry_20261112/score_tacc_20261113/per_cell.tsv.gz", sep="\t")
    summ, marks = [], []
    for u in UNITS:
        S, T, idx = bc.load_unit("larry", u); g = bc.gates("larry", u)
        rs = g["source"].reindex(S.obs_names).to_numpy(bool)
        cl_s = S.obs["clone"].astype(int).to_numpy(); cl_t = T.obs["clone"].astype(int).to_numpy(); ty = T.obs["cell_type"].astype(str).to_numpy()
        nm = pd.DataFrame({"clone": cl_t, "neu": ty == "Neutrophil", "mono": ty == "Monocyte"})
        nm = nm[(nm.clone >= 0) & (nm.neu | nm.mono)].groupby("clone").agg(neu=("neu", "sum"), mono=("mono", "sum"))
        nm = nm[(nm.neu + nm.mono) >= 2]; share = nm.neu / (nm.neu + nm.mono)
        fate = pd.Series(cl_s).map(share).to_numpy()
        has = np.isfinite(fate) & (fate != 0.5)
        L, tot = bc.lognorm(S); genes = np.asarray(S.var_names)
        truth = bc.wilcoxon_rank(L[has], genes, (fate[has] > 0.5))
        truth.to_csv(out / f"truth_programme_{u}.tsv.gz", sep="\t")
        rec = {"unit": u, "day2_cells_with_fate": int(has.sum()), "neu_majority": int((fate[has] > 0.5).sum()),
               "mono_majority": int((fate[has] < 0.5).sum()),
               "rejected_neu_majority_share": float((fate[has & rs] > 0.5).mean()) if (has & rs).any() else np.nan,
               "retained_neu_majority_share": float((fate[has & ~rs] > 0.5).mean()) if (has & ~rs).any() else np.nan,
               "rejected_with_fate": int((has & rs).sum()), "retained_with_fate": int((has & ~rs).sum())}
        # OT and kNN programmes on the scored cells
        pc = pc_all[(pc_all.unit_id == u) & (pc_all.config == "l5best") & (pc_all.method == "M4-E")].dropna(subset=["pred_neu_share"]).set_index("cell")
        q = S.obs_names.get_indexer(pc.index.astype(str)); ok = q >= 0; q = q[ok]; pc = pc[ok]
        C, Xc, Yc, scale, rng = bc.coordinates(S, T, idx)
        tm = np.isin(ty, ["Neutrophil", "Monocyte"]); tidx = np.flatnonzero(tm)
        sim = Xc[q] @ Yc[tidx].T; k = 50
        nn = np.argpartition(-sim, k - 1, axis=1)[:, :k]
        knn_share = (ty[tidx][nn] == "Neutrophil").mean(1)
        for tag, pred in (("ot", pc.pred_neu_share.to_numpy()), ("knn", knn_share)):
            split = pred > np.median(pred)
            if split.sum() < 10 or (~split).sum() < 10:
                continue
            de = bc.wilcoxon_rank(L[q], genes, split)
            both = truth.index.intersection(de.index)
            rec[f"{tag}_vs_truth_spearman_z"] = float(spearmanr(truth.loc[both, "z"], de.loc[both, "z"]).correlation)
            t_up = set(truth.loc[both].sort_values("z").index[-50:]); t_dn = set(truth.loc[both].sort_values("z").index[:50])
            d_up = set(de.loc[both].sort_values("z").index[-50:]); d_dn = set(de.loc[both].sort_values("z").index[:50])
            rec[f"{tag}_top50_overlap_neu"] = len(t_up & d_up); rec[f"{tag}_top50_overlap_mono"] = len(t_dn & d_dn)
            rec[f"{tag}_cells"] = int(len(q))
        summ.append(rec); print(rec, flush=True)
        for gname, gl in (("neutrophil", NEU), ("monocyte", MONO)):
            for gg in gl:
                if gg in truth.index:
                    marks.append({"unit": u, "programme": gname, "gene": gg, "truth_z_neu_vs_mono": float(truth.at[gg, "z"]),
                                  "truth_log2fc": float(truth.at[gg, "log2fc"])})
        truth.sort_values("z").head(25).assign(unit=u, direction="mono").to_csv(out / f"truth_top_mono_{u}.tsv", sep="\t")
        truth.sort_values("z").tail(25).assign(unit=u, direction="neu").to_csv(out / f"truth_top_neu_{u}.tsv", sep="\t")
    pd.DataFrame(summ).to_csv(out / "summary.tsv", sep="\t", index=False)
    pd.DataFrame(marks).to_csv(out / "canonical_markers.tsv", sep="\t", index=False)
    print("wrote", out)


if __name__ == "__main__":
    main()
