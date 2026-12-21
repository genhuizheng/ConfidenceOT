"""PLAN_TACC.md step 1: unit inputs for the v3 worker's manifest route, one dataset per call, on TACC. Reads the downloaded
files in place (archives through tarfile, nothing extracted next to the data) and writes

    OUT/<dataset>/inputs/<unit>__{source,target}.h5ad   integer counts; obs: sample_id, malignant = "malignant" (every
                                                       cell in scope) and the labels used for scoring only
    OUT/<dataset>/manifest.csv                         02_run_pair columns (absolute paths)
    OUT/<dataset>/prep/units.tsv                       cells per side before / after the cap, priority cells kept
    OUT/<dataset>/prep/*.tsv                           dataset checks (integer recovery, barcode match, crosstabs)

    python -I lineage_validation/app_search_20261117/06_prepare_tacc.py --dataset kang \
        --data $SCRATCH/OT_project/app_search_20261117/data --out $SCRATCH/OT_project/app_search_20261117

Cap: at most 10,000 cells per side, seed 20261118; cells carrying the dataset's truth label first (LARRY: clonally
informative cells; C. elegans: lineage-annotated cells), then random others. Datasets (PLAN_TACC.md):
  larry_invivo  GSM4185643; integer counts recovered as in larry_20261112/01_audit.py (a cell is rescaled by its smallest
                non-zero value; refused unless the median share of integer entries is >= 0.99); units day 2 -> day 9 /
                day 16 per starting population (LSK = Lin-Kit+Sca1hi, LK = Lin-Kit), recipients pooled
  kang          GSE96583 batch 2 singlets with a cell type; ctrl -> stim pooled, and per donor (8)
  schiebinger   pertpy subset of GSE122662; conditions from the GEO sample titles (schiebinger_gsm_map.tsv): Dox phase
                D0 -> D2 -> D4 -> D6 -> D8, then 2i D8 -> D9 -> D10 -> D11 -> D12 -> D16 -> iPSCs(2i) and serum
                D8 -> D10 -> D12 -> D16 -> iPSCs(serum). The iPSC samples are an established line, a reference rather
                than descendants of the time course
  sciplex2      pertpy sciPlex2; per drug, dose 0 of that drug -> each non-zero dose (7)
  celegans      GSE126954, QC-passed cells; adjacent embryo.time.bin
  pancreas      GSE132188: the authors' cells (h5ad obs), raw counts from RAW.tar matched by barcode and stage;
                E12.5 -> E13.5 -> E14.5 -> E15.5
  splintr       GSE186305 GEX with the singletCode SPLINTR sheet (post-hoc 2026-11-27): barcoded cells only, all barcodes
                of a cell kept, pool-2 days not split; TP0_1 / TP0_2 baseline -> each of 8 mice (16 units)
  zebrafish     GSE159032 / GSE158919 filtered h5 + moslin figshare metadata and trees; 9 units (untreated and morphine
                time steps, morphine -> morphine + IWR-1 at 3 / 7 dpi, untreated -> morphine at 3 dpi); tree leaves first
"""

from __future__ import annotations

import argparse
import gzip
import io
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

CAP, SEED = 10_000, 20261118
HERE = Path(__file__).resolve().parent


def read_mtx(fh, dtype=np.float32, chunk=20_000_000, transpose=False):
    """MatrixMarket coordinate reader (text handle); returns CSR, rows x cols as stored unless transpose."""
    line = fh.readline()
    while line.startswith("%"):
        line = fh.readline()
    nr, nc, _ = map(int, line.split())
    rows, cols, vals = [], [], []
    for df in pd.read_csv(fh, sep=" ", header=None, names=["r", "c", "v"], chunksize=chunk,
                          dtype={"r": np.int32, "c": np.int32, "v": np.float64}):
        rows.append(df.r.to_numpy() - 1); cols.append(df.c.to_numpy() - 1); vals.append(df.v.to_numpy().astype(dtype))
    r, c, v = np.concatenate(rows), np.concatenate(cols), np.concatenate(vals)
    if transpose:
        r, c, nr, nc = c, r, nc, nr
    return sp.csr_matrix((v, (r, c)), shape=(nr, nc))


def is_integer(X) -> bool:
    d = X.data if sp.issparse(X) else np.asarray(X).ravel()
    return bool(np.allclose(d, np.round(d)))


class Writer:
    def __init__(self, out: Path, dataset: str, cap: int = CAP, zebrafish_units: str = "production", rules: str = "20261127"):
        self.cap = cap  # cells per side; 0 = every cell of the side (no cap, so no priority order either)
        self.rules = rules  # 20261220: Kang keeps unannotated singlets; SPLINTR uses every GEX cell (splintr_all)
        self.zebrafish_units = zebrafish_units
        self.root = (out / dataset).resolve()  # manifest paths must be absolute for the worker
        (self.root / "inputs").mkdir(parents=True, exist_ok=True); (self.root / "prep").mkdir(exist_ok=True)
        self.dataset, self.man, self.units = dataset, [], []

    def unit(self, u, patient, A, src, tgt, obs_cols, priority=None, meta=None):
        """A: AnnData with integer counts; src / tgt: integer row indices; priority: boolean per row of A."""
        import anndata as ad
        rng = np.random.default_rng(SEED)
        rec = {"pair_id": u, "dataset_id": self.dataset, "patient_id": patient, **(meta or {})}
        man = {"pair_id": u, "dataset_id": self.dataset, "patient_id": patient}
        empty = [s for s, i in (("source", src), ("target", tgt)) if len(i) == 0]
        if empty:  # the unit does not exist in the data (no threshold: only zero cells); listed, never written
            rec.update({"source_all": len(src), "target_all": len(tgt), "formed": False, "note": "no cells on " + " and ".join(empty)})
            self.units.append(rec); print(rec, flush=True)
            return
        rec["formed"] = True
        for side, idx in (("source", src), ("target", tgt)):
            idx = np.asarray(idx)
            pri = idx[priority[idx]] if priority is not None else idx[:0]
            rest = np.setdiff1d(idx, pri)
            if self.cap == 0:
                keep = np.sort(idx).astype(int)
            elif len(pri) >= self.cap:
                keep = np.sort(rng.choice(pri, self.cap, replace=False))
            else:
                keep = np.sort(np.r_[pri, rng.choice(rest, min(self.cap - len(pri), len(rest)), replace=False)]).astype(int)
            B = A[keep].copy()
            B.obs = pd.DataFrame({"sample_id": f"{u}__{side}", "malignant": "malignant",
                                  **{c: (A.obs[c].to_numpy() if pd.api.types.is_numeric_dtype(A.obs[c]) else A.obs[c].astype(str).to_numpy())[keep]
                                     for c in obs_cols}},
                                 index=[f"{u}_{side}_{i}" for i in keep])
            B.var_names = B.var_names.astype(str)
            assert is_integer(B.X), f"{u} {side}: counts are not integers"
            f = self.root / "inputs" / f"{u}__{side}.h5ad"
            ad.AnnData(X=sp.csr_matrix(B.X, dtype=np.float32), obs=B.obs, var=pd.DataFrame(index=B.var_names)).write_h5ad(f, compression="gzip")
            rec.update({f"{side}_all": len(idx), f"{side}_cells": len(keep), f"{side}_priority_kept": int(min(len(pri), len(keep)))})
            man.update({f"{side}_sample": f"{u}__{side}", f"{side}_h5ad": str(f)})
        man["eligible"] = True
        self.man.append(man); self.units.append(rec); print(rec, flush=True)

    def close(self):
        cols = ["pair_id", "dataset_id", "patient_id", "source_sample", "target_sample", "source_h5ad", "target_h5ad", "eligible"]
        pd.DataFrame(self.man)[cols].to_csv(self.root / "manifest.csv", index=False)
        pd.DataFrame(self.units).to_csv(self.root / "prep" / "units.tsv", sep="\t", index=False)
        print("units", len(self.units), "->", self.root, flush=True)


def tar_text(tf: tarfile.TarFile, name: str):
    raw = tf.extractfile(name)
    return io.TextIOWrapper(gzip.GzipFile(fileobj=raw) if name.endswith(".gz") else raw)


# ----------------------------------------------------------------------------------------------------------------- data

def larry_invivo(d: Path, W: Writer):
    import anndata as ad
    pre = d / "larry_invivo_gse140802" / "GSM4185643_stateFate_inVivo_"
    meta = pd.read_csv(f"{pre}metadata.txt.gz", sep="\t")
    genes = pd.read_csv(f"{pre}gene_names.txt.gz", header=None)[0].astype(str).to_numpy()
    with gzip.open(f"{pre}clone_matrix.mtx.gz", "rt") as fh:
        clones = read_mtx(fh)
    with gzip.open(f"{pre}normed_counts.mtx.gz", "rt") as fh:
        X = read_mtx(fh)
    print("counts", X.shape, X.nnz, "clones", clones.shape, "metadata", meta.shape, flush=True)
    if clones.shape[0] != X.shape[0] and clones.shape[1] == X.shape[0]:
        clones = clones.T.tocsr()  # the in vivo clone matrix ships as clones x cells
    assert X.shape[0] == len(meta) == clones.shape[0]
    per_cell = np.diff((clones > 0).astype(np.int8).tocsr().indptr)
    print("clones per cell:", pd.Series(per_cell).value_counts().sort_index().to_dict(), flush=True)
    assert per_cell.max() <= 1, "a cell carries more than one clone"
    X.sort_indices()
    mins = np.array([X.data[X.indptr[i]:X.indptr[i + 1]].min() if X.indptr[i + 1] > X.indptr[i] else np.nan for i in range(X.shape[0])])
    R = X.data.astype(np.float64) * np.repeat(1 / mins, np.diff(X.indptr))
    share = np.add.reduceat(np.abs(R - np.round(R)) <= 0.02, X.indptr[:-1]) / np.maximum(np.diff(X.indptr), 1)
    summ = {"cells": X.shape[0], "integer_share_median": float(np.median(share)), "integer_share_p05": float(np.percentile(share, 5)),
            "cells_integer_share_ge_0.99": float(np.mean(share >= 0.99))}
    pd.Series(summ).to_csv(W.root / "prep" / "integer_recovery.tsv", sep="\t", header=False); print(summ, flush=True)
    if summ["integer_share_median"] < 0.99:
        raise SystemExit("integer recovery failed; not run (PLAN_TACC.md: integer counts only)")
    Rc = sp.csr_matrix((np.round(R).astype(np.float32), X.indices, X.indptr), shape=X.shape)
    cl = np.full(len(meta), -1); r_, c_ = clones.nonzero(); cl[r_] = c_
    o = pd.DataFrame({"time": meta["Time point"].astype(int).to_numpy(),
                      "population": np.where(meta["Starting population"].astype(str).str.contains("Sca1", regex=False), "LSK", "LK"),
                      "cell_type": meta["Cell type annotation"].astype(str).to_numpy(), "recipient": meta["Recipient mouse"].astype(str).to_numpy(),
                      "library": meta["Library"].astype(str).to_numpy(), "clone": cl}, index=[f"c{i}" for i in range(len(meta))])
    pd.crosstab([o.population, o.time], o.cell_type).to_csv(W.root / "prep" / "population_time_celltype.tsv", sep="\t")
    A = ad.AnnData(Rc, obs=o, var=pd.DataFrame(index=ad.utils.make_index_unique(pd.Index(genes))))
    for pop in ("LSK", "LK"):
        for day in (9, 16):
            src = np.flatnonzero(((o.population == pop) & (o.time == 2)).to_numpy())
            tgt = np.flatnonzero(((o.population == pop) & (o.time == day)).to_numpy())
            shared = (set(o.clone.to_numpy()[src]) & set(o.clone.to_numpy()[tgt])) - {-1}
            pri = np.isin(o.clone.to_numpy(), list(shared))
            W.unit(f"LARRYvivo_{pop}_d2_to_d{day}", pop, A, src, tgt, ["time", "population", "cell_type", "recipient", "library", "clone"],
                   priority=pri, meta={"shared_clones": len(shared)})


def kang(d: Path, W: Writer):
    import anndata as ad
    import scipy.io
    k = d / "kang_gse96583"
    genes = pd.read_csv(k / "GSE96583_batch2.genes.tsv.gz", sep="\t", header=None)
    sym = pd.Index(ad.utils.make_index_unique(pd.Index(genes[1].astype(str).to_numpy())), name=None)
    lab = pd.read_csv(k / "GSE96583_batch2.total.tsne.df.tsv.gz", sep="\t", index_col=0)
    with tarfile.open(k / "GSE96583_RAW.tar") as tf:
        def lane(gsm, mtx):
            X = scipy.io.mmread(gzip.GzipFile(fileobj=tf.extractfile(mtx))).tocsr().T.tocsr()
            bc = pd.read_csv(tf.extractfile(f"{gsm}_barcodes.tsv.gz"), compression="gzip", header=None)[0].astype(str).to_numpy()
            return X, bc
        Xc, bc_c = lane("GSM2560248", "GSM2560248_2.1.mtx.gz")
        Xs, bc_s = lane("GSM2560249", "GSM2560249_2.2.mtx.gz")
    key_s = np.array([b.replace("-1", "-11") if b in set(bc_c) else b for b in bc_s])   # as in 02_prepare_kang.py
    parts = []
    for name, X, keys in (("ctrl", Xc, bc_c), ("stim", Xs, key_s)):
        L = lab.reindex(keys)
        # authors' QC = the cells of their table with demuxlet 'singlet'; a missing cell-type label (6 stim singlets) is
        # not a QC exclusion, so rules 20261220 keep those cells as 'unannotated'
        ok = (L.stim == name).to_numpy() & (L.multiplets == "singlet").to_numpy()
        if W.rules == "20261127":
            ok &= L.cell.notna().to_numpy()
        parts.append(ad.AnnData(X=sp.csr_matrix(X[ok], dtype=np.float32),
                                obs=pd.DataFrame({"cell_type": L.cell[ok].fillna("unannotated").astype(str).to_numpy(), "donor": L.ind[ok].astype(str).to_numpy(),
                                                  "condition": name}, index=[f"{name}_{x}" for x in keys[ok]]), var=pd.DataFrame(index=sym)))
    A = ad.concat(parts); A.var_names = sym
    pd.crosstab([A.obs.condition, A.obs.donor], A.obs.cell_type).to_csv(W.root / "prep" / "condition_donor_celltype.tsv", sep="\t")
    c, s = (A.obs.condition == "ctrl").to_numpy(), (A.obs.condition == "stim").to_numpy()
    cols = ["cell_type", "donor", "condition"]
    W.unit("Kang_ctrl_to_stim_pooled", "pooled_8_donors", A, np.flatnonzero(c), np.flatnonzero(s), cols)
    for dn in sorted(A.obs.donor.unique()):
        m = (A.obs.donor == dn).to_numpy()
        W.unit(f"Kang_ctrl_to_stim_donor{dn}", f"donor{dn}", A, np.flatnonzero(c & m), np.flatnonzero(s & m), cols)


def schiebinger(d: Path, W: Writer):
    import anndata as ad
    A = ad.read_h5ad(d / "schiebinger_pertpy" / "schiebinger_2019_16day.h5ad")
    gm = pd.read_csv(HERE / "schiebinger_gsm_map.tsv", sep="\t", dtype=str).set_index("GSM")
    A.obs["condition"] = gm.condition.reindex(A.obs.GSM.astype(str)).to_numpy()
    A.obs["stage"] = gm.stage.reindex(A.obs.GSM.astype(str)).to_numpy()
    assert A.obs.condition.notna().all(), "GSM without a condition"
    pd.crosstab(A.obs.stage, A.obs.condition).to_csv(W.root / "prep" / "stage_condition.tsv", sep="\t")
    pd.crosstab(A.obs.GSM, [A.obs.age, A.obs.perturbation.astype(str)]).to_csv(W.root / "prep" / "gsm_age_pertpy_label.tsv", sep="\t")
    o = A.obs
    def cells(stage, cond):
        return np.flatnonzero(((o.stage == stage) & (o.condition == cond)).to_numpy())
    chains = {"dox": [("D0", "dox"), ("D2", "dox"), ("D4", "dox"), ("D6", "dox"), ("D8", "dox")],
              "2i": [("D8", "dox"), ("D9", "2i"), ("D10", "2i"), ("D11", "2i"), ("D12", "2i"), ("D16", "2i"), ("iPSC", "2i")],
              "serum": [("D8", "dox"), ("D10", "serum"), ("D12", "serum"), ("D16", "serum"), ("iPSC", "serum")]}
    for ch, steps in chains.items():
        for (s0, c0), (s1, c1) in zip(steps[:-1], steps[1:]):
            W.unit(f"Schiebinger_{ch}_{s0}_to_{s1}", ch, A, cells(s0, c0), cells(s1, c1), ["GSM", "stage", "condition"])


def sciplex2(d: Path, W: Writer):
    import anndata as ad
    A = ad.read_h5ad(d / "sciplex2_pertpy" / "srivatsan_2020_sciplex2.h5ad")
    o = A.obs
    o["drug"] = o.perturbation.astype(str); o["dose"] = o.dose_value.astype(str)
    pd.crosstab(o.drug, o.dose).to_csv(W.root / "prep" / "drug_dose.tsv", sep="\t")
    for drug in ("Dex", "Nutlin", "SAHA", "BMS"):
        veh = np.flatnonzero(((o.drug == drug) & (o.dose == "0")).to_numpy())
        for dose in ("0.1", "0.5", "1", "5", "10", "50", "100"):
            tgt = np.flatnonzero(((o.drug == drug) & (o.dose == dose)).to_numpy())
            if len(veh) and len(tgt):
                W.unit(f"sciPlex2_{drug}_0_to_{dose}uM", drug, A, veh, tgt, ["drug", "dose", "well"])
            else:
                print("no cells", drug, dose, len(veh), len(tgt), flush=True)


BINS = ["< 100", "100-130", "130-170", "170-210", "210-270", "270-330", "330-390", "390-450", "450-510", "510-580", "580-650", "> 650"]


def celegans(d: Path, W: Writer):
    import anndata as ad
    c = d / "celegans_gse126954"
    ann = pd.read_csv(c / "GSE126954_cell_annotation.csv.gz")
    genes = pd.read_csv(c / "GSE126954_gene_annotation.csv.gz")
    with gzip.open(c / "GSE126954_gene_by_cell_count_matrix.txt.gz", "rt") as fh:
        X = read_mtx(fh, transpose=True)                      # cells x genes
    print("counts", X.shape, X.nnz, flush=True)
    assert X.shape == (len(ann), len(genes)) and is_integer(X)
    o = pd.DataFrame({"time_bin": ann["embryo.time.bin"].astype(str).to_numpy(), "embryo_time": ann["embryo.time"].to_numpy(),
                      "lineage": ann["lineage"].fillna("").astype(str).to_numpy(), "cell_type": ann["cell.type"].fillna("").astype(str).to_numpy(),
                      "cell_subtype": ann["cell.subtype"].fillna("").astype(str).to_numpy(), "batch": ann["batch"].astype(str).to_numpy(),
                      "qc": ann["passed_initial_QC_or_later_whitelisted"].to_numpy()}, index=ann["cell"].astype(str).to_numpy())
    A = ad.AnnData(X, obs=o, var=pd.DataFrame(index=ad.utils.make_index_unique(pd.Index(genes.gene_short_name.astype(str)))))
    qc = o.qc.to_numpy(bool); pri = (o.lineage != "").to_numpy()
    pd.crosstab(o.time_bin[qc], pri[qc]).reindex(BINS).to_csv(W.root / "prep" / "bin_lineage_annotated.tsv", sep="\t")
    for b0, b1 in zip(BINS[:-1], BINS[1:]):
        src = np.flatnonzero(qc & (o.time_bin == b0).to_numpy()); tgt = np.flatnonzero(qc & (o.time_bin == b1).to_numpy())
        u = "Celegans_" + b0.replace("< ", "lt").replace("> ", "gt") + "_to_" + b1.replace("< ", "lt").replace("> ", "gt")
        W.unit(u, "embryo", A, src, tgt, ["time_bin", "embryo_time", "lineage", "cell_type", "cell_subtype", "batch"], priority=pri)


def pancreas(d: Path, W: Writer):
    import anndata as ad
    p = d / "pancreas_gse132188"
    H = ad.read_h5ad(p / "GSE132188_adata.h5ad.h5", backed="r")
    ho = H.obs[["day", "clusters_fig6_broad_final", "clusters_fig6_fine_final", "proliferation"]].copy()
    suf = pd.Series(H.obs_names).str.rsplit("-", n=1).str[1].to_numpy()
    chk = pd.crosstab(suf, ho.day.astype(str).to_numpy()); chk.to_csv(W.root / "prep" / "obs_suffix_vs_day.tsv", sep="\t")
    assert (chk.gt(0).sum(1) == 1).all(), "an obs-name suffix spans more than one day"
    stage_files = {"12.5": "GSM3852752_E12_5_counts.tar.gz", "13.5": "GSM3852753_E13_5_counts.tar.gz",
                   "14.5": "GSM3852754_E14_5_counts.tar.gz", "15.5": "GSM3852755_E15_5_counts.tar.gz"}
    parts, genes0, rep = [], None, []
    with tarfile.open(p / "GSE132188_RAW.tar") as outer:
        for day, fn in stage_files.items():
            with tarfile.open(fileobj=io.BytesIO(outer.extractfile(fn).read()), mode="r:gz") as inner:
                names = {Path(m.name).name: m.name for m in inner.getmembers() if m.isfile()}
                X = read_mtx(io.TextIOWrapper(inner.extractfile(names["matrix.mtx"])), transpose=True)
                bc = pd.read_csv(inner.extractfile(names["barcodes.tsv"]), header=None)[0].astype(str).to_numpy()
                g = pd.read_csv(inner.extractfile(names["genes.tsv"]), sep="\t", header=None)
            genes0 = g if genes0 is None else genes0
            assert (g[0].to_numpy() == genes0[0].to_numpy()).all(), "gene order differs between stages"
            sfx = chk.index[chk[day] > 0][0]
            want = ho.index[(suf == sfx)]
            raw_key = pd.Index(bc)
            pos = raw_key.get_indexer(pd.Index(want).str.rsplit("-", n=1).str[0])
            rep.append({"day": day, "obs_cells": len(want), "raw_barcodes": len(bc), "matched": int((pos >= 0).sum())})
            assert (pos >= 0).all(), f"E{day}: {(pos < 0).sum()} h5ad cells not in the raw barcodes"
            parts.append(ad.AnnData(X[pos], obs=ho.loc[want], var=pd.DataFrame(index=ad.utils.make_index_unique(pd.Index(g[1].astype(str).to_numpy(), name=None)))))
    pd.DataFrame(rep).to_csv(W.root / "prep" / "barcode_match.tsv", sep="\t", index=False); print(rep, flush=True)
    A = ad.concat(parts); A.var_names = parts[0].var_names
    tot = np.asarray(A.X.sum(1)).ravel()
    pd.DataFrame({"raw_total": tot, "authors_n_counts": H.obs.n_counts.reindex(A.obs_names).to_numpy()}).describe().to_csv(
        W.root / "prep" / "raw_vs_authors_total.tsv", sep="\t")
    A.obs["cell_type"] = A.obs.clusters_fig6_broad_final.astype(str); A.obs["cell_type_fine"] = A.obs.clusters_fig6_fine_final.astype(str)
    A.obs["day"] = A.obs.day.astype(str)
    days = ["12.5", "13.5", "14.5", "15.5"]
    for d0, d1 in zip(days[:-1], days[1:]):
        W.unit(f"Pancreas_E{d0}_to_E{d1}", "pancreas", A, np.flatnonzero((A.obs.day == d0).to_numpy()), np.flatnonzero((A.obs.day == d1).to_numpy()),
               ["day", "cell_type", "cell_type_fine", "proliferation"])


def tar_bytes(tf: tarfile.TarFile, name: str) -> io.BytesIO:
    raw = tf.extractfile(name).read()
    return io.BytesIO(gzip.decompress(raw) if name.endswith(".gz") else raw)


# SPLINTR (PLAN_TACC.md post-hoc 2026-11-27): sheet sample -> (GEX library, pool, hashtag, condition)
SPLINTR_SAMPLES = {
    "chemoKRASBaseline_1": ("GSM5643580_KF16_TP0_1", "TP0_1", "", "baseline"),
    "chemoKRASBaseline_2": ("GSM5643581_KF16_TP0_2", "TP0_2", "", "baseline"),
    "chemoVehicle_1": ("GSM5643582_KF16_POOL_1", "POOL1", "A0301", "vehicle"),
    "chemoVehicle_2": ("GSM5643582_KF16_POOL_1", "POOL1", "A0302", "vehicle"),
    "chemoDay2_1": ("GSM5643582_KF16_POOL_1", "POOL1", "A0303", "chemo_d2"),
    "chemoDay2_2": ("GSM5643582_KF16_POOL_1", "POOL1", "A0305", "chemo_d2"),
    "chemoDay5_1": ("GSM5643583_KF16_POOL_2", "POOL2", "A0301", "chemo_d5to7"),
    "chemoDay5_2": ("GSM5643583_KF16_POOL_2", "POOL2", "A0302", "chemo_d5to7"),
    "chemoDay7_1": ("GSM5643583_KF16_POOL_2", "POOL2", "A0303", "chemo_d5to7"),
    "chemoDay7_2": ("GSM5643583_KF16_POOL_2", "POOL2", "A0305", "chemo_d5to7"),
}
SPLINTR_HTO = {"POOL1": "GSM5643584_KF16_POOL_1_HTO", "POOL2": "GSM5643585_KF16_POOL_2_HTO"}


def splintr(d: Path, W: Writer):
    if W.rules == "20261220":
        return splintr_all(d, W)
    return splintr_barcoded(d, W)


def splintr_all(d: Path, W: Writer):
    """Rules 20261220 (user): every GEX cell of each library (the deposited Cell Ranger cell calls; GEO has no other
    cell QC for these libraries), barcoded or not. The singletCode barcode sheet is a label only (obs.clones, '' when
    the cell has no barcode). Baseline libraries hold one sample each. Pool libraries: the mouse of every cell is its
    hashtag with the most HTO counts among all hashtag features (the rule the 2026-11-27 preparation recorded as
    hto_top, which agrees with the sheet sample for 99-100% of barcoded cells); a cell whose top hashtag is not one of
    the pool's four mice, or with no HTO counts, or absent from the HTO matrix, belongs to no mouse and is counted in
    prep/hto_assignment.tsv (no threshold of ours)."""
    import anndata as ad
    import scipy.io
    sheet = pd.read_csv(d / "splintr_singletcode_figshare/extracted/allBarcodeSheets/SPLINTR/stepFourStarcodeShavedReads50.csv", dtype=str)
    sheet = sheet[sheet["sample"].isin(list(SPLINTR_SAMPLES))]
    sheet["library"] = sheet["sample"].map(lambda s: SPLINTR_SAMPLES[s][0])
    lab = sheet.groupby(["library", "cellID"]).agg(clones=("barcode", lambda x: ";".join(sorted(set(x)))),
                                                   sheet_sample=("sample", lambda x: ";".join(sorted(set(x)))))
    parts, var0, hto = {}, None, {}
    with tarfile.open(d / "splintr_gse186305/GSE186305_RAW.tar") as tf:
        for pool, gsm in SPLINTR_HTO.items():
            M = scipy.io.mmread(tar_bytes(tf, f"{gsm}_matrix.mtx.gz")).tocsc()
            bc = pd.read_csv(tar_bytes(tf, f"{gsm}_barcodes.tsv.gz"), header=None)[0].astype(str).str.replace("-1$", "", regex=True)
            ft = pd.read_csv(tar_bytes(tf, f"{gsm}_features.tsv.gz"), sep="\t", header=None)
            names = ft[1].astype(str).to_numpy() if ft.shape[1] > 1 else ft[0].astype(str).to_numpy()
            if M.shape[0] != len(names):
                M = M.T.tocsc()
            tot = np.asarray(M.sum(axis=0)).ravel()
            top = names[np.asarray(M.argmax(axis=0)).ravel()]
            hto[pool] = pd.DataFrame({"hto_top": top, "hto_total": tot}, index=bc.to_numpy())
        for lib in sorted({v[0] for v in SPLINTR_SAMPLES.values()}):
            ft = pd.read_csv(tar_bytes(tf, f"{lib}_features.tsv.gz"), sep="\t", header=None)
            bc = pd.read_csv(tar_bytes(tf, f"{lib}_barcodes.tsv.gz"), header=None)[0].astype(str).str.replace("-1$", "", regex=True)
            X = read_mtx(tar_text(tf, f"{lib}_matrix.mtx.gz"), transpose=True)
            assert X.shape == (len(bc), len(ft)), (lib, X.shape, len(bc), len(ft))
            if ft.shape[1] > 2:
                gex = (ft[2].astype(str) == "Gene Expression").to_numpy()
                X, ft = X[:, np.flatnonzero(gex)], ft[gex]
            var0 = ft if var0 is None else var0
            assert (ft[0].to_numpy() == var0[0].to_numpy()).all(), f"{lib}: gene order differs"
            parts[lib] = (X.tocsr(), bc.to_numpy())
            print(lib, "GEX cells", X.shape[0], flush=True)
    sym = pd.Index(ad.utils.make_index_unique(pd.Index(var0[1].astype(str).to_numpy())))
    libs = {}
    for s, (lib, pool, hto_code, cond) in SPLINTR_SAMPLES.items():
        libs.setdefault(lib, (pool, []))[1].append((s, hto_code, cond))
    blocks, obs, rep = [], [], []
    for lib, (pool, samples) in libs.items():
        X, bc = parts[lib]
        o = pd.DataFrame({"library": lib, "pool": pool, "barcode_cell": bc})
        key = pd.MultiIndex.from_arrays([np.full(len(bc), lib), bc])
        L = lab.reindex(key)
        o["clones"] = L.clones.fillna("").to_numpy(); o["sheet_sample"] = L.sheet_sample.fillna("").to_numpy()
        o["n_barcodes"] = [0 if c == "" else c.count(";") + 1 for c in o.clones]
        if pool in hto:
            h = hto[pool].reindex(bc)
            o["hto_top"] = h.hto_top.fillna("").astype(str).to_numpy(); o["hto_total"] = h.hto_total.fillna(0).to_numpy()
            mouse = np.full(len(bc), "", dtype=object); cond = np.full(len(bc), "", dtype=object); hc = np.full(len(bc), "", dtype=object)
            for s, code, c in samples:
                m = np.array([code in t for t in o.hto_top]) & (o.hto_total.to_numpy() > 0)
                mouse[m] = f"{pool}_{code}"; cond[m] = c; hc[m] = code
            o["mouse"], o["condition"], o["hashtag"] = mouse, cond, hc
            for code_, g in o.assign(m=mouse).groupby("m"):
                rep.append({"library": lib, "mouse": code_ or "unassigned", "gex_cells": len(g),
                            "barcoded": int((g.n_barcodes > 0).sum()),
                            "sheet_sample_agrees": float(np.mean([code_.split("_")[-1] in "".join(
                                SPLINTR_SAMPLES[x][2] for x in ss.split(";") if x) for ss in g.sheet_sample[g.n_barcodes > 0]])) if code_ and (g.n_barcodes > 0).any() else np.nan})
            un = o[mouse == ""]
            rep.append({"library": lib, "mouse": "unassigned: no HTO counts or absent from HTO", "gex_cells": int((un.hto_total <= 0).sum())})
            rep.append({"library": lib, "mouse": "unassigned: top hashtag not one of the pool's mice", "gex_cells": int((un.hto_total > 0).sum()),
                        "top_hashtags": un[un.hto_total > 0].hto_top.value_counts().to_dict()})
        else:
            (s, code, c), = samples
            o["hto_top"] = ""; o["hto_total"] = 0; o["mouse"] = pool; o["condition"] = c; o["hashtag"] = ""
            rep.append({"library": lib, "mouse": pool, "gex_cells": len(o), "barcoded": int((o.n_barcodes > 0).sum())})
        blocks.append(X); obs.append(o)
    pd.DataFrame(rep).to_csv(W.root / "prep" / "hto_assignment.tsv", sep="\t", index=False)
    print(pd.DataFrame(rep).to_string(), flush=True)
    o = pd.concat(obs, ignore_index=True); o.index = [f"c{i}" for i in range(len(o))]
    A = ad.AnnData(sp.vstack(blocks).tocsr().astype(np.float32), obs=o, var=pd.DataFrame(index=sym))
    cols = ["library", "barcode_cell", "pool", "hashtag", "condition", "mouse", "clones", "n_barcodes", "sheet_sample",
            "hto_top", "hto_total"]
    targets = [s for s, v in SPLINTR_SAMPLES.items() if v[3] != "baseline"]
    for base in ("TP0_1", "TP0_2"):
        src = np.flatnonzero((o.mouse == base).to_numpy())
        for s in targets:
            _, pool, code, cond = SPLINTR_SAMPLES[s]
            tgt = np.flatnonzero((o.mouse == f"{pool}_{code}").to_numpy())
            W.unit(f"SPLINTR_{base}_to_{pool}_{code}_{cond}", base, A, src, tgt, cols, meta={"target_condition": cond})


def splintr_barcoded(d: Path, W: Writer):
    """Fennell 2022 (GSE186305) with the singletCode SPLINTR barcode sheet. Barcoded cells only; every barcode of a
    cell kept (obs.clones, ';'-joined); pool-2 days not split (chemo_d5to7); HTO argmax per pool cell for the record."""
    import anndata as ad
    sheet = pd.read_csv(d / "splintr_singletcode_figshare/extracted/allBarcodeSheets/SPLINTR/stepFourStarcodeShavedReads50.csv", dtype=str)
    sheet = sheet[sheet["sample"].isin(list(SPLINTR_SAMPLES))]
    reads = sheet.groupby(["sample", "cellID", "barcode"]).size().rename("reads").reset_index()   # one sheet row per read
    reads["library"] = reads["sample"].map(lambda s: SPLINTR_SAMPLES[s][0])
    # (b) a cell listed under two samples of the same library: its mouse is not defined -> excluded, reported
    cs = reads.drop_duplicates(["library", "sample", "cellID"])
    nsamp = cs.groupby(["library", "cellID"])["sample"].transform("nunique")
    conflict = cs[nsamp > 1]
    conflict.groupby(["library", "sample"]).size().rename("cells").to_csv(W.root / "prep" / "sample_conflicts.tsv", sep="\t")
    bad = set(zip(conflict.library, conflict.cellID))
    reads = reads[[k not in bad for k in zip(reads.library, reads.cellID)]]
    reads.to_csv(W.root / "prep" / "cell_barcodes.tsv.gz", sep="\t", index=False)
    clones = reads.groupby(["sample", "cellID"])["barcode"].agg(lambda x: ";".join(sorted(set(x))))
    print("sheet cells per sample (after same-library conflicts):", clones.groupby(level=0).size().to_dict(),
          "conflict cells:", len(bad), flush=True)
    parts, rep, var0 = {}, [], None
    with tarfile.open(d / "splintr_gse186305/GSE186305_RAW.tar") as tf:
        hto_top = {}
        for pool, gsm in SPLINTR_HTO.items():
            import scipy.io
            M = scipy.io.mmread(tar_bytes(tf, f"{gsm}_matrix.mtx.gz")).tocsc()
            bc = pd.read_csv(tar_bytes(tf, f"{gsm}_barcodes.tsv.gz"), header=None)[0].astype(str).str.replace("-1$", "", regex=True)
            ft = pd.read_csv(tar_bytes(tf, f"{gsm}_features.tsv.gz"), sep="\t", header=None)
            names = ft[1].astype(str).to_numpy() if ft.shape[1] > 1 else ft[0].astype(str).to_numpy()
            if M.shape[0] != len(names):
                M = M.T.tocsc()
            hto_top[pool] = pd.Series(names[np.asarray(M.argmax(axis=0)).ravel()], index=bc.to_numpy())
        for lib in sorted({v[0] for v in SPLINTR_SAMPLES.values()}):
            ft = pd.read_csv(tar_bytes(tf, f"{lib}_features.tsv.gz"), sep="\t", header=None)
            bc = pd.read_csv(tar_bytes(tf, f"{lib}_barcodes.tsv.gz"), header=None)[0].astype(str).str.replace("-1$", "", regex=True)
            X = read_mtx(tar_text(tf, f"{lib}_matrix.mtx.gz"), transpose=True)      # cells x features
            assert X.shape == (len(bc), len(ft)), (lib, X.shape, len(bc), len(ft))
            if ft.shape[1] > 2:
                gex = (ft[2].astype(str) == "Gene Expression").to_numpy()
                print(lib, "feature types:", ft[2].value_counts().to_dict(), flush=True)
                X, ft = X[:, np.flatnonzero(gex)], ft[gex]
            var0 = ft if var0 is None else var0
            assert (ft[0].to_numpy() == var0[0].to_numpy()).all(), f"{lib}: gene order differs"
            parts[lib] = (X.tocsr(), pd.Index(bc))
            print(lib, "GEX", X.shape, X.nnz, flush=True)
    sym = pd.Index(ad.utils.make_index_unique(pd.Index(var0[1].astype(str).to_numpy())))
    blocks, obs = [], []
    for s, (lib, pool, hto, cond) in SPLINTR_SAMPLES.items():
        X, bc = parts[lib]
        cl = clones.loc[s]
        pos = bc.get_indexer(cl.index)
        ok = pos >= 0
        rec = {"sample": s, "library": lib, "sheet_cells": len(cl), "in_gex": int(ok.sum()), "share": round(float(ok.mean()), 4)}
        o = pd.DataFrame({"sheet_sample": s, "library": lib, "pool": pool, "hashtag": hto, "condition": cond,
                          "mouse": f"{pool}_{hto}" if hto else pool, "barcode_cell": cl.index[ok].to_numpy(),
                          "clones": cl.to_numpy()[ok], "n_barcodes": [c.count(";") + 1 for c in cl.to_numpy()[ok]]})
        if pool in hto_top:
            top = hto_top[pool].reindex(o.barcode_cell.to_numpy()).astype(str).to_numpy()
            o["hto_top"] = top
            rec["hto_agrees"] = round(float(np.mean([hto in t for t in top])), 4)
        else:
            o["hto_top"] = ""
        rep.append(rec); print(rec, flush=True)
        blocks.append(X[pos[ok]]); obs.append(o)
    pd.DataFrame(rep).to_csv(W.root / "prep" / "barcode_match.tsv", sep="\t", index=False)
    o = pd.concat(obs, ignore_index=True); o.index = [f"c{i}" for i in range(len(o))]
    A = ad.AnnData(sp.vstack(blocks).tocsr().astype(np.float32), obs=o, var=pd.DataFrame(index=sym))
    pd.crosstab(o.mouse, o.n_barcodes.clip(upper=4)).to_csv(W.root / "prep" / "barcodes_per_cell.tsv", sep="\t")
    cols = ["sheet_sample", "library", "barcode_cell", "pool", "hashtag", "condition", "mouse", "clones", "n_barcodes", "hto_top"]
    targets = [s for s, v in SPLINTR_SAMPLES.items() if v[3] != "baseline"]
    for base in ("TP0_1", "TP0_2"):
        src = np.flatnonzero((o.mouse == base).to_numpy())
        for s in targets:
            _, pool, hto, cond = SPLINTR_SAMPLES[s]
            tgt = np.flatnonzero((o.sheet_sample == s).to_numpy())
            W.unit(f"SPLINTR_{base}_to_{pool}_{hto}_{cond}", base, A, src, tgt, cols, meta={"target_condition": cond})


class _GraphUnpickler(__import__("pickle").Unpickler):
    """trees.pkl holds networkx DiGraphs (PLAN_TACC.md): only networkx graph classes and plain builtins load."""
    OK_BUILTINS = {"dict", "list", "set", "frozenset", "tuple", "str", "int", "float", "bool", "object"}

    def find_class(self, module, name):
        if module.startswith("networkx.classes.") or (module == "builtins" and name in self.OK_BUILTINS):
            return super().find_class(module, name)
        raise __import__("pickle").UnpicklingError(f"refused: {module}.{name}")


ZF_HEARTS = {  # PLAN_TACC.md section 8 (checked against the metadata 2026-11-27); asserted below
    ("Ctrl", "Ctrl", "NULL"): "H5 H6 H7 H8a H8v",
    ("3dpi", "Ctrl", "NULL"): "Hr11 Hr12 Hr24 Hr27",
    ("7dpi", "Ctrl", "NULL"): "Hr1 Hr13 Hr2a Hr2b Hr6a Hr6v Hr7a Hr7v Hr8 Hr9",
    ("30dpi", "Ctrl", "NULL"): "Hr19 Hr3 Hr4",
    ("3dpi", "Morph", "NULL"): "Hr10 Hr22 Hr23 Hr25 Hr26 Hr28",
    ("7dpi", "Morph", "NULL"): "Hr14 Hr15 Hr30",
    ("30dpi", "Morph", "NULL"): "Hr20 Hr21",
    ("3dpi", "Morph", "IWR1"): "Hr29 Hr34 Hr35",
    ("7dpi", "Morph", "IWR1"): "Hr31 Hr32 Hr33",
}


def read_10x_h5(b: io.BytesIO):
    import h5py
    with h5py.File(b, "r") as h:
        g = h["matrix"] if "matrix" in h else h[list(h.keys())[0]]
        shape = tuple(g["shape"][:])
        X = sp.csc_matrix((g["data"][:].astype(np.float32), g["indices"][:], g["indptr"][:]), shape=shape).T.tocsr()  # cells x genes
        bc = pd.Series(g["barcodes"][:].astype(str)).str.replace("-1$", "", regex=True).to_numpy()
        if "features" in g:
            gid, gname = g["features"]["id"][:].astype(str), g["features"]["name"][:].astype(str)
        else:
            gid, gname = g["genes"][:].astype(str), g["gene_names"][:].astype(str)
    return X, bc, gid, gname


def zebrafish(d: Path, W: Writer):
    """Hu 2022 heart regeneration: the authors' cells (moslin figshare metadata) with raw counts from the GEO filtered h5,
    matched by barcode within the library whose barcodes hold all of a heart's cells (Hr22 / Hr23 file names are
    swapped in GEO; 08_content_checks). Conditions never pooled; hearts pooled within a side; tree leaves first."""
    import anndata as ad
    z = d / "zebrafish_heart_moslin_figshare"
    m = pd.read_csv(z / "Zebrafish_metadata.csv", dtype=str, keep_default_na=False,
                    usecols=["Cell", "orig.ident", "time", "morphine", "inhib", "AV", "Cell_type", "nCount_RNA"])
    m["bc"] = m.Cell.str.split("_", n=1).str[1]
    got = m.groupby(["time", "morphine", "inhib"])["orig.ident"].agg(lambda x: " ".join(sorted(set(x)))).to_dict()
    assert got == ZF_HEARTS, f"heart lists differ from PLAN_TACC.md: {got}"
    with open(z / "trees.pkl", "rb") as fh:
        trees = _GraphUnpickler(fh).load()
    leaves = set()
    for t in (trees.values() if isinstance(trees, dict) else trees):
        leaves |= {n for n in t.nodes if t.out_degree(n) == 0}
    m["tree_leaf"] = m.Cell.isin(leaves)
    m.groupby("orig.ident").tree_leaf.agg(["size", "sum"]).to_csv(W.root / "prep" / "tree_leaves_per_heart.tsv", sep="\t")
    print("trees", len(trees), "leaves", len(leaves), "leaves in metadata", int(m.tree_leaf.sum()), flush=True)
    libs = {}
    for tar in (d / "zebrafish_heart_gse159032/GSE159032_RAW.tar", d / "zebrafish_heart_gse158919/GSE158919_RAW.tar"):
        with tarfile.open(tar) as tf:
            for mem in tf.getmembers():
                if mem.name.endswith("_filtered_matrix.h5"):
                    libs[f"{tar.parent.name.split('_')[-1]}:{mem.name}"] = read_10x_h5(io.BytesIO(tf.extractfile(mem).read()))
    gid0 = next(iter(libs.values()))[2]; gname0 = next(iter(libs.values()))[3]
    blocks, obs, rep = [], [], []
    for ident, g in m.groupby("orig.ident", sort=True):
        bcs = pd.Index(g.bc)
        best = max(libs, key=lambda k: int(bcs.isin(libs[k][1]).sum()))
        X, bc, gid, _ = libs[best]
        pos = pd.Index(bc).get_indexer(bcs)
        rep.append({"orig.ident": ident, "library": best, "metadata_cells": len(bcs), "matched": int((pos >= 0).sum())})
        assert (pos >= 0).all(), f"{ident}: {(pos < 0).sum()} metadata cells not in {best}"
        if not (gid == gid0).all():
            order = pd.Index(gid).get_indexer(gid0); assert (order >= 0).all(), f"{best}: gene set differs"
            X = X[:, order]
        blocks.append(X[pos]); obs.append(g)
    pd.DataFrame(rep).to_csv(W.root / "prep" / "barcode_match.tsv", sep="\t", index=False)
    o = pd.concat(obs); o.index = o.Cell.to_numpy()
    A = ad.AnnData(sp.vstack(blocks).tocsr(), obs=o, var=pd.DataFrame(index=ad.utils.make_index_unique(pd.Index(gname0))))
    tot = np.asarray(A.X.sum(1)).ravel()
    pd.DataFrame({"raw_total": tot, "authors_nCount_RNA": o.nCount_RNA.astype(float).to_numpy()}).describe().to_csv(
        W.root / "prep" / "raw_vs_authors_total.tsv", sep="\t")
    o = A.obs
    pd.crosstab([o.time, o.morphine, o.inhib], o.Cell_type).T.to_csv(W.root / "prep" / "condition_celltype.tsv", sep="\t")
    def cells(time, morph, inhib):
        return np.flatnonzero(((o.time == time) & (o.morphine == morph) & (o.inhib == inhib)).to_numpy())
    pri = o.tree_leaf.to_numpy(bool)
    cols = ["Cell", "orig.ident", "time", "morphine", "inhib", "AV", "Cell_type", "tree_leaf"]
    for u, s, t in ZF_UNITS[W.zebrafish_units]:
        W.unit(u, "heart", A, cells(*s), cells(*t), cols, priority=pri)


# production: the 9 units of 2026-11-27. treatment (user 2026-12-16): three treatments (untreated cryoinjury, morphine,
# morphine + IWR-1), each fitted on its own time steps only; no unit pairs two treatments. Each treatment starts from
# the one uninjured control (it has no morphine or IWR-1 version); IWR-1 has no 30 dpi group.
ZF_UNITS = {
    "production": [("Zebrafish_untreated_Ctrl_to_3dpi", ("Ctrl", "Ctrl", "NULL"), ("3dpi", "Ctrl", "NULL")),
                   ("Zebrafish_untreated_3dpi_to_7dpi", ("3dpi", "Ctrl", "NULL"), ("7dpi", "Ctrl", "NULL")),
                   ("Zebrafish_untreated_7dpi_to_30dpi", ("7dpi", "Ctrl", "NULL"), ("30dpi", "Ctrl", "NULL")),
                   ("Zebrafish_morphine_Ctrl_to_3dpi", ("Ctrl", "Ctrl", "NULL"), ("3dpi", "Morph", "NULL")),
                   ("Zebrafish_morphine_3dpi_to_7dpi", ("3dpi", "Morph", "NULL"), ("7dpi", "Morph", "NULL")),
                   ("Zebrafish_morphine_7dpi_to_30dpi", ("7dpi", "Morph", "NULL"), ("30dpi", "Morph", "NULL")),
                   ("Zebrafish_morphine_to_IWR1_3dpi", ("3dpi", "Morph", "NULL"), ("3dpi", "Morph", "IWR1")),
                   ("Zebrafish_morphine_to_IWR1_7dpi", ("7dpi", "Morph", "NULL"), ("7dpi", "Morph", "IWR1")),
                   ("Zebrafish_untreated_to_morphine_3dpi", ("3dpi", "Ctrl", "NULL"), ("3dpi", "Morph", "NULL"))],
    "treatment": [("Zebrafish_untreated_Ctrl_to_3dpi", ("Ctrl", "Ctrl", "NULL"), ("3dpi", "Ctrl", "NULL")),
                  ("Zebrafish_untreated_3dpi_to_7dpi", ("3dpi", "Ctrl", "NULL"), ("7dpi", "Ctrl", "NULL")),
                  ("Zebrafish_untreated_7dpi_to_30dpi", ("7dpi", "Ctrl", "NULL"), ("30dpi", "Ctrl", "NULL")),
                  ("Zebrafish_morphine_Ctrl_to_3dpi", ("Ctrl", "Ctrl", "NULL"), ("3dpi", "Morph", "NULL")),
                  ("Zebrafish_morphine_3dpi_to_7dpi", ("3dpi", "Morph", "NULL"), ("7dpi", "Morph", "NULL")),
                  ("Zebrafish_morphine_7dpi_to_30dpi", ("7dpi", "Morph", "NULL"), ("30dpi", "Morph", "NULL")),
                  ("Zebrafish_IWR1_Ctrl_to_3dpi", ("Ctrl", "Ctrl", "NULL"), ("3dpi", "Morph", "IWR1")),
                  ("Zebrafish_IWR1_3dpi_to_7dpi", ("3dpi", "Morph", "IWR1"), ("7dpi", "Morph", "IWR1"))],
}


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--dataset", required=True, choices=["larry_invivo", "kang", "schiebinger", "sciplex2", "celegans", "pancreas",
                                                        "splintr", "zebrafish"])
    p.add_argument("--data", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--cap", type=int, default=CAP, help="cells per side (default 10,000, labelled cells first); 0 = every cell")
    p.add_argument("--zebrafish-units", choices=sorted(ZF_UNITS), default="production",
                   help="production: the 9 units of 2026-11-27; treatment: time steps within each of the three "
                        "treatments, no cross-treatment unit (8 units, 2026-12-16)")
    p.add_argument("--rules", choices=["20261127", "20261220"], default="20261127",
                   help="20261220 (user): Kang keeps singlets without a cell-type label; SPLINTR every GEX cell")
    a = p.parse_args()
    if a.cap < 0:
        p.error("--cap must be 0 (every cell) or positive")
    W = Writer(a.out, a.dataset, cap=a.cap, zebrafish_units=a.zebrafish_units, rules=a.rules)
    globals()[a.dataset](a.data, W)
    W.close()


if __name__ == "__main__":
    main()
