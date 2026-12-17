"""Collect the bio decks, their notes and every table behind them into one folder, plus summary tables.

    python -I package_bio_results.py --out out/bio_results_package_20261216

Layout of the folder:
    slides/    the two decks (.pptx + .pdf) split from the hand-edited deck (split_bio_deck.py)
    notes/     BIO_MAIN_APPLICATIONS_NOTE.md, framework README, figure captions and sources
    figures/   composite figures (Figure 1, Figure 2, each application's main figure and QC figure)
    data/      source_data of every figure (copied unchanged) and the CRISPR lineage unit tables
    summary/   DATA_SUMMARY.md and the summary tables 01-07 (built here from the copied data)
Every summary number is computed from the copied tables or taken from bio_deck_content.py (the slide text, itself
read from those tables). Nothing is refitted.
"""
from __future__ import annotations

import argparse
import shutil
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import bio_deck_content as C  # noqa: E402
from build_bio_deck import TOOLS, crispr_tables  # noqa: E402

FW = ROOT / "report_20261201_bio" / "framework"
FIG1 = HERE / "out" / "Figure1"
FIG2_OUT = ROOT / "figure2_splatter" / "out"
CRISPR = ROOT / "results" / "rna_cnv_clade_20261123"
DECKS = ["ConfidenceOT_bio_20261202_main", "ConfidenceOT_bio_20261202_more_applications"]
MAIN_APPS = ("sciplex2", "zebrafish")


def cp(src: Path, dst: Path):
    dst.parent.mkdir(parents=True, exist_ok=True)
    (shutil.copytree(src, dst, dirs_exist_ok=True) if src.is_dir() else shutil.copy2(src, dst))


def md_table(df: pd.DataFrame) -> str:
    cols = list(df.columns)
    out = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for r in df.itertuples(index=False):
        out.append("| " + " | ".join("" if (isinstance(v, float) and v != v) else
                                     (f"{v:.3f}" if isinstance(v, float) else str(v)) for v in r) + " |")
    return "\n".join(out)


def collect(out: Path):
    for d in DECKS:
        for ext in ("pptx", "pdf"):
            cp(HERE / "out" / f"{d}.{ext}", out / "slides" / f"{d}.{ext}")
    cp(HERE / "BIO_MAIN_APPLICATIONS_NOTE.md", out / "notes" / "BIO_MAIN_APPLICATIONS_NOTE.md")
    cp(FW / "README.md", out / "notes" / "framework_README.md")
    cp(FIG1 / "caption.md", out / "notes" / "Figure1_caption.md")
    cp(FIG1 / "sources.md", out / "notes" / "Figure1_sources.md")
    cp(ROOT / "figure2_splatter" / "CAPTION.md", out / "notes" / "Figure2_caption.md")
    for ext in ("png", "pdf"):
        cp(FIG1 / f"Figure1.{ext}", out / "figures" / f"Figure1.{ext}")
        cp(FIG2_OUT / "Figure2" / f"Figure2.{ext}", out / "figures" / f"Figure2.{ext}")
    cp(FIG1 / "data", out / "data" / "figure1")
    cp(FIG2_OUT / "source_data", out / "data" / "figure2")
    for a in C.APPS:
        d, k = FW / a["key"], a["key"]
        cp(d / "source_data", out / "data" / "applications" / k / "source_data")
        for f in ("captions.md", "analysis_manifest.json"):
            cp(d / f, out / "data" / "applications" / k / f)
        for f in ("main_figure", "supplementary_qc"):
            for ext in ("png", "pdf"):
                cp(d / f"{f}.{ext}", out / "figures" / "applications" / f"{k}_{f}.{ext}")
    cp(CRISPR / "cot_clade_flow_l5best" / "rna" / "units.tsv", out / "data" / "crispr_lineage" / "rna_clade_flow_units.tsv")
    cp(CRISPR / "score_tools_20261201" / "units.tsv", out / "data" / "crispr_lineage" / "rna_cnv_tools_units.tsv")


def summarise(out: Path):
    S = out / "summary"; S.mkdir(parents=True, exist_ok=True)
    D = out / "data" / "applications"
    deck = {k: ("main" if k in MAIN_APPS else "more_applications") for k in (a["key"] for a in C.APPS)}

    # 01 overview (slide text) and 02 shown-unit numbers (computed)
    ov = pd.DataFrame([{"app": a["key"], "name": a["name"], "deck": deck[a["key"]], "system": a["system"],
                        "shown_unit": a["unit"], "question": a["question"], "main_result": a["summary"],
                        "independent_evidence": a["evidence"], "validation": a["validation"], "limits": a["limits"]}
                       for a in C.APPS])
    ov.to_csv(S / "01_applications_overview.tsv", sep="\t", index=False)

    units, states, flows, qc = [], [], [], []
    for a in C.APPS:
        k = a["key"]; src = D / k / "source_data"
        e = pd.read_csv(src / "e_retain_reject.tsv", sep="\t")
        c = pd.read_csv(src / "c_state_flows.tsv", sep="\t")
        for job, g in e.groupby("job"):
            row = {"app": k, "deck": deck[k], "job": job}
            for side in ("source", "target"):
                # e lists the plotted states only (zebrafish / IWR-1: 11 of more); the side totals come from its own
                # overall_rejected_fraction and share_of_all_rejected, which are computed on all cells of the side
                h = g[g.side == side]
                rej_all = h.rejected.sum() / h.share_of_all_rejected.sum()
                ov_frac = float(h.overall_rejected_fraction.iloc[0])
                row[f"{side}_cells"] = int(round(rej_all / ov_frac))
                row[f"{side}_rejected_fraction"] = ov_frac
                row[f"{side}_cells_in_listed_states"] = int(h.cells.sum())
            cj = c[c.job == job]
            row["transported_mass"] = float(cj.transported_mass.iloc[0]) if len(cj) else float("nan")
            units.append(row)
        states.append(e.assign(app=k))
        flows.append(c.sort_values("mass_ab", ascending=False).groupby("job").head(8).assign(app=k))
        if (src / "supp_qc.tsv").exists():
            qc.append(pd.read_csv(src / "supp_qc.tsv", sep="\t").assign(app=k))
    U = pd.DataFrame(units)
    U.to_csv(S / "02_shown_units_rejection.tsv", sep="\t", index=False)
    st = pd.concat(states)
    st = st[["app", "job", "side", "state", "cells", "retained", "rejected", "rejected_fraction", "E_k",
             "share_of_all_rejected", "overall_rejected_fraction"]]
    st.to_csv(S / "03_rejection_by_state.tsv", sep="\t", index=False)
    fl = pd.concat(flows)
    fl = fl[["app", "job", "source_state", "target_state", "mass_ab", "T_ab", "source_state_cells", "source_state_retained",
             "target_state_cells", "target_state_retained", "transported_mass"]]
    fl.to_csv(S / "04_top8_state_flows.tsv", sep="\t", index=False)

    # 05 every panel's result (Figure 1, Figure 2, eight applications), as on the slides
    pr = []
    for fig, F in (("Figure 1", C.FIG1), ("Figure 2", C.FIG2)):
        pr += [{"figure": fig, "deck": "main", "panel": p, "title": t, "shown": s, "result": r} for p, (t, s, r) in F["panels"].items()]
    for a in C.APPS:
        pr += [{"figure": a["name"], "deck": deck[a["key"]], "panel": p, "title": t, "shown": s, "result": r}
               for p, (t, s, r) in a["panels"].items()]
    pd.DataFrame(pr).to_csv(S / "05_panel_results.tsv", sep="\t", index=False)

    # 06 CRISPR same-clade overlap, the slide table (mean over each mouse's units; k/n = units that ran)
    order, t = crispr_tables()
    ok = t[t.status == "ok"]
    rows = []
    for ds, lv, lab, m, g in order:
        r = {"stratum": lab, "mouse_or_sample": m, "units": len(g)}
        for arm, name in TOOLS:
            x = ok[(ok.arm == arm) & ok.unit.isin(set(g.unit))]
            r[name] = x.same_clade.mean() if len(x) else float("nan")
            r[f"{name}_units_ran"] = len(x)
        rows.append(r)
    CR = pd.DataFrame(rows)
    CR.to_csv(S / "06_crispr_same_clade_overlap.tsv", sep="\t", index=False)

    # 07 QC of retained vs rejected cells
    Q = pd.concat(qc)
    Q.to_csv(S / "07_qc_retained_vs_rejected.tsv", sep="\t", index=False)
    return ov, U, st, CR, Q


def write_summary_md(out: Path, ov, U, st, CR, Q):
    name = {a["key"]: a["name"] for a in C.APPS}
    u = U.assign(application=U.app.map(name))[["application", "deck", "job", "source_cells", "source_rejected_fraction",
                                               "target_cells", "target_rejected_fraction", "transported_mass"]]
    order = {a["key"]: i for i, a in enumerate(C.APPS)}
    dep = Q[Q.metric == "total_counts"].pivot_table(index=["app", "side"], columns="retained", values="median").reset_index()
    dep.columns = ["app", "side", "median_counts_rejected", "median_counts_retained"]
    dep = dep.sort_values(["app", "side"], key=lambda s: s.map(order) if s.name == "app" else s)
    dep = dep.assign(application=dep.app.map(name))[["application", "side", "median_counts_retained", "median_counts_rejected"]]
    cr = CR[["stratum", "mouse_or_sample", "units"] + [n for _, n in TOOLS]]
    lines = [
        "# Data summary: ConfidenceOT-UOT biological applications",
        "",
        "Built by `report_20261118/package_bio_results.py` from the tables in `data/`. Only ConfidenceOT-UOT is shown "
        "(M4-E gate, acceptance 0.99, production preprocessing `ranknm256-midrank|none|scale|cos|pca50`, saved fits, "
        "no refit). A rejected cell has no counterpart in the other sample; this is not death and not ancestry.",
        "",
        "## 1. Applications",
        "",
        md_table(ov[["name", "deck", "system", "shown_unit", "main_result", "independent_evidence"]]),
        "",
        "## 2. Shown OT unit per application (from `03_rejection_by_state.tsv` / `c_state_flows.tsv`)",
        "",
        "Rejected fraction = rejected cells / all cells of that side. Transported mass = total mass of the retained coupling. "
        "Per state (cells, rejected, rejected fraction, E = P(reject | state) / P(reject)): `03_rejection_by_state.tsv`; "
        "for zebrafish and IWR-1 it lists the 11 plotted states, so its cells do not add up to the side totals here.",
        "",
        md_table(u.drop(columns=[c for c in u.columns if c.endswith("listed_states")], errors="ignore")),
        "",
        "## 3. Sequencing depth of retained and rejected cells (median total counts, `07_qc_retained_vs_rejected.tsv`)",
        "",
        "Shown unit of each application; detected genes, mitochondrial and ribosomal fractions are in the tsv. "
        "Zebrafish panel l shows rejection per depth quartile.",
        "",
        md_table(dep),
        "",
        "## 4. CRISPR lineage: same-clade overlap on retained cells (`06_crispr_same_clade_overlap.tsv`)",
        "",
        "Mean over each mouse's units. Blank: no unit passed the CNV full-coverage rule; the number of units that ran per "
        "tool is in the tsv. No tool and no beta is selected.",
        "",
        md_table(cr),
        "",
        "## 5. Figure 1 and Figure 2 (Splatter)",
        "",
    ]
    for F in (C.FIG1, C.FIG2):
        lines += [f"**{F['title']}**", ""] + [f"- {x}" for x in F["findings"]] + [""]
    lines += [
        "Every panel's result, for both method figures and all eight applications, is in `05_panel_results.tsv` "
        "(the slide text).",
        "",
        "## 6. Summary tables",
        "",
        "| File | Content |",
        "|---|---|",
        "| `01_applications_overview.tsv` | question, data, shown unit, main result, validation, limits per application |",
        "| `02_shown_units_rejection.tsv` | cells, retained, rejected fraction per side, transported mass, per shown unit |",
        "| `03_rejection_by_state.tsv` | per state and side: cells, rejected, rejected fraction, E |",
        "| `04_top8_state_flows.tsv` | 8 largest state-to-state flows per shown unit (mass and T_ab) |",
        "| `05_panel_results.tsv` | what every panel shows and its result (Figures 1-2, eight applications) |",
        "| `06_crispr_same_clade_overlap.tsv` | CRISPR same-clade overlap per mouse, RNA and seven CNV tools, units that ran |",
        "| `07_qc_retained_vs_rejected.tsv` | depth, genes, mitochondrial and ribosomal fraction of retained vs rejected cells |",
    ]
    (out / "summary" / "DATA_SUMMARY.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_readme(out: Path):
    apps = "\n".join(f"| `{a['key']}` | {a['name']} | {'main' if a['key'] in MAIN_APPS else 'more_applications'} | {a['unit']} |"
                     for a in C.APPS)
    txt = f"""# ConfidenceOT-UOT biological results package

Everything behind the two bio decks in one folder. Built by `report_20261118/package_bio_results.py`.

## Folders

| Folder | Content |
|---|---|
| `slides/` | `ConfidenceOT_bio_20261202_main` (Figures 1-2, sciPlex2, zebrafish, CRISPR lineage, summary) and `ConfidenceOT_bio_20261202_more_applications` (IWR-1, Kang, LARRY, França x2, Watermelon, summary); .pptx and .pdf |
| `notes/` | `BIO_MAIN_APPLICATIONS_NOTE.md` (technical details and biological meaning of sciPlex2 and zebrafish), framework README, Figure 1 / Figure 2 captions and sources |
| `figures/` | composite Figure 1, Figure 2, and each application's main and QC figure (.png, .pdf); single panels are in the decks |
| `data/` | the tables behind every plotted panel, copied unchanged: `figure1/`, `figure2/`, `applications/<app>/source_data/` (+ captions, analysis manifest), `crispr_lineage/` |
| `summary/` | `DATA_SUMMARY.md` and summary tables 01-07 |

## Applications

| Folder | Application | Deck | Shown OT unit |
|---|---|---|---|
{apps}

## Table names in `data/applications/<app>/source_data/`

Letters follow the figure panels: `b_umap_cells` (display embedding, per cell), `c_links` / `c_state_flows`,
`d1_composition`, `e_retain_reject`, `f_transitions`, `g_markers`, `h_deg_*`, `i_gsea_all_sets` (all 50 hallmark
sets) or `i_programme_auroc` (zebrafish, IWR-1), `j_ot_weighted_delta`, `k_*` / `l_*` (validation), `supp_qc`.
Panel definitions are in each `captions.md`.

## Not included

`biological_interpretation.md` of the framework is left out: two of its lines overstate the data (França acute says
both pools reproduce, but A320 target retained is 0.06 in R1 vs 0.50 in R2; França escalation says naive -> late
stages "lose most", but 0.50 / 0.61 are retained). The decks, the note and `05_panel_results.tsv` use the data.
"""
    (out / "README.md").write_text(txt, encoding="utf-8")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    out = a.out if a.out.is_absolute() else HERE / a.out
    collect(out)
    res = summarise(out)
    write_summary_md(out, *res)
    write_readme(out)
    n = sum(1 for p in out.rglob("*") if p.is_file())
    size = sum(p.stat().st_size for p in out.rglob("*") if p.is_file()) / 1e6
    print(f"{out}: {n} files, {size:.0f} MB")


if __name__ == "__main__":
    main()
