"""Collect the main bio deck, its notes and the tables behind its Splatter and application figures into one folder,
plus summary tables. Scope (user 2026-12-16): the two applications sciPlex2 and zebrafish only; no Splatter (Figure 1-2) or
CRISPR lineage data and none of the six applications of the companion deck.

    python -I package_bio_results.py --out out/bio_results_package_20261216

Layout of the folder:
    slides/    the two-application deck (two_app_deck.py, slides copied unchanged from the hand-edited main deck) + .pdf
    notes/     BIO_MAIN_APPLICATIONS_NOTE.md, framework README
    figures/   the two applications' main figures
    data/      source_data of those figures, copied unchanged
    summary/   DATA_SUMMARY.md and summary tables 01-06 (built here from the copied data)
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

FW = ROOT / "report_20261201_bio" / "framework"
DECK = "ConfidenceOT_bio_20261202_sciplex2_zebrafish"   # two_app_deck.py, cut from the hand-edited main deck
APPS = [a for a in C.APPS if a["key"] in ("sciplex2", "zebrafish")]
NAME = {a["key"]: a["name"] for a in APPS}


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
    pptx, pdf = HERE / "out" / f"{DECK}.pptx", HERE / "out" / f"{DECK}.pdf"
    assert pdf.stat().st_mtime >= pptx.stat().st_mtime, "PDF older than the edited .pptx: export it again first"
    cp(pptx, out / "slides" / pptx.name); cp(pdf, out / "slides" / pdf.name)
    cp(HERE / "BIO_MAIN_APPLICATIONS_NOTE.md", out / "notes" / "BIO_MAIN_APPLICATIONS_NOTE.md")
    cp(FW / "README.md", out / "notes" / "framework_README.md")
    for a in APPS:
        d, k = FW / a["key"], a["key"]
        cp(d / "source_data", out / "data" / "applications" / k / "source_data")
        for f in ("captions.md", "analysis_manifest.json"):
            cp(d / f, out / "data" / "applications" / k / f)
        for ext in ("png", "pdf"):
            cp(d / f"main_figure.{ext}", out / "figures" / "applications" / f"{k}_main_figure.{ext}")


def summarise(out: Path):
    S = out / "summary"; S.mkdir(parents=True, exist_ok=True)
    D = out / "data" / "applications"

    ov = pd.DataFrame([{"app": a["key"], "name": a["name"], "system": a["system"], "shown_unit": a["unit"],
                        "question": a["question"], "main_result": a["summary"], "independent_evidence": a["evidence"],
                        "validation": a["validation"], "limits": a["limits"]} for a in APPS])
    ov.to_csv(S / "01_applications_overview.tsv", sep="\t", index=False)

    units, states, flows, qc = [], [], [], []
    for a in APPS:
        k = a["key"]; src = D / k / "source_data"
        e = pd.read_csv(src / "e_retain_reject.tsv", sep="\t")
        c = pd.read_csv(src / "c_state_flows.tsv", sep="\t")
        for job, g in e.groupby("job"):
            row = {"app": k, "job": job}
            for side in ("source", "target"):
                # e lists the plotted states only (zebrafish: 11 of more); the side totals come from its own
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
        qc.append(pd.read_csv(src / "supp_qc.tsv", sep="\t").assign(app=k))
    U = pd.DataFrame(units)
    U.to_csv(S / "02_shown_units_rejection.tsv", sep="\t", index=False)
    st = pd.concat(states)[["app", "job", "side", "state", "cells", "retained", "rejected", "rejected_fraction", "E_k",
                            "share_of_all_rejected", "overall_rejected_fraction"]]
    st.to_csv(S / "03_rejection_by_state.tsv", sep="\t", index=False)
    fl = pd.concat(flows)[["app", "job", "source_state", "target_state", "mass_ab", "T_ab", "source_state_cells",
                           "source_state_retained", "target_state_cells", "target_state_retained", "transported_mass"]]
    fl.to_csv(S / "04_top8_state_flows.tsv", sep="\t", index=False)

    pr = []
    for a in APPS:
        pr += [{"figure": a["name"], "panel": p, "title": t, "shown": s, "result": r} for p, (t, s, r) in a["panels"].items()]
    pd.DataFrame(pr).to_csv(S / "05_panel_results.tsv", sep="\t", index=False)

    Q = pd.concat(qc)
    Q.to_csv(S / "06_qc_retained_vs_rejected.tsv", sep="\t", index=False)
    return ov, U, st, fl, Q


def write_summary_md(out: Path, ov, U, st, fl, Q):
    u = U.assign(application=U.app.map(NAME))[["application", "job", "source_cells", "source_rejected_fraction",
                                               "target_cells", "target_rejected_fraction", "transported_mass"]]
    s = st.assign(application=st.app.map(NAME))[["application", "side", "state", "cells", "rejected", "rejected_fraction", "E_k"]]
    f = fl.assign(application=fl.app.map(NAME))[["application", "source_state", "target_state", "mass_ab", "T_ab"]]
    dep = Q[Q.metric == "total_counts"].pivot_table(index=["app", "side"], columns="retained", values="median").reset_index()
    dep.columns = ["app", "side", "median_counts_rejected", "median_counts_retained"]
    dep = dep.assign(application=dep.app.map(NAME))[["application", "side", "median_counts_retained", "median_counts_rejected"]]
    lines = [
        "# Data summary: sciPlex2 and zebrafish applications",
        "",
        "Built by `report_20261118/package_bio_results.py` from the tables in `data/`. Only ConfidenceOT-UOT is shown "
        "(M4-E gate, acceptance 0.99, production preprocessing `ranknm256-midrank|none|scale|cos|pca50`, saved fits, "
        "no refit). A rejected cell has no counterpart in the other sample; this is not death and not ancestry.",
        "",
        "## 1. Applications",
        "",
        md_table(ov[["name", "system", "shown_unit", "main_result", "independent_evidence"]]),
        "",
        "## 2. Shown OT unit (`02_shown_units_rejection.tsv`)",
        "",
        "Rejected fraction = rejected cells / all cells of that side. Transported mass = total mass of the retained coupling.",
        "",
        md_table(u),
        "",
        "## 3. Rejection per state (`03_rejection_by_state.tsv`)",
        "",
        "E = P(reject | state) / P(reject). Zebrafish lists the 11 plotted states, so its cells do not add up to the side "
        "totals in section 2.",
        "",
        md_table(s),
        "",
        "## 4. Eight largest state-to-state flows (`04_top8_state_flows.tsv`)",
        "",
        "mass_ab = coupling mass from state a to state b (retained cells); T_ab = mass_ab / outgoing mass of state a.",
        "",
        md_table(f),
        "",
        "## 5. Sequencing depth of retained and rejected cells (median total counts, `06_qc_retained_vs_rejected.tsv`)",
        "",
        "Detected genes, mitochondrial and ribosomal fractions are in the tsv. Zebrafish panel l shows rejection per depth "
        "quartile (endocardium rejection is a depth effect).",
        "",
        md_table(dep),
        "",
        "## 6. Summary tables",
        "",
        "| File | Content |",
        "|---|---|",
        "| `01_applications_overview.tsv` | question, data, shown unit, main result, validation, limits |",
        "| `02_shown_units_rejection.tsv` | cells and rejected fraction per side, transported mass |",
        "| `03_rejection_by_state.tsv` | per state and side: cells, rejected, rejected fraction, E |",
        "| `04_top8_state_flows.tsv` | 8 largest state-to-state flows per shown unit (mass and T_ab) |",
        "| `05_panel_results.tsv` | what every panel shows and its result (sciPlex2, zebrafish), as on the slides |",
        "| `06_qc_retained_vs_rejected.tsv` | depth, genes, mitochondrial and ribosomal fraction of retained vs rejected cells |",
    ]
    (out / "summary" / "DATA_SUMMARY.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_readme(out: Path):
    apps = "\n".join(f"| `{a['key']}` | {a['name']} | {a['unit']} |" for a in APPS)
    txt = f"""# ConfidenceOT-UOT results package: sciPlex2 and zebrafish

The two biological applications of the main bio deck, their slides and the data behind their figures (user 2026-12-16: keep only
these two). Not included: Splatter (Figure 1-2) and CRISPR lineage data, and the six applications of the companion deck. Built by `report_20261118/package_bio_results.py`.

## Folders

| Folder | Content |
|---|---|
| `slides/` | `{DECK}` (.pptx and .pdf): title slide plus the sciPlex2 and zebrafish slides, copied unchanged from the hand-edited main deck |
| `notes/` | `BIO_MAIN_APPLICATIONS_NOTE.md` (technical details and biological meaning of sciPlex2 and zebrafish), framework README |
| `figures/` | the two applications' main figures (.png, .pdf); single panels are in the deck |
| `data/` | tables behind every plotted panel, copied unchanged: `applications/<app>/source_data/` (+ captions, analysis manifest) |
| `summary/` | `DATA_SUMMARY.md` and summary tables 01-06 |

## Applications

| Folder | Application | Shown OT unit |
|---|---|---|
{apps}

## Table names in `data/applications/<app>/source_data/`

Letters follow the figure panels: `b_umap_cells` (display embedding, per cell), `c_links` / `c_state_flows`,
`d1_composition`, `e_retain_reject`, `f_transitions`, `g_markers`, `h_deg_*`, `i_gsea_all_sets` (sciPlex2, all 50
hallmark sets) or `i_programme_auroc` (zebrafish), `j_ot_weighted_delta`, `k_*` / `l_*` (validation), `supp_qc`.
Panel definitions are in each `captions.md`.
"""
    (out / "README.md").write_text(txt, encoding="utf-8")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    out = a.out if a.out.is_absolute() else HERE / a.out
    if out.exists():   # empty it in place (the folder itself may be open elsewhere)
        for q in out.iterdir():
            shutil.rmtree(q) if q.is_dir() else q.unlink()
    collect(out)
    res = summarise(out)
    write_summary_md(out, *res)
    write_readme(out)
    n = sum(1 for p in out.rglob("*") if p.is_file())
    size = sum(p.stat().st_size for p in out.rglob("*") if p.is_file()) / 1e6
    print(f"{out}: {n} files, {size:.0f} MB")


if __name__ == "__main__":
    main()
