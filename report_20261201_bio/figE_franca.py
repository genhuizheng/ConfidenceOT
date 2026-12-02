"""Figure E | França et al. 2024 (resistance continuum): stepwise drug escalation preserves transcriptional correspondence between
adjacent stages while the naive -> late distance grows; acute persisters keep naive counterparts, adapted cells do not.

    python figE_franca.py   (data: results/cancer_pilots_20261201/analysis, from cancer_pilots_20261201/04_pilot_story.py + local GSEA)
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from common import MCOL, METHODS, MSHORT, OUT, REPO, fs, gl, method_legend, nes_heatmap, sch_frame, tsv, write_data

NAME = "FigureE_Franca2024_resistance_continuum"
P = REPO / "results/cancer_pilots_20261201/analysis"
SERIES = {"fk": ("Kuramochi + olaparib (µM)", ["C", "T1", "T2.5", "T5", "T10", "T20", "T40", "T80", "T160", "T320"], [6, 16, 39, 69, 119, 139, 179, 224, 271, 311],
                 [("C", "T10"), ("C", "T320")]),
          "fa": ("A375 + dabrafenib (µM)", ["C", "T003", "T006", "T0125", "T0250", "T05", "T1", "T2", "T4"], [5, 15, 22, 28, 34, 41, 48, 53, 58], []),
          "fp": ("PC9 + osimertinib (µM)", ["C", "T0008", "T0016", "T0032", "T0075", "T0150", "T0300", "T0600", "T1.2"], [5, 12, 21, 30, 37, 45, 51, 58, 68],
                 [("C", "T1.2"), ("C", "P1.2")])}
DOSE = {"C": "0", "T1": "1", "T2.5": "2.5", "T5": "5", "T10": "10", "T20": "20", "T40": "40", "T80": "80", "T160": "160", "T320": "320",
        "T003": ".03", "T006": ".06", "T0125": ".125", "T0250": ".25", "T05": ".5", "T2": "2", "T4": "4", "T0008": ".008", "T0016": ".016",
        "T0032": ".032", "T0075": ".075", "T0150": ".15", "T0300": ".3", "T0600": ".6", "T1.2": "1.2", "P1.2": "1.2 acute"}
SCOL = {"S1": "#9DBBD6", "S2": "#5B8DB8", "S3": "#7FB07F", "S4": "#C9A54B", "S5": "#B07AA1", "C": "#D9D9D9"}
GENES = {"cycling": ["MKI67", "TOP2A", "CCNB1", "MCM2"], "interferon": ["IFI27", "ISG15", "IFITM1", "IFI6", "MX1"],
         "EMT": ["VIM", "FN1", "TGFBI", "SERPINE1", "COL1A1"], "stress / p53": ["CDKN1A", "GDF15", "MDM2"]}


def panel_a(sh):
    sh.panel("a", 0.00, 7.70, 2.45, 10.00, "Design (schematic)")
    ax = sh.ax(0.05, 7.75, 2.35, 1.95); ax.set_xlim(0, 2.35); ax.set_ylim(0, 1.95); fs.blank(ax); sch_frame(ax)
    gl.label(ax, 1.17, 1.82, "dose escalation: each stage seeds the next", size=fs.FS_ANNOT)
    for k, (tag, (lab, st, days, _)) in enumerate(SERIES.items()):
        y = 1.50 - k * 0.30
        ax.plot([0.15, 2.15], [y, y], color=fs.RULE, lw=0.6)
        xs = np.interp(days, [days[0], days[-1]], [0.15, 2.15])
        ax.scatter(xs, np.full(len(xs), y), s=6, color=fs.INK, zorder=3)
        ax.text(0.15, y + 0.07, lab.split(" (")[0] + f", day {days[0]}-{days[-1]}", fontsize=fs.FS_SMALL, va="bottom")
    gl.label(ax, 1.17, 0.45, "acute arm: naive cells 9 days at one dose\n(Kuramochi 10 / 320 µM, 2 replicate pools; PC9 1.2 µM)", size=fs.FS_SMALL)
    gl.label(ax, 1.17, 0.12, "OT on RNA only; one unit per adjacent pair or naive -> X", size=fs.FS_SMALL)


def step_table(summ):
    rows = []
    for tag, (lab, st, days, jumps) in SERIES.items():
        pairs = [(a, b) for a, b in zip(st[:-1], st[1:])] + jumps
        for k, (a, b) in enumerate(pairs):
            job = f"{tag}_{a}_{b}"
            for m in METHODS:
                r = summ[(summ.job == job) & (summ.method == m)]
                if len(r):
                    rows.append({"series": tag, "pair": f"{a}->{b}", "step": k, "jump": (a, b) in jumps, "method": m,
                                 "target_retained": r.target_retained.iloc[0], "source_retained": r.source_retained.iloc[0],
                                 "transported_mass": r.transported_mass.iloc[0]})
    return pd.DataFrame(rows)


def panel_b(sh, steps):
    sh.panel("b", 2.50, 7.70, 7.20, 10.00, "Adjacent stages keep their counterparts; naive -> late do not (target cells retained)")
    for k, (tag, (lab, st, days, jumps)) in enumerate(SERIES.items()):
        ax = sh.ax(2.95 + k * 1.45, 8.15, 1.20, 1.35); fs.tidy(ax)
        s = steps[steps.series == tag]
        for m, ls in (("ConfidenceOT-UOT", "-"), ("ConfidenceOT-BOT", "--")):
            a = s[(s.method == m) & ~s.jump].sort_values("step")
            ax.plot(a.step, a.target_retained, color=MCOL[m], ls=ls, lw=1.0, marker="o", ms=2.5)
            j = s[(s.method == m) & s.jump]
            ax.scatter(len(st) - 1 + np.arange(len(j)) + 0.6, j.target_retained, s=12, marker="D", color=MCOL[m], lw=0, zorder=3)
        ticks = [f"{DOSE[a]}>{DOSE[b]}" for a, b in zip(st[:-1], st[1:])] + [f"C>{DOSE[b]}" for _, b in jumps]
        ax.set_xticks(list(range(len(st) - 1)) + list(len(st) - 1 + np.arange(len(jumps)) + 0.6))
        ax.set_xticklabels(ticks, rotation=90, fontsize=4.9)
        ax.set_ylim(0, 1.05); ax.set_yticks([0, 0.5, 1]); ax.set_title(lab, fontsize=fs.FS_SMALL)
        if k == 0:
            ax.set_ylabel("target cells retained")
            ax.text(0.03, 0.04, "— CoT-UOT  - - CoT-BOT  diamond: naive -> X", transform=ax.transAxes, fontsize=fs.FS_SMALL)
        if jumps:
            ax.axvline(len(st) - 1.7, **fs.REF_KW)


def panel_c(sh, al):
    sh.panel("c", 0.00, 5.10, 3.55, 7.50, "Kuramochi: authors' continuum states (G1 cells) per stage")
    ax = sh.ax(0.55, 5.85, 2.85, 1.25); fs.tidy(ax)
    st = SERIES["fk"][1]
    a = al[(al.method == "BOT") & al.job.str.startswith("fk_") & (al.label != "not G1")]
    comp = {}
    for s_ in st:
        prev = st[st.index(s_) - 1] if s_ != "C" else None
        r = a[(a.job == f"fk_{prev}_{s_}") & (a.side == "target")] if s_ != "C" else a[(a.job == "fk_C_T1") & (a.side == "source")]
        comp[s_] = r.groupby("label").cells.sum()
    C = pd.DataFrame(comp).fillna(0).T
    C = C.div(C.sum(1), axis=0)
    left = np.zeros(len(C))
    for lab in ["C", "S1", "S2", "S3", "S4", "S5"]:
        if lab in C:
            ax.bar(range(len(C)), C[lab], 0.75, bottom=left, color=SCOL[lab], label=lab if lab != "C" else "control")
            left += C[lab].to_numpy()
    ax.set_xticks(range(len(C))); ax.set_xticklabels([DOSE[s_] for s_ in C.index]); ax.set_xlabel("olaparib stage (µM)")
    ax.set_ylabel("share of G1 cells"); ax.set_ylim(0, 1)
    ax.legend(ncol=6, fontsize=fs.FS_SMALL, loc="lower center", bbox_to_anchor=(0.5, 1.0), handlelength=0.8, columnspacing=0.8)
    return C.reset_index().rename(columns={"index": "stage"})


def panel_d(sh, fl):
    sh.panel("d", 3.60, 5.10, 7.20, 7.50, "State-consistent correspondence at the two state transitions")
    specs = [("fk_T10_T20", "S3", "S3", "10 > 20 µM: S3 -> S3"), ("fk_T10_T20", "S4", "S4", "10 > 20 µM: S4 -> S4"),
             ("fk_T10_T20", "S4", "S2", "10 > 20 µM: S4 -> S2"), ("fk_T80_T160", "S4", "S5", "80 > 160 µM: S4 -> S5"),
             ("fk_T80_T160", "S3", "S5", "80 > 160 µM: S3 -> S5")]
    ax = sh.ax(5.00, 5.50, 1.55, 1.55); fs.tidy(ax); out = []
    for i, (job, a, b, lab) in enumerate(specs):
        r = fl[(fl.job == job) & (fl.source_label == a) & (fl.target_label == b)]
        for j, m in enumerate(METHODS):
            v = r[r.method == m].share_of_source_label_mass
            if len(v):
                ax.scatter(v.iloc[0], i + (j - 1.5) * 0.16, s=10, color=MCOL[m], lw=0, zorder=3)
        ax.scatter(r.target_label_cell_share.iloc[0], i, s=18, marker="|", color=fs.INK, lw=0.8)
        out.append(r)
    ax.set_yticks(range(len(specs))); ax.set_yticklabels([s[3] for s in specs]); ax.invert_yaxis()
    ax.set_xlim(0, 1); ax.set_xticks([0, 0.5, 1]); ax.set_xlabel("share of the source state's mass")
    method_legend(ax, 1.03, 0.95, dy=0.12); ax.text(1.03, 0.40, "| target state's\n  cell share", transform=ax.transAxes, fontsize=fs.FS_SMALL, va="top")
    return pd.concat(out)


def panel_e(sh, summ):
    sh.panel("e", 0.00, 2.55, 3.55, 4.95, "Kuramochi naive -> acute persisters (P) vs adapted (A), 2 pools")
    out = []
    for k, (col, lab) in enumerate((("target_retained", "target cells retained"), ("source_retained", "naive cells retained"))):
        ax = sh.ax(0.55 + k * 1.55, 2.95, 1.25, 1.50); fs.tidy(ax)
        conds = ["T10.P", "T320.P", "T10.A", "T320.A"]
        for i, c in enumerate(conds):
            for j, m in enumerate(("ConfidenceOT-BOT", "ConfidenceOT-UOT")):
                v = summ[summ.job.isin([f"ku_C_{c}_R1", f"ku_C_{c}_R2"]) & (summ.method == m)]
                ax.scatter(np.full(len(v), i + (j - 0.5) * 0.25), v[col], s=10, color=MCOL[m], lw=0, zorder=3)
                out.append(v.assign(condition=c))
        ax.set_xticks(range(4)); ax.set_xticklabels(["10 P", "320 P", "10 A", "320 A"]); ax.set_ylim(0, 1.05); ax.set_yticks([0, 0.5, 1])
        ax.set_ylabel(lab); ax.axvline(1.5, **fs.REF_KW)
    return pd.concat(out)


def panel_f(sh, gs):
    sh.panel("f", 3.60, 0.00, 7.20, 4.95, "Hallmark GSEA, rejected vs retained (all 50; dot FDR < 0.05)")
    jobs = [f"ku_C_{c}_{r}" for c in ("T10.P", "T320.P", "T10.A", "T320.A") for r in ("R1", "R2")]
    g = gs[gs.job.isin(jobs)].copy()
    g["col"] = g.side.map({"source": "naive", "target": "treated"}) + " " + g.job.str.replace("ku_C_", "").str.replace("_", " ")
    order = [f"{s} {c} {r}" for s in ("naive", "treated") for c in ("T10.P", "T320.P", "T10.A", "T320.A") for r in ("R1", "R2")]
    order = [o for o in order if o in set(g.col)]
    M = g.pivot_table(index="Term", columns="col", values="NES").reindex(columns=order)
    F = g.pivot_table(index="Term", columns="col", values="fdr").reindex(columns=order)
    rows = M.mean(1).sort_values(ascending=False).index
    ax = sh.ax(5.20, 0.85, 1.55, 3.75); cax = sh.ax(6.85, 3.85, 0.05, 0.70)
    nes_heatmap(sh, ax, M.loc[rows], F.loc[rows], cax=cax)
    for lab in ax.get_yticklabels():
        t = lab.get_text()
        if any(k in t for k in ("interferon", "epithelial", "e2f", "g2m")):
            lab.set_color(fs.REJECT)
    return M.reset_index().melt(id_vars="Term", var_name="contrast", value_name="NES").merge(F.reset_index().melt(id_vars="Term", var_name="contrast", value_name="fdr"))


def panel_g(sh):
    sh.panel("g", 0.00, 0.00, 3.55, 2.45, "Genes, rejected vs retained (Wilcoxon z, CoT-UOT, R1 / R2)")
    cols = [("ku_C_T320.P", "source", "naive vs P320"), ("ku_C_T320.P", "target", "P320 cells"), ("ku_C_T10.A", "target", "A10 cells"),
            ("ku_C_T320.A", "target", "A320 cells")]
    genes = [g for v in GENES.values() for g in v]
    M = np.full((len(genes), len(cols) * 2), np.nan); labels = []
    for j, (job, side, lab) in enumerate(cols):
        for r_, rep in enumerate(("R1", "R2")):
            f = P / f"de_{job}_{rep}_{side}.tsv.gz"
            labels.append(f"{lab} {rep}")
            if f.exists():
                de = pd.read_csv(f, sep="\t", index_col=0)
                M[:, 2 * j + r_] = de.z.reindex(genes).to_numpy()
    ax = sh.ax(1.05, 0.85, 1.85, 1.30)
    im = ax.imshow(M, cmap="RdBu_r", vmin=-10, vmax=10, aspect="auto")
    ax.set_yticks(range(len(genes))); ax.set_yticklabels(genes, style="italic", fontsize=4.9)
    ax.set_xticks(range(len(labels))); ax.set_xticklabels(labels, rotation=90, fontsize=4.9)
    y0 = 0
    for k, v in GENES.items():
        ax.axhline(y0 - 0.5, color="white", lw=0.8)
        ax.text(-0.30, 1 - (y0 + len(v) / 2) / len(genes), k, transform=ax.transAxes, fontsize=fs.FS_SMALL, va="center", ha="right")
        y0 += len(v)
    cax = sh.ax(3.00, 1.20, 0.05, 0.70); cb = sh.fig.colorbar(im, cax=cax); cb.set_ticks([-10, 0, 10]); cb.outline.set_linewidth(0.4); cb.ax.tick_params(labelsize=5.0)
    return pd.DataFrame(M, index=genes, columns=labels).reset_index()


def main():
    fs.apply()
    summ, al, fl, gs, pr = (tsv(P / f"{k}.tsv") for k in ("summary", "author_labels", "label_flows", "gsea_hallmark", "programmes"))
    sh = fs.Sheet(7.20, 10.05, NAME)
    panel_a(sh); steps = step_table(summ); panel_b(sh, steps); c = panel_c(sh, al); d = panel_d(sh, fl); e = panel_e(sh, summ)
    f = panel_f(sh, gs); g = panel_g(sh)
    sh.save(OUT)
    write_data(NAME, {"b_step_retention": steps, "c_author_states_per_stage": c, "d_state_flows": d, "e_acute_vs_adapted": e,
                      "f_gsea": f, "g_gene_z": g, "summary_all_methods": summ[summ.job.str.match(r"^(fk|fa|fp|ku)_")],
                      "depth_auroc": pr[pr.job.str.match(r"^(fk|fa|fp|ku)_")]})


if __name__ == "__main__":
    main()
