"""Local hallmark prerank (gseapy, 1,000 permutations, seed 20261201) on every DEG table of the framework export
(deg_<job>_<side>_<within>.tsv.gz, ranked by the Wilcoxon statistic of rejected vs retained). Zebrafish has no hallmark
collection: skipped (its figures use marker programmes instead). Writes <app>/gsea_hallmark.tsv.

    python fw_gsea.py <app> ...
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lineage_validation/app_bio_20261201"))
import bio_common as bc  # noqa: E402

FW = bc.REPO / "results/app_bio_20261201/analysis/framework"
for app in sys.argv[1:]:
    if app in ("zebrafish", "iwr1"):
        continue
    gmt = bc.GMT_MM if app == "larry" else bc.GMT_HS
    idx = pd.read_csv(FW / app / "deg_index.tsv", sep="\t")
    rows = []
    for _, r in idx.iterrows():
        within = "".join(c if c.isalnum() else "_" for c in str(r.within))[:40]
        d = pd.read_csv(FW / app / f"deg_{r.job}_{r.side}_{within}.tsv.gz", sep="\t")
        g = bc.prerank(d.set_index("gene")["statistic"], gmt)
        rows.append(g.assign(job=r.job, side=r.side, within=within, n_rejected=r.n_rejected, n_retained=r.n_retained))
    if rows:
        pd.concat(rows).to_csv(FW / app / "gsea_hallmark.tsv", sep="\t", index=False)
    print(app, len(rows), flush=True)
