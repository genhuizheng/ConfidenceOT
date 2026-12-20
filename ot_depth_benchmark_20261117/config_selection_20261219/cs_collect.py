"""Collect cs_run.py outputs: STATUS.tsv (one row per fit), UNIFIED_per_fit.tsv, UNIFIED_groups.tsv, GATES.tsv (gate
statistics and decision per fit).

    python cs_collect.py --out OUT
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    w = pd.read_csv(a.out / "WORKLIST.tsv", sep="\t")
    st, uni, grp, gates = [], [], [], []
    for r in w.itertuples():
        o = a.out / "rows" / Path(r.out).parent.name / Path(r.out).name
        s = "DONE" if (o / "DONE").exists() else "ERROR" if (o / "ERROR").exists() else "FAILED" if (o / "FAILED").exists() else "missing"
        row = {"level": r.level, "replicate": r.replicate, "case": r.biological_case, "config_id": r.config_id, "status": s}
        if s == "ERROR":
            row["error"] = (o / "ERROR").read_text().strip().splitlines()[-1][:300]
        if s == "DONE":
            row |= json.loads((o / "DONE").read_text())
            uni.append(pd.read_csv(o / "unified_per_fit.tsv", sep="\t"))
            grp.append(pd.read_csv(o / "unified_groups.tsv", sep="\t").assign(config_id=r.config_id, level=r.level,
                                                                                replicate=r.replicate, case=r.biological_case))
            rec = json.loads((o / "record.json").read_text())
            gates.append({k: rec[k] for k in ("level", "replicate", "case", "pair_id", "config_id", "n_source", "n_target",
                                               "obs_gap", "ref_min", "dis_min", "open", "anchors", "disp_norm_median")}
                         | {f"fwd_{k}": v for k, v in rec["gate_forward"].items()}
                         | {f"swp_{k}": v for k, v in rec["gate_swapped"].items()})
        st.append(row)
    pd.DataFrame(st).to_csv(a.out / "STATUS.tsv", sep="\t", index=False)
    if uni:
        pd.concat(uni, ignore_index=True).to_csv(a.out / "UNIFIED_per_fit.tsv", sep="\t", index=False)
        pd.concat(grp, ignore_index=True).to_csv(a.out / "UNIFIED_groups.tsv", sep="\t", index=False)
        pd.DataFrame(gates).to_csv(a.out / "GATES.tsv", sep="\t", index=False)
    print(pd.DataFrame(st).status.value_counts().to_string())


if __name__ == "__main__":
    main()
