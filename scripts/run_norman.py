"""Additive baseline on Norman pairs. Writes results/norman_*.csv

SUPPORTING RESULT. CellGemma was fine-tuned on part of this dataset and Google has not
published which pairs were held out. "est_both_seen" is a community ESTIMATE of the
held-out pairs whose two single genes were in training.
"""
import json
import pathlib

import numpy as np
import pandas as pd

from baselinefirst import baselines as bl
from baselinefirst import metrics
from baselinefirst.stats import bootstrap_mean

OLD_NAMES = {"MIDEAS": "ELMSAN1"}
ROOT = pathlib.Path(__file__).resolve().parents[1]


def main():
    z = np.load(ROOT / "data/processed/norman.npz")
    genes, pairs = z["genes"], [tuple(p) for p in z["pairs"]]
    S, T = z["D_single"].astype(float), z["D_pair"].astype(float)
    col = {g: i for i, g in enumerate(genes)}
    preds = {"no_change": bl.no_change(*T.shape), "training_mean": bl.training_mean(S, len(T)),
             "additive": bl.additive(S, z["singles"], pairs), "replicate_halves": z["D_a"].astype(float)}
    splits = json.load(open(ROOT / "data/raw/estimated_splits/cellgemma_splits.json"))
    est = splits["genetic"]["norman_2019"]["test_splits"]["both_genes_seen"]
    est = {tuple(sorted(OLD_NAMES.get(g, g) for g in p.split("+"))) for p in est}
    assert est <= set(pairs), est - set(pairs)
    rows = []
    for m, P in preds.items():
        truth = z["D_b"].astype(float) if m == "replicate_halves" else T
        for i, p in enumerate(pairs):
            skip = [col[g] for g in p if g in col]
            rows.append({"method": m, "pair": "+".join(p), "est_both_seen": p in est, "n_cells": z["n_cells"][i],
                         **metrics.score(P[i], truth[i], z["fdr"][i], skip)})
    R = pd.DataFrame(rows)
    out = []
    for name, sub in (("all_pairs", R), ("est_both_seen", R[R.est_both_seen])):
        for (m, c) in ((m, c) for m in preds for c in R.columns[5:]):
            a, lo, hi, n = bootstrap_mean(sub[sub.method == m][c])
            out.append({"pairs": name, "method": m, "metric": c, "mean": a, "lo": lo, "hi": hi, "n_pairs": n})
    O = pd.DataFrame(out)
    R.to_csv(ROOT / "results/norman_per_pair.csv", index=False)
    O.to_csv(ROOT / "results/norman_summary.csv", index=False)
    O["cell"] = O.apply(lambda r: "n/a" if np.isnan(r["mean"]) else f"{r['mean']:.3f} [{r.lo:.3f}, {r.hi:.3f}]", axis=1)
    for name in O.pairs.unique():
        o = O[O.pairs == name]
        print(name, o.n_pairs.max(), "\n", o.pivot(index="metric", columns="method", values="cell")[list(preds)].to_string())


if __name__ == "__main__":
    main()
