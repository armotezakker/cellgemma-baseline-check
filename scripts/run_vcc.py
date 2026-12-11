"""Baselines on the 100 VCC test genes. Writes results/vcc_*.csv"""
import json
import pathlib

import numpy as np
import pandas as pd

from baselinefirst import baselines as bl
from baselinefirst import features, metrics
from baselinefirst.stats import bootstrap_mean

ROOT = pathlib.Path(__file__).resolve().parents[1]
ALPHAS = [0.03, 0.1, 0.3, 1, 3, 10, 30, 100, 1000]


def main():
    z = np.load(ROOT / "data/processed/vcc.npz")
    genes, train, test = z["genes"], z["train"], z["test"]
    D, T, q = z["D_train"].astype(float), z["D_test"].astype(float), z["fdr"]
    col = {g: i for i, g in enumerate(genes)}
    skip = [col.get(t, -1) for t in test]

    sentences = json.load(open(ROOT / "data/raw/kg_sentences.json"))
    sets = features.standard_sets(D, z["ctrl_units"], genes, train, test, sentences)
    best, err = bl.tune_linear({k: (lambda r, f=f: f(r)[: len(train)]) for k, f in sets.items()}, D, ALPHAS)
    cv = pd.Series(err).sort_values().rename("cv_mse").rename_axis(["features", "alpha"]).reset_index()
    cv["vs_training_mean"] = cv.cv_mse / err["training_mean", np.inf] - 1
    print("tuning on training genes only:\n", cv.head(5).to_string(), "\n", cv[cv.features == "training_mean"].to_string())
    mean = bl.training_mean(D, len(test))
    if best[0] == "training_mean":
        linear = mean
    else:
        F = sets[best[0]](np.arange(len(train)))
        linear = bl.LinearModel(best[1]).fit(F[: len(train)], D).predict(F[len(train):])

    preds = {"no_change": bl.no_change(*T.shape), "training_mean": mean, "linear": linear}
    rows = []
    for name, P in preds.items():
        disc = metrics.discrimination(P, T, skip)
        for i, t in enumerate(test):
            s = [skip[i]] if skip[i] >= 0 else []
            rows.append({"method": name, "gene": t, "n_cells": z["n_cells"][i], **metrics.score(P[i], T[i], q[i], s),
                         "discrimination": disc[i]})
    disc = metrics.discrimination(z["D_test_a"].astype(float), z["D_test_b"].astype(float), skip)
    for i, t in enumerate(test):
        s = [skip[i]] if skip[i] >= 0 else []
        rows.append({"method": "replicate_halves", "gene": t, "n_cells": z["n_cells"][i],
                     **metrics.score(z["D_test_a"][i].astype(float), z["D_test_b"][i].astype(float), q[i], s),
                     "discrimination": disc[i]})
    R = pd.DataFrame(rows)
    names = [c for c in R.columns if c not in ("method", "gene", "n_cells", "n_de")]
    out = []
    ref = R[R.method == "training_mean"].set_index("gene")
    for m in R.method.unique():
        r = R[R.method == m].set_index("gene")
        for c in names:
            a, lo, hi, n = bootstrap_mean(r[c])
            d, dlo, dhi, _ = bootstrap_mean(r[c] - ref[c])
            out.append({"method": m, "metric": c, "mean": a, "lo": lo, "hi": hi, "n_genes": n,
                        "diff_vs_mean": d, "diff_lo": dlo, "diff_hi": dhi})
    S = pd.DataFrame(out)
    res = ROOT / "results"
    R.to_csv(res / "vcc_per_gene.csv", index=False)
    S.to_csv(res / "vcc_summary.csv", index=False)
    cv.to_csv(res / "vcc_linear_tuning.csv", index=False)
    np.savez_compressed(ROOT / "data/processed/vcc_predictions.npz", genes=genes, test=test,
                        **{k: v.astype("f4") for k, v in preds.items()})
    S["cell"] = S.apply(lambda r: "n/a" if np.isnan(r["mean"]) else f"{r['mean']:.3f} [{r.lo:.3f}, {r.hi:.3f}]", axis=1)
    print(S.pivot(index="metric", columns="method", values="cell")[list(R.method.unique())].to_string())
    print(S[S.method == "linear"][["metric", "diff_vs_mean", "diff_lo", "diff_hi", "n_genes"]].to_string())

    shipped = {k.upper(): v for k, v in json.load(open(ROOT / "data/raw/vcc_decoder/mean_delta_global.json")).items()}
    both = [i for i, g in enumerate(genes) if g in shipped]
    ours, theirs = D.mean(0)[both], np.array([shipped[genes[i]] for i in both])
    print(f"our training mean vs the one shipped with CellGemma: r={metrics.pearson(ours, theirs):.3f}, "
          f"slope={(ours @ theirs) / (ours @ ours):.2f}, genes={len(both)}")


if __name__ == "__main__":
    main()
