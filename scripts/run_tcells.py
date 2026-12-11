"""Baselines on CD4+ T cells for VCC test genes, reported separately for each donor.

Truth: shift of one donor's summed cells from that donor's non-targeting guides
(log1p of counts per 10,000). Changed genes come from the authors' published test, which
pools all four donors. "other_donors" predicts a donor from the average of the other three.
"""
import json
import pathlib

import numpy as np
import pandas as pd

from baselinefirst import baselines as bl
from baselinefirst import features, metrics
from baselinefirst.stats import bootstrap_mean

ROOT = pathlib.Path(__file__).resolve().parents[1]
ALPHAS = [0.03, 0.1, 0.3, 1, 3, 10, 30, 100, 1000]
MIN_CELLS = 20  # per gene and donor; 50 would leave only 28-32 test genes per condition
DONOR = {"CE0008162": "D1", "CE0010866": "D2", "CE0008678": "D3", "CE0006864": "D4"}  # authors' numbering


def main():
    z = np.load(ROOT / "data/processed/tcells.npz")
    prof = pd.read_csv(ROOT / "data/processed/tcells_profiles.csv")
    info = pd.read_csv(ROOT / "data/processed/tcells_test_info.csv")
    genes, train = z["genes"], z["train"]
    C = z["counts"].astype(float)
    L = np.log1p(C / C.sum(1, keepdims=True) * 1e4)
    at = {tuple(k): i for i, k in enumerate(prof[["name", "donor_id", "culture_condition"]].to_numpy())}
    col = {}
    for i, g in enumerate(genes):
        col.setdefault(g, i)
    sentences = json.load(open(ROOT / "data/raw/kg_sentences.json"))
    donors = sorted(prof.donor_id.unique(), key=DONOR.get)
    rows, tuned = [], []
    for cond in ("Rest", "Stim8hr", "Stim48hr"):
        ok = info[(info.culture_condition == cond) & info.ontarget_significant.astype(bool)
                  & ~info.distal_offtarget_flag.astype(bool) & ~info.neighboring_gene_KD.astype(bool)]

        def usable(t):
            r = [at.get((t, d, cond)) for d in donors]
            return all(i is not None and prof.n_cells[i] >= MIN_CELLS for i in r)

        ok = ok[ok.target_contrast_gene_name.map(usable)]
        test = list(ok.target_contrast_gene_name)
        q = np.nan_to_num(z["fdr"][ok.fdr_row.to_numpy()], nan=1.0)
        tr = [t for t in train if usable(t)]

        def shifts(names, ctrl):
            return np.stack([L[[at[t, d, cond] for t in names]] - L[at[ctrl, d, cond]] for d in donors])

        D, T = shifts(tr, "ctrl_train"), shifts(test, "ctrl_test")
        F = features.string_partners(sentences, [*tr, *test])
        best, err = bl.tune_linear({"string": lambda r: F[: len(tr)]}, D.mean(0), ALPHAS, repeats=2)
        tuned.append({"condition": cond, "n_train": len(tr), "n_test": len(test), "features": best[0], "alpha": best[1],
                      "cv_vs_mean": err[best] / err["training_mean", np.inf] - 1})
        skip = [col.get(t, -1) for t in test]
        for j, d in enumerate(donors):
            mean = bl.training_mean(D[j], len(test))
            lin = mean if best[0] == "training_mean" else (
                bl.LinearModel(best[1]).fit(F[: len(tr)], D[j]).predict(F[len(tr):]))
            preds = {"no_change": bl.no_change(*T[j].shape), "training_mean": mean, "linear": lin,
                     "other_donors": np.delete(T, j, 0).mean(0)}
            for m, P in preds.items():
                disc = metrics.discrimination(P, T[j], skip)
                for i, t in enumerate(test):
                    rows.append({"condition": cond, "donor": DONOR[d], "method": m, "gene": t,
                                 "n_cells": prof.n_cells[at[t, d, cond]],
                                 **metrics.score(P[i], T[j][i], q[i], [skip[i]] if skip[i] >= 0 else []),
                                 "discrimination": disc[i]})
    R = pd.DataFrame(rows)
    out = []
    for (c, d, m), r in R.groupby(["condition", "donor", "method"], sort=False):
        for x in R.columns[6:]:
            a, lo, hi, n = bootstrap_mean(r[x])
            out.append({"condition": c, "donor": d, "method": m, "metric": x, "mean": a, "lo": lo, "hi": hi, "n_genes": n})
    S = pd.DataFrame(out)
    R.to_csv(ROOT / "results/tcells_per_gene.csv", index=False)
    S.to_csv(ROOT / "results/tcells_summary.csv", index=False)
    print(pd.DataFrame(tuned).to_string())
    S["cell"] = S.apply(lambda r: "n/a" if np.isnan(r["mean"]) else f"{r['mean']:.3f} [{r.lo:.3f}, {r.hi:.3f}] n={r.n_genes}", axis=1)
    for x in ("pearson_delta_all", "pearson_delta_de", "overlap_at_50", "mae_all", "discrimination"):
        print("\n", x, "\n", S[S.metric == x].pivot(index=["condition", "donor"], columns="method", values="cell")[
            ["no_change", "training_mean", "linear", "other_donors"]].to_string())


if __name__ == "__main__":
    main()
