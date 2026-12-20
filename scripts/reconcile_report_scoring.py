"""Reconciliation only: why our Pearson Δ differs from the CellGemma report's VCC number.

This does NOT change our main scoring (`scripts/score_cellgemma_vcc.py`). It re-scores the same
outputs under the report's own definition so the two can be compared.

The report (Section M.3.3.2) defines Pearson Δ as the correlation between
    predicted effect   d_hat = y_pred - x_ctrl
    measured effect    d     = y_real - x_ctrl
over all G measured genes, per perturbation, averaged over perturbations. The same x_ctrl appears
on both sides. Our main scoring instead measures the truth from the mean of all test control
groups, because the single prompt control's noise would otherwise be shared by prediction and truth.

Reference values from the report, Table A.5 (VCC, "Unseen gene KD"):
    CellGemma 0.156 +/- 0.016, mean shift 0.108 +/- 0.008, split-half upper bound 0.923 +/- 0.004,
    control cell -0.004 +/- 0.003.

Needs data/processed/vcc_ub_parts.npz (written by --rebuild-parts, which reads the raw VCC files).
"""
import argparse
import pathlib
import zlib

import numpy as np

from baselinefirst.metrics import pearson
from baselinefirst.pseudobulk import halves, micro_pseudobulk

ROOT = pathlib.Path(__file__).resolve().parents[1]
PARTS = ROOT / "data/processed/vcc_ub_parts.npz"
K, DEPTH, SEED, NTC = 3, 52343, 0, "non-targeting"
PAPER = {"ceiling": 0.923, "mean_shift": 0.108, "cellgemma": 0.156, "control_cell": -0.004}


def rebuild_parts():
    """Half-profiles and control means for the 100 test genes, same groups and seeds as shrink_vcc.py."""
    import h5py
    import scipy.sparse as sp

    def rng_for(name):
        return np.random.default_rng([SEED, zlib.crc32(name.encode())])

    with h5py.File(ROOT / "data/raw/vcc/adata_Test.h5ad") as f:
        x = f["X"]
        X = sp.csr_matrix((x["data"][:], x["indices"][:], x["indptr"][:]), shape=tuple(x.attrs["shape"]))
        g = f["obs/target_gene"]
        label = g["categories"][:].astype(str)[g["codes"][:]]
        v = f["var"]
        genes = v[v.attrs["_index"]][:].astype(str)
        o = f["obs"]
        cells = o[o.attrs["_index"]][:].astype(str)

    units = lambda rows, name: micro_pseudobulk(X[rows], K, DEPTH, rng_for(name))
    ctrl_rows = np.flatnonzero(label == NTC)
    quarter = np.array([zlib.crc32(c.encode()) % 4 for c in cells[ctrl_rows]])
    C_a, C_b = units(ctrl_rows[quarter == 0], "ctrl_a"), units(ctrl_rows[quarter == 1], "ctrl_b")
    test = sorted(set(label) - {NTC})
    A, B, Y = (np.zeros((len(test), len(genes))) for _ in range(3))
    for i, name in enumerate(test):
        rows = np.flatnonzero(label == name)
        a, b = halves(len(rows), rng_for(name + "/halves"))
        Ua, Ub = units(rows[a], name + "/a"), units(rows[b], name + "/b")
        A[i], B[i], Y[i] = Ua.mean(0), Ub.mean(0), np.vstack([Ua, Ub]).mean(0)
    PARTS.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(PARTS, genes=genes, test=np.array(test), A=A.astype("f4"), B=B.astype("f4"),
                        Y=Y.astype("f4"), Ca=C_a.mean(0).astype("f4"), Cb=C_b.mean(0).astype("f4"),
                        C=np.vstack([C_a, C_b]).mean(0).astype("f4"))
    print(f"wrote {PARTS}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rebuild-parts", action="store_true", help="recompute from the raw VCC files first")
    ap.add_argument("--predictions", default=str(ROOT / "data/processed/cellgemma_vcc_bf16_cell_prompt_1sample_predictions.npz"))
    ap.add_argument("--out", default=str(ROOT / "results/reconcile_report_scoring.csv"))
    a = ap.parse_args()
    if a.rebuild_parts or not PARTS.exists():
        rebuild_parts()

    u = np.load(PARTS, allow_pickle=True)
    A, B, Y, Ca, Cb, C = (u[k].astype(float) for k in ("A", "B", "Y", "Ca", "Cb", "C"))
    genes, test = list(u["genes"]), list(u["test"])
    gi = {g: i for i, g in enumerate(genes)}

    p = np.load(a.predictions, allow_pickle=True)
    keep = p["stage"] == "test"
    names = [str(n) for n in p["names"][keep]]
    pred, ctrl, prior = (p[k][keep].astype(float) for k in ("pred_expr", "ctrl", "prior"))
    idx = [test.index(n) for n in names]

    def over_genes(fn, sel=None):
        vals = []
        for k, i in enumerate(idx):
            m = np.ones(len(genes), bool) if sel is None else sel.copy()
            m[gi[names[k]]] = False      # the knocked-down gene itself is never scored
            x, y = fn(k, i)
            vals.append(pearson(x[m], y[m]))
        return np.array(vals)

    rows = []

    def add(convention, method, v):
        rows.append(dict(convention=convention, method=method, mean=v.mean(),
                         sem=v.std(ddof=1) / np.sqrt(len(v)), n=len(v)))

    # 1. our main convention: truth measured from the mean of all test controls
    add("ours: truth vs mean control", "cellgemma", over_genes(lambda k, i: (pred[k] - ctrl[k], Y[i] - C)))
    add("ours: truth vs mean control", "mean shift", over_genes(lambda k, i: (prior[k] - ctrl[k], Y[i] - C)))
    add("ours: truth vs mean control", "ceiling (split half)",
        np.array([pearson(np.delete(A[i] - Ca, gi[test[i]]), np.delete(B[i] - Cb, gi[test[i]])) for i in range(len(test))]))

    # 2. the report's convention: the same control on both sides (here, the control in the prompt)
    add("report: same control both sides", "cellgemma", over_genes(lambda k, i: (pred[k] - ctrl[k], Y[i] - ctrl[k])))
    add("report: same control both sides", "mean shift", over_genes(lambda k, i: (prior[k] - ctrl[k], Y[i] - ctrl[k])))
    add("report: same control both sides", "ceiling (split half)",
        np.array([pearson(np.delete(A[i] - C, gi[test[i]]), np.delete(B[i] - C, gi[test[i]])) for i in range(len(test))]))
    add("report: same control both sides", "control cell (no change)",
        over_genes(lambda k, i: (ctrl[k] - C, Y[i] - C)))

    # 3. sensitivity to the gene set, under the report's convention
    for label, sel in (("top 5,000 expressed", np.isin(np.arange(len(genes)), np.argsort(-C)[:5000])),
                       ("expressed in control", C > 0)):
        add(f"report, {label}", "cellgemma", over_genes(lambda k, i: (pred[k] - ctrl[k], Y[i] - ctrl[k]), sel))
        add(f"report, {label}", "mean shift", over_genes(lambda k, i: (prior[k] - ctrl[k], Y[i] - ctrl[k]), sel))

    import pandas as pd
    R = pd.DataFrame(rows)
    R["paper"] = R.method.map({"cellgemma": PAPER["cellgemma"], "mean shift": PAPER["mean_shift"],
                               "ceiling (split half)": PAPER["ceiling"], "control cell (no change)": PAPER["control_cell"]})
    out = pathlib.Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    R.to_csv(out, index=False)
    with pd.option_context("display.width", 150):
        print(R.round(3).to_string(index=False))
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
