"""Reconciliation only: why our Pearson Δ differs from the CellGemma report's VCC number.

This does NOT change our main scoring (`scripts/score_cellgemma_vcc.py`). It re-scores the same
outputs under the report's own definition so the two can be compared.

The report (Section M.3.3.2) defines Pearson Δ as the correlation between
    predicted effect   d_hat = y_pred - x_ctrl
    measured effect    d     = y_real - x_ctrl
over all G measured genes, per perturbation, averaged over perturbations. The same x_ctrl appears
on both sides. Our main scoring instead measures the truth from the mean of all test control
groups, because the single prompt control's noise would otherwise be shared by prediction and truth.

The report defines Pearson delta twice: Section 2.2 calls it "Pearson correlation on differentially expressed
genes (DEGs)", while Section M.3.3.2 defines it over all G measured genes. Both readings are scored here. Only the
DEG reading comes close to the report's own VCC numbers.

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

    import pandas as pd
    from baselinefirst import baselines as bl
    from baselinefirst.stats import bootstrap_mean

    b = np.load(ROOT / "data/processed/vcc_predictions.npz")
    vcc = np.load(ROOT / "data/processed/vcc.npz", allow_pickle=True)
    fdr, vt = vcc["fdr"], [str(g) for g in vcc["test"]]      # for the DEG reading of Pearson delta
    runs = {"global": ROOT / "data/processed/cellgemma_vcc_bf16_global_prompt_1sample_predictions.npz",
            "cell": ROOT / "data/processed/cellgemma_vcc_bf16_cell_prompt_1sample_predictions.npz"}

    per_gene = []

    def add(method, convention, gene, value):
        per_gene.append(dict(method=method, convention=convention, gene=gene, value=value))

    def deg_mask(name):
        """Genes called changed for this knockdown (FDR < 0.05), as the report's Section 2.2 reading uses."""
        m = np.ones(len(genes), bool)
        m[gi[name]] = False
        return m & (fdr[vt.index(name)] < 0.05)

    # the ceiling needs no predictions: two halves of the same knockdown's cells
    for i, name in enumerate(test):
        m = np.ones(len(genes), bool)
        m[gi[name]] = False
        add("split_half", "independent controls", name, pearson((A[i] - Ca)[m], (B[i] - Cb)[m]))
        add("split_half", "shared control", name, pearson((A[i] - C)[m], (B[i] - C)[m]))
        d = deg_mask(name)
        if d.sum() >= 10:
            add("split_half", "DEGs, shared control", name, pearson((A[i] - C)[d], (B[i] - C)[d]))

    done_baselines = False
    for wording, path in runs.items():
        if not pathlib.Path(path).exists():
            print(f"skipping {wording}: no {path}")
            continue
        p = np.load(path, allow_pickle=True)
        keep = p["stage"] == "test"
        names = [str(n) for n in p["names"][keep]]
        pred, ctrl, prior = (p[k][keep].astype(float) for k in ("pred_expr", "ctrl", "prior"))
        idx = [test.index(n) for n in names]
        shifts = {f"cellgemma_{wording}": pred - ctrl}
        if not done_baselines:       # the same for both runs: shift applied to the same control profile
            shifts["prompt_prior"] = prior - ctrl
            for m in ("no_change", "training_mean", "linear"):
                shifts[m] = bl.through_control(b[m][idx].astype(float), ctrl)
        for method, D in shifts.items():
            for k, (name, i) in enumerate(zip(names, idx)):
                m = np.ones(len(genes), bool)
                m[gi[name]] = False
                # ours: the truth is measured from control cells the prompt never saw
                add(method, "independent controls", name, pearson(D[k][m], (Y[i] - C)[m]))
                # the report: the same control profile is subtracted from prediction and truth
                add(method, "shared control", name, pearson(D[k][m], (Y[i] - ctrl[k])[m]))
                # the report's Section 2.2 reading: the same, over changed genes only
                d = deg_mask(name)
                if d.sum() >= 10:
                    add(method, "DEGs, shared control", name, pearson(D[k][d], (Y[i] - ctrl[k])[d]))
            # the report's "control cell" row: predict another control profile, not zero change
            if method == "prompt_prior":
                for k, (name, i) in enumerate(zip(names, idx)):
                    m = np.ones(len(genes), bool)
                    m[gi[name]] = False
                    add("control_cell", "shared control", name, pearson((ctrl[k] - C)[m], (Y[i] - C)[m]))
        done_baselines = True

    G = pd.DataFrame(per_gene)
    rows = []
    for (method, convention), d in G.groupby(["method", "convention"], sort=False):
        mean, lo, hi, n = bootstrap_mean(d.value.values)
        rows.append(dict(method=method, convention=convention, mean=mean, ci_low=lo, ci_high=hi, n=n,
                         sem=d.value.std(ddof=1) / np.sqrt(len(d))))
    R = pd.DataFrame(rows)
    R["paper"] = R.apply(lambda r: PAPER.get({"cellgemma_cell": "cellgemma", "cellgemma_global": "cellgemma",
                                              "prompt_prior": "mean_shift", "split_half": "ceiling",
                                              "control_cell": "control_cell"}.get(r.method, ""), np.nan)
                         if "shared control" in r.convention else np.nan, axis=1)   # which reading produced
                         # the report's numbers is the open question, so they are shown against both readings
    out = pathlib.Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    R.to_csv(out, index=False)
    G.to_csv(out.with_name(out.stem + "_per_gene.csv"), index=False)
    with pd.option_context("display.width", 160):
        print(R.round(3).to_string(index=False))
    print(f"\nwrote {out} and {out.with_name(out.stem + '_per_gene.csv')}")


if __name__ == "__main__":
    main()
