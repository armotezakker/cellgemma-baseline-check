"""Does the report's ground-truth construction explain its 0.923 ceiling? (reconciliation only)

Our split-half ceiling on VCC is 0.655 under the report's scoring convention; the report gives 0.923
(Table A.5, VCC unseen gene KD). Our truth uses random groups of 3 cells and an unpaired control mean.
The report (Section M.2.2) builds pseudobulks by balanced k-means in PCA space and pairs each perturbed
pseudobulk with a control pseudobulk by optimal transport.

This script rebuilds the truth both ways and recomputes the ceiling, so the two can be compared. It
changes nothing in the main scoring. CPU only.

Grouping
  random   : random groups of k cells (what data/processed/vcc.npz uses)
  kmeans   : k-means in 50-PC space, then equal-size groups of k by capacity-limited assignment
Control for each condition
  global   : mean of all control pseudobulks
  ot       : mean of the control pseudobulks matched to that condition's pseudobulks, paired one to one
             by linear sum assignment on squared distance in PC space (the bijective case of the
             report's OT pairing; the report also extracts its pairings with linear sum assignment)

Writes results/truth_construction_test.csv.
"""
import argparse
import pathlib
import zlib

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.optimize import linear_sum_assignment
from sklearn.cluster import MiniBatchKMeans
from sklearn.decomposition import TruncatedSVD

from baselinefirst.metrics import pearson
from baselinefirst.pseudobulk import halves

ROOT = pathlib.Path(__file__).resolve().parents[1]
K, DEPTH, SEED, NTC = 3, 52343, 0, "non-targeting"
NPC = 50


def rng_for(name):
    return np.random.default_rng([SEED, zlib.crc32(name.encode())])


def load_test():
    import h5py
    with h5py.File(ROOT / "data/raw/vcc/adata_Test.h5ad") as f:
        x = f["X"]
        X = sp.csr_matrix((x["data"][:], x["indices"][:], x["indptr"][:]), shape=tuple(x.attrs["shape"]))
        g = f["obs/target_gene"]
        label = g["categories"][:].astype(str)[g["codes"][:]]
        v = f["var"]
        genes = v[v.attrs["_index"]][:].astype(str)
    return X, label, genes


def norm_log(S):
    total = S.sum(1, keepdims=True)
    return np.log1p(S / np.maximum(total, 1) * DEPTH)


def sum_groups(X, group, m):
    pool = sp.csr_matrix((np.ones(len(group), np.float32), (group, np.arange(len(group)))), shape=(m, len(group)))
    return np.asarray((pool @ X).todense(), dtype=np.float64)


def pcs(X, rng):
    """50 PCs of log-normalised cells, for grouping and pairing only."""
    n = X.shape[0]
    L = X.multiply(sp.csr_matrix(DEPTH / np.maximum(np.asarray(X.sum(1)), 1))).log1p()
    d = min(NPC, min(L.shape) - 1)
    if d < 2:
        return np.zeros((n, 1))
    return TruncatedSVD(d, random_state=int(rng.integers(1 << 31))).fit_transform(L)


def groups_random(n, m, rng):
    used = rng.permutation(n)[: m * K]
    return used, np.repeat(np.arange(m), K)


def groups_kmeans(P, m, rng):
    """Equal-size groups of K: k-means, then fill each cluster to capacity K by nearest centre."""
    n = len(P)
    km = MiniBatchKMeans(m, random_state=int(rng.integers(1 << 31)), n_init=3, batch_size=1024).fit(P)
    D = ((P[:, None, :] - km.cluster_centers_[None, :, :]) ** 2).sum(2) if m * n <= 4_000_000 else None
    if D is None:                      # too large to hold: fall back to distance to own centre
        lab = km.labels_
        D = np.full((n, m), np.inf)
        D[np.arange(n), lab] = ((P - km.cluster_centers_[lab]) ** 2).sum(1)
    order = np.argsort(D.min(1))       # cells closest to a centre choose first
    cap = np.zeros(m, int)
    used, group = [], []
    for i in order:
        for c in np.argsort(D[i]):
            if cap[c] < K:
                cap[c] += 1
                used.append(i)
                group.append(c)
                break
    used, group = np.array(used), np.array(group)
    full = np.flatnonzero(cap == K)    # keep only complete groups, as the report's equal-size clusters
    remap = -np.ones(m, int)
    remap[full] = np.arange(len(full))
    keep = remap[group] >= 0
    return used[keep], remap[group[keep]]


def build(X, rows, name, how, rng):
    n = len(rows)
    m = max(n // K, 1)
    if how == "random":
        used, group = groups_random(n, m, rng)
    else:
        used, group = groups_kmeans(pcs(X[rows], rng), m, rng)
    if len(used) == 0:
        return np.zeros((0, X.shape[1])), np.zeros((0, 1))
    S = sum_groups(X[rows][used], group, group.max() + 1)
    return norm_log(S), None


def paired_control_mean(P_cond, P_ctrl, C, rng):   # all PCs in one shared space
    """Mean of control pseudobulks matched one to one to this condition's pseudobulks."""
    m = len(P_cond)
    pick = rng.choice(len(P_ctrl), m, replace=m > len(P_ctrl))
    cost = ((P_cond[:, None, :] - P_ctrl[pick][None, :, :]) ** 2).sum(2)
    r, c = linear_sum_assignment(cost)
    return C[pick[c]].mean(0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--control-cells", type=int, default=12000, help="control cells sampled for the pool")
    ap.add_argument("--out", default=str(ROOT / "results/truth_construction_test.csv"))
    a = ap.parse_args()

    X, label, genes = load_test()
    print(f"cells {X.shape[0]:,}  genes {len(genes):,}", flush=True)
    ctrl_rows = np.flatnonzero(label == NTC)
    rng = rng_for("ctrl_pool")
    ctrl_rows = rng.permutation(ctrl_rows)[: a.control_cells]
    test = sorted(set(label) - {NTC})
    gi = {g: i for i, g in enumerate(genes)}

    ctrl = {}
    for how in ("random", "kmeans"):
        C, _ = build(X, ctrl_rows, "ctrl", how, rng_for("ctrl/" + how))
        svd = TruncatedSVD(min(NPC, min(C.shape) - 1), random_state=0).fit(C)   # one shared PC space
        ctrl[how] = (C, svd.transform(C), svd)
        print(f"control pseudobulks ({how}): {len(C):,}", flush=True)

    rows = []
    for gi_, name in enumerate(test):
        r = np.flatnonzero(label == name)
        ia, ib = halves(len(r), rng_for(name + "/halves"))
        for how in ("random", "kmeans"):
            A, _ = build(X, r[ia], name + "/a", how, rng_for(name + "/a/" + how))
            B, _ = build(X, r[ib], name + "/b", how, rng_for(name + "/b/" + how))
            if len(A) < 2 or len(B) < 2:
                continue
            C, Pc, svd = ctrl[how]
            keep = np.ones(len(genes), bool)
            keep[gi[name]] = False
            for ctrl_kind in ("global", "ot"):
                if ctrl_kind == "global":
                    ca = cb = C.mean(0)
                else:
                    ca = paired_control_mean(svd.transform(A), Pc, C, rng_for(name + "/a/ot"))
                    cb = paired_control_mean(svd.transform(B), Pc, C, rng_for(name + "/b/ot"))
                rows.append(dict(gene=name, grouping=how, control=ctrl_kind,
                                 ceiling=pearson((A.mean(0) - ca)[keep], (B.mean(0) - cb)[keep])))
        if (gi_ + 1) % 10 == 0:
            print(f"{gi_ + 1}/{len(test)} genes", flush=True)

    R = pd.DataFrame(rows)
    out = pathlib.Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    R.to_csv(out, index=False)
    S = R.groupby(["grouping", "control"]).ceiling.agg(["mean", "sem", "count"])
    print(S.round(3).to_string())
    print("\nreport's VCC ceiling: 0.923 +/- 0.004")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
