"""VCC single cells -> one small file of average profiles (data/processed/vcc.npz).

Settings follow the CellGemma report, Table M.4: groups of 3 cells, depth 52,343, log1p.
One difference: groups are random, not built by clustering.
Control cells are split in four so that training shifts, test shifts and the two halves
of the replicate check never share control cells.
"""
import pathlib
import zlib
from concurrent.futures import ThreadPoolExecutor

import h5py
import numpy as np
import scipy.sparse as sp

from baselinefirst.pseudobulk import halves, micro_pseudobulk
from baselinefirst.stats import bh_fdr, wilcoxon_z

ROOT = pathlib.Path(__file__).resolve().parents[1]
K, DEPTH, SEED, NTC = 3, 52343, 0, "non-targeting"


def load(path):
    with h5py.File(path) as f:
        x = f["X"]
        X = sp.csr_matrix((x["data"][:], x["indices"][:], x["indptr"][:]), shape=tuple(x.attrs["shape"]))
        g = f["obs/target_gene"]
        label = g["categories"][:].astype(str)[g["codes"][:]]
        v = f["var"]
        genes = v[v.attrs["_index"]][:].astype(str)
        o = f["obs"]
        cells = o[o.attrs["_index"]][:].astype(str)
    return X, label, genes, cells


def rng_for(name):
    return np.random.default_rng([SEED, zlib.crc32(name.encode())])


def units(X, rows, name):
    return micro_pseudobulk(X[rows], K, DEPTH, rng_for(name))


def main():
    raw = ROOT / "data/raw/vcc"
    Xt, lt, genes, ct = load(raw / "adata_Training.h5ad")
    Xe, le, genes2, ce = load(raw / "adata_Test.h5ad")
    assert (genes == genes2).all()
    nt, ne = np.flatnonzero(lt == NTC), np.flatnonzero(le == NTC)
    shared = len(set(ct[nt]) & set(ce[ne]))
    print(f"controls: train file {len(nt)}, test file {len(ne)}, same cells in both {shared}")

    quarter = np.array([zlib.crc32(c.encode()) % 4 for c in ce[ne]])
    train_ids = set(ce[ne][quarter >= 2])
    only_train = np.array([c in train_ids for c in ct[nt]]) if shared else np.ones(len(nt), bool)
    C_train = units(Xt, nt[only_train], "ctrl_train")
    C_a, C_b = units(Xe, ne[quarter == 0], "ctrl_a"), units(Xe, ne[quarter == 1], "ctrl_b")
    C_test = np.vstack([C_a, C_b])
    print("control groups: train", len(C_train), "test", len(C_test))

    train = sorted(set(lt) - {NTC})
    test = sorted(set(le) - {NTC})

    def one_train(g):
        return units(Xt, np.flatnonzero(lt == g), g).mean(0) - C_train.mean(0)

    def one_test(g):
        rows = np.flatnonzero(le == g)
        a, b = halves(len(rows), rng_for(g + "/halves"))
        A, B = units(Xe, rows[a], g + "/a"), units(Xe, rows[b], g + "/b")
        U = np.vstack([A, B])
        z = wilcoxon_z(U, C_test)
        return (U.mean(0) - C_test.mean(0), A.mean(0) - C_a.mean(0), B.mean(0) - C_b.mean(0), bh_fdr(z), z, len(rows))

    with ThreadPoolExecutor(16) as ex:
        D_train = np.stack(list(ex.map(one_train, train)))
        d, da, db, q, z, n = map(np.array, zip(*ex.map(one_test, test)))
    sub = C_train[rng_for("ctrl_pca").permutation(len(C_train))[:3000]]
    out = ROOT / "data/processed/vcc.npz"
    np.savez_compressed(
        out, genes=genes, train=np.array(train), test=np.array(test), D_train=D_train.astype("f4"),
        D_test=d.astype("f4"), D_test_a=da.astype("f4"), D_test_b=db.astype("f4"), fdr=q.astype("f4"),
        z=z.astype("f4"), n_cells=n, ctrl_test=C_test.mean(0).astype("f4"), ctrl_train=C_train.mean(0).astype("f4"),
        ctrl_units=sub.astype("f4"))
    print("wrote", out, round(out.stat().st_size / 1e6), "MB; median DE genes", np.median((q < 0.05).sum(1)))


if __name__ == "__main__":
    main()
