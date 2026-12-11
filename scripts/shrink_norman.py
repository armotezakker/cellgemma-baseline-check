"""Norman CRISPRa screen -> average shifts for single genes and pairs (data/processed/norman.npz).

Settings follow the CellGemma report, Table M.4: groups of 3 cells, depth 12,441, log1p.
Singles and pairs are compared with separate halves of the control cells.
"""
import pathlib
import zlib
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import scipy.sparse as sp

from baselinefirst.pseudobulk import halves, micro_pseudobulk
from baselinefirst.stats import bh_fdr, wilcoxon_z

ROOT = pathlib.Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw/norman"
K, DEPTH = 3, 12441


def rng_for(name):
    return np.random.default_rng([0, zlib.crc32(name.encode())])


def main():
    P = "GSE133344_filtered_"
    m = pd.read_csv(RAW / f"{P}matrix.mtx.gz", sep=" ", comment="%", header=None, dtype=np.int32).to_numpy()
    shape, m = m[0], m[1:]
    genes = pd.read_csv(RAW / f"{P}genes.tsv.gz", sep="\t", header=None)[1].str.upper().to_numpy()
    cells = pd.read_csv(RAW / f"{P}barcodes.tsv.gz", header=None)[0].to_numpy()
    X = sp.csr_matrix((m[:, 2].astype("f4"), (m[:, 1] - 1, m[:, 0] - 1)), shape=(shape[1], shape[0]))
    decoder = pd.read_json(ROOT / "data/raw/norman_decoder/mean_delta_global.json", typ="series")
    vocab = {g.upper() for g in decoder.index}
    first = ~pd.Series(genes).duplicated().to_numpy()
    cols = np.flatnonzero(first & np.isin(genes, list(vocab)))
    X, genes = X[:, cols], genes[cols]

    ident = pd.read_csv(RAW / f"{P}cell_identities.csv.gz").set_index("cell_barcode")
    ident = ident[(ident.good_coverage) & (ident.number_of_cells == 1)]
    label = ident.guide_identity.reindex(cells).to_numpy()

    def parse(s):
        if not isinstance(s, str):
            return None
        parts = s.split("__")[0].split("_")
        return tuple(sorted(p for p in parts if not p.startswith("NegCtrl"))) if len(parts) == 2 else None

    lab = np.array([parse(s) for s in label], dtype=object)
    groups = {}
    for i, g in enumerate(lab):
        if g is not None:
            groups.setdefault(g, []).append(i)
    ctrl = np.array(groups.pop(()))
    singles = sorted(g for g in groups if len(g) == 1)
    have = {g[0] for g in singles}
    pairs = sorted(g for g in groups if len(g) == 2 and set(g) <= have)
    print("cells", len(cells), "controls", len(ctrl), "singles", len(singles), "pairs with both singles", len(pairs))

    def U(rows, name):
        return micro_pseudobulk(X[rows], K, DEPTH, rng_for(name))

    h1, h2 = halves(len(ctrl), rng_for("ctrl"))
    C1, C2 = U(ctrl[h1], "c1"), U(ctrl[h2], "c2")
    a2, b2 = halves(len(C2), rng_for("c2/halves"))

    def single(g):
        return U(np.array(groups[g]), g[0]).mean(0) - C1.mean(0)

    def pair(g):
        rows = np.array(groups[g]); n = "+".join(g)
        a, b = halves(len(rows), rng_for(n + "/halves"))
        A, B = U(rows[a], n + "/a"), U(rows[b], n + "/b")
        V = np.vstack([A, B])
        return V.mean(0) - C2.mean(0), A.mean(0) - C2[a2].mean(0), B.mean(0) - C2[b2].mean(0), bh_fdr(wilcoxon_z(V, C2)), len(rows)

    with ThreadPoolExecutor(16) as ex:
        DS = np.stack(list(ex.map(single, singles)))
        d, da, db, q, n = map(np.array, zip(*ex.map(pair, pairs)))
    np.savez_compressed(ROOT / "data/processed/norman.npz", genes=genes.astype(str), singles=np.array([g[0] for g in singles]),
                        pairs=np.array(pairs), D_single=DS.astype("f4"), D_pair=d.astype("f4"), D_a=da.astype("f4"),
                        D_b=db.astype("f4"), fdr=q.astype("f4"), n_cells=n)
    print("genes", len(genes), "median DE genes per pair", np.median((q < 0.05).sum(1)))


if __name__ == "__main__":
    main()
