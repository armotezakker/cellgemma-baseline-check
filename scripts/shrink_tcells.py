"""CD4+ T cell screen -> counts per gene knockdown, donor and condition (data/processed/tcells.npz).

The public 45 GB pseudobulk file is held in memory (/dev/shm by default, or pass a folder),
then deleted at the end.
Kept: every VCC test gene found in the screen, plus 2,000 random other genes for training.
Non-targeting guides are split in two halves: one for training shifts, one for test shifts.
"""
import pathlib
import sys
import urllib.request
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor

import fsspec
import h5py
import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
BASE = "https://genome-scale-tcell-perturb-seq.s3.amazonaws.com/marson2025_data/"
BIG = "GWCD4i.pseudobulk_merged.h5ad"
TMP = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else "/dev/shm") / BIG
N_TRAIN, WORKERS = 2000, 24


def fetch(block=64 * 2**20):
    size = int(urllib.request.urlopen(urllib.request.Request(BASE + BIG, method="HEAD")).headers["Content-Length"])
    with open(TMP, "wb") as f:
        f.truncate(size)

    def part(a):
        b = min(a + block, size) - 1
        for attempt in range(6):
            try:
                req = urllib.request.Request(BASE + BIG, headers={"Range": f"bytes={a}-{b}"})
                data = urllib.request.urlopen(req, timeout=120).read()
                if len(data) == b - a + 1:
                    break
            except OSError:
                if attempt == 5:
                    raise
        else:
            raise OSError(f"incomplete block at {a}")
        with open(TMP, "r+b") as f:
            f.seek(a)
            f.write(data)

    with ThreadPoolExecutor(32) as ex:
        for i, _ in enumerate(ex.map(part, range(0, size, block))):
            if i % 100 == 0:
                print("downloaded", round(i * block / 1e9), "GB", flush=True)


def remote(name, block=2**20):
    return h5py.File(fsspec.filesystem("http", block_size=block).open(BASE + name), "r")


def column(v):
    return v["categories"][:].astype(str)[v["codes"][:]] if isinstance(v, h5py.Group) else v[:]


def sum_rows(job):
    """Sum counts of the given (row, output slot) pairs."""
    todo, n_slots, cols, n_genes = job
    S = np.zeros((n_slots, len(cols)), np.float32)
    slots = {}
    with h5py.File(TMP, "r") as f:
        ptr, X = f["X/indptr"][:], f["X"]
        for row, slot in todo:
            a, b = ptr[row], ptr[row + 1]
            full = np.zeros(n_genes)
            full[X["indices"][a:b]] = X["data"][a:b]
            S[slots.setdefault(slot, len(slots))] += full[cols]
    return list(slots), S[: len(slots)]


def main():
    fetch()
    rng = np.random.default_rng(0)
    with remote("GWCD4i.DE_stats.h5ad") as g:
        de = pd.DataFrame({k: column(g["obs"][k]) for k in (
            "target_contrast_gene_name", "culture_condition", "ontarget_significant", "distal_offtarget_flag",
            "neighboring_gene_KD", "n_total_de_genes")})
        de_genes = g["var/gene_ids"][:] if isinstance(g["var/gene_ids"], h5py.Dataset) else column(g["var/gene_ids"])
        de_names = column(g["var/gene_name"])
        vcc = set(np.load(ROOT / "data/processed/vcc.npz")["test"])
        test = sorted(vcc & set(de.target_contrast_gene_name))
        hit = de[de.target_contrast_gene_name.isin(test)].copy()
        hit["fdr_row"] = range(len(hit))
        fdr = np.stack([g["layers/adj_p_value"][i] for i in hit.index]).astype("f4")
    dec = lambda a: np.array([x.decode() if isinstance(x, bytes) else str(x) for x in a])
    de_genes, de_names = dec(de_genes), dec(de_names)

    with h5py.File(TMP, "r") as f:
        o = pd.DataFrame({k: column(f["obs"][k]) for k in (
            "donor_id", "culture_condition", "guide_id", "guide_type", "perturbed_gene_name", "n_cells")})
        ids = dec(column(f["var/gene_ids"]))
    at = {g: i for i, g in enumerate(ids)}
    cols = np.array([at[g] for g in de_genes])
    others = sorted(set(de.target_contrast_gene_name) - vcc)
    train = sorted(rng.choice(others, N_TRAIN, replace=False))
    ntc = sorted(set(o.guide_id[o.guide_type == "non-targeting"]))
    half = dict(zip(ntc, rng.permutation(len(ntc)) % 2))

    o["name"] = np.where(o.guide_type == "non-targeting",
                         ["ctrl_train" if half.get(g) == 0 else "ctrl_test" for g in o.guide_id], o.perturbed_gene_name)
    o = o[o.name.isin([*test, *train, "ctrl_train", "ctrl_test"])]
    key = o.groupby(["name", "donor_id", "culture_condition"], observed=True).n_cells.sum().reset_index()
    slot = {tuple(k): i for i, k in enumerate(key[["name", "donor_id", "culture_condition"]].to_numpy())}
    todo = [(r, slot[k]) for r, k in zip(o.index, o[["name", "donor_id", "culture_condition"]].itertuples(index=False, name=None))]
    print("rows to read", len(todo), "output profiles", len(slot), "test genes", len(test), flush=True)
    todo.sort()
    parts = [todo[i : i + 400] for i in range(0, len(todo), 400)]
    total = np.zeros((len(slot), len(cols)), np.float32)
    with ProcessPoolExecutor(WORKERS) as ex:
        jobs = ((p, len({s for _, s in p}), cols, len(ids)) for p in parts)
        for i, (slots, S) in enumerate(ex.map(sum_rows, jobs)):
            total[slots] += S
            if i % 20 == 0:
                print(i, "/", len(parts), flush=True)
    out = ROOT / "data/processed/tcells.npz"
    np.savez_compressed(out, counts=total.astype(np.int32), genes=de_names.astype(str), fdr=fdr,
                        test=np.array(test), train=np.array(train))
    key.to_csv(ROOT / "data/processed/tcells_profiles.csv", index=False)
    hit.to_csv(ROOT / "data/processed/tcells_test_info.csv", index=False)
    print("wrote", out, round(out.stat().st_size / 1e6), "MB")


if __name__ == "__main__":
    try:
        main()
    finally:
        TMP.unlink(missing_ok=True)
