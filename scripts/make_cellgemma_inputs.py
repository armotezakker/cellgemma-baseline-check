"""Small input file for the CellGemma notebook (data/processed/cellgemma_vcc_inputs.npz).

For each gene CellGemma will be asked about, it stores one control profile (the 'Source:' cell
in the prompt) and the gene's knowledge-graph sentence. The prompt itself is built in the notebook,
following the model card.

- 'pilot': 5 VCC *training* genes. Used to test fit and speed without touching the test genes.
  Their controls come from the training control pool.
- 'test': the 100 VCC test genes. Their controls come from the test control pool (the same pool
  our truth is measured against), one randomly chosen 3-cell group per gene.

Needs data/raw/vcc (re-creates the test control groups exactly as shrink_vcc.py does).
"""
import json
import pathlib
import sys
import zlib

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from shrink_vcc import NTC, ROOT, load, rng_for, units  # noqa: E402

N_PILOT = 5


def main():
    z = np.load(ROOT / "data/processed/vcc.npz")
    genes, train, test = z["genes"], z["train"], z["test"]
    kg = json.load(open(ROOT / "data/raw/kg_sentences.json"))

    Xe, le, genes2, ce = load(ROOT / "data/raw/vcc/adata_Test.h5ad")
    assert (genes == genes2).all()
    ne = np.flatnonzero(le == NTC)
    quarter = np.array([zlib.crc32(c.encode()) % 4 for c in ce[ne]])
    C_test = np.vstack([units(Xe, ne[quarter == 0], "ctrl_a"), units(Xe, ne[quarter == 1], "ctrl_b")])
    err = np.abs(C_test.mean(0) - z["ctrl_test"]).max()
    assert err < 1e-4, f"test controls do not match shrink_vcc.py ({err})"

    pool = z["ctrl_units"]  # training control groups
    pilot = [g for g in rng_for("pilot").permutation(train) if g in kg][:N_PILOT]
    names, stage, kg_text, ctrl, ctrl_idx = [], [], [], [], []
    for g in pilot:
        i = int(rng_for(g + "/prompt_ctrl").integers(len(pool)))
        names.append(g), stage.append("pilot"), kg_text.append(kg[g].strip()), ctrl.append(pool[i]), ctrl_idx.append(i)
    for g in test:
        i = int(rng_for(g + "/prompt_ctrl").integers(len(C_test)))
        names.append(g), stage.append("test"), kg_text.append(kg[g].strip()), ctrl.append(C_test[i]), ctrl_idx.append(i)

    out = ROOT / "data/processed/cellgemma_vcc_inputs.npz"
    np.savez_compressed(out, genes=genes.astype(str), names=np.array(names), stage=np.array(stage),
                        kg=np.array(kg_text), ctrl=np.array(ctrl, dtype="f4"), ctrl_idx=np.array(ctrl_idx))
    print("wrote", out, f"{out.stat().st_size / 1e6:.1f} MB;", "pilot genes:", ", ".join(pilot))


if __name__ == "__main__":
    main()
