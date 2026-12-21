"""The pre-registered averaging test: does CellGemma averaged over 4 outputs beat the linear model?

The decision rule was written into results/NOTES.md before the run, under "Pre-registered: averaging run 2".
It fixes everything this script does:

  * reading: Pearson delta over changed genes only (FDR < 0.05), with the same control profile subtracted
    from prediction and truth -- the report's Section 2.2 reading, the only one of the three under which
    averaging looked like it might close the gap;
  * primary analysis: the fresh 20 knockdowns alone, paired per knockdown, CellGemma-4 minus linear;
  * secondary: the pooled 30, labelled as containing the 10 knockdowns that generated the hypothesis;
  * 95% bootstrap interval over knockdowns, 10,000 resamples, seed 0;
  * all three outcomes (above zero, below zero, spanning zero) published either way.

Nothing here is chosen after seeing the numbers. The exploratory section at the end is labelled as such:
it was requested after the result was known, and exists only to show whether the primary depends on the
outputs that ran to the token cap and repeated themselves.
"""
import json
import pathlib
import zlib

import numpy as np
import pandas as pd

from baselinefirst import baselines as bl
from baselinefirst.metrics import pearson
from baselinefirst.stats import bootstrap_mean

ROOT = pathlib.Path(__file__).resolve().parents[1]
PARTS = ROOT / "data/processed/vcc_ub_parts.npz"
CG4 = ROOT / "data/processed/cellgemma_vcc_bf16_cell_prompt_4samples_predictions.npz"
CG1 = ROOT / "data/processed/cellgemma_vcc_bf16_cell_prompt_1sample_predictions.npz"
CHECKS = ROOT / "results/cellgemma_vcc_bf16_cell_prompt_4samples_preliminary_output_checks.csv"
OUT = ROOT / "results/averaging_test_v2.csv"

# The 20 knockdowns drawn before the run with numpy.random.default_rng(crc32(b"averaging_test_v2")),
# written into results/NOTES.md before any of them was generated. Round 1's 10 are the complement.
FRESH_SEED = zlib.crc32(b"averaging_test_v2")
FRESH_20 = ["APOE", "ASF1A", "COASY", "CTNNB1", "DCK", "HSP90B1", "INO80B", "MED25", "MFSD10",
            "NCKAP1", "NDUFB9", "NFX1", "NGRN", "NUDT9", "OSTC", "PGAM1", "TRAFD1", "UGDH",
            "ZFP62", "ZNF850"]


def main():
    u = np.load(PARTS, allow_pickle=True)
    Y, C = (u[k].astype(float) for k in ("Y", "C"))
    genes, test = list(u["genes"]), list(u["test"])
    gi = {g: i for i, g in enumerate(genes)}

    vcc = np.load(ROOT / "data/processed/vcc.npz", allow_pickle=True)
    fdr, vt = vcc["fdr"], [str(g) for g in vcc["test"]]
    b = np.load(ROOT / "data/processed/vcc_predictions.npz")

    def deg_mask(name):
        m = np.ones(len(genes), bool)
        m[gi[name]] = False
        return m & (fdr[vt.index(name)] < 0.05)

    # ---- per-knockdown scores under the pre-registered reading -------------------------------------
    p4 = np.load(CG4, allow_pickle=True)
    keep = p4["stage"] == "test"
    names = [str(n) for n in p4["names"][keep]]
    pred4, ctrl = (p4[k][keep].astype(float) for k in ("pred_expr", "ctrl"))
    idx = [test.index(n) for n in names]

    p1 = np.load(CG1, allow_pickle=True)
    k1 = p1["stage"] == "test"
    n1 = [str(n) for n in p1["names"][k1]]
    pred1_all, ctrl1_all = (p1[k][k1].astype(float) for k in ("pred_expr", "ctrl"))
    row1 = {n: i for i, n in enumerate(n1)}

    rows = []
    for k, (name, i) in enumerate(zip(names, idx)):
        d = deg_mask(name)
        if d.sum() < 10:
            print(f"{name}: only {d.sum()} changed genes, left out of the DEG reading")
            continue
        truth = (Y[i] - ctrl[k])[d]
        r = {"gene": name, "n_deg": int(d.sum())}
        r["cellgemma_4"] = pearson((pred4[k] - ctrl[k])[d], truth)
        j = row1[name]
        assert np.allclose(ctrl1_all[j], ctrl[k]), f"{name}: control profile differs between runs"
        r["cellgemma_1"] = pearson((pred1_all[j] - ctrl[k])[d], truth)
        for m in ("training_mean", "linear"):
            shift = bl.through_control(b[m][i][None].astype(float), ctrl[k][None])[0]
            r[m] = pearson(shift[d], truth)
        rows.append(r)
    G = pd.DataFrame(rows).set_index("gene")

    # ---- the two pre-registered groups -------------------------------------------------------------
    fresh = [g for g in FRESH_20 if g in G.index]
    round1 = sorted(set(G.index) - set(FRESH_20))
    assert len(fresh) == 20 and len(round1) == 10, f"groups are {len(fresh)} and {len(round1)}"

    cut = pd.read_csv(CHECKS)
    cut = cut[cut.stage == "test"].assign(cut_off=lambda d: d.output != "complete")
    cut_by_gene = cut.groupby("gene").cut_off.sum()

    # "no change" is left out: its shift is identically zero, so the correlation is undefined under
    # every reading, and it carries no information here.
    methods = ["cellgemma_4", "cellgemma_1", "linear", "training_mean"]
    out = []

    def report(label, which, exploratory=False):
        g = G.loc[which]
        print(f"\n=== {label} (n = {len(g)} knockdowns"
              f"{', EXPLORATORY, post-hoc' if exploratory else ', pre-registered'}) ===")
        print(f"outputs that ran to the token cap: {int(cut_by_gene.reindex(which).fillna(0).sum())}"
              f" of {4 * len(g)}")
        for m in methods:
            mean, lo, hi, n = bootstrap_mean(g[m].values)
            print(f"  {m:<16} {mean:+.3f}  [{lo:+.3f}, {hi:+.3f}]   n={n}")
            out.append(dict(group=label, kind="score", method=m, mean=mean, ci_low=lo, ci_high=hi,
                            n=n, exploratory=exploratory))
        for a, c in (("cellgemma_4", "linear"), ("cellgemma_4", "cellgemma_1"),
                     ("cellgemma_4", "training_mean")):
            d = (g[a] - g[c]).values
            mean, lo, hi, n = bootstrap_mean(d)
            verdict = "above zero" if lo > 0 else "below zero" if hi < 0 else "spans zero"
            print(f"  {a} - {c:<14} {mean:+.3f}  [{lo:+.3f}, {hi:+.3f}]   "
                  f"higher on {int((d > 0).sum())}/{len(d)}, sd {d.std(ddof=1):.3f}  -> {verdict}")
            out.append(dict(group=label, kind="paired", method=f"{a} - {c}", mean=mean, ci_low=lo,
                            ci_high=hi, n=n, higher=int((d > 0).sum()), sd=d.std(ddof=1),
                            verdict=verdict, exploratory=exploratory))

    report("primary: fresh 20", fresh)
    report("secondary: pooled 30 (includes the 10 that generated the hypothesis)", sorted(G.index))

    # ---- exploratory, requested after the result was known -----------------------------------------
    # A degenerate output is one that ran to the 8,192-token cap AND repeated itself heavily. Both parts
    # of that definition, and the threshold, are post-hoc: this is a sensitivity check, not a result.
    bad = cut[cut.cut_off & (cut.repeated_share > 0.12)]
    keep_fresh = [g for g in fresh if g not in set(bad.gene)]
    print(f"\nexploratory: {len(bad)} outputs are cut off and above 0.12 repeated share, "
          f"across {bad.gene.nunique()} knockdowns; {len(keep_fresh)} of the fresh 20 have none")
    report("exploratory: fresh 20 with no degenerate output", keep_fresh, exploratory=True)

    pd.DataFrame(out).to_csv(OUT, index=False)
    G.round(4).to_csv(OUT.with_name("averaging_test_v2_per_gene.csv"))
    print(f"\nwrote {OUT} and {OUT.with_name('averaging_test_v2_per_gene.csv')}")
    print(json.dumps({"fresh_20": fresh, "round_1": round1}, indent=1))


if __name__ == "__main__":
    main()
