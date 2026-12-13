"""Score CellGemma's VCC outputs with the same code as the baselines.

Usage: python scripts/score_cellgemma_vcc.py path/to/cellgemma_vcc_<mode>_predictions.npz [--out results]
       python scripts/score_cellgemma_vcc.py --baselines-only

Same controls for every method: each baseline's shift is added to the exact control profile that is in
CellGemma's prompt for that gene, floored at zero expression like CellGemma's own prior, and the same
profile is subtracted again. The script stops if the profiles differ from the prepared input file.
The truth is the same for all methods: knockdown cells minus the average of all test controls. It does not
use the single prompt profile, because noise shared by prediction and truth would inflate every score.

CellGemma's shift is its predicted expression minus the control profile that was in its prompt
(one output per gene, so this paired form avoids adding that one profile's noise to the prediction).
The alternative, minus the average test control, is reported as 'cellgemma_vs_mean_control'.
'prompt_prior' is the mean shift CellGemma was handed in its prompt (max(0, control + mean shift)
minus control): CellGemma minus prompt_prior is what the language model itself adds.

Cut-off outputs: a list that hits the 8,192-token cap is decoded as written and kept. Genes it never reached
stay at the prompt's mean shift. This is what the model card's code does with the report's settings. The number
cut off is reported, and scores are also split by cut-off and complete genes.

Pilot genes were in CellGemma's fine-tuning, so they are a sanity check only and are not in the summary.
Only genes present in the file are scored; baselines are scored on the same genes for paired comparisons.
"""
import argparse
import pathlib

import numpy as np
import pandas as pd

from baselinefirst import baselines as bl
from baselinefirst import metrics
from baselinefirst.stats import bootstrap_mean

ROOT = pathlib.Path(__file__).resolve().parents[1]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("predictions", nargs="?")
    ap.add_argument("--baselines-only", action="store_true")
    ap.add_argument("--out", default=str(ROOT / "results"))
    ap.add_argument("--status", default="preliminary", help="added to every label until the setup is settled")
    a = ap.parse_args()
    if bool(a.predictions) == a.baselines_only:
        ap.error("give a predictions file or --baselines-only")
    inputs = np.load(ROOT / "data/processed/cellgemma_vcc_inputs.npz")
    c = inputs if a.baselines_only else np.load(a.predictions)
    mode = None if a.baselines_only else str(c["mode"])
    n_samples = int(c["n_samples"]) if not a.baselines_only and "n_samples" in c.files else 1
    mode = mode and mode.removesuffix(f"_x{n_samples}").removesuffix("_cellprompt")  # wording and samples added below
    label = mode if mode and mode.startswith("bf16") else f"{mode}_NOT_OFFICIAL_PRECISION"
    if not a.baselines_only:  # name prompt, outputs per gene and status in every output: bf16_global_prompt_1sample_preliminary
        label += f"_{c['prompt_prior_wording']}_prompt" if "prompt_prior_wording" in c.files else "_UNKNOWN_prompt"
        label += f"_{n_samples}sample{'s' if n_samples > 1 else ''}" + (f"_{a.status}" if a.status else "")
    row_in = {str(n): i for i, n in enumerate(inputs["names"])}
    for i, n in enumerate(c["names"]):
        assert np.array_equal(c["ctrl"][i], inputs["ctrl"][row_in[str(n)]]), f"control profile differs for {n}"
    v = np.load(ROOT / "data/processed/vcc.npz")
    b = np.load(ROOT / "data/processed/vcc_predictions.npz")
    genes, test = v["genes"], list(v["test"])
    assert [g.upper() for g in genes] == [g.upper() for g in c["genes"]]
    col = {g: i for i, g in enumerate(genes)}

    if not a.baselines_only and "stopped_by_itself" not in c.files:
        raise SystemExit("this file has no cut-off information: re-run the decode step of the current notebook")

    # Pilot (training genes): one line each, sanity only.
    train = list(v["train"])
    for i in ([] if a.baselines_only else np.flatnonzero(c["stage"] == "pilot")):
        n = str(c["names"][i])
        t = v["D_train"][train.index(n)].astype(float)
        keep = np.arange(len(genes)) != col.get(n, -1)
        r = metrics.pearson((c["pred_expr"][i] - c["ctrl"][i])[keep], t[keep])
        r0 = metrics.pearson((c["prior"][i] - c["ctrl"][i])[keep], t[keep])
        print(f"pilot {n} (seen in fine-tuning): Pearson all genes, CellGemma {r:.3f}, its prompt prior {r0:.3f}")

    idx = [i for i in np.flatnonzero(c["stage"] == "test")]
    if not idx:
        print("no test genes in this file yet")
        return
    names = [str(c["names"][i]) for i in idx]
    rows_t = [test.index(n) for n in names]
    T = v["D_test"][rows_t].astype(float)
    q = v["fdr"][rows_t]
    skip = [col.get(n, -1) for n in names]
    ctrl = c["ctrl"][idx].astype(float)
    preds = {}
    if not a.baselines_only:
        pred = c["pred_expr"][idx].astype(float)
        preds[f"cellgemma_{label}"] = pred - ctrl
        preds[f"cellgemma_{label}_vs_mean_control"] = pred - v["ctrl_test"].astype(float)
        if n_samples > 1:  # the first output alone, to measure what averaging adds on the same genes
            preds[f"cellgemma_{label}_first_output_only"] = c["pred_expr_sample1"][idx].astype(float) - ctrl
        preds["prompt_prior"] = c["prior"][idx].astype(float) - ctrl
    for m in ("no_change", "training_mean", "linear"):
        preds[m] = bl.through_control(b[m][rows_t].astype(float), ctrl)
    rows = []
    for m, P in preds.items():
        disc = metrics.discrimination(P, T, skip)
        for k, n in enumerate(names):
            s = [skip[k]] if skip[k] >= 0 else []
            rows.append({"method": m, "gene": n, **metrics.score(P[k], T[k], q[k], s), "discrimination": disc[k]})
    R = pd.DataFrame(rows)
    cols = [x for x in R.columns if x not in ("method", "gene", "n_de")]
    out = []
    main_m = None if a.baselines_only else f"cellgemma_{label}"
    for m in preds:
        r = R[R.method == m].set_index("gene")
        for x in cols:
            mean, lo, hi, n = bootstrap_mean(r[x])
            row = {"method": m, "metric": x, "mean": mean, "lo": lo, "hi": hi, "n_genes": n}
            if main_m and m != main_m:  # paired difference: CellGemma minus this method, same genes
                d, dlo, dhi, _ = bootstrap_mean(R[R.method == main_m].set_index("gene")[x] - r[x])
                row |= {"cellgemma_minus_this": d, "diff_lo": dlo, "diff_hi": dhi}
            out.append(row)
    S = pd.DataFrame(out)
    o = pathlib.Path(a.out)
    o.mkdir(parents=True, exist_ok=True)
    stem = "vcc_baselines_matched_controls" if a.baselines_only else f"cellgemma_vcc_{label}"
    R.to_csv(o / f"{stem}_per_gene.csv", index=False)
    S.to_csv(o / f"{stem}_summary.csv", index=False)
    S["cell"] = S.apply(lambda r: "n/a" if np.isnan(r["mean"]) else f"{r['mean']:.3f} [{r.lo:.3f}, {r.hi:.3f}]", axis=1)
    print(f"\nVCC test genes scored: {len(names)} of 100 ({stem})")
    print(S.pivot(index="metric", columns="method", values="cell")[list(preds)].to_string())
    if a.baselines_only:
        return
    cut = ~c["stopped_by_itself"][idx]
    what = "test genes" if n_samples == 1 else f"test genes with at least one of {n_samples} outputs"
    print(f"\nCut off at the token cap: {cut.sum()} of {len(names)} {what} (kept, decoded as written)")
    group = dict(zip(names, np.where(cut, "cut_off", "complete")))
    R["output"] = R.gene.map(group)
    split = []
    for (g, m), r in R.groupby(["output", "method"], sort=False):
        for x in cols:
            mean, lo, hi, n = bootstrap_mean(r[x])
            split.append({"output": g, "method": m, "metric": x, "mean": mean, "lo": lo, "hi": hi, "n_genes": n})
    split = pd.DataFrame(split)
    split.to_csv(o / f"{stem}_by_cutoff.csv", index=False)
    R.to_csv(o / f"{stem}_per_gene.csv", index=False)
    show = split[split.metric.isin(["pearson_delta_all", "pearson_delta_de", "overlap_at_50"])]
    print("Descriptive only: the two groups contain different genes.")
    print(show.assign(cell=show["mean"].map("{:.3f}".format) + " (n=" + show.n_genes.astype(str) + ")")
          .pivot(index="method", columns=["metric", "output"], values="cell").to_string())

    print("\nCellGemma minus each method, same genes (95% CI):")
    S2 = S[S.method != main_m].dropna(subset=["cellgemma_minus_this"])
    S2 = S2.assign(diff=S2.apply(lambda r: f"{r.cellgemma_minus_this:+.3f} [{r.diff_lo:+.3f}, {r.diff_hi:+.3f}]", axis=1))
    print(S2.pivot(index="metric", columns="method", values="diff").to_string())


if __name__ == "__main__":
    main()
