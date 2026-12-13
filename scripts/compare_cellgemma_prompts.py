"""Compare two CellGemma VCC runs on the genes they share (paired, gene by gene).

    python scripts/compare_cellgemma_prompts.py \
        results/cellgemma_vcc_bf16_cell_prompt_1sample_preliminary_per_gene.csv \
        results/cellgemma_vcc_bf16_global_prompt_1sample_preliminary_per_gene.csv

Writes <A label>_vs_<B label>_{summary,per_gene}.csv next to the first file.
Differences are A minus B with a 95% bootstrap range over genes (10,000 resamples, seed 0).
"""
import argparse, pathlib
import numpy as np, pandas as pd

METRICS = ["pearson_delta_all", "pearson_delta_de", "overlap_at_50", "mae_all", "mae_de", "direction_de"]


def boot(d, rng):
    d = np.asarray(d, float); d = d[~np.isnan(d)]
    b = rng.choice(d, (10000, len(d))).mean(1)
    return d.mean(), np.percentile(b, 2.5), np.percentile(b, 97.5), len(d)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("a"); ap.add_argument("b"); a = ap.parse_args()
    A, B = pd.read_csv(a.a), pd.read_csv(a.b)
    ma = next(m for m in A.method.unique() if m.startswith("cellgemma_") and not m.endswith(("_vs_mean_control", "_first_output_only")))
    mb = next(m for m in B.method.unique() if m.startswith("cellgemma_") and not m.endswith(("_vs_mean_control", "_first_output_only")))
    genes = sorted(set(A[A.method == ma].gene) & set(B[B.method == mb].gene))
    get = lambda df, m, col: df[df.method == m].set_index("gene").loc[genes, col]
    rng = np.random.default_rng(0)
    rows = []
    for col in METRICS:
        pairs = {f"{ma} minus {mb}": get(A, ma, col) - get(B, mb, col),
                 f"{ma} minus its prompt_prior": get(A, ma, col) - get(A, "prompt_prior", col),
                 f"{mb} minus its prompt_prior": get(B, mb, col) - get(B, "prompt_prior", col),
                 f"{ma} minus linear": get(A, ma, col) - get(A, "linear", col)}
        for name, d in pairs.items():
            mean, lo, hi, n = boot(d, rng)
            rows.append(dict(metric=col, comparison=name, mean=mean, ci_low=lo, ci_high=hi, n_genes=n))
    S = pd.DataFrame(rows)
    P = pd.DataFrame({"output_a": get(A, ma, "output"), "output_b": get(B, mb, "output")})
    for col in ["pearson_delta_all", "overlap_at_50", "mae_all"]:
        P[f"{col}_a"], P[f"{col}_b"], P[f"{col}_prior"] = get(A, ma, col), get(B, mb, col), get(A, "prompt_prior", col)
    out = pathlib.Path(a.a).parent / f"cellgemma_vcc_{ma.removeprefix('cellgemma_')}_vs_{mb.removeprefix('cellgemma_')}"
    S.to_csv(f"{out}_summary.csv", index=False); P.to_csv(f"{out}_per_gene.csv")
    pd.set_option("display.width", 200)
    print(f"A = {ma}\nB = {mb}\nshared genes: {len(genes)}\n")
    print("cut-off status (rows B, columns A):\n", pd.crosstab(P.output_b, P.output_a), "\n")
    S["result"] = S.apply(lambda r: f"{r['mean']:+.3f} [{r.ci_low:+.3f}, {r.ci_high:+.3f}] n={r.n_genes}", axis=1)
    print(S.pivot(index="metric", columns="comparison", values="result").loc[METRICS].to_string())
    r = P.pearson_delta_all_a - P.pearson_delta_all_b
    print(f"\nPearson all genes: A higher than B on {(r > 0).sum()} of {len(r)} genes")
    print(f"wrote {out}_summary.csv and {out}_per_gene.csv")


if __name__ == "__main__":
    main()
