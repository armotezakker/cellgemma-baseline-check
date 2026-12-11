"""Scores for one perturbation. All inputs are shifts from control (deltas).

The perturbed gene itself is always removed first: its own knockdown is built in
by the experiment and predicting it is not a finding.
"""
import numpy as np
from scipy.stats import rankdata

MIN_DE = 10


def pearson(a, b):
    a, b = a - a.mean(), b - b.mean()
    d = np.sqrt((a @ a) * (b @ b))
    return float(a @ b / d) if d > 0 else np.nan


def score(pred, true, fdr, skip=(), alpha=0.05):
    """Return a dict of metrics.

    pearson_delta_all : correlation over every measured gene
    pearson_delta_de  : correlation over truly changed genes only
    overlap_at_N      : share of the N largest true changes found in the N largest
                        predicted changes (true changes limited to DE genes)
    direction_de      : share of DE genes with the right sign (0 counts as wrong)
    """
    keep = np.ones(len(true), bool)
    keep[list(skip)] = False
    pred, true, fdr = pred[keep], true[keep], fdr[keep]
    de = fdr < alpha
    out = {
        "n_de": int(de.sum()),
        "pearson_delta_all": pearson(pred, true),
        "mae_all": float(np.abs(pred - true).mean()),
    }
    names = ("pearson_delta_de", "spearman_de", "mae_de", "direction_de", "overlap_at_50", "overlap_at_100")
    if de.sum() < MIN_DE:
        return out | dict.fromkeys(names, np.nan)
    p, t = pred[de], true[de]
    out["pearson_delta_de"] = pearson(p, t)
    out["spearman_de"] = pearson(rankdata(p), rankdata(t))
    out["mae_de"] = float(np.abs(p - t).mean())
    out["direction_de"] = float((np.sign(p) == np.sign(t)).mean())
    flat = np.ptp(np.abs(pred)) == 0
    rank_true = np.where(de, np.abs(true), -1.0)
    for n in (50, 100):
        m = min(n, int(de.sum()))
        top_t = np.argpartition(-rank_true, m - 1)[:m]
        top_p = np.argpartition(-np.abs(pred), m - 1)[:m]
        out[f"overlap_at_{n}"] = np.nan if flat else len(np.intersect1d(top_t, top_p)) / m
    return out


def discrimination(P, T, skip):
    """How well each prediction picks out its own perturbation (0.5 = chance, 1 = perfect).

    Uses L1 distance. A method that predicts the same thing every time gets about 0.5.
    skip[i] is the column of perturbation i's own gene, or -1.
    """
    n = len(T)
    cols = np.array(sorted({s for s in skip if s >= 0}), int)
    keep = np.ones(T.shape[1], bool)
    keep[cols] = False
    P, T = P[:, keep], T[:, keep]
    D = np.stack([np.abs(T - p).sum(1) for p in P])
    own = np.diag(D)[:, None]
    worse = (D < own).sum(1) + 0.5 * ((D == own).sum(1) - 1)
    return 1 - worse / (n - 1)
