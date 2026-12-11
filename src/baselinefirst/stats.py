"""Rank tests and bootstrap intervals."""
import numpy as np
from scipy.stats import norm, rankdata


def wilcoxon_z(A, B):
    """Tie-corrected rank-sum z score per column (positive = higher in A)."""
    na, nb = len(A), len(B)
    n = na + nb
    z = np.zeros(A.shape[1])
    for start in range(0, A.shape[1], 1000):
        s = slice(start, start + 1000)
        M = np.vstack([A[:, s], B[:, s]])
        R = rankdata(M, axis=0)
        M.sort(axis=0)
        for j in range(M.shape[1]):
            edge = np.flatnonzero(np.r_[True, np.diff(M[:, j]) != 0, True])
            t = np.diff(edge).astype(float)
            var = na * nb / 12 * ((n + 1) - (t**3 - t).sum() / (n * (n - 1)))
            if var > 0:
                z[start + j] = (R[:na, j].sum() - na * (n + 1) / 2) / np.sqrt(var)
    return z


def bh_fdr(z):
    """Benjamini-Hochberg adjusted two-sided p-values from z scores."""
    p = 2 * norm.sf(np.abs(z))
    order = np.argsort(p)
    q = p[order] * len(p) / np.arange(1, len(p) + 1)
    out = np.empty_like(p)
    out[order] = np.minimum(np.minimum.accumulate(q[::-1])[::-1], 1)
    return out


def bootstrap_mean(x, n=10000, seed=0):
    """Mean and 95% interval over perturbations. NaNs are dropped."""
    x = np.asarray(x, float)
    x = x[~np.isnan(x)]
    if len(x) < 2:
        return np.nan, np.nan, np.nan, len(x)
    rng = np.random.default_rng(seed)
    b = x[rng.integers(0, len(x), (n, len(x)))].mean(1)
    return x.mean(), *np.percentile(b, [2.5, 97.5]), len(x)
