"""Shrink single cells to small average profiles.

Cells with the same label are pooled in random groups of k (micro-pseudobulks),
scaled to a fixed depth and log1p-transformed. Only means, variances and counts
of those groups are kept.
"""
import numpy as np
import scipy.sparse as sp


def micro_pseudobulk(X, k, depth, rng):
    """Cells x genes counts -> (cells // k) x genes log1p-normalised profiles."""
    n = X.shape[0]
    m = max(n // k, 1)
    used = rng.permutation(n)[: m * k]
    group = np.repeat(np.arange(m), k)[: len(used)]
    pool = sp.csr_matrix((np.ones(len(used), np.float32), (group, used)), shape=(m, n))
    S = np.asarray((pool @ X).todense(), dtype=np.float64)
    total = S.sum(1, keepdims=True)
    return np.log1p(S / np.maximum(total, 1) * depth)


def halves(n, rng):
    """Two disjoint random halves of range(n)."""
    p = rng.permutation(n)
    return p[: n // 2], p[n // 2 :]
