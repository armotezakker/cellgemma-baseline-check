"""Four baselines. Each one predicts shifts from control (perturbations x genes)."""
import numpy as np


def no_change(n, n_genes):
    return np.zeros((n, n_genes))


def training_mean(D_train, n):
    """Same answer for every perturbation: the average training shift."""
    return np.repeat(D_train.mean(0, keepdims=True), n, axis=0)


def additive(D_single, names, pairs):
    """Sum of the two single-gene shifts. Only defined for two-gene perturbations."""
    at = {g: i for i, g in enumerate(names)}
    return np.stack([D_single[at[a]] + D_single[at[b]] for a, b in pairs])


def _unit_rows(F):
    s = np.linalg.norm(F, axis=1, keepdims=True)
    return F / np.where(s > 0, s, 1)


def gene_loadings(M, k):
    """Gene vectors from a samples x genes matrix (PCA)."""
    M = M - M.mean(0)
    w, U = np.linalg.eigh(M @ M.T)
    top = np.argsort(w)[::-1][:k]
    top = top[w[top] > 1e-9 * w.max()]
    return (U[:, top].T @ M).T / np.sqrt(np.maximum(w[top], 1e-12))


class LinearModel:
    """Training mean plus ridge regression on a description of the perturbed gene.

    F holds one row per perturbation. With a very large penalty this is exactly the
    training mean, so tuning can fall back to it when the features do not help.
    """

    def __init__(self, alpha):
        self.alpha = alpha

    def fit(self, F, D):
        F = _unit_rows(F)
        self.f0, self.d0 = F.mean(0), D.mean(0)
        self.Fc = F - self.f0
        K = self.Fc @ self.Fc.T
        self.coef = np.linalg.solve(K + self.alpha * np.eye(len(K)), D - self.d0)
        return self

    def predict(self, F):
        return self.d0 + (_unit_rows(F) - self.f0) @ self.Fc.T @ self.coef


def tune_linear(feature_sets, D, alphas, folds=5, repeats=5, seed=0):
    """Cross-validate over feature sets and penalties using training data only.

    feature_sets: name -> function(train_rows) returning features for all rows, so
    anything learned from shifts is relearned without the held-out fold.
    Returns the best (name, alpha), and the table of mean squared errors.
    """
    rng = np.random.default_rng(seed)
    n, err = len(D), {}
    base = 0.0
    for _ in range(repeats):
        for test in np.array_split(rng.permutation(n), folds):
            train = np.setdiff1d(np.arange(n), test)
            base += ((D[test] - D[train].mean(0)) ** 2).mean(1).sum()
            for name, make in feature_sets.items():
                F = make(train)
                for a in alphas:
                    P = LinearModel(a).fit(F[train], D[train]).predict(F[test])
                    err[name, a] = err.get((name, a), 0) + ((D[test] - P) ** 2).mean(1).sum()
    err = {k: v / (n * repeats) for k, v in err.items()}
    err["training_mean", np.inf] = base / (n * repeats)
    return min(err, key=err.get), err


def through_control(delta, ctrl):
    """Apply predicted shifts to given control profiles; expression cannot go below zero.

    Gives every method the same per-perturbation starting profile. Returns shifts from that profile.
    """
    return np.maximum(0.0, ctrl + delta) - ctrl
