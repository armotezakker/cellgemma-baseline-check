import numpy as np
import scipy.sparse as sp
from scipy.stats import mannwhitneyu

from baselinefirst import baselines as b, metrics as m, pseudobulk as pb, stats


def test_metrics_perfect_and_flat():
    rng = np.random.default_rng(0)
    t = rng.normal(size=500)
    fdr = np.where(np.abs(t) > 1, 0.01, 0.5)
    s = m.score(t, t, fdr, [3])
    assert s["pearson_delta_all"] > 0.999 and s["mae_all"] == 0 and s["overlap_at_50"] == 1
    z = m.score(np.zeros(500), t, fdr)
    assert np.isnan(z["pearson_delta_all"]) and np.isnan(z["overlap_at_50"]) and z["direction_de"] == 0


def test_target_gene_is_ignored():
    rng = np.random.default_rng(1)
    t, p = rng.normal(size=200), rng.normal(size=200)
    f = np.full(200, 0.01)
    a = m.score(p, t, f, [7])
    t2 = t.copy(); t2[7] = -99
    assert a == m.score(p, t2, f, [7])


def test_discrimination():
    T = np.random.default_rng(2).normal(size=(20, 300))
    assert (m.discrimination(T, T, [-1] * 20) == 1).all()
    same = np.repeat(T.mean(0)[None], 20, 0)
    assert abs(m.discrimination(same, T, [-1] * 20).mean() - 0.5) < 1e-9


def test_wilcoxon_matches_scipy():
    rng = np.random.default_rng(3)
    A, B = rng.poisson(2, (40, 6)).astype(float), rng.poisson(3, (90, 6)).astype(float)
    z = stats.wilcoxon_z(A, B)
    p = mannwhitneyu(A, B, axis=0, method="asymptotic", use_continuity=False).pvalue
    from scipy.stats import norm
    assert np.allclose(2 * norm.sf(np.abs(z)), p)


def test_linear_learns_and_falls_back():
    rng = np.random.default_rng(4)
    F, W = rng.normal(size=(80, 10)), rng.normal(size=(10, 50))
    real = F / np.linalg.norm(F, axis=1, keepdims=True) @ W
    alphas = [0.01, 1, 1e6]
    best, err = b.tune_linear({"f": lambda tr: F}, real, alphas)
    assert best[0] == "f" and err[best] < 0.2 * err["training_mean", np.inf]
    big = b.LinearModel(1e12).fit(F, real).predict(F[:3])
    assert np.allclose(big, real.mean(0), atol=1e-6)


def test_additive_and_pseudobulk():
    D = np.arange(6.0).reshape(3, 2)
    assert (b.additive(D, ["a", "b", "c"], [("a", "c")]) == D[0] + D[2]).all()
    X = sp.csr_matrix(np.ones((7, 4), np.float32))
    U = pb.micro_pseudobulk(X, 3, 100, np.random.default_rng(0))
    assert U.shape == (2, 4) and np.allclose(np.expm1(U).sum(1), 100)


def test_through_control_floors_at_zero():
    ctrl = np.array([[1.0, 0.0, 2.0]])
    out = b.through_control(np.array([[-3.0, -1.0, 0.5]]), ctrl)
    assert np.allclose(out, [[-1.0, 0.0, 0.5]])
