"""Descriptions of a perturbed gene that never use that gene's own perturbation data."""
import re

import numpy as np

from .baselines import _unit_rows, gene_loadings


def from_matrix(M, genes, targets, k):
    """PCA gene vectors looked up for each target (zeros if the gene is not measured)."""
    L = gene_loadings(np.asarray(M, float), k)
    at = {g: i for i, g in enumerate(genes)}
    return np.stack([L[at[t]] if t in at else np.zeros(L.shape[1]) for t in targets])


def string_partners(sentences, targets):
    """One column per direct STRING partner, rarer partners weighted more."""
    sets = []
    for t in targets:
        pairs = re.findall(rf"^{re.escape(t)} functional (\S+)$", sentences.get(t, ""), re.M)
        sets.append(set(pairs) | {t})
    vocab = {g: i for i, g in enumerate(sorted(set().union(*sets)))}
    F = np.zeros((len(targets), len(vocab)))
    for r, s in enumerate(sets):
        F[r, [vocab[g] for g in s]] = 1
    return F * np.log(len(targets) / F.sum(0))


def join(*parts):
    return np.hstack([_unit_rows(p) for p in parts])


def standard_sets(D_train, ctrl_units, genes, train, test, sentences, ks=(5, 10, 20, 50)):
    """name -> function(train_rows) giving features for train then test targets."""
    names = [*train, *test]
    S = string_partners(sentences, names)
    ctrl = {k: from_matrix(ctrl_units, genes, names, k) for k in ks}
    sets = {"string": lambda rows: S}
    for k in ks:
        sets[f"control_pca{k}"] = lambda rows, k=k: ctrl[k]
        sets[f"shift_pca{k}"] = lambda rows, k=k: from_matrix(D_train[rows], genes, names, k)
        sets[f"string+control_pca{k}"] = lambda rows, k=k: join(S, ctrl[k])
        sets[f"string+shift_pca{k}"] = lambda rows, k=k: join(S, from_matrix(D_train[rows], genes, names, k))
    return sets
