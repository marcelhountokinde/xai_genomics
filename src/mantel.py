"""
mantel.py -- block 2d: the permutation framework, written once and reused by every later analysis.

Mantel test: do two distance matrices over the same species agree? We use the rank (Spearman) version: the
statistic is the Pearson correlation between the ranks of the pairwise values of A and of B (upper triangle,
ties get average ranks). The p-value comes from shuffling species labels of A, never individual pairs: every
species sits in n-1 pairs, so pairs are not independent and shuffling them would make p-values too small.

Exact when n! permutations fit in the budget (e.g. 5 plants: 120), otherwise Monte Carlo with a fixed seed;
one-sided p = (1 + #{r_perm >= r_obs}) / (1 + #perms). Values are rounded before ranking (pairs that are equal
in the source must stay tied whatever the floating-point noise; see DECISIONS 4).

Partial Mantel (A vs B controlling for C): correlation of the residuals of rank(A) and rank(B) after regressing
each on rank(C); labels of A are shuffled. Used later for "representation vs divergence, controlling for
composition".
"""
from __future__ import annotations

import itertools
import math

import numpy as np
from scipy.stats import rankdata


def _upper(m: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    return np.triu_indices(m.shape[0], 1)


def rank_matrix(m: np.ndarray, decimals: int) -> np.ndarray:
    """Matrix whose (i, j) entry is the rank of pair (i, j) among all pairs (symmetric, diagonal 0)."""
    iu = _upper(m)
    r = np.zeros_like(m, dtype=float)
    r[iu] = rankdata(np.round(m[iu], decimals))
    return r + r.T


def _perms(n: int, n_perm: int, seed: int):
    if math.factorial(n) <= n_perm:
        return np.array(list(itertools.permutations(range(n)))), True
    rng = np.random.default_rng(seed)
    return np.array([rng.permutation(n) for _ in range(n_perm)]), False


def _corr(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Pearson correlation of each row of x with the vector y."""
    x = x - x.mean(axis=-1, keepdims=True)
    y = y - y.mean()
    return (x @ y) / np.sqrt((x ** 2).sum(axis=-1) * (y ** 2).sum())


def mantel_rho(a: np.ndarray, b: np.ndarray, decimals_a: int = 9, decimals_b: int = 6) -> float:
    """The Mantel statistic alone (no permutations), e.g. for bootstrap replicates."""
    iu = _upper(a)
    return float(_corr(rank_matrix(a, decimals_a)[iu][None, :], rank_matrix(b, decimals_b)[iu])[0])


def mantel(a: np.ndarray, b: np.ndarray, n_perm: int = 9999, seed: int = 0,
           decimals_a: int = 9, decimals_b: int = 6) -> dict:
    """Spearman Mantel test of a vs b. Returns rho, one-sided p, number of permutations, exact flag."""
    n = a.shape[0]
    iu = _upper(a)
    ra, rb = rank_matrix(a, decimals_a), rank_matrix(b, decimals_b)
    obs = float(_corr(ra[iu][None, :], rb[iu])[0])
    perms, exact = _perms(n, n_perm, seed)
    null = np.concatenate([_corr(np.stack([ra[np.ix_(p, p)][iu] for p in chunk]), rb[iu])
                           for chunk in np.array_split(perms, max(1, len(perms) // 2000))])
    if exact:   # the identity is among the permutations; count it once as the observed value
        p = float((null >= obs - 1e-12).mean())
    else:
        p = float((1 + (null >= obs - 1e-12).sum()) / (1 + len(null)))
    return dict(rho=obs, p=p, n_perm=len(perms), exact=exact)


def _resid(y: np.ndarray, x: np.ndarray) -> np.ndarray:
    """Residuals of y (rows) after a least-squares line on x."""
    x = x - x.mean()
    y = y - y.mean(axis=-1, keepdims=True)
    return y - np.outer((y @ x) / (x @ x), x) if y.ndim == 2 else y - (y @ x) / (x @ x) * x


def partial_mantel(a: np.ndarray, b: np.ndarray, c: np.ndarray, n_perm: int = 9999, seed: int = 0,
                   decimals: tuple[int, int, int] = (9, 6, 9)) -> dict:
    """Spearman partial Mantel test of a vs b controlling for c (labels of a shuffled)."""
    n = a.shape[0]
    iu = _upper(a)
    ra, rb, rc = (rank_matrix(m, d) for m, d in zip((a, b, c), decimals))
    eb = _resid(rb[iu], rc[iu])
    obs = float(_corr(_resid(ra[iu][None, :], rc[iu]), eb)[0])
    perms, exact = _perms(n, n_perm, seed)
    null = np.concatenate([_corr(_resid(np.stack([ra[np.ix_(p, p)][iu] for p in chunk]), rc[iu]), eb)
                           for chunk in np.array_split(perms, max(1, len(perms) // 2000))])
    if exact:
        p = float((null >= obs - 1e-12).mean())
    else:
        p = float((1 + (null >= obs - 1e-12).sum()) / (1 + len(null)))
    return dict(rho=obs, p=p, n_perm=len(perms), exact=exact)
