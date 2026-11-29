# Copyright (c) 2026 Ismayil Huseynzade
# SPDX-License-Identifier: MIT
# https://github.com/sertblokaj/cholesky-in-disguise
"""Accuracy measures and tests."""
import numpy as np
from scipy.stats import chi2


def _angle(x, y):
    c = abs(x @ y) / np.linalg.norm(x) / np.linalg.norm(y)
    return np.degrees(np.arccos(min(1.0, c)))


def max_angle(B, R):
    """Largest angle (degrees) between matched columns of B and R, ignoring sign, scale and column order (k = 2 or 3)."""
    from itertools import permutations
    k = B.shape[1]
    return min(max(_angle(B[:, j], R[:, p[j]]) for j in range(k)) for p in permutations(range(k)))


def cholesky_factor(S, order=None):
    """Cholesky factor of S with the variables ordered as in `order` (default: as given), returned in the original order."""
    k = S.shape[0]; order = list(range(k)) if order is None else list(order)
    P = np.eye(k)[order]; L = np.linalg.cholesky(P @ S @ P.T)
    return P.T @ L


def lr_equal_covariances(S0, S1, n0, n1, level=0.05):
    """Gaussian LR test of equal covariance matrices in two regimes. Returns (statistic, reject)."""
    k = S0.shape[0]; S = (n0 * S0 + n1 * S1) / (n0 + n1)
    st = (n0 + n1) * np.linalg.slogdet(S)[1] - n0 * np.linalg.slogdet(S0)[1] - n1 * np.linalg.slogdet(S1)[1]
    return st, st > chi2.ppf(1 - level, k * (k + 1) // 2)


def strength(variances, shares):
    """Identification strength S = kappa12 * kappa21 - 1 for two shocks.

    variances: list of (d1, d2) shock variances per regime; shares: regime shares.
    """
    p = np.asarray(shares, float); p = p / p.sum()
    k12 = sum(q * d2 / d1 for q, (d1, d2) in zip(p, variances))
    k21 = sum(q * d1 / d2 for q, (d1, d2) in zip(p, variances))
    return k12 * k21 - 1


def hac_contrast_test(U, w, ok=None, lags=42, level=0.05):
    """HAC Wald test of a regime contrast: E[(w_t - p) vech(u_t u_t' - Sigma)] = 0 (two variables).

    Bartlett kernel with `lags` lags (of order twice the window length). Intended for donut or lagged regimes,
    whose dependence on neighbouring dates the Gaussian LR test ignores. Chi-square(3) critical values;
    in the paper's simulations the size was 7-9 percent at a nominal 5 percent with 1,000 or more
    observations and 14-29 percent with about 300, where a permutation version (archive/r55/app_em_perm.py)
    should be used. Returns (statistic, reject).
    """
    U = np.asarray(U); ok = np.ones(len(U), bool) if ok is None else np.asarray(ok)
    X = U[ok]; ww = np.asarray(w)[ok].astype(float); p = ww.mean()
    Q = np.column_stack([X[:, 0] ** 2, X[:, 1] ** 2, X[:, 0] * X[:, 1]]); Q = Q - Q.mean(0)
    m = (ww - p)[:, None] * Q; n = len(m); mb = m.mean(0); mc = m - mb
    V = mc.T @ mc / n
    for l in range(1, lags + 1):
        G = mc[l:].T @ mc[:-l] / n; V += (1 - l / (lags + 1)) * (G + G.T)
    st = n * mb @ np.linalg.solve(V, mb)
    return st, st > chi2.ppf(1 - level, 3)
