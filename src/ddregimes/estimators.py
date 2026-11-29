# Copyright (c) 2026 Ismayil Huseynzade
# SPDX-License-Identifier: MIT
# https://github.com/sertblokaj/cholesky-in-disguise
"""Estimators: two-regime eigen solution, Gaussian QML for many regimes, logcosh ICA, Rigobon-Sack beta."""
import numpy as np
from scipy.optimize import minimize, minimize_scalar

E_LOGCOSH_Z = 0.37433  # E log cosh(Z), Z ~ N(0, 1); four million draws


def two_regime(U, w, ok=None):
    """Rigobon (2003) two-regime estimator.

    U: (n, k) residuals; w: 0/1 regime indicator; ok: dates to use.
    Returns (B, S0, S1, n0, n1) with B the estimated impact matrix (columns = shocks, order arbitrary).
    """
    U = np.asarray(U); w = np.asarray(w).astype(bool)
    ok = np.ones(len(U), bool) if ok is None else np.asarray(ok)
    S0 = np.cov(U[ok & ~w].T); S1 = np.cov(U[ok & w].T)
    L = np.linalg.cholesky(S0); Li = np.linalg.inv(L)
    _, V = np.linalg.eigh(Li @ S1 @ Li.T)
    return L @ V, S0, S1, int((ok & ~w).sum()), int((ok & w).sum())


def qml(covs, shares, starts=6, seed=0):
    """Gaussian QML / joint-diagonalisation criterion of Pham and Cardoso (2001).

    covs: list of regime covariance matrices; shares: regime shares.
    Returns (B, value) with B the estimated impact matrix.
    """
    k = covs[0].shape[0]; rng = np.random.default_rng(seed); ps = np.asarray(shares, float); ps = ps / ps.sum()

    def F(wv):
        W = wv.reshape(k, k); f = -np.linalg.slogdet(W)[1]; G = -np.linalg.inv(W).T
        for C, p in zip(covs, ps):
            WC = W @ C; s = np.einsum("ij,ij->i", WC, W)
            f += 0.5 * p * np.log(s).sum(); G += p * WC / s[:, None]
        return f, G.ravel()

    best = None
    for s in range(starts):
        W0 = np.eye(k) if s == 0 else np.linalg.qr(rng.standard_normal((k, k)))[0]
        r = minimize(F, W0.ravel(), jac=True, method="BFGS", options=dict(gtol=1e-11, maxiter=2000))
        if best is None or r.fun < best.fun - 1e-12:
            best = r
    return np.linalg.inv(best.x.reshape(k, k)), best.fun


def _whiten(U):
    U = np.asarray(U, float); U = U - U.mean(0)
    ev, E = np.linalg.eigh(np.cov(U.T)); W = E @ np.diag(ev ** -0.5) @ E.T
    return U @ W.T, W


def ica(U, grid=181, refine=True):
    """Two-variable ICA with the logcosh contrast: whitening, grid search over rotation angles, refinement.

    Returns the estimated impact matrix B (columns = shocks).
    """
    Z, W = _whiten(U)

    def contrast(t):
        c, s = np.cos(t), np.sin(t); Y = Z @ np.array([[c, -s], [s, c]])
        return -((np.log(np.cosh(Y)).mean(0) - E_LOGCOSH_Z) ** 2).sum()

    th = np.linspace(0, np.pi / 2, grid, endpoint=False)
    t0 = th[int(np.argmin([contrast(t) for t in th]))]
    if refine:
        t0 = minimize_scalar(contrast, bounds=(t0 - np.pi / grid, t0 + np.pi / grid), method="bounded").x
    R = np.array([[np.cos(t0), -np.sin(t0)], [np.sin(t0), np.cos(t0)]])
    return np.linalg.inv(W) @ R


def rigobon_sack_beta(S, tri=(1, 2, 3)):
    """Policy response beta from the quadratic equation of Rigobon and Sack (2003), eq. (11).

    S: dict of regime covariance matrices keyed by regime code; variable 1 = rate, variable 2 = stock return.
    Uses the differences of regimes tri[1] and tri[2] relative to tri[0]; returns the root of smaller size.
    """
    O2, O3 = S[tri[1]] - S[tri[0]], S[tri[2]] - S[tri[0]]
    a = O3[1, 1] * O2[0, 1] - O2[1, 1] * O3[0, 1]
    b = O3[1, 1] * O2[0, 0] - O2[1, 1] * O3[0, 0]
    c = O3[0, 1] * O2[0, 0] - O2[0, 1] * O3[0, 0]
    disc = b * b - 4 * a * c
    if disc < 0 or a == 0:
        return np.nan
    r = [(b + np.sqrt(disc)) / (2 * a), (b - np.sqrt(disc)) / (2 * a)]
    return min(r, key=abs)


def symmetric_root(S):
    """Symmetric square root of the correlation matrix, rescaled to the residual scales."""
    d = np.sqrt(np.diag(S)); R = S / np.outer(d, d); w, V = np.linalg.eigh(R)
    return (V * np.sqrt(w)) @ V.T * d[:, None]
