"""r37 library: data-chosen regimes in identification through heteroskedasticity."""
import numpy as np
from itertools import permutations
from scipy.optimize import minimize
def rollmean(q, K, mode):
    """rolling mean of q; centered (K odd) and trailing contain the current date, lagged does not"""
    n = len(q); c = np.cumsum(np.r_[0.0, q]); v = np.full(n, np.nan); t = np.arange(n)
    if mode == "centered": a, b = t - K // 2, t + K // 2 + 1
    elif mode == "trailing": a, b = t - K + 1, t + 1
    else: a, b = t - K, t
    ok = (a >= 0) & (b <= n); v[ok] = (c[b[ok]] - c[a[ok]]) / K
    return v
def rigobon(U, reg):
    S0 = np.cov(U[reg == 0].T); S1 = np.cov(U[reg == 1].T)
    L = np.linalg.cholesky(S0); Li = np.linalg.inv(L); w, V = np.linalg.eigh(Li @ S1 @ Li.T)
    return L @ V, w                                   # columns = shocks; w ascending variance ratios
def ang(a, b):
    c = abs(a @ b) / np.linalg.norm(a) / np.linalg.norm(b); return float(np.degrees(np.arccos(min(1.0, c))))
def dist(B, R):
    k = B.shape[1]
    return min(max(ang(B[:, j], R[:, q[j]]) for j in range(k)) for q in permutations(range(k)))
def chol_order(S, order):
    """Cholesky factor with variables in the given causal order (first = moved only by its own shock)"""
    P = list(order); L = np.linalg.cholesky(S[np.ix_(P, P)]); out = np.zeros_like(S); out[P, :] = L; return out
def shocks(rng, n, k, dist_):
    if dist_ == "gauss": return rng.standard_normal((n, k))
    nu = float(dist_[1:]); return rng.standard_t(nu, (n, k)) / np.sqrt(nu / (nu - 2))
def fit_het(U, reg, starts=8, seed=0):
    """Gaussian regime ML for any k and number of regimes; returns B (columns = shocks)"""
    R = int(reg.max()) + 1; n, k = U.shape; rng = np.random.default_rng(seed)
    A0 = np.linalg.inv(np.linalg.cholesky(np.cov(U.T)))
    def F(av):
        A = av.reshape(k, k); E = U @ A.T; sg, ld = np.linalg.slogdet(A); f = -n * ld; G = -n * np.linalg.inv(A).T
        for r in range(R):
            m = reg == r; Sv = (E[m] ** 2).mean(0); f += 0.5 * m.sum() * np.log(Sv).sum(); G += (E[m] / Sv).T @ U[m]
        return f, G.ravel()
    best = None
    for s in range(starts):
        Q = np.eye(k) if s == 0 else np.linalg.qr(rng.standard_normal((k, k)))[0]
        r = minimize(F, (Q @ A0).ravel(), jac=True, method="BFGS", options=dict(gtol=1e-9))
        if best is None or r.fun < best.fun: best = r
    return np.linalg.inv(best.x.reshape(k, k))
def lr_equal(U, reg):
    Sp = np.cov(U.T); lr = len(U) * np.log(np.linalg.det(Sp))
    for r in np.unique(reg): lr -= (reg == r).sum() * np.log(np.linalg.det(np.cov(U[reg == r].T)))
    return lr
