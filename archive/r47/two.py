"""r47: two-regime tools for monthly data (regimes sorted on one residual's rolling variance, median split)."""
import numpy as np
from core import ica
def rollvar(x, K, mode):
    c = np.cumsum(np.r_[0, x ** 2]); n = len(x); v = np.full(n, np.nan); t = np.arange(n)
    if mode == "centered": a, b = t - K // 2, t + K // 2 + 1
    elif mode == "trailing": a, b = t - K + 1, t + 1
    else: a, b = t - K, t
    ok = (a >= 0) & (b <= n); v[ok] = (c[b[ok]] - c[a[ok]]) / (b[ok] - a[ok]); return v
def regime(U, mode, j=0):
    K = 12 if mode == "lagged" else 13; v = rollvar(U[:, j], K, mode); ok = np.isfinite(v)
    reg = np.full(len(U), -1); reg[ok] = (v[ok] > np.median(v[ok])).astype(int); return reg
def rigobon(U, reg):
    S0 = np.cov(U[reg == 0].T); S1 = np.cov(U[reg == 1].T); L = np.linalg.cholesky(S0); Li = np.linalg.inv(L)
    w, V = np.linalg.eigh(Li @ S1 @ Li.T); return L @ V, w
def fx_col(B): return int(np.argmax(np.abs(B[0]) / np.linalg.norm(B, axis=0)))
def pt(B, SD):
    c = fx_col(B); return B[1, c] / B[0, c] * SD[1] / SD[0]
def est(U, mode, j=0):
    reg = regime(U, mode, j); ok = reg >= 0; B, w = rigobon(U[ok], reg[ok]); return B, w, reg
def moments(E, reg):
    out = []
    for r in (0, 1):
        m = reg == r; out.append((m.mean() / (reg >= 0).mean(), E[m].T @ E[m] / m.sum()))
    return out
def corrected(U, mode, rng, nshuf=40, j=0):
    """r46 correction for the two-regime rule: kappa from actual regimes, mechanical cross moment from shuffles"""
    B, w, reg = est(U, mode, j); A = np.linalg.inv(B); E = U @ A.T; ok = reg >= 0
    Ma = moments(E[ok], reg[ok]); k12 = sum(p * C[1, 1] / C[0, 0] for p, C in Ma); k21 = sum(p * C[0, 0] / C[1, 1] for p, C in Ma)
    m12 = m21 = 0.0
    for _ in range(nshuf):
        idx = rng.permutation(len(U)); r2 = regime(U[idx], mode, j); o2 = r2 >= 0; Ms = moments(E[idx][o2], r2[o2])
        m12 += sum(p * C[0, 1] / C[0, 0] for p, C in Ms) / nshuf; m21 += sum(p * C[0, 1] / C[1, 1] for p, C in Ms) / nshuf
    O = np.linalg.solve(np.array([[k12, 1.0], [1.0, k21]]), np.array([m12, m21]))
    Bc = np.linalg.inv((np.eye(2) + np.array([[0, O[0]], [O[1], 0]])) @ A); return Bc, B, k12 * k21 - 1
def ica_B(U):
    from scipy.optimize import minimize_scalar
    from core import G0
    U = U - U.mean(0); w, V = np.linalg.eigh(np.cov(U.T)); Wh = V @ np.diag(w ** -0.5) @ V.T; Z = U @ Wh.T
    def J(th):
        c, s = np.cos(th), np.sin(th); Y = Z @ np.array([[c, s], [-s, c]]).T; return -np.sum((np.mean(np.log(np.cosh(Y)), 0) - G0) ** 2)
    g = np.linspace(0, np.pi / 2, 91); t0 = g[np.argmin([J(t) for t in g])]; th = minimize_scalar(J, bounds=(t0 - .03, t0 + .03), method="bounded").x
    c, s = np.cos(th), np.sin(th); return np.linalg.inv(np.array([[c, s], [-s, c]]) @ Wh), -J(th)
