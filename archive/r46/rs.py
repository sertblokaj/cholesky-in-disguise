"""Rigobon-Sack machinery on residuals U (columns: interest rate i, stock return s)."""
import numpy as np
from multi import pham
def roll(q, K, mode):
    n = len(q); c = np.cumsum(np.r_[0.0, q]); t = np.arange(n); v = np.full(n, np.nan)
    if mode == "centered": a, b = t - K // 2, t - K // 2 + K          # K = 30: t-15 .. t+14
    elif mode == "trailing": a, b = t - K + 1, t + 1                  # t-29 .. t
    else: a, b = t - K, t                                             # lagged: t-30 .. t-1
    ok = (a >= 0) & (b <= n); v[ok] = (c[b[ok]] - c[a[ok]]) / K; return v
def regimes(U, mode, k=1.0, K=30):
    v = [roll(U[:, j] ** 2, K, mode) for j in (0, 1)]; ok = np.isfinite(v[0]) & np.isfinite(v[1])
    hi = [v[j] > np.nanmean(v[j]) + k * np.nanstd(v[j]) for j in (0, 1)]
    reg = np.where(~hi[0] & ~hi[1], 1, np.where(hi[1] & ~hi[0], 2, np.where(hi[0] & hi[1], 3, 4)))
    return reg, ok
def covs(U, reg):
    return {r: np.cov(U[reg == r].T) for r in (1, 2, 3, 4) if (reg == r).sum() >= 10}, {r: (reg == r).mean() for r in (1, 2, 3, 4)}
def beta_triple(S, tri=(1, 2, 3)):
    """their equation (11): roots of a b^2 - b b + c = 0 from Omega_21, Omega_31; returns the root of smaller size"""
    O2, O3 = S[tri[1]] - S[tri[0]], S[tri[2]] - S[tri[0]]
    a = O3[1, 1] * O2[0, 1] - O2[1, 1] * O3[0, 1]; b = O3[1, 1] * O2[0, 0] - O2[1, 1] * O3[0, 0]; c = O3[0, 1] * O2[0, 0] - O2[0, 1] * O3[0, 0]
    disc = b * b - 4 * a * c
    if disc < 0 or a == 0: return np.nan
    r = [(b + np.sqrt(disc)) / (2 * a), (b - np.sqrt(disc)) / (2 * a)]; return min(r, key=abs)
def beta_qml(S, P):
    rs = sorted(S); W, f = pham([S[r] for r in rs], [P[r] for r in rs], starts=4); B = np.linalg.inv(W)
    js = int(np.argmax(np.abs(B[1] / B[0]))); return B[0, js] / B[1, js], B[1, 1 - js] / B[0, 1 - js]
def estimate(U, mode, k=1.0, K=30):
    reg, ok = regimes(U, mode, k, K); Uo, ro = U[ok], reg[ok]; S, P = covs(Uo, ro)
    b1 = beta_triple(S) if all(r in S for r in (1, 2, 3)) else np.nan
    b2, a2 = beta_qml(S, P) if len(S) >= 2 else (np.nan, np.nan)
    return dict(b123=b1, bqml=b2, aqml=a2, S=S, P=P)
