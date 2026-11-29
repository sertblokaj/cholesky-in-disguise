"""r41 tools: Gaussian quasi-ML with R regimes, worked in the space of the TRUE shocks.
Estimand: B = B0 W^-1, W = argmin J(W), J(W) = sum_r p_r 0.5 sum_i log(w_i' C_r w_i) - log|det W|
(C_r = second-moment matrix of the true shocks in regime r). This is Pham's joint-diagonalisation criterion."""
import numpy as np
from scipy.optimize import minimize
from lib import *
def pham(Cs, ps, starts=6, seed=0):
    k = Cs[0].shape[0]; rng = np.random.default_rng(seed); ps = np.asarray(ps) / np.sum(ps)
    def F(wv):
        W = wv.reshape(k, k); sg, ld = np.linalg.slogdet(W); f = -ld; G = -np.linalg.inv(W).T
        for C, p in zip(Cs, ps):
            WC = W @ C; s = np.einsum("ij,ij->i", WC, W); f += 0.5 * p * np.log(s).sum(); G += p * WC / s[:, None]
        return f, G.ravel()
    best = None
    for s in range(starts):
        W0 = np.eye(k) if s == 0 else np.linalg.qr(rng.standard_normal((k, k)))[0]
        r = minimize(F, W0.ravel(), jac=True, method="BFGS", options=dict(gtol=1e-11, maxiter=2000))
        if best is None or r.fun < best.fun - 1e-12: best = r
    return best.x.reshape(k, k), best.fun
def moments(e, reg):
    labs = np.unique(reg); return [e[reg == r].T @ e[reg == r] / (reg == r).sum() for r in labs], [(reg == r).mean() for r in labs]
def first_order(Cs, ps):
    """first-order solution W = I + Omega for small off-diagonal parts of C_r"""
    k = Cs[0].shape[0]; ps = np.asarray(ps) / np.sum(ps); Om = np.zeros((k, k))
    for i in range(k):
        for j in range(i + 1, k):
            kij = sum(p * C[j, j] / C[i, i] for C, p in zip(Cs, ps)); kji = sum(p * C[i, i] / C[j, j] for C, p in zip(Cs, ps))
            mij = sum(p * C[i, j] / C[i, i] for C, p in zip(Cs, ps)); mji = sum(p * C[i, j] / C[j, j] for C, p in zip(Cs, ps))
            den = kij * kji - 1; Om[i, j] = (-mij * kji + mji) / den; Om[j, i] = (-mji * kij + mij) / den
    return Om
def rs_regimes(U, K, mode, thr="sd"):
    """four regimes: each variable's K-date rolling variance high or low (Rigobon-Sack: above mean + 1 s.d.)"""
    v = [rollmean(U[:, j] ** 2, K, mode) for j in range(U.shape[1])]; ok = np.all(np.isfinite(v), 0); reg = np.full(len(U), -1)
    code = np.zeros(len(U), int)
    for j, vj in enumerate(v):
        c = np.nanmean(vj) + np.nanstd(vj) if thr == "sd" else np.nanmedian(vj); code += (vj > c).astype(int) << j
    reg[ok] = code[ok]; return reg
def symroot(S):
    d = np.sqrt(np.diag(S)); R = S / np.outer(d, d); w, V = np.linalg.eigh(R); return (V * np.sqrt(w)) @ V.T * d[:, None]
def coefs(B):
    """simultaneous coefficients: u2 on u1 through the shock that mainly moves u1, and u1 on u2 through the other"""
    c1 = int(np.argmax(np.abs(B[0] / B[1]))); return B[1, c1] / B[0, c1], B[0, 1 - c1] / B[1, 1 - c1]
