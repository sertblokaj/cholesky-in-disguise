"""H1. More than two regimes: the artifact. Gaussian i.i.d. data (no heteroskedasticity), n = 4,000,000.
Part A: rules based on ONE variable with 3 or 4 regimes -> exactly Cholesky (joint diagonalisability).
Part B: the Rigobon-Sack four-regime rule (both variables) -> symmetric orthogonalisation, B = D^(1/2) R^(1/2)."""
import numpy as np
from multi import *
rng = np.random.default_rng(411); N = 4_000_000
print("PART A. One-variable rules, R regimes from quantiles of the K-date rolling variance of u1. True B = [[1, .5], [.3, 1]]")
B0 = np.array([[1.0, 0.5], [0.3, 1.0]]); C = chol_order(B0 @ B0.T, [0, 1])
for K in (1, 21):
    for R in (2, 3, 4, 6):
        e = rng.standard_normal((N, 2)); U = e @ B0.T; v = rollmean(U[:, 0] ** 2, K, "centered"); ok = np.isfinite(v)
        reg = np.searchsorted(np.quantile(v[ok], np.arange(1, R) / R), v[ok]); Cs, ps = moments(e[ok], reg); W, f = pham(Cs, ps)
        B = B0 @ np.linalg.inv(W); print("  K=%2d, R=%d | to Cholesky(u1 first) %5.2f deg | to truth %5.1f deg" % (K, R, dist(B, C), dist(B, B0)), flush=True)
print("\nPART B. Four-regime rule on both variables. Standardised coefficients c1, c2 (u2 on u1, u1 on u2, each in s.d. units);")
print("prediction of symmetric orthogonalisation: both = tan(0.5 asin(rho)).")
for nm, B0 in (("RS-like truth, coefficients +0.40 / -0.60", np.array([[1.0, -0.6], [0.4, 1.0]])),
               ("truth [[1, .5], [.3, 1]]", np.array([[1.0, 0.5], [0.3, 1.0]])),
               ("recursive truth [[1, 0], [.8, 1]]", np.array([[1.0, 0.0], [0.8, 1.0]]))):
    S = B0 @ B0.T; sd = np.sqrt(np.diag(S)); rho = S[0, 1] / sd[0] / sd[1]; SR = symroot(S)
    print("%s: residual correlation %+.3f, prediction %+.3f; truth in s.d. units %+.3f / %+.3f" % (
        nm, rho, np.tan(0.5 * np.arcsin(rho)), coefs(B0)[0] * sd[0] / sd[1], coefs(B0)[1] * sd[1] / sd[0]))
    for K, thr in ((1, "median"), (1, "sd"), (30, "median"), (30, "sd")):
        e = rng.standard_normal((N, 2)); U = e @ B0.T; reg = rs_regimes(U, K, "centered", thr); ok = reg >= 0
        Cs, ps = moments(e[ok], reg[ok]); W, f = pham(Cs, ps); B = B0 @ np.linalg.inv(W); c = coefs(B)
        print("  K=%2d, threshold %-6s | shares %s | c1 %+.3f, c2 %+.3f | to symmetric root %5.2f deg | to truth %5.1f | to Cholesky 1 / 2: %5.1f / %5.1f" % (
            K, thr, " ".join("%.2f" % p for p in ps), c[0] * sd[0] / sd[1], c[1] * sd[1] / sd[0], dist(B, SR), dist(B, B0),
            dist(B, chol_order(S, [0, 1])), dist(B, chol_order(S, [1, 0]))), flush=True)
