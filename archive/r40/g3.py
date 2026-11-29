"""G3. Window rules, i.i.d. t shocks: turbulent if the K-date mean of u_1^2 (window containing the date) exceeds a
threshold. Semi-exact: M_K = E_J[ M_1( sqrt(K y - J) ) ], J = sum of the other K-1 squared residuals (independent of
date t), M_1 from the exact quadrature of G1. Tests the scaling law theta_K(p) / theta_1(p) -> K^(-2/alpha)."""
import numpy as np, sys
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from exact import *
from lib import dist, chol_order
a = (1.0, 0.5); B0 = np.array([[1.0, 0.5], [0.3, 1.0]]); C = chol_order(B0 @ B0.T, [0, 1]); thC = np.degrees(np.arctan2(a[1], a[0]))
rng = np.random.default_rng(43); NJ = 1_000_000
for nu in (6.0, 4.0, 3.0):
    lx = np.linspace(np.log(1e-3), np.log(1e7), 700); G = np.array([M1(np.exp(v), a, nu) for v in lx])
    sp = CubicSpline(lx, np.log(G))
    def M1i(x):
        out = np.zeros((len(x), 4)); out[:] = (1.0, 1.0, 0.0, 1.0); m = x > 1e-3
        out[m] = np.exp(sp(np.log(np.minimum(x[m], 9.9e6)))); out[x > 9.9e6] = 0.0; return out
    res = {}
    for K in (1, 5, 21, 61):
        if K == 1: J = np.zeros(1)
        else:
            J = np.zeros(NJ)
            for _ in range(K - 1):
                e = rng.standard_t(nu, (NJ, 2)) / np.sqrt(nu / (nu - 2)); J += (e @ np.array(a)) ** 2
        def MK(y): return M1i(np.sqrt(np.maximum(K * y - J, 0.0))).mean(0)
        for p in (0.5, 0.15, 0.05, 0.01, 1e-3, 1e-4):
            y = np.exp(brentq(lambda ly: MK(np.exp(ly))[0] - p, -12, 25, xtol=1e-10)); D = Delta(MK(y)); th = theta_of(D)
            B = B0 @ rot(th); da, db = dist(B, B0), dist(B, C); res[(K, p)] = (th, da / (da + db))
    print("tail index %.0f: rotation theta in deg (old pull measure in brackets); ratio to K = 1; law K^(-2/alpha)" % nu)
    for K in (1, 5, 21, 61):
        print("  K=%2d | " % K + " | ".join("p=%.2g: %6.3f (%.2f) r=%.3f" % (p, res[(K, p)][0], res[(K, p)][1], res[(K, p)][0] / res[(1, p)][0])
                                           for p in (0.5, 0.15, 0.05, 0.01, 1e-3, 1e-4)) + " | law %.3f" % K ** (-2 / nu), flush=True)
