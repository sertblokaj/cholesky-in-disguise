"""G1. Exact estimand for the current-date rule |u_1t| > x with i.i.d. t shocks (quadrature, no simulation).
(a) self-check of the closed forms; (b) the dial at extreme thresholds; (c) rate law theta ~ K0 / x^2 ~ p^(2/alpha);
(d) dependence on the loadings a2/a1 (equal loadings: no rescue)."""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad
from exact import *
from lib import dist, chol_order
B0 = np.array([[1.0, 0.5], [0.3, 1.0]])
# (a) self-check: closed-form partial moments against direct numerical integration, and M1 against brute force
S = TShock(3.0)
for y in (-1.0, 0.5, 3.0):
    n0 = quad(lambda z: S.pdf(z), y, np.inf)[0]; n1 = quad(lambda z: z * S.pdf(z), y, np.inf)[0]; n2 = quad(lambda z: z * z * S.pdf(z), y, np.inf, limit=500)[0]
    assert abs(n0 - S.p0(y)) < 1e-7 and abs(n1 - S.p1(y)) < 1e-7 and abs(n2 - S.p2(y)) < 1e-5, (y, n0, S.p0(y), n1, S.p1(y), n2, S.p2(y))
rng = np.random.default_rng(1); e = rng.standard_t(5.0, (4_000_000, 2)) / np.sqrt(5 / 3); hit = np.abs(e @ np.array([1, 0.5])) > 2.0
mc = [hit.mean(), (e[:, 0] ** 2 * hit).mean(), (e[:, 0] * e[:, 1] * hit).mean(), (e[:, 1] ** 2 * hit).mean()]
print("self-check t5, x = 2: exact", np.round(M1(2.0, (1, 0.5), 5.0), 5), " Monte Carlo", np.round(mc, 5))
def xof(p, a, nu): return brentq(lambda lx: M1(np.exp(lx), a, nu)[0] - p, -8, 14, xtol=1e-12)
def row(p, a, nu):
    x = np.exp(xof(p, a, nu)); D = Delta(M1(x, a, nu)); th = theta_of(D); thC = np.degrees(np.arctan2(a[1], a[0]))
    return x, th, thC, D[0, 1] / np.sqrt(D[0, 0] * D[1, 1])
def K0(a, al):
    a1, a2 = a; w1 = a1 ** al / (a1 ** al + a2 ** al); w2 = 1 - w1
    return np.degrees((al - 2) * (a2 / a1 * w1 + a1 / a2 * w2) / (w1 / a1 ** 2 - w2 / a2 ** 2))
a = (1.0, 0.5); thC = np.degrees(np.arctan2(a[1], a[0])); C = chol_order(B0 @ B0.T, [0, 1])
print("\n(b,c) loadings a = (1, 0.5); Cholesky rotation = %.2f deg. Columns: turbulent share p | threshold x (s.d. of a shock) |"
      " rotation theta (deg) | exact pull theta/theta_C | old pull measure (r38) | cross share | theta x^2 / K0" % thC)
for nu in (10.0, 6.0, 4.0, 3.0, 2.5):
    print("tail index %.1f  (limit constant K0 = %.1f deg)" % (nu, K0(a, nu)))
    prev = None
    for p in (0.5, 0.15, 0.05, 0.01, 1e-3, 1e-4, 1e-5, 1e-6, 1e-8):
        x, th, _, cs = row(p, a, nu); B = B0 @ rot(th); da, db = dist(B, B0), dist(B, C)
        sl = "" if prev is None else "  local slope dlog(theta)/dlog(p) = %.2f (law: %.2f)" % (np.log(th / prev[1]) / np.log(p / prev[0]), 2 / nu)
        print("  p=%.2g | x=%9.2f | %6.3f | %.3f | %.2f | %.3f | %.3f%s" % (p, x, th, th / thC, da / (da + db), cs, th * x * x / K0(a, nu), sl)); prev = (p, th)
print("\nGaussian check: theta = %.3f at p = 0.5 and %.3f at p = 0.01 (Cholesky = %.3f)" % (
    theta_of(Delta(M1_gauss(0.6745 * np.sqrt(1.25), a))), theta_of(Delta(M1_gauss(2.5758 * np.sqrt(1.25), a))), thC))
print("\n(d) loadings: exact pull theta/theta_C by a2/a1 (a1 = 1). Rows: tail index, turbulent share")
rs = (0.1, 0.25, 0.5, 0.75, 0.9, 0.99, 1.0)
print("            a2/a1: " + " | ".join("%5.2f" % r for r in rs))
for nu in (4.0, 3.0):
    for p in (0.5, 0.15, 0.05, 0.01, 1e-4):
        out = []
        for r in rs:
            x, th, tc, cs = row(p, (1.0, r), nu); out.append(abs(th) / tc)
        print("nu=%.0f p=%.2g : " % (nu, p) + " | ".join("%5.2f" % v for v in out))
