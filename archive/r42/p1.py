"""P1. Numerical check of Theorem E in its general form: two DIFFERENT shock distributions with the same tail index
alpha and tail ratio c = lim P(|e2| > y) / P(|e1| > y). Shock A: Student t(alpha). Shock B: symmetric Lomax
(double Pareto type II), density (alpha / 2s) (1 + |y|/s)^(-alpha-1). Both scaled to unit variance.
Limit: theta x^2 -> K0 = (alpha-2) [ (a2/a1) w1 + (a1/a2) w2 ] / [ w1/a1^2 - w2/a2^2 ], w_i prop. to c_i a_i^alpha."""
import numpy as np
from scipy.integrate import quad_vec
from scipy.optimize import brentq
from exact import TShock, theta_of, Delta
class Lomax:
    def __init__(s_, al): s_.al = al; s_.s = np.sqrt((al - 1) * (al - 2) / 2.0)        # unit variance
    def pdf(s_, y): return s_.al / (2 * s_.s) * (1 + np.abs(y) / s_.s) ** (-s_.al - 1)
    def _u(s_, y):                                                                      # upper partial moments for y >= 0
        v = 1 + y / s_.s; al = s_.al; s = s_.s
        return 0.5 * v ** -al, s * al / 2 * (v ** (1 - al) / (al - 1) - v ** -al / al), s * s * al / 2 * (v ** (2 - al) / (al - 2) - 2 * v ** (1 - al) / (al - 1) + v ** -al / al)
    def p0(s_, y): y = np.asarray(y, float); u = s_._u(np.abs(y))[0]; return np.where(y >= 0, u, 1 - u)
    def p1(s_, y): return s_._u(np.abs(np.asarray(y, float)))[1]
    def p2(s_, y): y = np.asarray(y, float); u = s_._u(np.abs(y))[2]; return np.where(y >= 0, u, 1 - u)
    def tailc(s_): return s_.s ** s_.al                                                 # P(|e| > y) ~ tailc y^-alpha
def tailc_t(nu):
    S = TShock(nu); y = 1e7; return 2 * S.p0(y) * y ** nu
def M1g(x, a, S1, S2):
    a1, a2 = a
    def f(z):
        yU = (x - a2 * z) / a1; yLn = (x + a2 * z) / a1; fz = S2.pdf(z)
        return np.array([fz * (S1.p0(yU) + S1.p0(yLn)), fz * (S1.p2(yU) + S1.p2(yLn)), z * fz * (S1.p1(yU) - S1.p1(yLn)), z * z * fz * (S1.p0(yU) + S1.p0(yLn))])
    b = x / a2; tot = np.zeros(4)
    for lo, hi in ((0, b), (b, 4 * b + 4), (4 * b + 4, np.inf)): tot += quad_vec(f, lo, hi, epsabs=1e-16, epsrel=1e-11, limit=500)[0]
    return 2 * tot
def K0(a, al, c1, c2):
    a1, a2 = a; w1 = c1 * a1 ** al; w2 = c2 * a2 ** al; w1, w2 = w1 / (w1 + w2), w2 / (w1 + w2)
    return np.degrees((al - 2) * (a2 / a1 * w1 + a1 / a2 * w2) / (w1 / a1 ** 2 - w2 / a2 ** 2)), w1
# self-check of the Lomax moments
L = Lomax(3.0); from scipy.integrate import quad
for y in (-1.0, 0.7, 4.0):
    n = [quad(lambda z, k=k: z ** k * L.pdf(z), y, np.inf, limit=400)[0] for k in (0, 1, 2)]
    assert abs(n[0] - L.p0(y)) < 1e-7 and abs(n[1] - L.p1(y)) < 1e-7 and abs(n[2] - L.p2(y)) < 1e-5, (y, n)
assert abs(quad(lambda z: z * z * L.pdf(z), -np.inf, np.inf, limit=400)[0] - 1) < 1e-5
print("design | tail index | loadings | tail ratio c | w1 | K0 (deg) | theta x^2 / K0 at turbulent share 1e-2, 1e-4, 1e-6, 1e-8, 1e-10")
for al in (3.0, 4.0, 6.0):
    T, Lx = TShock(al), Lomax(al); ct, cl = tailc_t(al), Lx.tailc()
    for nm, S1, S2, c1, c2 in (("e1 Student, e2 Lomax", T, Lx, ct, cl), ("e1 Lomax, e2 Student", Lx, T, cl, ct), ("both Lomax", Lx, Lx, cl, cl)):
        for a in ((1.0, 0.5), (0.5, 1.0), (1.0, 0.9)):
            k0, w1 = K0(a, al, c1, c2); out = []
            for p in (1e-2, 1e-4, 1e-6, 1e-8, 1e-10):
                x = np.exp(brentq(lambda lx: M1g(np.exp(lx), a, S1, S2)[0] - p, -6, 40, xtol=1e-12)); th = theta_of(Delta(M1g(x, a, S1, S2))); out.append(th * x * x / k0)
            print("%-21s | %.0f | (%.1f, %.1f) | %6.3f | %.3f | %8.1f | " % (nm, al, a[0], a[1], c2 / c1, w1, k0) + "  ".join("%.3f" % v for v in out), flush=True)
