"""r40 exact tools. Estimand of two-regime identification through heteroskedasticity under ANY regime rule w_t:
B = B0 Q, Q = orthonormal eigenvectors of Delta = E[(w_t - p) e_t e_t'] (true shocks e, Cov(e) = I).
For two shocks Q is a rotation by theta with tan(2 theta) = 2 Delta_12 / (Delta_11 - Delta_22)."""
import numpy as np
from scipy import special
from scipy.integrate import quad_vec
def theta_of(D):
    """rotation angle in degrees, reduced to (-45, 45] (shock labels are free)"""
    th = 0.5 * np.degrees(np.arctan2(2 * D[0, 1], D[0, 0] - D[1, 1]))
    if th > 45: th -= 90
    if th <= -45: th += 90
    return th
def rot(th):
    c, s = np.cos(np.radians(th)), np.sin(np.radians(th)); return np.array([[c, -s], [s, c]])
def tpdf(t, nu):
    return np.exp(special.gammaln((nu + 1) / 2) - special.gammaln(nu / 2) - 0.5 * np.log(nu * np.pi) - (nu + 1) / 2 * np.log1p(t * t / nu))
def tsf(t, nu): return special.stdtr(nu, -t)
class TShock:
    """unit-variance Student t shock e = T / s; upper partial moments in closed form"""
    def __init__(s_, nu): s_.nu = nu; s_.s = np.sqrt(nu / (nu - 2))
    def pdf(s_, y): return s_.s * tpdf(s_.s * y, s_.nu)
    def p0(s_, y): return tsf(s_.s * y, s_.nu)
    def g(s_, t): return s_.nu / (s_.nu - 1) * (1 + t * t / s_.nu) * tpdf(t, s_.nu)
    def p1(s_, y): return s_.g(s_.s * y) / s_.s
    def p2(s_, y):
        t = s_.s * y; nu = s_.nu
        return (t * s_.g(t) + nu / (nu - 2) * tsf(t * np.sqrt((nu - 2) / nu), nu - 2)) / s_.s ** 2
def M1(x, a, nu):
    """current-date rule |a1 e1 + a2 e2| > x, i.i.d. unit-variance t(nu) shocks: returns p, M11, M12, M22 with
    M = E[e e' 1{rule}]. One-dimensional quadrature over e2, closed form in e1."""
    a1, a2 = a; S = TShock(nu)
    def f(z):
        yU = (x - a2 * z) / a1; yLn = (x + a2 * z) / a1; fz = S.pdf(z)
        P = S.p0(yU) + S.p0(yLn); E1 = S.p1(yU) - S.p1(yLn); E2 = S.p2(yU) + S.p2(yLn)
        return np.array([fz * P, fz * E2, z * fz * E1, z * z * fz * P])
    b = x / a2; tot = np.zeros(4)
    for lo, hi in ((0, b), (b, 4 * b + 4), (4 * b + 4, np.inf)):
        tot += quad_vec(f, lo, hi, epsabs=1e-15, epsrel=1e-11, limit=400)[0]
    return 2 * tot
def M1_gauss(x, a):
    a = np.asarray(a, float); s2 = a @ a; c = x / np.sqrt(s2); from scipy.stats import norm
    P = 2 * norm.sf(c); M = P * np.eye(2) + np.outer(a, a) / s2 * 2 * c * norm.pdf(c)
    return np.array([P, M[0, 0], M[0, 1], M[1, 1]])
def Delta(v):
    p, m11, m12, m22 = v; return np.array([[m11 - p, m12], [m12, m22 - p]])
