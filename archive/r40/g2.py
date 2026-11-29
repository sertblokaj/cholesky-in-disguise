"""G2. Simulation check of the rotation theorem. For each design: estimate B from the DATA with the two-regime
(Rigobon) estimator, and separately predict it as B0 Q, with Q = eigenvectors of the regime contrast of the TRUE
shocks. Theorem: the two coincide in population. n = 2,000,000 per design."""
import numpy as np
from lib import *
from exact import theta_of
rng = np.random.default_rng(40); N = 2_000_000
B2 = np.array([[1.0, 0.5], [0.3, 1.0]]); B3 = np.array([[1.0, 0.5, 0.3], [0.3, 1.0, -0.4], [-0.2, 0.4, 1.0]])
def tsh(nu, k): return rng.standard_t(nu, (N, k)) / np.sqrt(nu / (nu - 2))
def markov(dur):
    s = np.zeros(N, np.int8); r = rng.random(N) < 1 / dur; return (np.cumsum(r) % 2).astype(int)
def garch(al, be, innov):
    h = np.ones(N); e = np.empty(N); om = 1 - al - be; hp = 1.0; z = innov
    for t in range(N):
        e[t] = np.sqrt(hp) * z[t]; hp = om + al * e[t] ** 2 + be * hp
    return e
def report(name, U, e, reg, B0):
    ok = reg >= 0; U, e, reg = U[ok], e[ok], reg[ok]
    B, w = rigobon(U, reg); D = np.cov(e[reg == 1].T) - np.cov(e[reg == 0].T); ev, Q = np.linalg.eigh(D)
    C = chol_order(np.cov(U.T), list(range(U.shape[1]))); gap = np.min(np.diff(ev)) / np.max(np.abs(ev))
    extra = "" if U.shape[1] > 2 else " | theta = %+6.2f" % theta_of(D)
    print("%-58s | share %.2f | est vs B0 Q: %5.2f deg | est vs truth: %5.1f | est vs Cholesky: %5.1f | rel. eigen gap %.2f%s" % (
        name, reg.mean(), dist(B, B0 @ Q), dist(B, B0), dist(B, C), gap, extra), flush=True)
def win(q, K, quant):
    v = rollmean(q, K, "centered"); reg = np.full(N, -1); ok = np.isfinite(v); reg[ok] = v[ok] > np.quantile(v[ok], quant); return reg
e = tsh(3, 2); U = e @ B2.T; report("1 i.i.d. t3, current date, top 15%", U, e, win(U[:, 0] ** 2, 1, 0.85), B2)
e = tsh(4, 2); U = e @ B2.T; report("2 i.i.d. t4, 21-date window, median split", U, e, win(U[:, 0] ** 2, 21, 0.5), B2)
for ratio in (2.0, 4.0, 8.0):
    s = markov(20); e = rng.standard_normal((N, 2)); e[:, 1] *= np.where(s == 1, np.sqrt(ratio), 1.0)
    sd = np.sqrt((1 + ratio) / 2); e[:, 1] /= sd; B0 = B2 * np.array([1.0, sd]); U = e @ B0.T
    report("3 Gaussian, Markov vol. in shock 2 (ratio %.0f), 5-date, median" % ratio, U, e, win(U[:, 0] ** 2, 5, 0.5), B0)
z = rng.standard_t(5, (N, 2)) / np.sqrt(5 / 3); e = np.column_stack([garch(0.10, 0.85, z[:, 0]), garch(0.10, 0.85, z[:, 1])])
e /= e.std(0); U = e @ B2.T; v = rollmean(U[:, 0] ** 2, 31, "centered"); reg = np.full(N, -1); ok = np.isfinite(v)
reg[ok] = v[ok] > v[ok].mean() + v[ok].std(); report("4 GARCH(0.10, 0.85) + t5, 31-date variance > mean + 1 sd", U, e, reg, B2)
e = tsh(4, 3); U = e @ B3.T; report("5 three shocks, i.i.d. t4, current date, top 10% of |u1|", U, e, win(U[:, 0] ** 2, 1, 0.9), B3)
e = tsh(4, 3); U = e @ B3.T; report("6 three shocks, i.i.d. t4, 5-date window of u'u, top 20%", U, e, win((U ** 2).sum(1), 5, 0.8), B3)
e = rng.standard_normal((N, 3)); U = e @ B3.T; report("7 three shocks, Gaussian, current date, top 10% of |u1|", U, e, win(U[:, 0] ** 2, 1, 0.9), B3)
