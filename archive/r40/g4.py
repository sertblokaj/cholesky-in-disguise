"""G4. True heteroskedasticity AND a data-chosen regime. Gaussian shocks; an exogenous state multiplies the variance
of ONE shock by `ratio` (state probability 1/2, unconditional variances 1). The analyst sorts on variable 1,
u_1 = a'e with a = (1, 0.5), so shock 1 dominates the sorting variable.
Part A (exact, current-date rule): Delta = signal (diagonal) + mechanical (not diagonal), and
tan(2 theta) = 2 m12 / (m11 - m22 + signal). Part B: window rules with persistent states, by simulation."""
import numpy as np
from scipy.stats import norm
from scipy.optimize import brentq
from exact import theta_of, rot
from lib import *
a = np.array([1.0, 0.5]); B0 = np.array([[1.0, 0.5], [0.3, 1.0]]); C = chol_order(B0 @ B0.T, [0, 1])
def Ds(ratio, h):
    lo, hi = 2 / (1 + ratio), 2 * ratio / (1 + ratio); out = []
    for d in (lo, hi):
        D = np.eye(2); D[h, h] = d; out.append(D)
    return out
def parts(x, ratio, h):
    P, sig, mech = [], np.zeros((2, 2)), np.zeros((2, 2)); D2 = Ds(ratio, h)
    for D in D2:
        s2 = a @ D @ a; c = x / np.sqrt(s2); P.append(2 * norm.sf(c)); mech += 0.5 * 2 * c * norm.pdf(c) * np.outer(D @ a, D @ a) / s2
    p = 0.5 * (P[0] + P[1])
    for D, Ps in zip(D2, P): sig += 0.5 * (Ps - p) * D
    return p, sig, mech
def solve(p, ratio, h):
    x = brentq(lambda x: parts(x, ratio, h)[0] - p, 1e-6, 50); _, sig, mech = parts(x, ratio, h); return sig, mech
print("PART A. Exact, current-date rule. |theta| = rotation away from the truth in shock space (0 = truth, 45 = worst,")
print("26.57 = Cholesky when there is no true heteroskedasticity). Data-space angle to truth / to Cholesky in brackets.")
rg = (1, 1.5, 2, 3, 4, 6, 8, 12, 16, 32, 64, 256)
for p in (0.5, 0.15):
    for h, nm in ((1, "shock 2 (minor in the sorting variable)"), (0, "shock 1 (dominant in the sorting variable)")):
        print("turbulent share %.2f, true heteroskedasticity in %s" % (p, nm)); line = []
        for ratio in rg:
            sig, mech = solve(p, float(ratio), h); D = sig + mech; th = theta_of(D); B = B0 @ rot(th)
            ev = np.linalg.eigvalsh(D) / (p * (1 - p)); lam = (1 + (1 - p) * ev) / (1 - p * ev)
            line.append("  ratio %4s: |theta| %5.2f (%4.1f / %4.1f) | signal %+.3f, mech. diff %+.3f, mech. cross %+.3f | est. variance ratios %.2f, %.2f" % (
                ratio, abs(th), dist(B, B0), dist(B, C), sig[0, 0] - sig[1, 1], mech[0, 0] - mech[1, 1], mech[0, 1], lam[0], lam[1]))
        print("\n".join(line))
        if h == 1:
            f = lambda r: (lambda s, m: s[0, 0] - s[1, 1] + m[0, 0] - m[1, 1])(*solve(p, r, h))
            if f(1.0001) * f(1e6) < 0: print("  worst point (theta = 45 deg): true ratio = %.2f" % brentq(f, 1.0001, 1e6))
            else: print("  no worst point: signal + mech. diff stays at %+.3f even for ratio 1e6 (the state share caps the signal)" % f(1e6))
print("\nSimulation check of Part A (n = 2,000,000, share 0.5, heteroskedasticity in shock 2): estimate vs exact B0 Q")
rng = np.random.default_rng(44); N = 2_000_000
for ratio in (2.0, 4.0, 8.0, 16.0):
    s = rng.random(N) < 0.5; D2 = Ds(ratio, 1); e = rng.standard_normal((N, 2)); e[:, 1] *= np.where(s, np.sqrt(D2[1][1, 1]), np.sqrt(D2[0][1, 1]))
    U = e @ B0.T; reg = (np.abs(U[:, 0]) > np.median(np.abs(U[:, 0]))).astype(int); B, w = rigobon(U, reg)
    sig, mech = solve(0.5, ratio, 1); th = theta_of(sig + mech)
    print("  ratio %4.0f: exact theta %+6.2f | estimate vs B0 Q(theta): %.2f deg | estimate vs truth %.1f | est. variance ratios %.2f, %.2f" % (ratio, th, dist(B, B0 @ rot(th)), dist(B, B0), w[0], w[1]))
print("\nPART B. Window rules, persistent state (expected duration 20), median split, n = 2,000,000 per cell.")
print("|theta| from the regime contrast of the true shocks (G2 shows this equals the estimate). Lagged = window of past dates only.")
def markov(dur): return (np.cumsum(rng.random(N) < 1 / dur) % 2).astype(bool)
for h, nm in ((1, "shock 2 (minor)"), (0, "shock 1 (dominant)")):
    for K, mode in ((5, "centered"), (21, "centered"), (61, "centered"), (21, "lagged")):
        out = []
        for ratio in (1, 1.5, 2, 3, 4, 6, 8, 12, 16, 32):
            s = markov(20); D2 = Ds(float(ratio), h); e = rng.standard_normal((N, 2)); e[:, h] *= np.where(s, np.sqrt(D2[1][h, h]), np.sqrt(D2[0][h, h]))
            U = e @ B0.T; v = rollmean(U[:, 0] ** 2, K, mode); ok = np.isfinite(v); hi = v[ok] > np.median(v[ok]); ee = e[ok]
            D = np.cov(ee[hi].T) - np.cov(ee[~hi].T); out.append(abs(theta_of(D)))
        print("  het. in %-18s %s K=%2d | " % (nm, mode, K) + " | ".join("%4s: %4.1f" % (r, v) for r, v in zip((1, 1.5, 2, 3, 4, 6, 8, 12, 16, 32), out)), flush=True)
