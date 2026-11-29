"""H2. The four-regime Rigobon-Sack rule (30-date rolling variance of each residual above mean + 1 s.d.) beyond the
Gaussian i.i.d. case. RS-like truth: coefficients +0.40 / -0.60. Population values, n = 2,000,000 per cell.
Part C: i.i.d. fat tails. Part D: true heteroskedasticity (Markov states), centered against lagged windows.
Part E: accuracy of the first-order bias formula."""
import numpy as np
from multi import *
rng = np.random.default_rng(412); N = 2_000_000; B0 = np.array([[1.0, -0.6], [0.4, 1.0]]); S = B0 @ B0.T; SR = symroot(S); A0 = np.linalg.inv(B0); I2 = np.eye(2)
def run(e, mode, K=30, want=False):
    U = e @ B0.T; reg = rs_regimes(U, K, mode); ok = reg >= 0; Cs, ps = moments(e[ok], reg[ok]); W, f = pham(Cs, ps); B = B0 @ np.linalg.inv(W)
    out = (coefs(B), dist(B, B0), dist(B, SR), dist(np.linalg.inv(W), I2))
    return (out, Cs, ps, W) if want else out
print("PART C. i.i.d. shocks, no volatility structure. Truth +0.40 / -0.60; symmetric root %+.2f / %+.2f" % coefs(SR))
for nu in (np.inf, 10, 5, 4, 3):
    for mode in ("centered",):
        e = rng.standard_normal((N, 2)) if nu == np.inf else rng.standard_t(nu, (N, 2)) / np.sqrt(nu / (nu - 2))
        c, dt, ds, _ = run(e, mode); print("  tail index %4s | coefficients %+.2f / %+.2f | to truth %5.1f deg | to symmetric root %5.1f deg" % (nu, *c, dt, ds), flush=True)
def markov(dur, pi=0.5):
    return (np.cumsum(rng.random(N) < 1 / dur) % 2).astype(bool)
def het(ratios, dur=40, tdf=None):
    e = rng.standard_normal((N, 2)) if tdf is None else rng.standard_t(tdf, (N, 2)) / np.sqrt(tdf / (tdf - 2))
    for j, r in enumerate(ratios):
        if r != 1:
            s = markov(dur); e[:, j] *= np.where(s, np.sqrt(2 * r / (1 + r)), np.sqrt(2 / (1 + r)))
    return e
print("\nPART D. Gaussian shocks; persistent volatility states (expected duration 40) with variance ratio `ratio`.")
print("Entries: angle to truth in deg (coefficients). The truth is +0.40 / -0.60.")
for nm, pat in (("shock 1 only", lambda r: (r, 1)), ("shock 2 only", lambda r: (1, r)), ("both shocks, independent states", lambda r: (r, r))):
    for mode in ("centered", "lagged"):
        out = []
        for ratio in (1, 1.5, 2, 3, 4, 8, 16):
            c, dt, ds, _ = run(het(pat(ratio)), mode); out.append("%s: %4.1f (%+.2f/%+.2f)" % (ratio, dt, *c))
        print("  %-32s %-8s | " % (nm, mode) + " | ".join(out), flush=True)
print("\nPART E. First-order formula W = I + Omega against the exact minimiser (both shocks, independent states, centered)")
for ratio, tdf in ((4, None), (8, None), (16, None), (8, 5)):
    (c, dt, ds, _), Cs, ps, W = run(het((ratio, ratio), tdf=tdf), "centered", want=True); Om = first_order(Cs, ps)
    Wn = W / np.diag(W)[:, None]; Bf = B0 @ np.linalg.inv(np.eye(2) + Om)
    print("  ratio %2d%s | exact off-diagonals %+.4f, %+.4f | first-order %+.4f, %+.4f | exact angle to truth %.2f, first-order %.2f | strength kappa_12 kappa_21 - 1 = %.3f" % (
        ratio, "" if tdf is None else " (t5)", Wn[0, 1], Wn[1, 0], Om[0, 1], Om[1, 0], dt, dist(Bf, B0),
        sum(p * C[1, 1] / C[0, 0] for C, p in zip(Cs, ps)) * sum(p * C[0, 0] / C[1, 1] for C, p in zip(Cs, ps)) - 1), flush=True)
