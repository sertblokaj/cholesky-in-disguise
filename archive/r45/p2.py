"""P2. Uncertainty that includes the regime classification, plus the shuffle placebo.
(a) Leverage of the crash: drop only 1987-10-19 and 1987-10-20.
(b) Stationary block bootstrap of residual dates (mean block 60 days), regimes recomputed in every draw: beta by window
    and the difference lagged minus centered. 300 draws.
(c) Shuffle placebo: random permutation of dates (destroys all real volatility regimes), 300 draws: beta and the
    regime variance contrasts that the rule produces mechanically."""
import sys, numpy as np
from data import load, reduced_form
from rs import estimate
P = sys.argv[1]; rng = np.random.default_rng(45)
def resid(a, b, drop=None, dropdays=()):
    ymd, di, ds, Z, sel = load(P, a, b); U, rows = reduced_form(di, ds, Z, sel); d = ymd[rows]
    keep = np.ones(len(U), bool)
    if drop: keep &= ~((d >= drop[0]) & (d <= drop[1]))
    for x in dropdays: keep &= d != x
    return U[keep]
def contrast(e):
    S, P1 = e["S"], e["S"][1]; return [S[r][1, 1] / P1[1, 1] for r in (2, 3) if r in S] + [S[r][0, 0] / P1[0, 0] for r in (3, 4) if r in S]
U = resid((1985, 3, 1), (1999, 12, 31), dropdays=(19871019, 19871020))
print("(a) their period without 19 and 20 October 1987 only (n = %d), threshold 1 s.d.:" % len(U))
for mode in ("centered", "trailing", "lagged"):
    e = estimate(U, mode); print("    %-8s | regimes 1-2-3 beta %+.4f | QML beta %+.4f" % (mode, e["b123"], e["bqml"]))
def sboot(n, L=60):
    idx = np.empty(n, int); i = 0
    while i < n:
        s = rng.integers(n); l = rng.geometric(1 / L); m = min(l, n - i); idx[i:i + m] = (s + np.arange(m)) % n; i += m
    return idx
SAMPLES = (("their period", resid((1985, 3, 1), (1999, 12, 31))),
           ("their period without Oct-Dec 1987", resid((1985, 3, 1), (1999, 12, 31), (19871001, 19871231))),
           ("1988-1999", resid((1988, 1, 1), (1999, 12, 31))),
           ("2000-2008:11", resid((2000, 1, 1), (2008, 11, 30))))
R = int(sys.argv[2]) if len(sys.argv) > 2 else 300
print("\n(b) block bootstrap, %d draws, threshold 1 s.d. Median [10th, 90th] of beta (regimes 1-2-3); share of draws with lagged > centered" % R)
for nm, U in SAMPLES:
    B = []
    for _ in range(R):
        Ub = U[sboot(len(U))]; B.append([estimate(Ub, m)["b123"] for m in ("centered", "trailing", "lagged")])
    B = np.array(B); q = lambda c: (np.nanmedian(B[:, c]), np.nanpercentile(B[:, c], 10), np.nanpercentile(B[:, c], 90))
    d = B[:, 2] - B[:, 0]; ok = np.isfinite(d)
    print("  %-34s | centered %+.4f [%+.4f, %+.4f] | trailing %+.4f [%+.4f, %+.4f] | lagged %+.4f [%+.4f, %+.4f] | lagged - centered %+.4f [%+.4f, %+.4f], share > 0: %.2f" % (
        nm, *q(0), *q(1), *q(2), np.median(d[ok]), np.percentile(d[ok], 10), np.percentile(d[ok], 90), np.mean(d[ok] > 0)), flush=True)
print("\n(c) shuffle placebo, %d draws, threshold 1 s.d. Actual vs shuffled: beta (regimes 1-2-3) and mechanical variance ratios" % R)
for nm, U in SAMPLES:
    for mode in ("centered", "trailing"):
        e = estimate(U, mode); c0 = contrast(e); Bs, Cs = [], []
        for _ in range(R):
            es = estimate(U[rng.permutation(len(U))], mode); Bs.append(es["b123"]); Cs.append(contrast(es))
        Bs = np.array(Bs); Cs = np.array([c for c in Cs if len(c) == 4])
        print("  %-34s %-8s | actual beta %+.4f; shuffled beta median %+.4f [%+.4f, %+.4f] | actual variance ratios %s | shuffled medians %s" % (
            nm, mode, e["b123"], np.nanmedian(Bs), np.nanpercentile(Bs, 10), np.nanpercentile(Bs, 90),
            " ".join("%.1f" % c for c in c0), " ".join("%.1f" % c for c in np.median(Cs, 0))), flush=True)
