"""C1. Simulation calibrated to the published Rigobon-Sack regime moments (Table 3). NOT a re-run on their data.
DGP: i = beta s + eps, s = alpha i + eta (daily; i in percentage points, s in percent). A joint Markov chain puts the
two shocks in low or high volatility states (tranquil, stock high, both high, rate high). The analyst applies the
Rigobon-Sack rule (30-day rolling variance of each residual above its mean + 1 s.d.) with a centered, trailing or
lagged window. Estimators: (E1) their three-regime estimator on regimes 1-2-3 (differences of covariances);
(E2) four-regime Gaussian quasi-ML. Reported: beta (true value 0.0200) and alpha."""
import sys, warnings, numpy as np
warnings.filterwarnings('ignore')
from multi import *
rng = np.random.default_rng(431)
def chain(n, shares, durs):
    q = np.array(shares) / np.array(durs); q /= q.sum(); out = []; tot = 0
    while tot < n + 2000:
        st = rng.choice(4, size=4000, p=q); d = rng.geometric(1 / np.array(durs)[st]); out.append(np.repeat(st, d)); tot += d.sum()
    s = np.concatenate(out); k = rng.integers(0, len(s) - n); return s[k:k + n]
def simulate(n, alpha, beta, tdf, ms=(1.0, 5.5, 10.0, 1.0), mi=(1.0, 1.0, 12.0, 5.5), shares=(0.905, 0.030, 0.025, 0.040), durs=(400, 40, 40, 40), iid=False):
    st = chain(n, shares, durs)                                                        # 0 tranquil, 1 stock high, 2 both high, 3 rate high
    if iid: st = np.zeros(n, int)
    z = rng.standard_normal((n, 2)) if tdf is None else rng.standard_t(tdf, (n, 2)) / np.sqrt(tdf / (tdf - 2))
    d = 1 - alpha * beta; se2 = (0.00226 * d * d - beta ** 2 * 0.5238 * d * d) / (1 - (alpha * beta) ** 2); sh2 = 0.5238 * d * d - alpha ** 2 * se2
    eps = z[:, 0] * np.sqrt(se2 * np.array(mi)[st]); eta = z[:, 1] * np.sqrt(sh2 * np.array(ms)[st])
    return np.column_stack([(eps + beta * eta) / d, (alpha * eps + eta) / d])
def regimes(U, mode, K=30):
    v = [rollmean(U[:, j] ** 2, K, mode) for j in (0, 1)]; ok = np.isfinite(v[0]) & np.isfinite(v[1])
    hi_i = v[0] > np.nanmean(v[0]) + np.nanstd(v[0]); hi_s = v[1] > np.nanmean(v[1]) + np.nanstd(v[1])
    reg = np.where(~hi_i & ~hi_s, 1, np.where(hi_s & ~hi_i, 2, np.where(hi_s & hi_i, 3, 4))); return reg, ok
def estimates(U, mode):
    reg, ok = regimes(U, mode); U, reg = U[ok], reg[ok]; S = {r: U[reg == r].T @ U[reg == r] / max((reg == r).sum(), 1) for r in (1, 2, 3, 4)}
    P = {r: (reg == r).mean() for r in (1, 2, 3, 4)}; b1 = np.nan
    if min((reg == r).sum() for r in (1, 2, 3)) >= 15:
        D1, D2 = S[2] - S[1], S[3] - S[1]; w, Vv = np.linalg.eig(np.linalg.solve(D1, D2)); Vc = (D1 @ Vv).real
        b1 = min((Vc[0, j] / Vc[1, j] for j in range(2)), key=abs)                               # stock-type direction
    use = [r for r in (1, 2, 3, 4) if (reg == r).sum() >= 15]; W, f = pham([S[r] for r in use], [P[r] for r in use], starts=3); B = np.linalg.inv(W)
    js = int(np.argmax(np.abs(B[1] / B[0]))); return b1, B[0, js] / B[1, js], B[1, 1 - js] / B[0, 1 - js], [P[r] for r in (1, 2, 3, 4)], [S[r][1, 1] / S[1][1, 1] for r in (2, 3)], [S[r][0, 0] / S[1][0, 0] for r in (3, 4)], [S[r][0, 1] / np.sqrt(S[r][0, 0] * S[r][1, 1]) for r in (1, 2, 3, 4)]
def main():
    REPS = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    print("Target (Table 3): shares 0.902 0.031 0.026 0.041; stock variance ratio 4.7 (regime 2), 8.7 (3); rate variance ratio 10.3 (3), 4.7 (4);")
    print("correlations by regime -0.08 +0.29 +0.12 -0.35. True beta = 0.0200 in every design.\n")
    DES = (("A: alpha = -3, Gaussian", dict(alpha=-3.0, tdf=None)), ("B: alpha = -6, Gaussian", dict(alpha=-6.0, tdf=None)),
           ("C: alpha = -6, t5 innovations", dict(alpha=-6.0, tdf=5.0)),
           ("D: alpha = -6, Gaussian, short states (10 days)", dict(alpha=-6.0, tdf=None, durs=(100, 10, 10, 10))),
           ("E: alpha = -6, Gaussian, weak volatility (multipliers 2-3)", dict(alpha=-6.0, tdf=None, ms=(1, 2, 3, 1), mi=(1, 1, 3, 2))),
           ("F: alpha = -6, Gaussian, NO volatility states (pure artifact)", dict(alpha=-6.0, tdf=None, iid=True)))
    for nm, kw in DES:
        print("DESIGN %s" % nm)
        for mode in ("centered", "trailing", "lagged"):
            b1, b2, a2, P, vs, vi, cr = estimates(simulate(2_000_000, beta=0.02, **kw), mode)
            R = np.array([estimates(simulate(2733, beta=0.02, **kw), mode)[:3] for _ in range(REPS)])
            q = lambda c: (np.nanmedian(R[:, c]), np.nanpercentile(R[:, c], 10), np.nanpercentile(R[:, c], 90))
            print("  %-8s | population: E1 beta %+.4f, E2 beta %+.4f, E2 alpha %+.2f | shares %s | stock var. ratio %.1f, %.1f | rate var. ratio %.1f, %.1f | corr %s" % (
                mode, b1, b2, a2, " ".join("%.3f" % p for p in P), *vs, *vi, " ".join("%+.2f" % c for c in cr)))
            print("  %-8s | n = 2,733 (%d samples): E1 beta %+.4f [%+.4f, %+.4f] | E2 beta %+.4f [%+.4f, %+.4f] | E2 alpha %+.2f [%+.2f, %+.2f]" % (mode, REPS, *q(0), *q(1), *q(2)), flush=True)
if __name__ == '__main__':
    main()
