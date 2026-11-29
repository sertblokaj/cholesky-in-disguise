"""T7. Threshold sensitivity. Rigobon-Sack (2003, NBER WP 8350, Table 7) report beta = 0.009540 (threshold 0.5 s.d.),
0.021386 (1 s.d., Table 4) and 0.031816 (2 s.d.); random 3- and 6-month splits give 0.033 and 0.036 (Table 6).
Our theory: the mechanical part of a data-chosen regime pulls beta toward the artifact value (about zero, slightly
negative); a stricter threshold selects cleaner dates, so the estimate should RISE with the threshold.
Here: population values (n = 2,000,000) of their three-regime estimator (E1, regimes 1-2-3) and four-regime quasi-ML
(E2) in the calibrated designs of c1.py, for thresholds 0.5, 1, 2 s.d."""
import sys, warnings, numpy as np
warnings.filterwarnings('ignore')
import c1
from multi import pham, rollmean
def regimes(U, mode, k, K=30):
    v = [rollmean(U[:, j] ** 2, K, mode) for j in (0, 1)]; ok = np.isfinite(v[0]) & np.isfinite(v[1])
    hi_i = v[0] > np.nanmean(v[0]) + k * np.nanstd(v[0]); hi_s = v[1] > np.nanmean(v[1]) + k * np.nanstd(v[1])
    return np.where(~hi_i & ~hi_s, 1, np.where(hi_s & ~hi_i, 2, np.where(hi_s & hi_i, 3, 4))), ok
def est(U, mode, k):
    reg, ok = regimes(U, mode, k); U, reg = U[ok], reg[ok]
    S = {r: U[reg == r].T @ U[reg == r] / (reg == r).sum() for r in (1, 2, 3, 4)}; P = [(reg == r).mean() for r in (1, 2, 3, 4)]
    D1, D2 = S[2] - S[1], S[3] - S[1]; w, Vv = np.linalg.eig(np.linalg.solve(D1, D2)); Vc = (D1 @ Vv).real
    b1 = min((Vc[0, j] / Vc[1, j] for j in range(2)), key=abs)
    W, f = c1.pham([S[r] for r in (1, 2, 3, 4)], P, starts=3); B = np.linalg.inv(W); js = int(np.argmax(np.abs(B[1] / B[0])))
    return b1, B[0, js] / B[1, js], P
DES = (("A: alpha -3, Gaussian, beta 0.02", dict(alpha=-3.0, beta=0.02, tdf=None)),
       ("B: alpha -6, Gaussian, beta 0.02", dict(alpha=-6.0, beta=0.02, tdf=None)),
       ("C: alpha -6, t5, beta 0.02", dict(alpha=-6.0, beta=0.02, tdf=5.0)),
       ("D: alpha -6, short states (10 days), beta 0.02", dict(alpha=-6.0, beta=0.02, tdf=None, durs=(100, 10, 10, 10))),
       ("E: alpha -6, weak volatility (x2-3), beta 0.02", dict(alpha=-6.0, beta=0.02, tdf=None, ms=(1, 2, 3, 1), mi=(1, 1, 3, 2))),
       ("G: alpha -6, short states, beta 0.035", dict(alpha=-6.0, beta=0.035, tdf=None, durs=(100, 10, 10, 10))),
       ("H: alpha -6, medium volatility (x3-5), states 20 days, beta 0.035", dict(alpha=-6.0, beta=0.035, tdf=None, ms=(1, 3, 5, 1), mi=(1, 1, 5, 3), durs=(200, 20, 20, 20))),
       ("I: alpha -6, medium volatility (x3-5), states 20 days, beta 0.05", dict(alpha=-6.0, beta=0.05, tdf=None, ms=(1, 3, 5, 1), mi=(1, 1, 5, 3), durs=(200, 20, 20, 20))))
def main():
    print("Paper (bootstrap means): 0.5 s.d. 0.0095 | 1 s.d. 0.0214 | 2 s.d. 0.0318. Ratio 2 s.d. / 0.5 s.d. = 3.3\n")
    print("design | window | E1 beta at 0.5 / 1 / 2 s.d. | E2 beta at 0.5 / 1 / 2 s.d. | tranquil share at 0.5 / 1 / 2 s.d.")
    for nm, kw in DES:
        U = c1.simulate(2_000_000, **kw)
        for mode in ("centered", "trailing", "lagged"):
            R = [est(U, mode, k) for k in (0.5, 1.0, 2.0)]
            print("%-62s | %-8s | %+.4f %+.4f %+.4f | %+.4f %+.4f %+.4f | %.2f %.2f %.2f" % (nm, mode, *[r[0] for r in R], *[r[1] for r in R], *[r[2][0] for r in R]), flush=True)

if __name__ == '__main__':
    main()
