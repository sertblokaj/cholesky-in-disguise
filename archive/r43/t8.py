"""T8. Finite-sample check of the threshold pattern. At their sample size (2,733 days), how often does the
Table-3-calibrated model produce a rise as large as the paper's (beta 0.0095 at 0.5 s.d. to 0.0318 at 2 s.d.,
difference 0.022)? Estimator E1 (their regimes 1-2-3). 200 samples per design."""
import sys, warnings, numpy as np
warnings.filterwarnings('ignore')
import c1
from t7 import est
REPS = int(sys.argv[1]) if len(sys.argv) > 1 else 200
DES = (("B: alpha -6, Gaussian, beta 0.02", dict(alpha=-6.0, beta=0.02, tdf=None)),
       ("C: alpha -6, t5, beta 0.02", dict(alpha=-6.0, beta=0.02, tdf=5.0)),
       ("D: alpha -6, short states, beta 0.02", dict(alpha=-6.0, beta=0.02, tdf=None, durs=(100, 10, 10, 10))),
       ("H: medium volatility, beta 0.035", dict(alpha=-6.0, beta=0.035, tdf=None, ms=(1, 3, 5, 1), mi=(1, 1, 5, 3), durs=(200, 20, 20, 20))))
print("design | window | median E1 beta at 0.5 / 1 / 2 s.d. | median rise (2 s.d. minus 0.5 s.d.) [10th, 90th] | share of samples with rise >= 0.022")
for nm, kw in DES:
    for mode in ("centered", "trailing"):
        R = []
        for _ in range(REPS):
            U = c1.simulate(2733, **kw)
            try: R.append([est(U, mode, k)[0] for k in (0.5, 1.0, 2.0)])
            except Exception: pass
        R = np.array(R); d = R[:, 2] - R[:, 0]; m = np.nanmedian(R, 0)
        print("%-38s | %-8s | %+.4f %+.4f %+.4f | %+.4f [%+.4f, %+.4f] | %.3f (n = %d)" % (nm, mode, *m, np.nanmedian(d), np.nanpercentile(d, 10), np.nanpercentile(d, 90), np.nanmean(d >= 0.022), len(R)), flush=True)
