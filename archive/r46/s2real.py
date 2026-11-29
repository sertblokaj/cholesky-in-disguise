"""S2 on real data: identification strength, mechanical cross moments, and the corrected estimate, with a block
bootstrap (mean block 60 days, regimes re-estimated, 200 draws). QML four-regime estimator, threshold 1 s.d."""
import sys, warnings, numpy as np
warnings.filterwarnings("ignore")
from core import *
from data import load, reduced_form
P = sys.argv[1]; R = int(sys.argv[2]) if len(sys.argv) > 2 else 200; rng = np.random.default_rng(463)
def resid(a, b, drop=None):
    ymd, di, ds, Z, sel = load(P, a, b); U, rows = reduced_form(di, ds, Z, sel); d = ymd[rows]
    return U if drop is None else U[~((d >= drop[0]) & (d <= drop[1]))]
def sboot(n, L=60):
    idx = np.empty(n, int); i = 0
    while i < n:
        s = rng.integers(n); l = rng.geometric(1 / L); m = min(l, n - i); idx[i:i + m] = (s + np.arange(m)) % n; i += m
    return idx
print("sample | centered QML | corrected | lagged QML | ICA | strength k12k21-1 | mechanical m12, m21 | bootstrap median [10th, 90th]: centered, corrected, ICA")
for nm, U in (("1985:3-1999:12", resid((1985, 3, 1), (1999, 12, 31))), ("without Oct-Dec 1987", resid((1985, 3, 1), (1999, 12, 31), (19871001, 19871231))),
              ("1988-1999", resid((1988, 1, 1), (1999, 12, 31))), ("2000-2008:11", resid((2000, 1, 1), (2008, 11, 30)))):
    bcorr, bc, st, m = corrected(U, "centered", nshuf=40, rng=rng); bl = qml(U, "lagged")[0]; bi = ica(U)
    BB = []
    for _ in range(R):
        Ub = U[sboot(len(U))]
        try: x = corrected(Ub, "centered", nshuf=10, rng=rng); BB.append((x[1], x[0], ica(Ub)))
        except Exception: pass
    BB = np.array(BB); q = lambda c: (np.median(BB[:, c]), np.percentile(BB[:, c], 10), np.percentile(BB[:, c], 90))
    print("%-22s | %+.4f | %+.4f | %+.4f | %+.4f | %.3f | %+.4f, %+.3f | %+.4f [%+.4f, %+.4f]; %+.4f [%+.4f, %+.4f]; %+.4f [%+.4f, %+.4f]" % (
        nm, bc, bcorr, bl, bi, st, *m, *q(0), *q(1), *q(2)), flush=True)
