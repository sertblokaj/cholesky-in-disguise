"""P3. A regime-free benchmark: non-Gaussian identification (ICA). Whiten the residuals, then choose the rotation
that maximises non-Gaussianity (logcosh contrast, grid over angles plus refinement). No regimes are used, so there is
no selection artifact. beta = response of i to the stock-type shock. Block bootstrap (mean block 60), 300 draws.
Also: excess kurtosis of the residuals, and the residual-day leverage of the crash."""
import sys, numpy as np
from scipy.optimize import minimize_scalar
from data import load, reduced_form
P = sys.argv[1]; rng = np.random.default_rng(453)
def resid(a, b, drop=None):
    ymd, di, ds, Z, sel = load(P, a, b); U, rows = reduced_form(di, ds, Z, sel); d = ymd[rows]
    return U if drop is None else U[~((d >= drop[0]) & (d <= drop[1]))]
G0 = np.mean(np.log(np.cosh(np.random.default_rng(0).standard_normal(2_000_000))))
def ica_beta(U):
    U = U - U.mean(0); S = np.cov(U.T); w, V = np.linalg.eigh(S); Wh = V @ np.diag(w ** -0.5) @ V.T; Z = U @ Wh.T
    def J(th):
        c, s = np.cos(th), np.sin(th); Y = Z @ np.array([[c, s], [-s, c]]).T
        return -np.sum((np.mean(np.log(np.cosh(Y)), 0) - G0) ** 2)
    grid = np.linspace(0, np.pi / 2, 91); th0 = grid[np.argmin([J(t) for t in grid])]
    th = minimize_scalar(J, bounds=(th0 - 0.03, th0 + 0.03), method="bounded").x
    c, s = np.cos(th), np.sin(th); W = np.array([[c, s], [-s, c]]) @ Wh; B = np.linalg.inv(W)
    js = int(np.argmax(np.abs(B[1] / B[0]))); return B[0, js] / B[1, js], B[1, 1 - js] / B[0, 1 - js], -J(th)
def sboot(n, L=60):
    idx = np.empty(n, int); i = 0
    while i < n:
        s = rng.integers(n); l = rng.geometric(1 / L); m = min(l, n - i); idx[i:i + m] = (s + np.arange(m)) % n; i += m
    return idx
R = int(sys.argv[2]) if len(sys.argv) > 2 else 300
print("sample | excess kurtosis i, s | ICA beta | ICA alpha | non-Gaussianity | bootstrap beta median [10th, 90th]")
for nm, U in (("their period", resid((1985, 3, 1), (1999, 12, 31))), ("their period without Oct-Dec 1987", resid((1985, 3, 1), (1999, 12, 31), (19871001, 19871231))),
              ("1988-1999", resid((1988, 1, 1), (1999, 12, 31))), ("2000-2008:11", resid((2000, 1, 1), (2008, 11, 30)))):
    k = [np.mean((x - x.mean()) ** 4) / np.var(x) ** 2 - 3 for x in U.T]; b, a, ng = ica_beta(U)
    bb = np.array([ica_beta(U[sboot(len(U))])[0] for _ in range(R)])
    print("%-34s | %5.1f %5.1f | %+.4f | %+.2f | %.4f | %+.4f [%+.4f, %+.4f]" % (nm, *k, b, a, ng, np.median(bb), np.percentile(bb, 10), np.percentile(bb, 90)), flush=True)
