"""Load ECBData.csv (Ehrmann, Fratzscher and Rigobon 2011 replication data; no header). Column roles were inferred
from values, not from a codebook: col 7 = US 3-month rate (percent), col 10 = S&P 500 index (911.29 on 2008-11-13),
cols 12-40 = 29 macro news surprise series (nonzero on 1-5 percent of days). Returns the Rigobon-Sack variables:
i = daily change of col 7 (percentage points), s = 100 x log change of col 10 (percent)."""
import numpy as np
def load(path, start=(1985, 3, 1), end=(1999, 12, 31)):
    X = np.loadtxt(path, delimiter=",")
    ymd = X[:, 1] * 10000 + X[:, 2] * 100 + X[:, 3]
    r, p = X[:, 6], X[:, 9]; Z = X[:, 11:40]
    di = np.r_[np.nan, np.diff(r)]; ds = np.r_[np.nan, 100 * np.diff(np.log(p))]
    trade = (np.r_[True, np.diff(p) != 0]) | (np.r_[True, np.diff(r) != 0])          # drop non-trading days (both unchanged)
    keep = trade & np.isfinite(di)
    ymd, di, ds, Z = ymd[keep], di[keep], ds[keep], Z[keep]
    lo, hi = start[0] * 10000 + start[1] * 100 + start[2], end[0] * 10000 + end[1] * 100 + end[2]
    return ymd, di, ds, Z, (ymd >= lo) & (ymd <= hi)
def reduced_form(di, ds, Z, sel, lags=5, controls=True):
    Y = np.column_stack([di, ds]); n = len(Y); rows = np.arange(lags, n)
    Xs = [np.ones(len(rows))] + [Y[rows - l, j] for l in range(1, lags + 1) for j in (0, 1)]
    if controls: Xs += [Z[rows, k] for k in range(Z.shape[1]) if np.any(Z[rows, k] != 0)]
    X = np.column_stack(Xs); m = sel[rows]; X, Yr = X[m], Y[rows][m]
    b = np.linalg.lstsq(X, Yr, rcond=None)[0]; return Yr - X @ b, rows[m]
