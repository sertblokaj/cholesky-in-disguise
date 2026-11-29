# Round 12: per-country null distributions (saved) and power draws, for a POOLED panel test of whether cleaning blips
# changes statistically identified SVARs in emerging markets. Two schemes: HET (heteroskedasticity) and NG (ICA).
# For each country and scheme we save:
#   obs_rot, obs_dpt                  observed rotation of B from cleaning and |change in pass-through|
#   null_rot[NB], null_dpt[NB]        same statistics on data simulated from the fitted model (no blips by construction)
#   pow_rot[K][R], pow_dpt[K][R]      same statistics on simulated data with K planted blips (size 5 s.d.)
# Usage: python3 emPool.py NB R part nparts
import sys, json
import numpy as np
import pandas as pd
sys.path.insert(0, "./cases")
sys.path.insert(0, "./r11")
from data_load import load_panel
from coreP import var_p, rigobon, echo_clean_p, match
from ngA import ica

if __name__ == "__main__":
    NB, R, part, nparts = (int(a) for a in sys.argv[1:5])
KS = [1, 2, 4]
PAN = load_panel()
F, C = PAN["DPANUSSPB"], PAN["CPTOTNSXN"]
idx = pd.period_range("2000-01", "2025-12", freq="M")
SKIP = {"ECU", "VEN", "LBN", "IRN", "IRQ", "MMR", "ZWE"}


def deseason(x, months):
    out = x.copy()
    for m in range(12):
        sel = months == m
        out[sel] = x[sel] - np.nanmean(x[sel])
    return out


def bic_p(y, pmax=6):
    best = None
    for p in range(1, pmax + 1):
        yy = y[pmax - p:]
        _, U, _ = var_p(yy, p)
        n = len(U); k = y.shape[1]
        b = np.linalg.slogdet(U.T @ U / n)[1] + np.log(n) * k * (1 + k * p) / n
        if best is None or b < best[0]:
            best = (b, p)
    return best[1]


def countries():
    out = []
    for cty in sorted(set(F.columns) & set(C.columns) - SKIP):
        f = F[cty].reindex(idx); pr = C[cty].reindex(idx)
        if f.isna().sum() > 0 or pr.isna().sum() > 0 or (f <= 0).any() or (pr <= 0).any():
            continue
        de = 100 * np.log(f).diff().values; dp = 100 * np.log(pr).diff().values
        months = np.array([q.month - 1 for q in idx])
        y = np.column_stack([deseason(de, months), deseason(dp, months)])[1:]
        per = idx[1:]
        if np.nanstd(y[:, 0]) < 0.05:
            continue
        vol = pd.Series(y[:, 0]).rolling(12).std().shift(1).values
        ok = np.isfinite(vol); y, per, vol = y[ok], per[ok], vol[ok]
        reg = (vol > np.median(vol)).astype(int)
        SD = y.std(0)
        out.append((cty, y / SD, reg, SD))
    return out


def ptf(B, SD):
    Bn = B / np.linalg.norm(B, axis=0)
    j = int(np.argmax(np.abs(Bn[0]) / (np.abs(Bn[1]) + 1e-12)))
    return B[1, j] / B[0, j] * SD[1] / SD[0]


def est(y, reg, p, scheme):
    A, U, b = var_p(y, p)
    r = reg[p:]
    B = rigobon(np.cov(U[r == 0].T), np.cov(U[r == 1].T)) if scheme == "HET" else ica(U, "gauss", ngrid=180)
    return B, A, U, b[0]


def stats(y, reg, p, scheme, SD):
    B0 = est(y, reg, p, scheme)[0]
    ye, fl = echo_clean_p(y, reg if scheme == "HET" else np.zeros_like(reg), p)
    if not fl:
        return 0.0, 0.0
    B1 = est(ye, reg, p, scheme)[0]
    return match(B0, B1)[0], abs(ptf(B1, SD) - ptf(B0, SD))


def boot(rng, y, p, A, U, c):
    yb = y.copy(); eta = rng.choice([-1.0, 1.0], len(U))
    for t in range(p, len(y)):
        yb[t] = c + sum(A[j] @ yb[t - 1 - j] for j in range(p)) + eta[t - p] * U[t - p]
    return yb


if __name__ == "__main__":
    CS = countries()
    for i, (cty, y, reg, SD) in enumerate(CS):
        if i % nparts != part:
            continue
        p = bic_p(y)
        rng = np.random.default_rng(1000 + i)
        res = {"country": cty, "p": p}
        for scheme in ["HET", "NG"]:
            B0, A0, U0, c0 = est(y, reg, p, scheme)
            o = stats(y, reg, p, scheme, SD)
            nr, nd = [], []
            for _ in range(NB):
                s = stats(boot(rng, y, p, A0, U0, c0), reg, p, scheme, SD); nr.append(s[0]); nd.append(s[1])
            pw = {}
            for K in KS:
                pr_, pd_ = [], []
                for _ in range(R):
                    yb = boot(rng, y, p, A0, U0, c0)
                    pos = rng.choice(np.arange(p + 2, len(y) - p - 2), K, replace=False)
                    for t in pos:
                        yb[t, rng.integers(2)] += 5.0 * rng.choice([-1, 1])      # data standardised: 5 s.d.
                    s = stats(yb, reg, p, scheme, SD); pr_.append(s[0]); pd_.append(s[1])
                pw[K] = (pr_, pd_)
            res[scheme] = dict(obs_rot=o[0], obs_dpt=o[1], null_rot=nr, null_dpt=nd,
                               pow_rot={k: v[0] for k, v in pw.items()}, pow_dpt={k: v[1] for k, v in pw.items()})
        print(json.dumps(res), flush=True)
