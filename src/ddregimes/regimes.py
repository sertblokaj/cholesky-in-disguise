# Copyright (c) 2026 Ismayil Huseynzade
# SPDX-License-Identifier: MIT
# https://github.com/sertblokaj/cholesky-in-disguise
"""Regime rules built from rolling averages of squared residuals."""
import numpy as np


def rolling_mean(q, K, mode):
    """Rolling mean of the series q with window length K.

    mode = "current"  : the value at t itself (K is ignored)
    mode = "centered" : K dates around t, including t
    mode = "trailing" : the K dates ending at t, including t
    mode = "lagged"   : the K dates ending at t-1 (excludes t)
    mode = "donut"    : the centered window without date t itself (K - 1 dates; Proposition 6)
    Dates without a full window are NaN.
    """
    q = np.asarray(q, float); n = len(q)
    if mode == "current":
        return q.copy()
    c = np.concatenate([[0.0], np.cumsum(q)]); t = np.arange(n); v = np.full(n, np.nan)
    if mode in ("centered", "donut"):
        a, b = t - K // 2, t - K // 2 + K
    elif mode == "trailing":
        a, b = t - K + 1, t + 1
    elif mode == "lagged":
        a, b = t - K, t
    else:
        raise ValueError("mode must be current, centered, trailing, lagged or donut")
    ok = (a >= 0) & (b <= n)
    v[ok] = (c[b[ok]] - c[a[ok]]) / K
    if mode == "donut":
        v[ok] = (v[ok] * K - q[ok]) / (K - 1)
    return v


def one_variable_regimes(U, j=0, mode="centered", K=21, share=0.5):
    """Two regimes sorted on the rolling variance of residual j.

    The turbulent regime contains the top `share` of dates (share = 0.5 is a median split).
    Returns (w, ok): w[t] = 1 for turbulent dates, ok[t] = True where the window is complete.
    """
    v = rolling_mean(np.asarray(U)[:, j] ** 2, K, mode)
    ok = np.isfinite(v); w = np.zeros(len(v), int)
    w[ok] = v[ok] > np.quantile(v[ok], 1 - share)
    return w, ok


def rigobon_sack_regimes(U, mode="centered", K=30, k=1.0):
    """Four regimes of Rigobon and Sack (2003).

    A date is 'high' for variable j if the K-date rolling variance of residual j exceeds its mean by more
    than k standard deviations. Codes: 1 both low, 2 only variable 2 high, 3 both high, 4 only variable 1 high
    (with variable 1 = interest rate and variable 2 = stock return this is their ordering).
    Returns (reg, ok).
    """
    U = np.asarray(U)
    v = [rolling_mean(U[:, j] ** 2, K, mode) for j in (0, 1)]
    ok = np.isfinite(v[0]) & np.isfinite(v[1])
    hi = [v[j] > np.nanmean(v[j]) + k * np.nanstd(v[j]) for j in (0, 1)]
    reg = np.where(~hi[0] & ~hi[1], 1, np.where(hi[1] & ~hi[0], 2, np.where(hi[0] & hi[1], 3, 4)))
    return reg, ok
