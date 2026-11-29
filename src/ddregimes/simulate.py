# Copyright (c) 2026 Ismayil Huseynzade
# SPDX-License-Identifier: MIT
# https://github.com/sertblokaj/cholesky-in-disguise
"""Shock generators used in the Monte Carlo experiments."""
import numpy as np


def student_t(rng, n, k, df=None):
    """n x k independent shocks with unit variance: normal if df is None, otherwise Student-t(df) rescaled."""
    if df is None:
        return rng.standard_normal((n, k))
    return rng.standard_t(df, (n, k)) / np.sqrt(df / (df - 2))


def sv_shocks(rng, n, rho_v=0.0, sd_logv=0.8, phi=0.98, df=5.0, burn=500):
    """Two shocks with AR(1) log-variances whose innovations have correlation rho_v; t(df) innovations.

    Returns (e, log_variances).
    """
    m = n + burn; sv = sd_logv * np.sqrt(1 - phi ** 2)
    nu = rng.standard_normal((m, 2)); nu[:, 1] = rho_v * nu[:, 0] + np.sqrt(max(1 - rho_v ** 2, 0.0)) * nu[:, 1]
    lv = np.zeros((m, 2))
    for t in range(1, m):
        lv[t] = phi * lv[t - 1] + sv * nu[t]
    lv = lv[burn:]; h = np.exp(lv); h /= h.mean(0)
    z = student_t(rng, n, 2, df)
    return z * np.sqrt(h), lv
