# Copyright (c) 2026 Ismayil Huseynzade
# SPDX-License-Identifier: MIT
# https://github.com/sertblokaj/cholesky-in-disguise
"""Shuffle placebo for the mechanical share of a regime contrast."""
import numpy as np


def shuffle_placebo(U, rule, n_perm=200, seed=0):
    """Mechanical share of the variance contrast of a regime rule.

    rule(U) must return (w, ok) with w the turbulent indicator; the contrast is the variance ratio of the
    sorting variable (column 0 of U) between the turbulent and the calm regime.
    Dates are permuted (both residuals together), which destroys volatility clustering but keeps the
    marginal distribution of each residual.
    Returns dict(actual, shuffled (array), mechanical_share, p_value).
    """
    U = np.asarray(U); rng = np.random.default_rng(seed)

    def ratio(X):
        w, ok = rule(X); w = w.astype(bool)
        return X[ok & w, 0].var() / X[ok & ~w, 0].var()

    a = ratio(U); s = np.array([ratio(U[rng.permutation(len(U))]) for _ in range(n_perm)])
    return dict(actual=a, shuffled=s, mechanical_share=(np.median(s) - 1) / (a - 1),
                p_value=(1 + np.sum(s >= a)) / (1 + n_perm))
