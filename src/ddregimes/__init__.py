# Copyright (c) 2026 Ismayil Huseynzade
# SPDX-License-Identifier: MIT
# https://github.com/sertblokaj/cholesky-in-disguise
"""ddregimes: identification through heteroskedasticity with data-chosen volatility regimes.

Small, dependency-light tools (NumPy and SciPy only) used in the paper
"Cholesky in Disguise: What Identification Through Heteroskedasticity Delivers When Volatility Regimes
Are Chosen From the Data".
"""
from .regimes import rolling_mean, one_variable_regimes, rigobon_sack_regimes
from .estimators import two_regime, qml, ica, rigobon_sack_beta, symmetric_root
from .metrics import max_angle, cholesky_factor, lr_equal_covariances, strength, hac_contrast_test
from .placebo import shuffle_placebo
from .simulate import student_t, sv_shocks

__all__ = ["rolling_mean", "one_variable_regimes", "rigobon_sack_regimes", "two_regime", "qml", "ica",
           "rigobon_sack_beta", "symmetric_root", "max_angle", "cholesky_factor", "lr_equal_covariances",
           "strength", "hac_contrast_test", "shuffle_placebo", "student_t", "sv_shocks"]
__version__ = "2.0.0"
