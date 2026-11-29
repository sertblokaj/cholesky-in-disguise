# Copyright (c) 2026 Ismayil Huseynzade
# SPDX-License-Identifier: MIT
# https://github.com/sertblokaj/cholesky-in-disguise
"""Table 1 of the paper: within-regime correlation of independent shocks, regression slope of u2 on u1 and
residual variance inside regimes sorted on the first residual (median split), n = 2,000,000."""
import _setup  # noqa: F401
import numpy as np
from ddregimes import student_t, one_variable_regimes

B0 = np.array([[1.0, 0.5], [0.3, 1.0]])


def main(n=2_000_000, seed=4902):
    rng = np.random.default_rng(seed)
    print("shocks rule | corr(e1,e2) calm, turb | slope u2~u1 calm, turb | resid var calm, turb | var u1 calm, turb")
    for name, df in [("normal", None), ("t5", 5), ("t3", 3)]:
        e = student_t(rng, n, 2, df); U = e @ B0.T
        for mode in ["current", "centered", "lagged"]:
            w, ok = one_variable_regimes(U, 0, mode, K=21)
            out = []
            for m in [ok & (w == 0), ok & (w == 1)]:
                S = np.cov(U[m].T); b = S[0, 1] / S[0, 0]
                out.append((np.corrcoef(e[m].T)[0, 1], b, S[1, 1] - b * S[0, 1], S[0, 0]))
            print(f"{name:6s} {mode:8s} | " + " | ".join(f"{out[0][i]:+.3f} {out[1][i]:+.3f}" for i in range(4)))


if __name__ == "__main__":
    main()
