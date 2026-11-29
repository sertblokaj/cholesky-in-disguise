# Copyright (c) 2026 Ismayil Huseynzade
# SPDX-License-Identifier: MIT
# https://github.com/sertblokaj/cholesky-in-disguise
"""Table 3 of the paper: two-regime estimator with data-chosen regimes when there is no genuine
heteroskedasticity. Normal, t5 and t3 shocks; current-date, centered and lagged 21-date windows; median split;
n = 300 (2,000 samples) and n = 3,000 (1,200 samples); residuals simulated directly as u = B0 e (no VAR estimated);
dates without a complete window dropped; regime covariances are sample covariances (demeaned).
Reports the median column angle d to the truth [90th percentile], with bootstrap Monte Carlo standard errors,
the median angle to the Cholesky factor (variable 1 first), the LR rejection rate and the median ICA angle to
the truth. Each shock distribution uses its own random stream with the same seed."""
import _setup  # noqa: F401
import numpy as np
from ddregimes import (student_t, one_variable_regimes, two_regime, ica, max_angle, cholesky_factor,
                       lr_equal_covariances)

B0 = np.array([[1.0, 0.5], [0.3, 1.0]])
CH = cholesky_factor(B0 @ B0.T)


def mc_se(x, q, R=400, seed=0):
    x = np.asarray(x); r = np.random.default_rng(seed)
    return np.std([np.percentile(r.choice(x, len(x)), q) for _ in range(R)])


def main(seed=7301):
    print("shocks rule n | angle truth median (MC s.e.) [p90 (MC s.e.)] | angle Cholesky median (MC s.e.) | LR reject | ICA angle truth")
    for name, df in [("normal", None), ("t5", 5), ("t3", 3)]:
        rng = np.random.default_rng(seed)
        for n, reps in [(300, 2000), (3000, 1200)]:
            ica_med = None
            for mode in ["current", "centered", "lagged"]:
                at, ac, rj, ai = [], [], [], []
                for _ in range(reps):
                    U = student_t(rng, n, 2, df) @ B0.T
                    w, ok = one_variable_regimes(U, 0, mode, K=21)
                    B, S0, S1, n0, n1 = two_regime(U, w, ok)
                    at.append(max_angle(B, B0)); ac.append(max_angle(B, CH)); rj.append(lr_equal_covariances(S0, S1, n0, n1)[1])
                    if mode == "current":
                        ai.append(max_angle(ica(U), B0))
                if mode == "current":
                    ica_med = np.median(ai)
                print(f"{name:6s} {mode:8s} {n:5d} | {np.median(at):5.1f} ({mc_se(at, 50):.2f}) [{np.percentile(at, 90):5.1f} ({mc_se(at, 90):.2f})] | "
                      f"{np.median(ac):5.1f} ({mc_se(ac, 50):.2f}) | {np.mean(rj):5.3f} | {ica_med:5.1f}", flush=True)


if __name__ == "__main__":
    main()
