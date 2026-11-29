# Copyright (c) 2026 Ismayil Huseynzade
# SPDX-License-Identifier: MIT
# https://github.com/sertblokaj/cholesky-in-disguise
"""Table 7, first block: four-regime rule of Rigobon and Sack with genuine volatility clustering.
Truth: u1 = e1 - 0.60 e2, u2 = 0.40 e1 + e2 (raw coefficients +0.40 / -0.60), no VAR estimated.
Shocks: independent GARCH(1,1) processes e_jt = sqrt(h_jt) z_jt, h_jt = (1 - a - b) + a e_j,t-1^2 + b h_j,t-1
(unit unconditional variance), z normal or Student-t(5) scaled to unit variance; 500 burn-in dates.
Weak GARCH: a = 0.05, b = 0.85. Strong GARCH: a = 0.10, b = 0.88.
Rule: 30-date rolling variance of each residual above its mean + 1 s.d. (centered or lagged window); estimator:
four-regime Gaussian QML. n = 3,700, 200 samples per design; samples in which a regime has fewer than 10 dates are skipped and counted. Reported: median raw coefficients
(b21 = B[1,0]/B[0,0], b12 = B[0,1]/B[1,1], after matching columns to the truth) and median column angle d to the truth."""
import _setup  # noqa: F401
import numpy as np
from ddregimes import rigobon_sack_regimes, qml, max_angle, student_t

B0 = np.array([[1.0, -0.6], [0.4, 1.0]])


def garch(rng, n, a, b, df, burn=500):
    z = student_t(rng, n + burn, 2, df); e = np.zeros_like(z); h = np.ones(2)
    for t in range(n + burn):
        e[t] = np.sqrt(h) * z[t]; h = (1 - a - b) + a * e[t] ** 2 + b * h
    return e[burn:]


def coefs(B):
    # match columns to the truth: column with the larger first-row entry relative to the second is shock 1
    j1 = int(np.argmax(np.abs(B[0] / np.linalg.norm(B, axis=0)) - np.abs(B[1] / np.linalg.norm(B, axis=0)))); j2 = 1 - j1
    return B[1, j1] / B[0, j1], B[0, j2] / B[1, j2]


def main(n=3700, reps=200, seed=4907):
    rng = np.random.default_rng(seed)
    designs = [("i.i.d. t5, no volatility clustering", 0.0, 0.0, 5, "centered"),
               ("weak GARCH, normal innovations", 0.05, 0.85, None, "centered"),
               ("weak GARCH, t5 innovations", 0.05, 0.85, 5, "centered"),
               ("strong GARCH, normal innovations", 0.10, 0.88, None, "centered"),
               ("strong GARCH, t5 innovations", 0.10, 0.88, 5, "centered"),
               ("strong GARCH, t5 innovations", 0.10, 0.88, 5, "lagged")]
    for name, a, b, df, mode in designs:
        cs, ds = [], []; skipped = 0
        for _ in range(reps):
            e = garch(rng, n, a, b, df) if a > 0 else student_t(rng, n, 2, df)
            U = e @ B0.T
            reg, ok = rigobon_sack_regimes(U, mode, K=30, k=1.0)
            if min(np.sum(ok & (reg == r)) for r in (1, 2, 3, 4)) < 10:
                skipped += 1; continue
            covs = [np.cov(U[ok & (reg == r)].T) for r in (1, 2, 3, 4)]; shares = [np.mean(reg[ok] == r) for r in (1, 2, 3, 4)]
            B, _ = qml(covs, shares, starts=4)
            cs.append(coefs(B)); ds.append(max_angle(B, B0))
        c = np.median(np.array(cs), axis=0)
        print(f"{name:36s} {mode:8s} | coefficients {c[0]:+.2f} / {c[1]:+.2f} | angle to truth {np.median(ds):.1f} | samples with a regime below 10 dates (skipped) {skipped}", flush=True)


if __name__ == "__main__":
    main()
