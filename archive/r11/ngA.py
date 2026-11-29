# Identification from NON-GAUSSIAN shocks (no variance regimes): do additive outliers bias it, do real big shocks not?
# DGP: VAR(1), A = [[0.8,0.1],[0.1,0.7]], B = [[1,0.5],[0.4,1]], independent Student-t(5) shocks (standardised).
# Estimators on VAR residuals (whitened, then a rotation is chosen):
#   ICA-kurt  : maximise sum of squared excess kurtosis of the rotated components (classical kurtosis contrast)
#   ICA-gauss : maximise sum of squared negentropy proxies with the bounded FastICA contrast G(s) = -exp(-s^2/2)
#   echo+ICA  : echo-clean the data (single regime), then ICA-gauss
# Part 1 (population): very long samples with a FIXED contamination rate, to show the bias does not vanish with T.
# Part 2 (finite sample, T=240): angle errors; Part 3 in ngBayes.py: Bayesian t-SVAR with and without AO layer.
import sys, json
import numpy as np
from coreP import simulate, var_p, echo_clean_p, match

A1 = [np.array([[0.8, 0.1], [0.1, 0.7]])]
B = np.array([[1.0, 0.5], [0.4, 1.0]])
GZ = -np.mean(np.exp(-np.random.default_rng(0).standard_normal(400000) ** 2 / 2))


def whiten(U):
    U = U - U.mean(0)
    S = np.cov(U.T); w, V = np.linalg.eigh(S)
    Wm = V @ np.diag(w ** -0.5) @ V.T
    return U @ Wm.T, np.linalg.inv(Wm)


def ica(U, kind="gauss", ngrid=360):
    Z, Winv = whiten(U)
    best, bth = -1, 0.0
    for th in np.linspace(0, np.pi / 2, ngrid, endpoint=False):
        R = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
        S = Z @ R
        if kind == "kurt":
            val = ((S ** 4).mean(0) - 3) ** 2
        else:
            val = (-np.exp(-S ** 2 / 2).mean(0) - GZ) ** 2
        v = val.sum()
        if v > best:
            best, bth = v, th
    R = np.array([[np.cos(bth), -np.sin(bth)], [np.sin(bth), np.cos(bth)]])
    return Winv @ R


def run(rng, T, nao, nio, rate=None):
    if rate is not None:
        nao = int(rate[0] * T); nio = int(rate[1] * T)
    yo, y, reg, ao, io = simulate(rng, A1, B, T, lam=None, n_ao=nao, n_io=nio, size=5.0, tails="t", nu=5.0)
    out = {}
    _, U, _ = var_p(yo, 1)
    out["ICA-kurt"] = match(B, ica(U, "kurt"))[0]
    out["ICA-gauss"] = match(B, ica(U, "gauss"))[0]
    if T <= 2000:
        ye, f = echo_clean_p(yo, reg, 1); _, Ue, _ = var_p(ye, 1)
        out["echo+ICA"] = match(B, ica(Ue, "gauss"))[0]
        out["_hit"] = len(f & set(ao.tolist())) / max(nao, 1) if nao else None
    _, U0, _ = var_p(y, 1)
    out["oracle"] = match(B, ica(U0, "gauss"))[0]
    return out


if __name__ == "__main__":
    rng = np.random.default_rng(11)
    print("Part 1: long samples (T = 50,000), contamination as a RATE (share of months)")
    for lab, rate in [("clean", (0, 0)), ("AO 1%", (0.01, 0)), ("AO 2%", (0.02, 0)), ("IO 1%", (0, 0.01)), ("IO 2%", (0, 0.02))]:
        o = run(rng, 50000, 0, 0, rate)
        print("  %-7s ICA-kurt %5.1f deg | ICA-gauss %5.1f deg | clean-data %4.1f deg" % (lab, o["ICA-kurt"], o["ICA-gauss"], o["oracle"]))
    reps = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    print("\nPart 2: T = 240, %d replications, median angle error (degrees)" % reps)
    for lab, nao, nio in [("clean", 0, 0), ("2 AO", 2, 0), ("4 AO", 4, 0), ("4 IO", 0, 4), ("2 AO + 2 IO", 2, 2)]:
        R = [run(rng, 240, nao, nio) for _ in range(reps)]
        med = {m: np.median([r[m] for r in R]) for m in ["ICA-kurt", "ICA-gauss", "echo+ICA", "oracle"]}
        hit = np.mean([r["_hit"] for r in R]) if nao else float("nan")
        print("  %-12s ICA-kurt %5.1f | ICA-gauss %5.1f | echo+ICA %5.1f | clean data %5.1f | AO caught %.2f"
              % (lab, med["ICA-kurt"], med["ICA-gauss"], med["echo+ICA"], med["oracle"], hit))
