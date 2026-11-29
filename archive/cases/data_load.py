# Load the World Bank GEM monthly panel (CPI index, LCU per USD, total reserves),
# US CPI (BLS CPI-U via datasets/cpi-us) and Brent (datasets/oil-prices).
# Also runs a transcription-error screen: an isolated one-month spike that fully reverses
# next month (|dlog| > 0.15 both ways, opposite signs, net move < 20% of the spike) is flagged.
import glob, os
import numpy as np
import pandas as pd

_here = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(_here, "data") if os.path.isdir(os.path.join(_here, "data")) else os.path.join(_here, "..", "data")
IDX = pd.period_range("1990-01", "2025-12", freq="M")


def _read(f):
    d = pd.read_csv(f, dtype=str)
    d["date"] = pd.PeriodIndex([s.replace("M", "-") for s in d["date"]], freq="M")
    v = pd.to_numeric(d["value"], errors="coerce")
    s = pd.Series(v.values, index=d["date"]).groupby(level=0).first()
    return s.reindex(IDX)


def load_panel():
    out = {}
    for f in sorted(glob.glob(D + "/gem/*.csv")):
        c, s = os.path.basename(f)[:-4].split("_", 1)
        out.setdefault(s, {})[c] = _read(f)
    P = {k: pd.DataFrame(v) for k, v in out.items()}
    us = pd.read_csv(D + "/us_cpi.csv")
    us.index = pd.PeriodIndex(us["Date"].str[:7], freq="M")
    P["USCPI"] = us["Index"].reindex(IDX)
    b = pd.read_csv(D + "/brent_monthly.csv")
    b.index = pd.PeriodIndex(b["Date"].str[:7], freq="M")
    P["BRENT"] = b["Price"].reindex(IDX)
    return P


def spike_screen(df, thr=0.15):
    flags = []
    for c in df.columns:
        x = np.log(df[c].where(df[c] > 0))
        d = x.diff()
        for i in range(1, len(d) - 1):
            a, b = d.iloc[i], d.iloc[i + 1]
            if np.isfinite(a) and np.isfinite(b) and abs(a) > thr and abs(b) > thr and np.sign(a) != np.sign(b) \
                    and abs(a + b) < 0.2 * abs(a):
                flags.append((c, str(d.index[i]), round(a, 3), round(b, 3)))
    return flags


if __name__ == "__main__":
    P = load_panel()
    for k in ["CPTOTNSXN", "DPANUSSPB", "TOTRESV"]:
        print(k, P[k].shape[1], "countries")
        for f in spike_screen(P[k]):
            print("   spike-reversal:", f)
