"""which areas move the independent limits; medians inside the models. usage: report_sensitivity.py <project> (after report_numbers.py)"""

import sys, os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd, warnings

warnings.filterwarnings("ignore")
import report_numbers as rn
from models import *

P = sys.argv[1]
rn.P = P
D = rn.stations()
D = D[D.use == "yes"].reset_index(drop=True)
z = np.load(P + "/results/archive_hist.npz")
H, T, DB = z["H"].astype(float), z["T"], z["db"]
rn.DB = DB
s = ((D.days >= 60) & (D.depth > 1000)).values
J = [int(np.argmin(np.abs(np.log(T / t)))) for t in (0.1, 1, 5, 15, 25, 40, 100, 140)]
h = H[:, :, J]
print("periods", T[J].round(2))
f = lambda k: np.array([rn.pooled(h[k], q)[0] for q in (0.05, 0.95)]).round(1)
R = [("all areas", s.sum(), *f(s).ravel())]
for a in D.no[s].unique():
    k = s & (D.no != a).values
    R.append((f"without {D.name[D.no == a].iloc[0][:26]}", k.sum(), *f(k).ravel()))
k = s & ~D.no.isin([68, 67]).values
R.append(("without Taiwan and Sao Jorge", k.sum(), *f(k).ravel()))
limits = pd.read_csv(P + "/results/independent_limits_deep.csv")
limits["low79"], limits["high79"] = (
    rn.pooled(H[k], q)[0].round(3) for q in (0.05, 0.95)
)
limits.to_csv(P + "/results/independent_limits_deep.csv", index=False)
k = s & ~D.no.isin([68, 67, 42]).values
R.append(("also without Gulf of California", k.sum(), *f(k).ravel()))
w = np.full(len(D), 0.0)
for a in D.no[s].unique():
    w[s & (D.no == a).values] = 1 / (s & (D.no == a).values).sum()
o = []
for q in (0.05, 0.95):
    for j in range(len(J)):
        g = np.isfinite(h[:, 0, j]) & s
        m = (h[g, :, j] * w[g, None]).sum(0) / w[g].sum()
        o.append(round(float(np.interp(q, np.cumsum(m), DB + 0.5)), 1))
R.append(("same weight per area", s.sum(), *o))
R.append(
    (
        "static deep model",
        np.nan,
        *np.r_[line(DEEP_LO, T[J]), line(DEEP_HI, T[J])].round(1),
    )
)
C = ["case", "stations"] + [
    f"{x}_{t:g}s" for x in ("low", "high") for t in (0.1, 1, 5, 15, 25, 40, 100, 140)
]
R = pd.DataFrame(R, columns=C)
R.to_csv(P + "/results/independent_limits_sensitivity.csv", index=False)
print(R.to_string())
# medians inside
M = np.full((len(D), len(T)), np.nan)
for i in range(len(D)):
    c = np.cumsum(H[i], 0)
    for j in np.where(np.isfinite(H[i, 0]))[0]:
        M[i, j] = np.interp(0.5, c[:, j], DB + 0.5)
g = (T >= 0.05) & (T <= 440)
for nm, k in (
    ("deep long", s),
    ("deep DPG", s & (D.kind == "DPG").values),
    ("deep hyd", s & (D.kind == "hydrophone").values),
    ("deep long no Taiwan/SJ", s & ~D.no.isin([67, 68]).values),
    ("short deep hyd", (D.days < 60).values & (D.depth > 1000).values),
    ("<500", (D.depth <= 500).values),
):
    for w_ in ("static", "any"):
        A = []
        N = 0
        I = 0
        for i in np.where(k)[0]:
            lo, hi = (
                (line(DEEP_LO, T), line(DEEP_HI, T))
                if w_ == "static"
                else (anydepth(T, D.depth[i], "lo"), anydepth(T, D.depth[i], "hi"))
            )
            ok = g & np.isfinite(M[i]) & np.isfinite(lo) & np.isfinite(hi)
            N += ok.sum()
            I += (ok & (M[i] >= lo) & (M[i] <= hi)).sum()
            A.append((ok & (M[i] >= lo) & (M[i] <= hi)).sum() / ok.sum())
        print(
            nm,
            w_,
            k.sum(),
            "share of median levels inside %.1f" % (100 * I / N),
            "median station %.1f" % (100 * np.median(A)),
            "stations fully inside",
            np.sum(np.array(A) == 1),
        )
for h0, h1 in ((1000, 2000), (2000, 4000), (4000, 6500)):
    for nm, x in (("all", []), ("no Taiwan", [68])):
        k = (
            s
            & (D.kind == "DPG").values
            & (D.depth > h0).values
            & (D.depth <= h1).values
            & ~D.no.isin(x).values
        )
        hm = D.depth[k].median()
        print(
            h0,
            h1,
            nm,
            k.sum(),
            D.no[k].nunique(),
            "areas; 5/95 at 140 s",
            f(k)[:, -1],
            "model at",
            hm,
            anydepth(140.0, hm, "lo").round(1),
            anydepth(140.0, hm, "hi").round(1),
        )
