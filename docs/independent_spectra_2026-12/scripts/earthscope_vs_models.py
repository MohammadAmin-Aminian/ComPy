"""archive medians against the models (models.py) at the station depth. usage: earthscope_vs_models.py <project>"""

import sys, os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from models import anydepth

P = sys.argv[1]
d = pd.read_csv(
    P + "/earthscope.csv",
    dtype={"net": str, "sta": str, "year": str},
    keep_default_na=False,
)
R = []
B = [(0.05, 0.3), (0.3, 2), (2, 10), (10, 30), (30, 200)]
X = []
for r in d.itertuples():
    if r.use != "yes":
        continue
    days = (
        pd.to_datetime(r.end, errors="coerce") if r.end else pd.Timestamp("2026-12-01")
    )
    days = (days - pd.to_datetime(r.start)).days if pd.notna(days) else 999
    c = pd.read_csv(f"{P}/digitized/{r.file}.csv", keep_default_na=False)
    c = c[(c.statistic == "median") & (c.flag == "")]
    T = c.period_s.values
    y = c.level_db.astype(float).values
    lo, hi = anydepth(T, r.depth, "lo"), anydepth(T, r.depth, "hi")
    ok = np.isfinite(lo) & np.isfinite(hi) & (T >= 0.05) & (T <= 440)
    dv = np.where(y > hi, y - hi, np.where(y < lo, y - lo, 0))
    o = dict(
        no=r.no,
        name=r.name,
        station=f"{r.net}.{r.sta}",
        depth=r.depth,
        sensor=r.sensor.split("/")[-1],
        days=days,
        inside_pct=round(100 * (dv[ok] == 0).mean()),
    )
    for a, b in B:
        k = ok & (T >= a) & (T < b)
        o[f"{a}-{b}s"] = round(float(np.median(dv[k])), 1) if k.any() else np.nan
    for a, b in B:
        k = ok & (T >= a) & (T < b)
        X.append(
            (
                r.depth,
                o["sensor"],
                days >= 60,
                f"{a}-{b}s",
                (dv[k] == 0).mean() if k.any() else np.nan,
                (dv[k] > 0).mean() if k.any() else np.nan,
                (dv[k] < 0).mean() if k.any() else np.nan,
            )
        )
    R.append(o)
D = pd.DataFrame(R)
D.to_csv(P + "/digitized/earthscope_vs_models.csv", index=False)
X = pd.DataFrame(X, columns="depth sensor long band inside above below".split())
X["cls"] = pd.cut(X.depth, [0, 500, 1000, 1e4], labels=["<500", "500-1000", ">1000"])
print(
    D.groupby(
        [pd.cut(D.depth, [0, 500, 1000, 1e4]), D.days >= 60, "sensor"], observed=True
    ).inside_pct.agg(["size", "median"])
)
g = (
    X[X.long]
    .groupby(["cls", "sensor", "band"], observed=True)[["inside", "above", "below"]]
    .mean()
    .mul(100)
    .round()
)
g["n"] = X[X.long].groupby(["cls", "sensor", "band"], observed=True).inside.count()
print(g.to_string())
L = D[(D.days >= 60) & (D.depth > 1000)]
print(L.sort_values("inside_pct").head(12).to_string())
