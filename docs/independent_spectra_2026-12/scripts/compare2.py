"""every curve against the models (models.py) at its depth. usage: compare2.py <project>  -> digitized/summary.csv"""

import sys, os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from models import *
from sites import catalogue

GOOD = (
    "",
    "unit_assumed",
    "moored_strumming_possible",
    "joint_line",
    "authors_doubt_level",
    "narrow_instrument_floor",
)
FAILED = ("JOT01", "JOT08", "JOT10", "JOT12", "JOT14")
DOUBT = (
    "JOT02",
    "JOT03",
    "JOT07",
    "JOT09",
    "JOT15",
    "TDC02",
    "TDC19",
)  # see README, Jotul and Tristan checks
P = sys.argv[1]
R = []
for no, name, reg, sen, fs in catalogue(P):
    for i, (k, f, h, st) in enumerate(fs):
        d = pd.read_csv(f"{P}/digitized/{f}.csv", keep_default_na=False)
        d = d[d.statistic == st].sort_values("period_s")
        d["level_db"] = d.level_db.astype(float)
        u = d[d.flag.isin(GOOD)]
        t, y = u.period_s.values, u.level_db.values
        at = lambda q: (
            float(np.interp(np.log(q), np.log(t), y))
            if len(t) and t[0] <= q <= t[-1]
            else np.nan
        )
        m = (t >= 0.05) & (t <= 440)
        T, Y = t[m], y[m]
        lo, hi = (
            (line(DEEP_LO, T), line(DEEP_HI, T))
            if h == "deep"
            else (anydepth(T, h, "lo"), anydepth(T, h, "hi"))
        )
        if not len(T):
            R.append(
                dict(
                    no=no,
                    site=name,
                    curve=k,
                    letter=chr(97 + i),
                    region=reg,
                    depth_m=h,
                    use="no_unflagged_points",
                )
            )
            continue
        g = np.isfinite(lo) & np.isfinite(hi)
        dv = np.where(Y > hi, Y - hi, np.where(Y < lo, Y - lo, 0))

        def w(sel):  # share of log-period, so dense plots do not count more
            if not (g & sel).any():
                return np.nan
            b = np.round(np.log2(T) * 4)
            v = [(dv[(b == q) & g & sel] == 0).mean() for q in np.unique(b[g & sel])]
            return round(100 * np.mean(v))

        A = np.ones(len(T), bool)
        j = np.argmax(abs(np.where(g, dv, 0))) if len(T) else 0
        R.append(
            dict(
                no=no,
                site=name,
                curve=k,
                letter=chr(97 + i),
                region=reg,
                depth_m=h,
                tmin_s=round(t[0], 3),
                tmax_s=round(t[-1], 1),
                db_1s=at(1),
                db_5s=at(5),
                db_15s=at(15),
                db_100s=at(100),
                inside_pct=w(A),
                inside_ge1s_pct=w(T >= 1),
                largest_db=round(dv[j], 1),
                at_s=round(T[j], 2),
                use="failed_sensor"
                if k in FAILED
                else "doubtful"
                if k in DOUBT
                else "yes",
            )
        )
D = pd.DataFrame(R).round(
    {c: 1 for c in ("db_1s", "db_5s", "db_15s", "db_100s", "inside_pct", "largest_db")}
)
D.to_csv(P + "/digitized/summary.csv", index=False)
if __name__ == "__main__":
    print(D.drop(columns=["site", "region", "letter"]).to_string(index=False))
    g = D[D.use == "yes"].groupby("no")
    print(
        g.agg(
            n=("curve", "size"),
            inside=("inside_pct", "median"),
            mn=("inside_pct", "min"),
            worst=("largest_db", lambda v: v.iloc[v.abs().argmax()]),
        )
    )
