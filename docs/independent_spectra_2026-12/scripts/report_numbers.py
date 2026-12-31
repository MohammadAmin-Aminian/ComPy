"""independent low and high limits from the archive stations, by the rule of the noise models (same weight per station).
usage: report_numbers.py <project>  -> results/*.csv"""

import sys, os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from models import *

P = sys.argv[1] if len(sys.argv) > 1 else "."


def stations():
    d = pd.read_csv(
        P + "/earthscope.csv",
        dtype={"net": str, "sta": str, "year": str},
        keep_default_na=False,
    )
    end = pd.to_datetime(d.end, errors="coerce").fillna(pd.Timestamp("2026-12-01"))
    d["days"] = (end - pd.to_datetime(d.start)).dt.days
    d["kind"] = d.sensor.str.split("/").str[-1]
    return d


def load(r):
    """histogram (dB x period, columns sum to 1), NaN columns where flagged"""
    z = np.load(f"{P}/grids/{r.file}.npz")
    T, db, pr = z["period"], z["db"], z["prob"].astype(float)
    s = pr.sum(0)
    pr = np.where(s > 50, pr / np.where(s > 0, s, 1), np.nan)
    c = pd.read_csv(f"{P}/digitized/{r.file}.csv", keep_default_na=False)
    c = c[(c.statistic == "median") & (c.flag == "")]
    good = np.array([np.any(np.abs(np.log(c.period_s.values / t)) < 0.01) for t in T])
    pr[:, ~good] = np.nan
    if r.kind == "DPG":
        pr[:, T > 300] = np.nan  # same limit as the models
    return T, db, pr


def pooled(H, q, nmin=8):
    """H: station x dB x period"""
    n = np.isfinite(H[:, 0, :]).sum(0)
    m = np.nanmean(np.where(np.isfinite(H), H, np.nan), 0) if len(H) else None
    c = np.cumsum(m, 0)
    o = np.full(H.shape[2], np.nan)
    for j in range(H.shape[2]):
        if n[j] >= nmin:
            o[j] = np.interp(q, c[:, j], DB + 0.5)
    return o, n


if __name__ == "__main__":
    import warnings

    warnings.filterwarnings("ignore")
    D = stations()
    D = D[D.use == "yes"].reset_index(drop=True)
    HH = []
    for r in D.itertuples():
        T, db, pr = load(r)
        HH.append((T, db, pr))
    TT = max((h[0] for h in HH), key=len)
    DB = HH[0][1]
    assert all(len(h[1]) == len(DB) and np.allclose(h[1], DB) for h in HH)
    H = np.full((len(HH), len(DB), len(TT)), np.nan)
    for i, (T, db, pr) in enumerate(HH):
        for j, t in enumerate(T):
            k = np.argmin(np.abs(np.log(TT / t)))
            assert abs(np.log(TT[k] / t)) < 0.01
            H[i, :, k] = pr[:, j]
    np.savez_compressed(P + "/results/archive_hist.npz", H=H.astype("f4"), T=TT, db=DB)
    long = (D.days >= 60).values
    deep = (D.depth > 1000).values
    dpg = (D.kind == "DPG").values
    hyd = (D.kind == "hydrophone").values
    sj = D.name.str.contains("Jorge").values
    print(
        "n sound",
        len(D),
        "long",
        long.sum(),
        "deep long",
        (long & deep).sum(),
        "by kind",
        D[long & deep].kind.value_counts().to_dict(),
    )
    rng = np.random.default_rng(1)
    out = pd.DataFrame({"period_s": TT})
    for nm, k in (
        ("all", long & deep),
        ("dpg", long & deep & dpg),
        ("hyd", long & deep & hyd),
    ):
        for q in (0.05, 0.5, 0.95):
            out[f"{nm}_p{int(q * 100):02d}"], n = pooled(H[k], q)
        out[f"{nm}_n"] = n
    ar = D.no.values
    k = np.where(long & deep)[0]
    A = np.unique(ar[k])
    BS = {0.05: [], 0.95: []}
    for b in range(120):
        i = np.concatenate([k[ar[k] == a] for a in rng.choice(A, len(A))])
        for q in BS:
            BS[q].append(pooled(H[i], q)[0])
    for q in BS:
        lo, hi = np.nanpercentile(BS[q], [16, 84], axis=0)
        out[f"all_p{int(q * 100):02d}_16"], out[f"all_p{int(q * 100):02d}_84"] = lo, hi
    out["model_low"], out["model_high"] = line(DEEP_LO, TT), line(DEEP_HI, TT)
    out.round(3).to_csv(P + "/results/independent_limits_deep.csv", index=False)
    print("areas", len(A))
    print(
        out[
            [
                c
                for c in out
                if c.startswith("all") or c in ("period_s", "model_low", "model_high")
            ]
        ]
        .iloc[::6]
        .round(1)
        .to_string()
    )

    # share of windows outside,
    def out_share(sel, which, a, b):
        L = []
        U = []
        for i in np.where(sel)[0]:
            j = (TT >= a) & (TT <= b) & np.isfinite(H[i, 0])
            if not j.any():
                continue
            h = D.depth[i]
            lo, hi = (
                (line(DEEP_LO, TT), line(DEEP_HI, TT))
                if which == "static"
                else (anydepth(TT, h, "lo"), anydepth(TT, h, "hi"))
            )
            jj = np.where(j & np.isfinite(lo) & np.isfinite(hi))[0]
            if not len(jj):
                continue
            c = np.vstack([np.zeros(len(TT)), np.nancumsum(H[i], 0)])
            e = np.append(DB - 0.5, DB[-1] + 0.5)
            L.append(np.mean([np.interp(lo[x], e, c[:, x]) for x in jj]))
            U.append(np.mean([1 - np.interp(hi[x], e, c[:, x]) for x in jj]))
        return len(L), 100 * np.mean(L), 100 * np.mean(U)

    R = []
    for nm, s in (
        ("1000-2000 m", long & (D.depth > 1000) & (D.depth <= 2000)),
        ("2000-4000 m", long & (D.depth > 2000) & (D.depth <= 4000)),
        ("4000-6500 m", long & (D.depth > 4000)),
        ("deep, all", long & deep),
        ("deep, DPG", long & deep & dpg),
        ("deep, hydrophones", long & deep & hyd),
        ("deep, without Sao Jorge", long & deep & ~sj),
        (
            "deep, without Taiwan and Sao Jorge",
            long & deep & ~D.no.isin([67, 68]).values,
        ),
        ("deep DPG, without Taiwan", long & deep & dpg & (D.no != 68).values),
        ("500-1000 m, long", long & (D.depth > 500) & (D.depth <= 1000)),
        ("500-1000 m, short", ~long & (D.depth > 500) & (D.depth <= 1000)),
        ("<500 m, short", ~long & (D.depth <= 500)),
        ("deep, short hydrophones", ~long & deep & hyd),
    ):
        for a, b, bn in (
            (0.05, 440, "all"),
            (0.05, 2, "0.05-2 s"),
            (2, 8, "2-8 s"),
            (8, 30, "8-30 s"),
            (30, 440, "30-440 s"),
        ):
            for w in (
                ("static", "any depth")
                if "deep" in nm or nm[0] in "124"
                else ("any depth",)
            ):
                n, l, u = (
                    out_share(np.asarray(s), w, a, b)
                    if np.asarray(s).any()
                    else (0, np.nan, np.nan)
                )
                R.append((nm, bn, w, n, round(l, 1), round(u, 1)))
    R = pd.DataFrame(
        R, columns="group band model stations below_low_pct above_high_pct".split()
    )
    R.to_csv(P + "/results/windows_outside.csv", index=False)
    print(R[R.band == "all"].to_string())
    print(R[(R.group.isin(["deep, all", "deep, DPG", "4000-6500 m"]))].to_string())
    for h0, h1 in ((1000, 2000), (2000, 4000), (4000, 6500)):
        s = long & dpg & (D.depth > h0).values & (D.depth <= h1).values
        hm = np.median(D.depth[s])
        for t in (100, 144, 200):
            j = np.argmin(np.abs(np.log(TT / t)))
            print(
                h0,
                h1,
                "n",
                s.sum(),
                "median depth",
                hm,
                "T",
                round(TT[j], 1),
                "obs 5/95",
                [round(float(pooled(H[s], q)[0][j]), 1) for q in (0.05, 0.95)],
                "model",
                anydepth(TT[j], hm, "lo").round(1),
                anydepth(TT[j], hm, "hi").round(1),
            )
