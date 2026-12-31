"""Open bottom-pressure archives -> PPSD. usage: python -I bpr_psd.py <s3 dir> <project dir>"""

import sys, glob, numpy as np, pandas as pd, concurrent.futures as cf
from scipy.signal import welch

S, P = sys.argv[1:3]


def ppsd(x, dt, win, name, tmin, tmax, sens_note=""):
    """x in Pa, NaN = missing. windows of win s, half overlap; each window: Welch with segments win/4, 75 % overlap, Hann"""
    n = int(win / dt)
    m = n // 4
    out = []
    for i in range(0, len(x) - n + 1, n // 2):
        w = x[i : i + n]
        if np.isnan(w).any():
            continue
        t = np.linspace(-1, 1, n)
        w = w - np.polyval(np.polyfit(t, w, 3), t)
        f, p = welch(w, 1 / dt, "hann", m, int(0.75 * m), detrend="linear")
        out.append(p)
    p = np.array(out)[:, 1:]
    f = f[1:]
    c = np.arange(
        np.ceil(8 * np.log2(max(tmin, 2 * dt))), np.floor(8 * np.log2(tmax)) + 1
    )
    T = 2 ** (c / 8)
    g = np.full((len(p), len(T)), np.nan)
    for j, t in enumerate(T):
        k = (1 / f >= t * 2**-0.25) & (1 / f <= t * 2**0.25)
        if k.any():
            g[:, j] = 10 * np.log10(p[:, k].mean(1))
    ok = ~np.isnan(g).all(0)
    T, g = T[ok], g[:, ok]
    q = np.nanpercentile(g, [5, 50, 95], 0)
    pd.DataFrame(
        [
            (1 / t, t, q[i, j], s, "")
            for j, t in enumerate(T)
            for i, s in enumerate(("p05", "median", "p95"))
        ],
        columns=["frequency_hz", "period_s", "level_db", "statistic", "flag"],
    ).round(5).to_csv(f"{P}/digitized/{name}.csv", index=False)
    e = np.arange(-60, 81, 1.0)
    h = np.array([np.histogram(g[:, j], e)[0] / len(g) * 100 for j in range(len(T))]).T
    np.savez_compressed(
        f"{P}/grids/{name}.npz",
        period=T,
        db=(e[1:] + e[:-1]) / 2,
        prob=h,
        windows=len(g),
    )
    return name, len(g), [(round(t), round(v, 1)) for t, v in zip(T[::6], q[1][::6])]


def mar(a):
    d, name = a
    fs = glob.glob(f"{S}/mar/{d}/**/*.csv", recursive=True)
    D = pd.concat([pd.read_csv(f, usecols=[0, 3], encoding="latin1") for f in fs])
    D.columns = ["t", "p"]
    D["p"] = pd.to_numeric(D.p, errors="coerce")
    D["t"] = pd.to_datetime(D.t, errors="coerce")
    D = D.dropna().sort_values("t").drop_duplicates("t")
    s = (D.t - D.t.iloc[0]).dt.total_seconds().values
    dt = np.median(np.diff(s))
    k = np.round(s / dt).astype(int)
    x = np.full(k[-1] + 1, np.nan)
    x[k] = D.p.values * 1e4
    md = np.nanmedian(x)
    x[abs(x - md) > 3e4] = np.nan  # deployment and recovery
    good = np.where(~np.isnan(x))[0]
    day = int(86400 / dt)
    x[: good[0] + day] = np.nan
    x[good[-1] - day :] = np.nan
    return ppsd(x, dt, 10800, name, 10, 900) + (
        dt,
        str(D.t.iloc[0]),
        str(D.t.iloc[-1]),
        round(md / 1e4, 1),
        round(np.isnan(x).mean() * 100, 1),
    )


if __name__ == "__main__":
    import os

    os.makedirs(P + "/grids", exist_ok=True)
    with cf.ProcessPoolExecutor(4) as ex:
        for r in ex.map(
            mar,
            [
                ("82525", "MARMARA_BPR1"),
                ("82526", "MARMARA_BPR2"),
                ("82528", "MARMARA_BPR3"),
                ("82530", "MARMARA_BPR4"),
            ],
        ):
            print(r)
    D = pd.read_csv(S + "/geo/130027.csv")
    t = pd.to_datetime(D.iloc[:, 0])
    s = (t - t[0]).dt.total_seconds().values
    k = np.round(s / 60).astype(int)
    print("GEODAMS", D.columns.tolist(), np.median(np.diff(s)), np.diff(s).max())
    for c in ("Paros1", "Paros2"):
        x = np.full(k[-1] + 1, np.nan)
        x[k] = D[c].values * 1e4
        md = np.nanmedian(x)
        x[abs(x - md) > 8e4] = np.nan
        print(ppsd(x, 60, 21600, "SEIR_BPR_" + c, 240, 1500), md / 1e4)
