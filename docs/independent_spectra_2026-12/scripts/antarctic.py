"""Dziak et al. 2015 (PLoS ONE 10, e0123425) Fig. 6: daily spectrogram colours -> distribution over days. usage: antarctic.py <fig6.jpg> <project>"""

import sys, cv2, numpy as np, pandas as pd

a = cv2.imread(sys.argv[1])[:, :, ::-1].astype(float)
P = sys.argv[2]


def dark(v, lim=90):
    i = np.where(v < lim)[0]
    return (
        [round(q.mean(), 1) for q in np.split(i, np.where(np.diff(i) > 1)[0] + 1)]
        if len(i)
        else []
    )


if "-v" in sys.argv:
    for x in (66, 68, 70, 71, 72):
        print("x", x, dark(a[:, x].max(1))[:30])
    for x in (445, 448, 452, 455, 457, 659, 662, 665, 668):
        print(
            "bar x", x, a[10:40:6, x].astype(int).tolist(), dark(a[:, x].max(1), 60)[:6]
        )


def go(name, xr, y0, y120, bar, by, lv, band):
    cy = np.arange(int(by[0]) + 3, int(by[1]) - 2)
    cb = np.median(a[cy][:, bar[0] : bar[1]], 1)
    L = np.interp(cy, by, lv) - 120
    xs = np.concatenate([np.arange(u, v) for u, v in xr])
    q = []
    T = []
    for f in np.geomspace(3, 115, 34):
        y = y0 + (y120 - y0) * f / 120
        r = int(round(y))
        p = a[r, xs]
        d = ((p[:, None] - cb[None]) ** 2).sum(2)
        l = L[d.argmin(1)]
        l[(d.min(1) > 45**2) | (p.min(1) > 235)] = np.nan
        q.append(l)
        T.append(1 / f)
    q = np.array(q)
    T = np.array(T)
    s = np.nanpercentile(q, [5, 50, 95], 1)
    fr = np.isfinite(q).mean(1)
    print(
        name,
        "read fraction",
        fr.round(2)[::6],
        "median",
        (s[1] + 120).round(0)[::3],
        "f",
        (1 / T).round(1)[::3],
    )
    for lo, hi, v in band:
        k = (1 / T >= lo) & (1 / T <= hi)
        print(
            "   band %g-%g Hz: read %.1f, Fig. 7 about %g"
            % (lo, hi, 10 * np.log10(np.mean(10 ** (s[1][k] / 10))) + 120, v)
        )
    pd.DataFrame(
        [
            (1 / t, t, s[j, i], n, "moored_strumming_possible" if 1 / t < 4 else "")
            for i, t in enumerate(T)
            for j, n in enumerate(("p05", "median", "p95"))
        ],
        columns=["frequency_hz", "period_s", "level_db", "statistic", "flag"],
    ).round(5).to_csv(f"{P}/digitized/{name}.csv", index=False)
    e = np.arange(-80, 21, 1.0)
    H = np.array(
        [
            np.histogram(r[np.isfinite(r)], e)[0] / max(1, np.isfinite(r).sum()) * 100
            for r in q
        ]
    ).T
    np.savez_compressed(
        f"{P}/grids/{name}.npz", period=T, db=(e[1:] + e[:-1]) / 2, prob=H, windows=0
    )


if "-v" not in sys.argv:
    go(
        "ANTARCTIC_M2",
        [(75, 377), (539, 698)],
        *map(float, (306, 16.5)),
        (449, 454),
        (23, 270),
        (125, 55),
        [(3, 10, 86), (11, 30, 85), (31, 50, 81), (51, 90, 79)],
    )
    go(
        "ANTARCTIC_M4",
        [(75, 611)],
        *map(float, (670, 379)),
        (662, 666),
        (386, 635),
        (125, 90),
        [(3, 10, 113), (11, 30, 107), (31, 50, 102), (51, 90, 98)],
    )
