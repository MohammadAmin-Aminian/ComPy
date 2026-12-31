"""Digitise published pressure spectra. usage: python digitize.py <scratch dir> <project dir>
Output CSVs: frequency_hz, period_s, level_db (re 1 Pa^2/Hz), statistic, flag ('' = usable)."""

import sys, json, numpy as np, pandas as pd, cv2, pymupdf

S, P = sys.argv[1], sys.argv[2]
rgb = lambda f: cv2.imread(f)[:, :, ::-1].astype(float)


def save(name, rows):
    d = pd.DataFrame(rows, columns=["frequency_hz", "level_db", "statistic", "flag"])
    d.insert(1, "period_s", 1 / d.frequency_hz)
    d.round(5).to_csv(f"{P}/digitized/{name}.csv", index=False)
    print(name, len(d))
    return d


# ---------- 1 MARS: spectrogram colours, before the earthquake arrivals only
def lookup(px, c, v):
    d = np.empty(px.shape[:-1])
    err = d.copy()
    f = px.reshape(-1, 3)
    out = np.empty(len(f))
    e = np.empty(len(f))
    for i in range(0, len(f), 20000):
        q = ((f[i : i + 20000, None] - c[None]) ** 2).sum(2)
        k = q.argmin(1)
        out[i : i + 20000] = v[k]
        e[i : i + 20000] = np.sqrt(q.min(1))
    return out.reshape(d.shape), e.reshape(d.shape)


def pct(L, f, lo, hi):
    """5/50/95 % over time; values on a colour-scale limit are flagged"""
    r = []
    for i, ff in enumerate(f):
        x = L[i][np.isfinite(L[i])]
        for q, n in ((5, "p05"), (50, "median"), (95, "p95")):
            v = np.percentile(x, q, method="nearest")
            r.append(
                (
                    ff,
                    v,
                    n,
                    "clipped_low" if v <= lo else "clipped_high" if v >= hi else "",
                )
            )
    return r


def mean_power(L, f):
    """time average of power = one Welch PSD of the quiet stretch (single 180-s windows scatter too much for percentiles).
    Below 1 dB the colour scale is saturated: 'upper_limit' if more than half of the pixels are saturated."""
    r = []
    for i, ff in enumerate(f):
        x = L[i][np.isfinite(L[i])]
        r.append(
            (
                ff,
                10 * np.log10(np.mean(10 ** (x / 10))),
                "mean_power",
                "window_limit"
                if ff < 0.0125
                else "upper_limit"
                if (x < 1).mean() > 0.5
                else "",
            )
        )
    return r


if __name__ == "__main__":
    cal = json.load(open(f"{P}/scripts/calibration.json"))
    for k in ("marsA", "marsB"):
        a = rgb(f"{S}/dig/{k}.png")
        C = cal[k]
        y = np.arange(C["cb_y"][0], C["cb_y"][1])
        c = np.median(a[y][:, C["cb_x"][0] : C["cb_x"][1]], axis=1)
        v = np.polyval(np.polyfit(C["cb_ylab"], C["cb_db"], 1), y)
        yy = np.arange(C["y"][0] + 3, C["y"][1] - 3)
        f = 10 ** np.polyval(np.polyfit(C["f_y"], np.log10(C["f_hz"]), 1), yy)
        L, e = lookup(a[yy][:, C["x"][0] + 3 : C["x_event"], :], c, v)
        print(
            k,
            "colour distance median/95%",
            np.median(e),
            np.percentile(e, 95),
            "f",
            f[0],
            f[-1],
            "bar",
            v[0],
            v[-1],
        )
        L[e > 40] = np.nan
        fg = np.geomspace(0.0056, 0.95, 90)
        idx = [np.abs(np.log(f / x)).argmin() for x in fg]
        rows = mean_power(L[idx], fg)
        save("01_MARS_" + C["tag"], rows)
    # ---------- 2 MERMAID: vector paths of Fig. 7a,c
    pg = pymupdf.open(f"{S}/papers/mermaid2022.pdf")[7]
    for tag, y60, ym60 in (("2018-11", 80.75, 226.55), ("2019-02", 247.06, 392.87)):
        paths = {"median": [], "g": []}
        for q in pg.get_drawings():
            c = q.get("color")
            n = len(q["items"])
            if (
                not c
                or n < 22
                or q["rect"].x1 > 265
                or not (y60 - 1 < q["rect"].y0 < ym60)
            ):
                continue
            pts = []
            for it in q["items"]:
                pts += [(it[1].x, it[1].y), (it[-1].x, it[-1].y)]
            pts = np.unique(np.round(pts, 2), axis=0)
            if c[0] > 0.9 and c[1] < 0.2:
                paths["median"].append(pts)
            elif abs(c[0] - 0.502) < 0.01:
                paths["g"].append(pts)
        rows = []

        def conv(p):
            return 10 ** (-2 + (p[:, 0] - 94.08) / 73.53), 60 - (
                p[:, 1] - y60
            ) * 120 / (ym60 - y60)

        full = [p for p in paths["g"] if np.ptp(p[:, 0]) > 150]
        assert len(full) == 2
        full.sort(key=lambda p: p[:, 1].mean())
        for n, p in (
            ("upper", full[0]),
            ("median", max(paths["median"], key=lambda p: np.ptp(p[:, 0]))),
            ("lower", full[1]),
        ):
            f_, v_ = conv(p)
            o = np.argsort(f_)
            g = np.r_[np.arange(0.01, 0.6, 0.01), np.arange(0.6, 2.0, 0.02)]
            rows += [
                (x, y, n, "" if x >= 0.0999 else "below_float_band")
                for x, y in zip(g, np.interp(np.log10(g), np.log10(f_[o]), v_[o]))
            ]
        save("02_MERMAID_P0023_" + tag, rows)

    # ---------- 3, 4 line plots. Grey pixels next to black/red/blue ones are blended edges and are not used
    def masks(a):
        blk = a.max(2) < 70
        col = np.ptp(a, axis=2) > 60
        near = cv2.dilate((blk | col).astype(np.uint8), np.ones((3, 3), np.uint8)) > 0
        g = (np.ptp(a, axis=2) < 20) & (a.mean(2) > 100) & (a.mean(2) < 165) & ~near
        return blk, col, g

    def extents(m, box):
        x0, x1, y0, y1 = box
        r = []
        for x in range(x0, x1):
            y = np.where(m[y0:y1, x])[0] + y0
            if len(y):
                r.append((x, y.min(), y.max()))
        return np.array(r, float)

    def binned(f, l, flag, n=8):
        b = np.round(np.log2(f) * n)
        return [
            (2 ** (k / n), l[b == k].mean(), "spectrum", flag(2 ** (k / n)))
            for k in np.unique(b)
        ]

    # 3 Muroto: the corrected (grey) curve is partly behind the others; grey = black + instrument term R(f), R smooth in f
    a = rgb(f"{S}/pmc/PMC7854736/img/main-000.png")[40:640, 1080:2012]
    blk, col, g = masks(a)
    F = lambda x: 10 ** np.polyval(np.polyfit([138, 635], [-3, 2], 1), x)
    D = lambda y: np.polyval(np.polyfit([20, 517], [100, -80], 1), y)
    B = {int(x): (t, b) for x, t, b in extents(blk, (300, 470, 310, 505))}
    white = a.min(2) > 235
    T = []
    for x, t, b in extents(g, (300, 470, 110, 400)):
        x, t, b = int(x), int(t), int(b)
        if x not in B or not 0.16 < F(x) < 1.6:
            continue
        if white[t - 4 : t - 1, x].any():
            T.append((F(x), D(t) - D(B[x][0]), 0))  # upper edges both visible
        if white[b + 2 : b + 5, x].any() and F(x) < 1.1:
            T.append((F(x), D(b) - D(B[x][1]), 1))
    T = np.array(T)
    lf = np.log10(T[:, 0])
    k = np.ones(len(T), bool)
    for _ in range(4):
        c = np.polyfit(lf[k], T[k, 1], 2)
        r = T[:, 1] - np.polyval(c, lf)
        k = np.abs(r) < 2.5 * max(np.std(r[k]), 1)
    print(
        "Muroto R(f): used",
        k.sum(),
        "of",
        len(T),
        "rms dB",
        r[k].std(),
        "R at .16 .235 .5 1:",
        np.polyval(c, np.log10([0.16, 0.235, 0.5, 1])),
        "span",
        T[k, 0].min(),
        T[k, 0].max(),
    )
    f1 = []
    l1 = []
    for x, (t, b) in B.items():
        if 0.16 < F(x) < 1.0:
            f1.append(F(x))
            l1.append((D(t) + D(b)) / 2 + np.polyval(c, np.log10(F(x))))
    for x, t, b in extents(g, (300, 480, 110, 460)):
        if 1.0 <= F(x) < 2.6:
            f1.append(F(x))
            l1.append((D(t) + D(b)) / 2)
    f1, l1 = np.array(f1), np.array(l1)
    np.save(f"{S}/dig/muroto.npy", np.c_[f1, l1])
    save("03_MUROTO_OBS51", binned(f1, l1, lambda f: ""))
    # 4 DONET MRA04
    a = rgb(f"{S}/pmc/PMC7854736/img/sup-005.png")
    blk, col, g = masks(a)
    e = extents(g, (1650, 2120, 185, 700))
    f1 = 10 ** np.polyval(np.polyfit([1557, 2154.5], [-2, 2], 1), e[:, 0])
    l1 = np.polyval(np.polyfit([113.5, 711], [60, -80], 1), (e[:, 1] + e[:, 2]) / 2)
    np.save(f"{S}/dig/mra.npy", np.c_[f1, l1])
    save(
        "04_DONET_MRA04",
        binned(
            f1,
            l1,
            lambda f: (
                "few_estimates"
                if f < 0.14
                else "hidden_by_other_curve"
                if f > 35
                else ""
            ),
        ),
    )
    # ---------- 5 ULF-P Oregon: spectrogram colours
    a = rgb(f"{S}/dig/ulfc.png")
    x = np.arange(520, 1100)
    c = np.median(a[1108:1124][:, x], axis=0)
    v = -15 + (x - 505) * 35 / 605
    c = np.vstack([c, [[225, 80, 180]]])
    v = np.r_[v, 20.0]  # pink = at/above the top of the scale
    fg = np.arange(0.015, 0.478, 0.005)
    yy = np.round(
        np.polyval(np.polyfit([0.1, 0.2, 0.3, 0.4], [687.5, 538, 392, 243], 1), fg)
    ).astype(int)
    L, e = lookup(a[yy][:, 282:1335], c, v)
    w = a[yy][:, 282:1335].mean(2) > 215
    L[(e > 70) | w] = np.nan
    print("ulf kept", np.isfinite(L).mean(), "colour distance", np.nanmedian(e))
    np.save(f"{S}/dig/ulfL.npy", L)
    save("05_ULF_Oregon", pct(L, fg, -13.5, 19.0))
