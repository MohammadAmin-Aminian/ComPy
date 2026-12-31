"""Published PPSD images -> 5/50/95 % curves. The colour of each pixel is turned back into probability with the panel's own colour bar.
usage: python ppsd_colours.py <image dir> <frames.json> <project dir>"""

import sys, json, cv2, numpy as np, pandas as pd

I, FR, P = sys.argv[1:4]
F = json.load(open(FR))
rgb = lambda f: cv2.imread(f)[:, :, ::-1].astype(float)


def ticks(a, x0, x1, yb, n0):
    """major x ticks: longest dark strokes just below the frame"""
    d = 255 - a[int(yb) + 3 : int(yb) + n0, int(x0) - 2 : int(x1) + 3].max(2).min(0)
    i = np.where(d > 120)[0]
    if not len(i):
        return []
    return [
        q.mean() + int(x0) - 2 for q in np.split(i, np.where(np.diff(i) > 2)[0] + 1)
    ]


def ungrid(a, fr, xcal):
    """replace dashed grid lines (drawn over the data) by linear interpolation between the clean neighbours"""
    a = a.copy()
    x0, x1, y0, y1 = fr
    c = [
        (np.log10(m * 10.0**d) - xcal[1]) / xcal[0]
        for d in (-2, -1, 0, 1, 2)
        for m in range(1, 10)
    ]
    hs = [c for c in np.linspace(y0, y1, 9)[1:-1]]
    for h in hs:
        lo, hi = int(np.floor(h - 2.5)), int(np.ceil(h + 2.5))
        w = (np.arange(lo, hi + 1) - lo) / (hi - lo)
        X = slice(int(x0), int(x1) + 1)
        a[lo : hi + 1, X] = (
            a[lo, X][None] * (1 - w)[:, None, None] + a[hi, X][None] * w[:, None, None]
        )
    m = np.zeros(a.shape[1], bool)
    for q in c:
        if x0 < q < x1:
            m[int(np.floor(q - 1.7)) : int(np.ceil(q + 1.7)) + 1] = True
    return a, m


def read(a, fr, cbx, xcal, dbtop, dbbot, cbmax=30.0, white0=247):
    x0, x1, y0, y1 = fr
    cy = np.arange(int(y0) + 2, int(y1) - 1)
    cb = np.median(a[cy][:, cbx[0] : cbx[1]], 1)
    pv = np.interp(cy, [y0, y1], [cbmax, 0])
    ys = np.arange(int(np.ceil(y0)) + 3, int(y1) - 3)
    xs = np.arange(int(np.ceil(x0)) + 2, int(x1) - 1)
    q = a[ys][:, xs]
    f = q.reshape(-1, 3)
    pr = np.empty(len(f))
    e = np.empty(len(f))
    cu, ix = np.unique(f.astype(int), axis=0, return_inverse=True)
    dd = np.sqrt(((cu[:, None].astype(float) - cb[None]) ** 2).sum(2))
    k = dd.argmin(1)
    pr = pv[k][ix.ravel()].reshape(q.shape[:2])
    e = dd.min(1)[ix.ravel()].reshape(q.shape[:2])
    white = q.min(2) > white0
    pr[white] = 0
    bad = e > 45
    pr[bad] = np.nan
    db = np.interp(ys, [y0, y1], [dbtop, dbbot])
    T = 10 ** np.polyval(xcal, xs)
    return T, db, pr, q


def curves(T, db, pr, lo, hi, mincol=40.0):
    keep = (db > lo) & (db < hi)
    r = []
    step = abs(db[1] - db[0])
    for j, t in enumerate(T):
        p = pr[keep, j].copy()
        d = db[keep]
        n = np.isnan(p)
        if n.mean() > 0.15:
            continue
        p[n] = (
            np.interp(d[n][::-1], d[~n][::-1], p[~n][::-1])[::-1] if (~n).any() else 0
        )
        s = p.sum() * step
        if s < mincol:
            continue  # a full column adds up to about 100 %
        c = np.cumsum(p[::-1]) / p.sum()
        r.append((t, s, *[np.interp(q, c, d[::-1]) for q in (0.05, 0.5, 0.95)]))
    return np.array(r)


def smooth(r, n=8):
    b = np.round(np.log2(r[:, 0]) * n)
    o = np.array([[2 ** (k / n), *np.median(r[b == k, 1:], 0)] for k in np.unique(b)])
    ok = np.ones(
        len(o), bool
    )  # drop isolated spikes left by grid lines: >4 dB off on the same side of both neighbours
    for i in range(1, len(o) - 1):
        a, b2 = (
            o[i, 2:] - np.median(o[max(0, i - 3) : i, 2:], 0),
            o[i, 2:] - np.median(o[i + 1 : i + 4, 2:], 0),
        )
        ok[i] = not ((a * b2 > 0) & (np.minimum(abs(a), abs(b2)) > 4)).any()
    o = o[ok]
    ok = np.ones(len(o), bool)
    for i in range(1, len(o) - 1):
        a, b2 = o[i, 2:] - o[i - 1, 2:], o[i, 2:] - o[i + 1, 2:]
        ok[i] = not ((a * b2 > 0) & (np.minimum(abs(a), abs(b2)) > 4)).any()
    return o[ok]


def write(name, r):
    rows = []
    for t, s, a, m, b in r:
        fl = "narrow_instrument_floor" if b - a < 4.5 else ""
        rows += [
            (1 / t, t, v, n, fl) for v, n in ((a, "p05"), (m, "median"), (b, "p95"))
        ]
    pd.DataFrame(
        rows, columns=["frequency_hz", "period_s", "level_db", "statistic", "flag"]
    ).round(5).to_csv(f"{P}/digitized/{name}.csv", index=False)


if __name__ == "__main__":
    out = {}
    a = rgb(I + "/ssA4-000.png")
    for k, fr in F.items():
        if k.startswith("JOT") or k == "CHARL":
            continue
        x0, x1, y0, y1 = fr
        tk = np.array(ticks(a, x0, x1, y1, 6))
        xc = np.polyfit([79.5 + x0 - 79, 296 + x0 - 79, 512.5 + x0 - 79], [-2, 0, 2], 1)
        near = np.abs(10 ** (np.polyval(xc, tk) - np.round(np.polyval(xc, tk))) - 1)
        if k == "BRIAN":
            print("ticks at periods", np.round(10 ** np.polyval(xc, tk), 3)[:40])
        T, db, pr, _ = read(a, fr, (int(x1) + 32, int(x1) + 42), xc, 100, -200)
        gl = np.array(
            [
                (np.log10(m * 10.0**d) - xc[1]) / xc[0]
                for d in (-2, -1, 0, 1, 2)
                for m in range(1, 10)
            ]
        )
        px = (np.log10(T) - xc[1]) / xc[0]
        ok = np.abs(px[:, None] - gl[None]).min(1) > 0.8
        r = curves(T[ok], db, pr[:, ok], -70, 90)
        s = smooth(r)
        out[k] = s
        write("SEASEIS_" + k, s)
        i = lambda t: np.round(s[np.argmin(abs(np.log(s[:, 0] / t)))][1:], 1)
        print(
            k,
            "column sum",
            np.round(np.percentile(r[:, 1], [5, 50, 95])),
            "5s",
            i(5),
            "100s",
            i(100),
            "n",
            len(s),
        )
    for fn, ks in (("jotr-000.jpg", range(1, 8)), ("jotr-001.jpg", range(8, 16))):
        a = rgb(I + "/" + fn)
        for n in ks:
            k = "JOT%02d" % n
            x0, x1, y0, y1 = F[k]
            tk = np.array(ticks(a, x0, x1, y1, 9))
            xc = np.polyfit([2110, 2215.5, 2321, 2426.5], [-1, 0, 1, 2], 1)
            if n in (1, 8):
                print("ticks", np.round(tk, 1), np.round(10 ** np.polyval(xc, tk), 3))
            b, m = ungrid(a, F[k], xc)
            T, db, pr, _ = read(b, F[k], (2484, 2498), xc, 100, -100, white0=240)
            ok = ~m[np.round((np.log10(T) - xc[1]) / xc[0]).astype(int)]
            r = curves(T[ok], db, pr[:, ok], -60, 60)
            s = smooth(r)
            out[k] = s
            write("JOTUL_" + k, s)
            i = lambda t: np.round(s[np.argmin(abs(np.log(s[:, 0] / t)))][1:], 1)
            print(
                k,
                "column sum",
                np.round(np.percentile(r[:, 1], [5, 50, 95])),
                "5s",
                i(5),
                "100s",
                i(100),
                "n",
                len(s),
            )
