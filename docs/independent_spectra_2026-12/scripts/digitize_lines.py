"""Stage 2: line plots and spectrograms. usage: digitize_lines.py <folder with PDFs and img/k> <project dir>"""

import sys, warnings, cv2, numpy as np, pandas as pd

warnings.filterwarnings("ignore")
import pymupdf

S, P = sys.argv[1:3]
rgb = lambda f: cv2.imread(f)[:, :, ::-1].astype(float)


def save(n, rows):
    d = pd.DataFrame(rows, columns=["frequency_hz", "level_db", "statistic", "flag"])
    d.insert(1, "period_s", 1 / d.frequency_hz)
    d.round(5).to_csv(f"{P}/digitized/{n}.csv", index=False)
    print(n, len(d))


def fit(px, v, name):
    c = np.polyfit(px, v, 1)
    print("  axis", name, "max residual %.4f" % np.abs(np.polyval(c, px) - v).max())
    return c


def smooth(f, L, n=24):
    """power mean in 1/24-decade boxes: evens out one-pixel zigzags of the scanned line"""
    b = np.round(np.log10(f) * n)
    return [
        (10 ** (k / n), 10 * np.log10(np.mean(10 ** (L[b == k] / 10))))
        for k in np.unique(b)
    ]


near = lambda a, c, t: np.sqrt(((a - np.array(c)) ** 2).sum(2)) < t


def trace(m, ys):
    o = []
    for j in range(m.shape[1]):
        i = np.where(m[:, j])[0]
        o.append((ys[i].min() + ys[i].max()) / 2 if len(i) else np.nan)
    return np.array(o)


# --- Faroes, SINDRI report Fig. 4 right
a = rgb(S + "/img/k/far8-000.png")
fx = fit(
    np.array([117.5, 310, 502.5, 637]) + 640, [-3, -2, -1, np.log10(0.5)], "Faroes x"
)
fy = fit(np.array([22, 151.7, 282, 412]), [60, 40, 20, 0], "Faroes y dB")
xs = np.arange(640 + 119, 640 + 636)
ys = np.arange(24, 475)
b = a[ys][:, xs]
R, G, B = b[..., 0], b[..., 1], b[..., 2]
for n, m in (
    ("FR1", (B > R + 45) & (B > G + 45)),
    ("FR6", (R > G + 90) & (R > B + 90)),
    ("FR4", (G > R + 50) & (G > B + 35)),
):
    t = trace(m, ys)
    ok = np.isfinite(t)
    f = 10 ** np.polyval(fx, xs[ok])
    L = np.polyval(fy, t[ok])
    save("FAROES_" + n, [(x, l, "mean", "") for x, l in smooth(f, L)])
# --- Webb & Constable 1986 Fig. 3 (scan, 300 dpi crop)
a = rgb(S + "/img/web.png")
d = a.max(2) < 128
wx = fit([360, 525, 693], [-3, -2, -1], "Webb x")
wy = fit([24, 189, 354, 519, 685, 850], [50, 40, 30, 20, 10, 0], "Webb y dB")
xs = np.arange(368, 819)
top, bot = [], []
for x in xs:
    i = np.where(d[28:828, x])[0] + 28
    g = np.split(i, np.where(np.diff(i) > 1)[0] + 1) if len(i) else []
    f = 10 ** np.polyval(wx, x)
    if not g:
        continue
    if f > 0.105:
        v = np.polyval(wy, (i.min() + i.max()) / 2)
        top.append((f, v))
        bot.append((f, v)) if f < 0.4 else None
    else:
        top.append(
            (f, np.polyval(wy, g[0].mean() if len(g[0]) < 12 else np.median(g[0])))
        )
        if len(g) > 1:
            bot.append((f, np.polyval(wy, g[-1].mean())))
for n, r in (("NORTH", top), ("SOUTH", bot)):
    r = np.array(r)
    save("WEBB86_" + n, [(x, l, "mean", "") for x, l in smooth(r[:, 0], r[:, 1])])
# --- ALOHA, Ardhuin 2013 Fig. 8a orange 'Observed'
a = rgb(S + "/img/k/ar-003.png")
ax = fit(
    [106.5, 217, 328, 438.5, 549, 659.5, 770, 880.5],
    [0, 0.2, 0.4, 0.6, 0.8, 1, 1.2, 1.4],
    "ALOHA x",
)
ay = fit(
    [10.5, 88, 165.6, 243.4, 321, 398.6, 476.2, 863.7],
    [40, 30, 20, 10, 0, -10, -20, -70],
    "ALOHA y",
)
xs = np.arange(150, 878)
ys = np.arange(60, 420)
b = a[ys][:, xs]
m = near(b, a[578, 600], 45)
r = []
prev = None
for j, x in enumerate(xs):
    i = ys[m[:, j]]
    g = np.split(i, np.where(np.diff(i) > 2)[0] + 1) if len(i) else []
    g = [q for q in g if 3 <= len(q) <= 30]
    if not g:
        continue
    c = [q.mean() for q in g]
    k = int(np.argmin([abs(v - (prev if prev else 209)) for v in c]))
    if prev and abs(c[k] - prev) > 14:
        continue
    prev = c[k]
    r.append((np.polyval(ax, x), np.polyval(ay, c[k])))
r = np.array(r)
save("ALOHA_ACO_fig", [(x, l, "mean", "") for x, l in smooth(r[:, 0], r[:, 1], 40)])


# --- spectrograms
def spec(a, x0, x1, yt, fr, cbx, cby, cbv, off, bad):
    y = np.arange(int(min(cby)) + 1, int(max(cby)))
    c = np.median(a[y][:, cbx[0] : cbx[1]], 1)
    v = np.interp(y, cby, cbv)
    out = []
    for f in fr:
        q = a[int(round(np.interp(f, yt[1], yt[0]))), x0:x1]
        D = np.sqrt(((q[:, None] - c[None]) ** 2).sum(2))
        L = v[D.argmin(1)]
        ok = D.min(1) < 40
        L = L[ok]
        if ok.mean() < 0.6:
            continue
        for p, n in ((5, "p05"), (50, "median"), (95, "p95")):
            out.append((f, np.percentile(L, p) + off, n, bad(f)))
    return out


a = rgb(S + "/img/k/ar-001.png")
save(
    "IROISE_SBE26",
    spec(
        a,
        90,
        672,
        ([666, 586, 505, 423.5, 342, 261], [0, 0.1, 0.2, 0.3, 0.4, 0.5]),
        np.geomspace(0.02, 0.42, 34),
        (712, 736),
        [258, 665],
        [0, -70],
        80.05,
        lambda f: (
            "instrument_floor"
            if f > 0.3
            else "label_line"
            if abs(f - 0.143) < 0.005 or abs(f - 0.035) < 0.003
            else ""
        ),
    ),
)
a = rgb(S + "/img/k/ar-008.png")
save(
    "WKER3",
    spec(
        a,
        112,
        1290,
        ([616, 494.4, 372.8, 251.2, 129.6, 8], [0, 0.2, 0.4, 0.6, 0.8, 1]),
        np.geomspace(0.03, 0.97, 36),
        (1346, 1366),
        [8, 616],
        [90, 10],
        0,
        lambda f: (
            "mooring_motion" if f < 0.15 else "near_scale_floor" if f > 0.8 else ""
        ),
    ),
)
# --- IMS hydrophones, Lawrence 2004 Fig. 9 (vector)
pg = pymupdf.open(S + "/lawrence2004.pdf")[4]
names = {
    ((0, 1, 0), 1.19): "H01W",
    ((1, 0, 0), 0.6): "H08N",
    ((0, 0, 0.5), 0.6): "H08S",
    ((1, 0, 0), 1.79): "H03N",
    ((0, 0, 0.5), 1.79): "H03S",
}
got = {v: [] for v in names.values()}
for q in pg.get_drawings():
    if not q["color"] or q["rect"].y0 < 469.5:
        continue
    k = (tuple(round(c, 1) for c in q["color"]), round(q["width"], 2))
    if k in names and not (
        q["rect"].x0 > 200
        and q["rect"].y1 < 515
        and len(q["items"]) < 4
        and q["rect"].height < 1
    ):
        got[names[k]] += [
            (p.x, p.y) for it in q["items"] if it[0] == "l" for p in it[1:3]
        ]
for n, p in got.items():
    p = np.unique(np.array(p), axis=0)
    p = p[(p[:, 0] >= 75.4) & (p[:, 0] <= 259)]
    f = 10 ** ((p[:, 0] - 75.5) / (258.98 - 75.5) * 2)
    L = 110 - (p[:, 1] - 454.86) / (603.54 - 454.86) * 50 - 120
    print("  ", n, len(p), f.min(), f.max())
    save(
        "IMS_" + n, [(x, l, "yearly_mean", "unit_assumed") for x, l in smooth(f, L, 30)]
    )
# --- Arctic NRS-01, Fig. 6 medians
a = rgb(S + "/img/arc.png")
a = np.hstack([a])
full = rgb(S + "/img/k/arc-09.png")[270:900, 1130:2250]
nx = fit([386.5, 709.5], [0, 1], "Arctic x")
ny = fit(
    [33, 105.5, 177.5, 250, 322, 394, 466, 538],
    [130, 120, 110, 100, 90, 80, 70, 60],
    "Arctic y",
)
xs = np.arange(390, 1030)
ys = np.arange(100, 530)
b = full[ys][:, xs]
for n, c in (
    ("melt", (64, 224, 208)),
    ("low_ice", (240, 214, 220)),
    ("freeze_up", (128, 60, 150)),
    ("full_ice", (25, 25, 112)),
):
    m = near(b, c, 38)
    if n == "low_ice":
        dk = cv2.dilate((b.min(2) < 150).astype("u1"), np.ones((9, 5))) > 0
        m = near(b, c, 16) & ~dk
    m[np.ix_(ys < 245, xs > 690)] = False  # legend box
    t = trace(m, ys)
    ok = np.isfinite(t)
    f = 10 ** np.polyval(nx, xs[ok])
    L = np.polyval(ny, t[ok]) - 120
    ii = f < 100
    save(
        "ARCTIC_" + n,
        [
            (x, l, "median", "authors_doubt_level" if x < 10 else "")
            for x, l in smooth(f[ii], L[ii], 30)
        ],
    )
