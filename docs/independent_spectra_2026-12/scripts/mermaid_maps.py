"""MERMAID P0023 Fig. 6 (GJI 228, 193): 12 monthly heat maps -> count grids and 5/50/95 %. usage: mermaid_maps.py <pdf> <project>"""

import sys, numpy as np, pandas as pd, pymupdf, io
from PIL import Image

CAL = 20 * np.log10(
    1.494e5
)  # Fig. 6 is in counts^2/Hz; the paper gives 1.494e5 counts per Pa
P = sys.argv[2]
d = pymupdf.open(sys.argv[1])
p = d[6]
mon = [
    "2018-09",
    "2018-10",
    "2018-11",
    "2018-12",
    "2019-01",
    "2019-02",
    "2019-03",
    "2019-04",
    "2019-05",
    "2019-06",
    "2019-07",
    "2019-08",
]
big = [i for i in p.get_image_info(xrefs=True) if i["height"] > 400]
big.sort(key=lambda i: (round(i["bbox"][1] / 40), i["bbox"][0]))
bar = [i for i in p.get_image_info(xrefs=True) if i["height"] < 60]
im = lambda x: np.array(
    Image.open(io.BytesIO(d.extract_image(x)["image"])).convert("RGB")
).astype(float)
L = [
    (q, q["rect"])
    for q in p.get_drawings()
    if q["type"] == "s" and len(q["items"]) > 200
]
tot = []
for i, m in zip(big, mon):
    x0, y0, x1, y1 = i["bbox"]
    a = im(i["xref"])
    h, w = a.shape[:2]
    b = im(
        min(bar, key=lambda j: abs(j["bbox"][0] - x0) + abs(j["bbox"][1] - y1))["xref"]
    )
    cb = np.median(b[8:-8], 0)
    cb = cb[5:]
    v = np.linspace(0, 1, len(cb))  # relative counts, 0..max; column sums set the scale
    f = a.reshape(-1, 3)
    q = ((f[:, None] - cb[None, ::3]) ** 2).sum(2)
    k = q.argmin(1)
    r = (v[::3][k]).reshape(h, w)
    r[a.min(2) > 225] = 0
    n = r.sum(0)
    r = r / n * 100
    F = 10 ** (-2 + (np.arange(w) + 0.5) / w * np.log10(2000))
    db = 160 - (np.arange(h) + 0.5) / h * 140 - CAL
    dy = 140 / h
    # onto a common grid: 1/16 octave by 1 dB
    c = np.round(np.log2(1 / F) * 8)
    T = 2 ** (np.unique(c) / 8)
    e = np.arange(-90, 61, 1.0)
    H = np.zeros((150, len(T)))
    for j, u in enumerate(np.unique(c)):
        H[:, j] = np.histogram(db, e, weights=r[:, c == u].mean(1))[0]
    C = np.cumsum(r[::-1], 0) / 100
    q3 = np.array(
        [[np.interp(z, C[:, j], db[::-1]) for j in range(w)] for z in (0.05, 0.5, 0.95)]
    )
    # check with the authors' vector median and percentile lines
    own = []
    for s, rc in L:
        if rc.x0 > x0 - 2 and rc.x1 < x1 + 2 and rc.y0 > y0 - 2 and rc.y1 < y1 + 2:
            pts = np.array(
                [(o.x, o.y) for it in s["items"] if it[0] == "l" for o in it[1:3]]
            )
            pts = pts[np.argsort(pts[:, 0])]
            own.append(
                (
                    s["color"],
                    np.interp(
                        np.arange(w) / w * (x1 - x0) + x0,
                        pts[:, 0],
                        160 - CAL - (pts[:, 1] - y0) / (y1 - y0) * 140,
                    ),
                )
            )
    med = [o for c_, o in own if c_[1] < 0.5][0]
    wh = sorted([o for c_, o in own if c_[1] > 0.5], key=lambda o: -o.mean())
    s = slice(4, -4)
    e_ = [
        np.median(q3[1][s] - med[s]),
        np.percentile(abs(q3[1][s] - med[s]), 95),
        np.median(q3[2][s] - wh[0][s]),
        np.median(q3[0][s] - wh[1][s]),
    ]
    print(
        m,
        "mine minus authors: median %.2f (95%% within %.2f) p95 %.2f p05 %.2f"
        % tuple(e_),
    )
    rows = []
    for u in np.unique(c):
        t = 2 ** (u / 8)
        k = c == u
        fl = "" if t <= 10 else "beyond_sensor_band"
        fl = "antialias_filter" if 1 / t > 13 else fl
        rows += [
            (1 / t, t, o[k].mean(), n_, fl)
            for o, n_ in ((wh[1], "p05"), (med, "median"), (wh[0], "p95"))
        ]
    pd.DataFrame(
        rows, columns=["frequency_hz", "period_s", "level_db", "statistic", "flag"]
    ).round(5).to_csv(f"{P}/digitized/02_MERMAID_P0023_{m}.csv", index=False)
    np.savez_compressed(
        f"{P}/grids/02_MERMAID_P0023_{m}.npz",
        period=T,
        db=(e[1:] + e[:-1]) / 2,
        prob=H,
        windows=0,
    )
