"""Draw the digitised curves back on the source figures. usage: python check_overlay.py <scratch dir> <project dir>"""

import sys, numpy as np, pandas as pd, matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt, cv2, pymupdf

S, P = sys.argv[1:3]
im = lambda f: cv2.imread(f)[:, :, ::-1]
R = lambda n: pd.read_csv(f"{P}/digitized/{n}.csv")
pg = pymupdf.open(f"{S}/papers/mermaid2022.pdf")[7]
z = 4
pm = pg.get_pixmap(matrix=pymupdf.Matrix(z, z))
m = np.frombuffer(pm.samples, np.uint8).reshape(pm.h, pm.w, pm.n)[:, :, :3]
mu = im(f"{S}/pmc/PMC7854736/img/main-000.png")[40:640, 1080:2012]
mr = im(f"{S}/pmc/PMC7854736/img/sup-005.png")
fig, ax = plt.subplots(2, 2, figsize=(15, 11))
for a, n, y60, ym in (
    (ax[0, 0], "2018-11", 80.75, 226.55),
    (ax[0, 1], "2019-02", 247.06, 392.87),
):
    a.imshow(m)
    a.set_xlim(85 * z, 275 * z)
    a.set_ylim((ym + 10) * z, (y60 - 10) * z)
    for s, d in R("02_MERMAID_P0023_" + n).groupby("statistic"):
        a.plot(
            (94.08 + 73.53 * (np.log10(d.frequency_hz) + 2)) * z,
            (y60 + (60 - d.level_db) * (ym - y60) / 120) * z,
            "-",
            color="lime",
            lw=1,
        )


def lp(a, i, n, xx, yy):
    d = R(n)
    a.imshow(i)
    a.plot(
        np.interp(np.log10(d.frequency_hz), *xx),
        np.interp(d.level_db, *yy),
        "o-",
        color="magenta",
        ms=4,
        lw=1,
    )


lp(ax[1, 0], mu, "03_MUROTO_OBS51", ([-3, 2], [138, 635]), ([-80, 100], [517, 20]))
ax[1, 0].set_xlim(300, 520)
ax[1, 0].set_ylim(420, 180)
lp(ax[1, 1], mr, "04_DONET_MRA04", ([-2, 2], [1557, 2154.5]), ([-80, 60], [711, 113.5]))
ax[1, 1].set_xlim(1540, 2170)
ax[1, 1].set_ylim(720, 100)
plt.tight_layout()
plt.savefig(f"{P}/figures/check_overlay.png", dpi=110)
