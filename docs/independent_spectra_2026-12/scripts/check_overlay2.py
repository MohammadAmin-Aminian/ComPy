"""draw the read curves back on the source images. usage: check_overlay2.py <papers2 dir> <project>"""

import sys, json, cv2, numpy as np, pandas as pd

S, P = sys.argv[1:3]
F = json.load(open(S + "/frames.json"))
C = {"p05": (0, 140, 255), "median": (0, 0, 0), "p95": (0, 140, 255), "mean": (0, 0, 0)}


def pts(n):
    return pd.read_csv(f"{P}/digitized/{n}.csv")


def draw(a, n, fx, fy, k, col=None):
    d = pts(n)
    for s, g in d.groupby("statistic"):
        q = np.stack([fx(g), fy(g)], 1)
        q = q[np.isfinite(q).all(1)]
        for x, y in q:
            cv2.circle(
                a,
                (int(round(x * k)), int(round(y * k))),
                2 if k > 1 else 1,
                col or C.get(s, (0, 0, 0)),
                -1,
            )


def big(f, k):
    return cv2.resize(cv2.imread(f), None, fx=k, fy=k, interpolation=cv2.INTER_CUBIC)


k = 2
a = big(S + "/img/ssA4-000.png", k)
for n, (x0, x1, y0, y1) in F.items():
    if n.startswith("JOT") or n == "CHARL":
        continue
    draw(
        a,
        "SEASEIS_" + n,
        lambda g: x0 + 0.5 + (np.log10(g.period_s) + 2) * 108.25,
        lambda g: np.interp(-g.level_db, [-100, 200], [y0, y1]),
        k,
    )
cv2.imwrite(S + "/img/ov_ss.png", a)
for fn, rg in (("jotr-000.jpg", range(1, 8)), ("jotr-001.jpg", range(8, 16))):
    a = cv2.imread(S + "/img/" + fn)
    for i in rg:
        n = "JOT%02d" % i
        x0, x1, y0, y1 = F[n]
        draw(
            a,
            "JOTUL_" + n,
            lambda g: 2110 + (np.log10(g.period_s) + 1) * 105.5,
            lambda g: np.interp(-g.level_db, [-100, 100], [y0, y1]),
            1,
        )
    cv2.imwrite(S + "/img/ov_" + fn[:-4] + ".png", a[:, 1960:])
k = 2
a = big(S + "/img/k/far8-000.png", k)
for n in ("FR1", "FR6", "FR4"):
    draw(
        a,
        "FAROES_" + n,
        lambda g: (
            640
            + np.interp(
                np.log10(g.frequency_hz),
                [-3, -2, -1, np.log10(0.5)],
                [117.5, 310, 502.5, 637],
            )
        ),
        lambda g: np.interp(-g.level_db, [-60, 0], [22, 412]),
        k,
    )
o = [a[:, 1280:]]
a = cv2.imread(S + "/img/web.png")
for n, c in (("NORTH", (0, 0, 255)), ("SOUTH", (255, 120, 0))):
    draw(
        a,
        "WEBB86_" + n,
        lambda g: np.interp(
            np.log10(g.frequency_hz), [-3, -2, -1, -0.1], [360, 525, 693, 843]
        ),
        lambda g: np.interp(-g.level_db, [-50, 0], [24, 850]),
        1.0001,
        c,
    )
o.append(a)
a = cv2.imread(S + "/img/k/ar-003.png")
draw(
    a,
    "ALOHA_ACO_fig",
    lambda g: 106.5 + g.frequency_hz * 552.9,
    lambda g: np.interp(-g.level_db, [-40, 70], [10.5, 863.7]),
    1.0001,
)
o.append(a[:900])
a = cv2.imread(S + "/img/k/arc-09.png")[270:900, 1130:2250].copy()
for n in ("melt", "low_ice", "freeze_up", "full_ice"):
    draw(
        a,
        "ARCTIC_" + n,
        lambda g: 386.5 + 323 * np.log10(g.frequency_hz),
        lambda g: np.interp(-g.level_db - 120, [-130, -60], [33, 538]),
        1.0001,
        (0, 0, 255),
    )
o.append(a)
H = 1200
o = [
    cv2.resize(v, None, fx=H / v.shape[0], fy=H / v.shape[0])
    if v.shape[0] > v.shape[1] * 0.8
    else cv2.resize(v, None, fx=1300 / v.shape[1], fy=1300 / v.shape[1])
    for v in o
]
o = [
    np.vstack([v, np.full((max(H - v.shape[0], 0), v.shape[1], 3), 255, "u1")])
    for v in o
]
cv2.imwrite(S + "/img/ov_lines.png", np.hstack(o))
