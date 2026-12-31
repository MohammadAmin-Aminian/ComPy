"""Webb et al. 1991 Pacific and Atlantic spectra, as reprinted in Crawford & Singh, SINDRI report 2006, Fig. 1. usage: webb91.py <image> <project> <check png>"""

import sys, cv2, numpy as np, pandas as pd

im = cv2.imread(sys.argv[1])
P = sys.argv[2]
g = im.min(2) < 110
X = np.polyfit([206, 393, 579.5, 766, 954], [-3, -2, -1, 0, 1], 1)
Y = np.polyfit(
    [79.5, 186.5, 292, 398, 504.5, 610.5, 716, 823, 932],
    [6, 5, 4, 3, 2, 1, 0, -1, -2],
    1,
)
print(
    "axis residual (decades)",
    np.abs(np.polyval(X, [206, 393, 579.5, 766, 954]) - [-3, -2, -1, 0, 1])
    .max()
    .round(4),
    np.abs(
        np.polyval(Y, [79.5, 186.5, 292, 398, 504.5, 610.5, 716, 823, 932])
        - np.arange(6, -3, -1)
    )
    .max()
    .round(4),
)
g[:, :135] = False
g[:, 930:] = False
g[:32] = False
g[912:] = False
g[285:315, 695:808] = False
g[685:716, 780:920] = False


def runs(v):
    i = np.where(v)[0]
    return [q for q in np.split(i, np.where(np.diff(i) > 1)[0] + 1)] if len(i) else []


x = lambda f: (np.log10(f) - X[1]) / X[0]
y = lambda p: (np.log10(p) - Y[1]) / Y[0]
pac = []
atl = []
for c in range(int(x(0.0005)), int(x(0.0132))):
    r = [q for q in runs(g[:, c])]
    if not r:
        continue
    pac.append((c, r[0].mean()))
    if len(r) > 1 and c >= x(0.001):
        atl.append((c, r[-1].mean()))
for row in range(
    int(y(2500)), int(y(2.0))
):  # steep falls: left line Pacific, right line Atlantic
    r = runs(g[row, int(x(0.0125)) : int(x(0.0325))])
    if len(r) >= 2:
        pac.append((int(x(0.0125)) + r[0].mean(), row))
        atl.append((int(x(0.0125)) + r[-1].mean(), row))
for c in range(int(x(0.0325)), int(x(0.068))):
    r = runs(g[int(y(8)) :, c])
    if r:
        z = np.concatenate(r).mean() + int(y(8))
        pac.append((c, z))
        atl.append((c, z))
for c in range(int(x(0.074)), int(x(0.092))):
    r = runs(g[int(y(30)) :, c])
    if len(r) > 1:
        atl.append((c, int(y(30)) + r[0].mean()))
        pac.append((c, int(y(30)) + r[-1].mean()))
for row in range(int(y(8000)), int(y(5))):
    r = runs(g[row, int(x(0.094)) : int(x(0.16))])
    if r:
        pac.append((int(x(0.094)) + r[0].mean(), row))
    if len(r) > 1 and row > y(400):
        atl.append((int(x(0.094)) + r[-1].mean(), row))
for c in range(int(x(0.15)), int(x(1.0))):
    r = runs(g[:, c])
    s = [r[0]] if r else []
    for q in r[1:]:
        if q[0] - s[-1][-1] > 12:
            break
        s.append(q)
    top = np.concatenate(s) if s else []
    if len(top):
        pac.append((c, (top.min() + top.max()) / 2))
    rest = [q for q in r if len(top) and q[0] > top.max() + 8 and len(q) > 2]
    if rest:
        z = np.concatenate(rest)
        atl.append((c, (z.min() + z.max()) / 2))
for c in range(int(x(1.03)), int(x(2.0))):
    r = runs(g[:, c])
    if r:
        z = np.concatenate([q for q in r if len(q) > 2] or r)
        atl.append((c, (z.min() + z.max()) / 2))
ov = cv2.resize(im, None, fx=1, fy=1)
for n, p, col in (("PACIFIC", pac, (0, 0, 255)), ("ATLANTIC", atl, (255, 80, 0))):
    p = np.array(p)
    f = 10 ** np.polyval(X, p[:, 0])
    L = 10 * np.polyval(Y, p[:, 1])
    b = np.round(np.log2(f) * 8)
    R = [(2 ** (k / 8), L[b == k].mean()) for k in np.unique(b)]
    pd.DataFrame(
        [
            (f_, 1 / f_, l, "mean", "joint_line" if 0.0325 < f_ < 0.068 else "")
            for f_, l in R
        ],
        columns=["frequency_hz", "period_s", "level_db", "statistic", "flag"],
    ).round(5).to_csv(f"{P}/digitized/WEBB91_{n}.csv", index=False)
    q = [(int(x(f_)), int(y(10 ** (l / 10)))) for f_, l in R]
    [cv2.circle(ov, t, 5, col, 2) for t in q]
    print(n, len(R), [(round(1 / a), round(l, 1)) for a, l in R[::7]])
cv2.imwrite(sys.argv[3], ov)
