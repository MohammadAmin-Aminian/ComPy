"""check of the Marmara spectra by a second method, and flags of the gauge floor. usage: marmara_check.py <project> <raw folder>"""

import sys, glob, numpy as np, pandas as pd
import os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from models import anydepth

P, S = sys.argv[1:3]  # project, folder with the unpacked Marmara files
for d, n, h in (
    ("82525", "BPR1", 805),
    ("82526", "BPR2", 1225),
    ("82528", "BPR3", 1184),
    ("82530", "BPR4", 406),
):
    fs = sorted(glob.glob(f"{S}/{d}/**/*.csv", recursive=True))
    D = pd.read_csv(fs[len(fs) // 2], usecols=[0, 3], encoding="latin1")
    p = pd.to_numeric(D.iloc[:, 1], errors="coerce").values * 1e4
    p = p[np.isfinite(p)]
    md = np.median(p)
    p = p[abs(p - md) < 3e4]
    # independent: plain FFT over 6 h blocks, second difference-free, band averages in Pa^2; plus variance of band-passed series
    N = 4320
    X = np.array(
        [
            p[i : i + N]
            - np.polyval(np.polyfit(np.arange(N), p[i : i + N], 3), np.arange(N))
            for i in range(0, len(p) - N, N)
        ]
    )
    w = np.hanning(N)
    F = np.fft.rfft(X * w, axis=1)
    f = np.fft.rfftfreq(N, 5.0)
    psd = 2 * abs(F) ** 2 * 5 / (w**2).sum()
    b = lambda a, c: (
        10 * np.log10(np.median(psd[:, (1 / f >= a) & (1 / f <= c)].mean(1)))
    )
    with np.errstate(divide="ignore"):
        v = [round(b(*q), 1) for q in ((10, 14), (25, 35), (90, 110), (280, 350))]
    m = pd.read_csv(f"{P}/digitized/MARMARA_{n}.csv")
    m = m[m.statistic == "median"]
    g = [
        round(float(np.interp(np.log(t), np.log(m.period_s), m.level_db)), 1)
        for t in (12, 30, 100, 315)
    ]
    q = np.unique(np.abs(np.diff(p[:20000])))
    print(
        n,
        "direct FFT",
        v,
        "| Welch file",
        g,
        "| model low",
        anydepth(np.array([12.0, 30, 100, 315]), h, "lo").round(1),
        "high",
        anydepth(np.array([12.0, 30, 100, 315]), h, "hi").round(1),
        "| smallest pressure step Pa",
        q[q > 0][:2].round(3),
    )
    # flag the floor
    D = pd.read_csv(f"{P}/digitized/MARMARA_{n}.csv", keep_default_na=False)
    M = D[D.statistic == "median"].set_index("period_s").level_db
    fl = M[M.index < 20].median()
    lim = M.index[(M < fl + 3)].max()
    D.loc[D.period_s <= lim, "flag"] = "instrument_floor"
    D.to_csv(f"{P}/digitized/MARMARA_{n}.csv", index=False)
    print("   floor %.1f dB, flagged up to %.0f s" % (fl, lim))
for n in ("AZORES_WEST", "AZORES_EAST"):
    D = pd.read_csv(f"{P}/digitized/{n}.csv", keep_default_na=False)
    D["flag"] = "aliased_upper_limit"
    D.to_csv(f"{P}/digitized/{n}.csv", index=False)
