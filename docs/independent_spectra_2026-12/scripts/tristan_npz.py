"""Tristan da Cunha hydrophone PPSDs (Zenodo 7239034, authors' ObsPy files) -> exact 5/50/95 % curves. usage: tristan_npz.py <npz dir> <project dir>"""

import sys, glob, os, numpy as np, pandas as pd

I, P = sys.argv[1:3]
for f in sorted(glob.glob(I + "/*.npz")):
    d = np.load(f, allow_pickle=False)
    k = os.path.basename(f).split("_")[1]
    b = d["_binned_psds"]
    T = d["_period_binning"][2]
    sr = float(d["sampling_rate"])
    tmax = float(d["_nfft"]) / sr / 2
    m = (T >= 3.5 / sr) & (T <= tmax)  # stay clear of the anti-alias filter
    b = b.astype(float)
    b[b < -150] = np.nan  # dead windows are stored as -3076 dB
    good = np.isfinite(b[:, m]).all(1)
    live = good.mean()
    b = b[good]
    if len(b) < 500:
        print(k, "SKIPPED, live windows", len(b))
        continue
    p = np.nanpercentile(b, [5, 50, 95], 0)
    rows = [
        (1 / T[i], T[i], p[j, i], n, "")
        for i in np.where(m)[0]
        for j, n in enumerate(("p05", "median", "p95"))
    ]
    pd.DataFrame(
        rows, columns=["frequency_hz", "period_s", "level_db", "statistic", "flag"]
    ).round(5).to_csv(f"{P}/digitized/TRISTAN_{k}.csv", index=False)
    g = lambda t: np.round(p[:, np.argmin(abs(np.log(T / t)))], 1)
    print(
        k,
        "live %.2f" % live,
        str(d["id"]),
        str(d["special_handling"]),
        "n",
        b.shape[0],
        "Tmax",
        tmax,
        "1s",
        g(1),
        "5s",
        g(5),
        "15s",
        g(15),
        "100s",
        g(100),
    )
