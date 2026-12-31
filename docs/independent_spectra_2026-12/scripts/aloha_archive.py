"""ALOHA Cabled Observatory hourly spectra (SEANOE 92104) -> 5/50/95 %. Response: port of the authors' ACOHYDRORESP_12_10_08.m (digital units^2 per Pa^2).
usage: aloha_archive.py <ALOHAdata_8_24_10.mat> <project>"""

import sys, numpy as np, pandas as pd, scipy.io as sio


def resp(f):
    s = 2j * np.pi * f
    Kh, Kp, o1, o2, o3, on, K, z1 = (
        0.000251,
        11.0,
        0.8929,
        0.0106,
        0.0106,
        0.0975,
        0.8695,
        0.021,
    )
    G = Kh * Kp * s * (s + z1) / (s**2 + s * (o1 - o1 * K + o2 + o3) + on**2)
    b = 0.5

    def tw(f0, k):
        u = f0 / f - f / f0
        return (u + 1j * (b + b / k - 1)) / (u + 1j * (b + b / k + 1 / k + 1 / b))

    return (
        abs(
            G
            * 3
            * tw(0.20, 0.70)
            * tw(0.42, 0.6)
            * 2
            / (1 + 1j / (f * 2 * np.pi * 10000 * 0.001))
            * (1 / (1 + 1j * f / 40000))
            * 2**24
            / 5.65
        )
        ** 2
    )


if __name__ == "__main__":
    d = sio.loadmat(sys.argv[1])
    P = sys.argv[2]
    f = d["F"].ravel().astype(float)
    X = d["PSDmean"].astype(float)
    t = d["Days"].ravel()
    ok = np.isfinite(X).all(1) & (X > 0).all(1)
    X = X[ok] / resp(f)
    t = t[ok]
    print("hours", ok.sum(), "of", len(ok), "f", f[0], f[-1])
    y07 = t < 733408  # 1 Jan 2008
    r = pd.read_csv(P + "/digitized/ALOHA_ACO_fig.csv")
    m = 10 * np.log10(X[y07].mean(0))
    q = np.interp(r.frequency_hz, f, m) - r.level_db
    print(
        "2007 mean minus Ardhuin Fig 8a (dB):",
        dict(zip(r.frequency_hz.round(2)[::5], q.round(1)[::5])),
        "median %.2f, 90 %% within %.1f" % (q.median(), q.abs().quantile(0.9)),
    )
    b = np.round(np.log10(f) * 24)
    R = []
    for k in np.unique(b):
        L = 10 * np.log10(np.median(X[:, b == k], 1))
        fc = 10 ** np.log10(f[b == k]).mean()
        for p, n in ((5, "p05"), (50, "median"), (95, "p95")):
            R.append(
                (
                    fc,
                    1 / fc,
                    np.percentile(L, p),
                    n,
                    "uncertain_response" if fc < 0.04 else "",
                )
            )
    D = pd.DataFrame(
        R, columns=["frequency_hz", "period_s", "level_db", "statistic", "flag"]
    )
    D.round(5).to_csv(P + "/digitized/ALOHA_ACO.csv", index=False)
    g = D[D.statistic == "median"]
    print(g.iloc[::8][["period_s", "level_db", "flag"]].round(2).to_string(index=False))
