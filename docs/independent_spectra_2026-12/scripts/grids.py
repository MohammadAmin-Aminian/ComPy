"""PPSD grids for data sets of stage 2 (Tristan, ALOHA, SEA-SEIS, Jotul, Iroise, WKER-3). usage: grids.py <scratch> <project>"""

import sys, glob, os, re, json, numpy as np, importlib.util as u

S, P = sys.argv[1:3]
e = np.arange(-100, 101, 1.0)
mid = (e[1:] + e[:-1]) / 2


def load(n, argv):
    old = sys.argv
    sys.argv = ["x"] + argv
    s = u.spec_from_file_location(n, f"{P}/scripts/{n}.py")
    m = u.module_from_spec(s)
    s.loader.exec_module(m)
    sys.argv = old
    return m


def save(n, T, H, w):
    k = np.where(H.sum(1) > 0)[0]
    H = H[k[0] : k[-1] + 1]
    np.savez_compressed(
        f"{P}/grids/{n}.npz",
        period=np.array(T),
        db=mid[k[0] : k[-1] + 1],
        prob=H,
        windows=w,
    )


def samples(n, T, rows, w):
    save(
        n,
        T,
        np.array(
            [
                np.histogram(r[np.isfinite(r)], e)[0]
                / max(1, np.isfinite(r).sum())
                * 100
                for r in rows
            ]
        ).T,
        w,
    )


part = sys.argv[3]
if part == "tdc":
    for f in sorted(glob.glob(S + "/tdc/x/*.npz")):
        d = np.load(f, allow_pickle=False)
        k = os.path.basename(f).split("_")[1]
        b = d["_binned_psds"].astype(float)
        T = d["_period_binning"][2]
        sr = float(d["sampling_rate"])
        m = (T >= 3.5 / sr) & (T <= float(d["_nfft"]) / sr / 2)
        b[b < -150] = np.nan
        b = b[np.isfinite(b[:, m]).all(1)]
        if len(b) >= 500:
            samples("TRISTAN_" + k, T[m], b[:, m].T, len(b))
if part == "aco":
    import scipy.io as sio

    A = load("aloha_archive", [])
    d = sio.loadmat(glob.glob(S + "/aco/x/**/*8_24_10.mat", recursive=True)[0])
    f = d["F"].ravel().astype(float)
    X = d["PSDmean"].astype(float)
    ok = np.isfinite(X).all(1) & (X > 0).all(1)
    X = X[ok] / A.resp(f)
    b = np.round(np.log10(f) * 24)
    q = np.unique(b)
    samples(
        "ALOHA_ACO",
        [1 / f[b == k].mean() for k in q],
        [10 * np.log10(np.median(X[:, b == k], 1)) for k in q],
        int(ok.sum()),
    )
if part == "col":
    I = S + "/papers2/img"
    C = load("ppsd_colours", [I, P + "/scripts/frames.json", P])
    F = C.F

    def fold(n, T, db, pr):
        c = np.round(np.log2(T) * 8)
        q = np.unique(c)
        H = np.zeros((200, len(q)))
        keep = np.ones(len(q), bool)
        for j, k in enumerate(q):
            z = pr[:, c == k]
            g = np.isnan(z).mean(0) < 0.15
            z = z[:, g]
            if not z.shape[1]:
                keep[j] = False
                continue
            z = np.nanmean(z, 1)
            z = np.nan_to_num(z)
            h = np.histogram(db, e, weights=z)[0]
            s = h.sum()
            keep[j] = s > 0
            H[:, j] = h / s * 100 if s else 0
        save(n, 2 ** (q[keep] / 8), H[:, keep], 0)

    def find(n):
        return [x for x in glob.glob(S + "/**/" + n, recursive=True)][0]

    a = C.rgb(find("ssA4-000.png"))
    for k, fr in F.items():
        if k.startswith("JOT") or k == "CHARL":
            continue
        x0, x1, y0, y1 = fr
        xc = np.polyfit([79.5 + x0 - 79, 296 + x0 - 79, 512.5 + x0 - 79], [-2, 0, 2], 1)
        T, db, pr, _ = C.read(a, fr, (int(x1) + 32, int(x1) + 42), xc, 100, -200)
        gl = np.array(
            [
                (np.log10(m * 10.0**d) - xc[1]) / xc[0]
                for d in (-2, -1, 0, 1, 2)
                for m in range(1, 10)
            ]
        )
        px = (np.log10(T) - xc[1]) / xc[0]
        ok = np.abs(px[:, None] - gl[None]).min(1) > 0.8
        w = (db > -70) & (db < 90)
        fold("SEASEIS_" + k, T[ok], db[w], pr[w][:, ok])
    for fn, ks in (("jotr-000.jpg", range(1, 8)), ("jotr-001.jpg", range(8, 16))):
        a = C.rgb(find(fn))
        for n in ks:
            k = "JOT%02d" % n
            xc = np.polyfit([2110, 2215.5, 2321, 2426.5], [-1, 0, 1, 2], 1)
            b, m = C.ungrid(a, F[k], xc)
            T, db, pr, _ = C.read(b, F[k], (2484, 2498), xc, 100, -100, white0=240)
            ok = ~m[np.round((np.log10(T) - xc[1]) / xc[0]).astype(int)]
            w = (db > -60) & (db < 60)
            fold("JOTUL_" + k, T[ok], db[w], pr[w][:, ok])
if part == "spec":
    import cv2

    rgb = lambda f: cv2.imread(f)[:, :, ::-1].astype(float)

    def spec(n, a, x0, x1, yt, fr, cbx, cby, cbv, off):
        y = np.arange(int(min(cby)) + 1, int(max(cby)))
        c = np.median(a[y][:, cbx[0] : cbx[1]], 1)
        v = np.interp(y, cby, cbv)
        R = []
        T = []
        for f in fr:
            q = a[int(round(np.interp(f, yt[1], yt[0]))), x0:x1]
            D = np.sqrt(((q[:, None] - c[None]) ** 2).sum(2))
            L = v[D.argmin(1)] + off
            ok = D.min(1) < 40
            if ok.mean() >= 0.6:
                L[~ok] = np.nan
                R.append(L)
                T.append(1 / f)
        samples(n, T, R, 0)

    I = glob.glob(S + "/**/k/ar-001.png", recursive=True)[0][:-10]
    spec(
        "IROISE_SBE26",
        rgb(I + "ar-001.png"),
        90,
        672,
        ([666, 586, 505, 423.5, 342, 261], [0, 0.1, 0.2, 0.3, 0.4, 0.5]),
        np.geomspace(0.02, 0.42, 34),
        (712, 736),
        [258, 665],
        [0, -70],
        80.05,
    )
    spec(
        "WKER3",
        rgb(I + "ar-008.png"),
        112,
        1290,
        ([616, 494.4, 372.8, 251.2, 129.6, 8], [0, 0.2, 0.4, 0.6, 0.8, 1]),
        np.geomspace(0.03, 0.97, 36),
        (1346, 1366),
        [8, 616],
        [90, 10],
        0,
    )
