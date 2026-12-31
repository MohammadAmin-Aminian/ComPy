"""PPSDs from raw open pressure data of EarthScope, networks that are not among the gauges of the models.
usage: iris_ppsd.py <work dir with ch.txt> [NET.STA ...]
Per deployment: up to 5 stations spread over depth. Long periods: 8 blocks of 5 days (1 day if only a fast channel exists) spread evenly over the recording, 3 h windows. Short periods: 8 blocks of 3 h of the fastest channel, 1 h windows.
Welch, Hann, half overlap; response divided out at each frequency (counts -> Pa)."""

import sys, os, json, zlib, subprocess, collections, warnings, numpy as np

warnings.filterwarnings("ignore")
from multiprocessing import Pool
import obspy
from obspy import UTCDateTime as U

W = sys.argv[1]
D = "https://service.earthscope.org/fdsnws"
HELD = "1L 1T 2D 5F 7B 7D 7K 8F 8J OO XE XI XO YF YH YI YO YV Z3 ZM ZS ZU ZX ZZ DA Z4 Z5".split()
SKIP = {("YL", "2016"), ("YL", "2017"), ("YQ", "2015"), ("8I", "2022")}  # lakes, land
SKIPN = {
    "AU",
    "IM",
    "BK",
    "CI",
    "IU",
    "PB",
    "SB",
}  # IMS (sound channel), land barometers
BIN = 2 ** np.arange(-6, 9.51, 0.125)  # period bins, 1/8 octave


def stations():
    G = collections.defaultdict(lambda: collections.defaultdict(list))
    for l in open(W + "/ch.txt"):
        if l[0] == "#":
            continue
        r = l.rstrip("\n").split("|")
        try:
            z = float(r[6]) - float(r[7] or 0)
            la, lo, fs = float(r[4]), float(r[5]), float(r[14])
        except ValueError:
            continue
        if (
            r[0] in HELD
            or r[0] in SKIPN
            or z > -20
            or abs(la) + abs(lo) == 0
            or fs < 0.4
            or r[3][2] not in "HGO"
            or r[13].upper() != "PA"
        ):
            continue
        y = r[15][:4] if r[0][0] in "0123456789XYZ" else "perm"
        if (r[0], y) in SKIP:
            continue
        G[(r[0], y)][r[1]].append(
            dict(
                net=r[0],
                sta=r[1],
                loc=r[2],
                cha=r[3],
                lat=la,
                lon=lo,
                z=-z,
                fs=fs,
                t0=r[15],
                t1=r[16],
                sensor=r[10],
            )
        )
    return G


def pick(G):
    J = []
    for k, s in sorted(G.items()):
        q = sorted(s, key=lambda n: s[n][0]["z"])
        n = min(5, len(q))
        J += [
            (k, a, s[a])
            for a in dict.fromkeys(
                q[int(i)] for i in np.linspace(0, len(q) - 1, n).round()
            )
        ]
    return J


def curl(url, out, post=None):
    c = (
        ["curl", "-s", "--max-time", "170", "-o", out, "-w", "%{http_code}"]
        + (["--data-binary", "@" + post] if post else [])
        + [url]
    )
    return subprocess.run(c, capture_output=True, text=True).stdout


from concurrent.futures import ThreadPoolExecutor


def blocks(c, n, days):
    a = U(c["t0"])
    b = min(U(c["t1"]) if c["t1"] else U(2026, 12, 1), U(2026, 12, 1))
    L = b - a
    a += 0.03 * L
    b -= 0.03 * L
    days = min(days, (b - a) / 86400 / n)
    return [(a + (b - a - days * 86400) * (i / (n - 1)), days) for i in range(n)]


def psds(c, n, days, h, seg, tag):
    """n blocks spread evenly over the recording, cut into h-hour windows; list of (f, psd in Pa^2/Hz)"""
    base = f"{W}/raw/{c['net']}_{c['sta']}_{tag}"
    loc = c["loc"] or "--"
    B = blocks(c, n, days)
    q = f"net={c['net']}&sta={c['sta']}&loc={loc}&cha={c['cha']}"
    get = lambda i: curl(
        f"{D}/dataselect/1/query?{q}&starttime={B[i][0].strftime('%Y-%m-%dT%H:%M:%S')}&endtime={(B[i][0] + B[i][1] * 86400).strftime('%Y-%m-%dT%H:%M:%S')}",
        f"{base}_{i}.ms",
    )
    with ThreadPoolExecutor(2) as e:
        codes = list(e.map(get, range(n)))
    good = [i for i in range(n) if codes[i] == "200"]
    if good:
        curl(f"{D}/station/1/query?{q}&level=response", base + ".xml")
        inv = obspy.read_inventory(base + ".xml")
    R = []
    C = {}
    err = ""
    for i in range(n):
        fn = f"{base}_{i}.ms"
        if i in good:
            for x in obspy.read(fn):
                fs = x.stats.sampling_rate
                m = int(h * 3600 * fs)
                N = int(seg * fs)
                w = np.hanning(N)
                tt = np.arange(N)
                f = np.fft.rfftfreq(N, 1 / fs)[1:]
                key = (x.id, fs)
                try:
                    if key not in C:
                        C[key] = abs(
                            inv.get_response(
                                x.id, x.stats.starttime + 1
                            ).get_evalresp_response_for_frequencies(f, output="DEF")
                        )
                except Exception as e:
                    err = "response " + str(e)[:60]
                    continue
                H = C[key]
                ok = (f < 0.4 * fs) & (H > 0) & (f >= 4 / seg)
                for a in range(0, x.stats.npts - m + 1, m):
                    d = x.data[a : a + m].astype(float)
                    if np.ptp(d) == 0:
                        continue
                    S = np.array([d[k : k + N] for k in range(0, m - N + 1, N // 2)])
                    A = np.c_[np.ones(N), tt - tt.mean()]
                    S = S - (A @ np.linalg.lstsq(A, S.T, rcond=None)[0]).T
                    P = (
                        2
                        * (abs(np.fft.rfft(S * w, axis=1)) ** 2).mean(0)
                        / (fs * (w**2).sum())
                    )
                    R.append((f[ok], P[1:][ok] / H[ok] ** 2))
        if os.path.exists(fn):
            os.remove(fn)
    return R if R else (err or "http " + ",".join(sorted(set(codes))))


def binned(R):
    M = np.full((len(R), len(BIN)), np.nan)
    for i, (f, p) in enumerate(R):
        k = np.round(np.log2(1 / f) * 8).astype(int) + 48
        for j in np.unique(k):
            if 0 <= j < len(BIN):
                M[i, j] = 10 * np.log10(p[k == j].mean())
    return M


def one(a):
    k, s, C = a
    out = f"{W}/out/{k[0]}_{k[1]}_{s}"
    if os.path.exists(out + ".json"):
        return out
    dur = lambda c: (U(c["t1"]) if c["t1"] else U(2026, 12, 1)) - U(c["t0"])
    C = [
        max((c for c in C if c["cha"] == h), key=dur)
        for h in sorted({c["cha"] for c in C})
    ]  # longest epoch of each channel
    info = dict(
        net=k[0], year=k[1], sta=s, lat=C[0]["lat"], lon=C[0]["lon"], depth=C[0]["z"]
    )
    M = {}
    try:
        lo = (
            sorted([c for c in C if 0.4 <= c["fs"] <= 70], key=lambda c: c["fs"])[:1]
            or sorted(C, key=lambda c: c["fs"])[:1]
        )
        hi = sorted(
            [c for c in C if c["fs"] > lo[0]["fs"] * 1.5 and c["fs"] <= 250],
            key=lambda c: -c["fs"],
        )[:1]
        r = psds(
            lo[0],
            8,
            5 if lo[0]["fs"] < 5 else 1 if lo[0]["fs"] <= 70 else 0.26,
            3,
            2700,
            "L",
        )
        info["low"] = dict(
            cha=lo[0]["cha"],
            fs=lo[0]["fs"],
            sensor=lo[0]["sensor"],
            t0=lo[0]["t0"],
            t1=lo[0]["t1"],
            result=r if isinstance(r, str) else len(r),
        )
        if not isinstance(r, str) and r:
            M["L"] = binned(r)
        if hi:
            r = psds(hi[0], 8, 0.126, 1, 100, "H")
            info["high"] = dict(
                cha=hi[0]["cha"],
                fs=hi[0]["fs"],
                sensor=hi[0]["sensor"],
                result=r if isinstance(r, str) else len(r),
            )
            if not isinstance(r, str) and r:
                M["H"] = binned(r)
    except Exception as e:
        info["error"] = repr(e)[:200]
    np.savez_compressed(out + ".npz", period=BIN, **M)
    json.dump(info, open(out + ".json", "w"))
    return out


if __name__ == "__main__":
    J = pick(stations())
    sel = sys.argv[2:]
    if sel == ["list"]:
        print(len(J), "stations", len({j[0] for j in J}), "deployments")
        sys.exit()
    if sel:
        J = [
            (k, s, C)
            for k, q in stations().items()
            for s, C in q.items()
            if f"{k[0]}.{s}" in sel
        ]
    with Pool(4) as p:
        for o in p.imap_unordered(one, J):
            print(o, flush=True)
