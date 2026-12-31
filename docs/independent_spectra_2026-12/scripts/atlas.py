"""PDF atlas: map, overview, every PPSD, tables. usage: atlas.py <project> <folder with Natural Earth zips>"""

import sys, os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd, textwrap, matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt, shapefile
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.collections import PolyCollection
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import FuncFormatter
from models import *
from sites import catalogue
from compare2 import GOOD, FAILED, DOUBT

P, NE = sys.argv[1:3]
INK, SEC, GRID = "#191919", "#666666", "#e6e6e6"
W, H = 11.69, 8.27
plt.rcParams.update(
    {
        "font.size": 8,
        "font.family": "DejaVu Sans",
        "axes.edgecolor": "#9a9a9a",
        "text.color": INK,
        "axes.labelcolor": INK,
        "xtick.color": SEC,
        "ytick.color": SEC,
        "pdf.fonttype": 42,
        "axes.linewidth": 0.7,
    }
)
BLUE = LinearSegmentedColormap.from_list(
    "b", ["#ffffff", "#cce3fd", "#84b9f3", "#338ced", "#1757ac", "#0e3d7e"]
)
MOD = "#ec6a1f"
OC = {
    "Atlantic": "#257de0",
    "Pacific": "#00b894",
    "Arctic and Nordic Seas": "#f2a600",
    "Indian and Southern Oceans": "#ee7fac",
    "Sea of Marmara": "#6a4ce2",
}


def ocean(no, k=""):
    if no == 16:
        return k if k in OC else "Atlantic"
    if no == 14:
        return "Pacific" if k.startswith("H03") else "Indian and Southern Oceans"
    return {
        **{n: "Pacific" for n in (1, 2, 3, 4, 5, 10, 11)},
        **{n: "Atlantic" for n in (6, 8, 9, 12, 18)},
        7: "Arctic and Nordic Seas",
        15: "Arctic and Nordic Seas",
        13: "Indian and Southern Oceans",
        19: "Indian and Southern Oceans",
        20: "Indian and Southern Oceans",
        17: "Sea of Marmara",
    }[no]


cat = catalogue(P)
ST = pd.read_csv(P + "/stations.csv")
SU = pd.read_csv(P + "/digitized/summary.csv")
TT = np.geomspace(0.0212, 440, 500)
page = [0]


def new(pdf, title, sub=""):
    f = plt.figure(figsize=(W, H))
    page[0] += 1
    f.text(0.045, 0.955, title, fontsize=14, fontweight="bold")
    f.text(
        0.045,
        0.935,
        "\n".join(textwrap.fill(q, 178) for q in sub.split("\n")),
        fontsize=8.3,
        color=SEC,
        va="top",
    )
    f.text(0.955, 0.02, str(page[0]), ha="right", color=SEC)
    return f


def done(pdf, f):
    pdf.savefig(f)
    f.savefig(f"{P}/figures/atlas_pages/p{page[0]:02d}.png", dpi=110) if os.environ.get(
        "LOOK", "1"
    ) == "1" else None
    plt.close(f)


def land(a, r, box):
    s = shapefile.Reader(f"{NE}/{r}.zip")
    V = []
    for q in s.iterShapes():
        x0, y0, x1, y1 = q.bbox
        if x1 < box[0] or x0 > box[1] or y1 < box[2] or y0 > box[3]:
            continue
        pt = np.array(q.points)
        k = list(q.parts) + [len(pt)]
        for i, j in zip(k[:-1], k[1:]):
            part = pt[i:j]
            # points far outside the map only close the polygon: one in 20 is enough and keeps the PDF small
            m = max(box[1] - box[0], box[3] - box[2])
            out = (part < [box[0] - m, box[2] - m]) | (part > [box[1] + m, box[3] + m])
            keep = ~out.any(1) | (np.arange(len(part)) % 20 == 0)
            V.append(part[keep] if keep.sum() > 2 else part)
    a.add_collection(
        PolyCollection(V, facecolor="#e3e1da", edgecolor="#a8a59b", lw=0.4, zorder=1)
    )
    a.set_xlim(box[0], box[1])
    a.set_ylim(box[2], box[3])
    a.set_facecolor("#f6f9fc")
    a.grid(color="#dfe5ea", lw=0.5)
    a.set_axisbelow(True)
    a.tick_params(length=2, labelsize=6.8)


def badge(a, x, y, n, c, fs=8, tr=None):
    a.text(
        x,
        y,
        str(n),
        ha="center",
        va="center",
        fontsize=fs,
        fontweight="bold",
        color=INK,
        zorder=9,
        bbox=dict(boxstyle="circle,pad=0.22", fc="white", ec=c, lw=1.8),
        **({"transform": tr} if tr is not None else {}),
    )


APPROX = ST.position_from.str.contains("map|approximate|track|centre")


def dots(a, d, ms=5, **k):
    for i, r in d.iterrows():
        a.plot(
            r.longitude,
            r.latitude,
            "o",
            ms=ms,
            mfc="white" if APPROX[i] else OC[ocean(r.no, r.station)],
            mec=OC[ocean(r.no, r.station)],
            mew=1.2,
            zorder=5,
        )


def rd(f, st):
    d = pd.read_csv(f"{P}/digitized/{f}.csv", keep_default_na=False)
    d = d[d.statistic == st].sort_values("period_s")
    return d.period_s.values, d.level_db.astype(float).values, d.flag.isin(GOOD).values


def gap(t, y, ok, r=1.7):
    y = np.where(ok, y, np.nan)
    k = np.where(t[1:] / t[:-1] > r)[0] + 1
    return np.insert(t, k, np.sqrt(t[k] * t[k - 1])), np.insert(y, k, np.nan)


def axs(a, xl=True, yl=True, ylim=(-72, 82), fs=7):
    a.set_xscale("log")
    a.set_xlim(0.02, 1000)
    a.set_ylim(*ylim)
    a.grid(color=GRID, lw=0.5)
    a.set_axisbelow(True)
    a.set_xticks([0.1, 1, 10, 100, 1000])
    a.set_yticks(range(-60, 81, 20))
    a.minorticks_off()
    a.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    a.tick_params(length=2, labelsize=fs, pad=2)
    for s in ("top", "right"):
        a.spines[s].set_visible(False)
    if not xl:
        a.set_xticklabels([])
    if not yl:
        a.set_yticklabels([])


def model(a, h, **k):
    lo, hi = (
        (line(DEEP_LO, TT), line(DEEP_HI, TT))
        if h == "deep"
        else (anydepth(TT, h, "lo"), anydepth(TT, h, "hi"))
    )
    [a.plot(TT, v, color=MOD, lw=1.1, zorder=6, **k) for v in (lo, hi)]


def ppsd(a, name, h, title, sub="", grey=False, st="median"):
    g = f"{P}/grids/{name}.npz"
    if os.path.exists(g):
        d = np.load(g)
        T, db, pr = d["period"], d["db"], d["prob"]
        o = np.argsort(T)
        T, pr = T[o], pr[:, o]
        w = max(1, round(1 / np.diff(db)[0]))
        L = np.log(T)
        r = np.median(np.diff(L))
        if name[:7] in (
            "SEASEIS",
            "JOTUL_J",
        ):  # remove left-over grid-line pixels far outside the 5-95 % range
            for s_, sg in (("p05", -1), ("p95", 1)):
                t, y, _ = rd(name, s_)
                lim = np.interp(np.log(T), np.log(t), y)
                pr = np.where(sg * (db[:, None] - lim) > 10, 0, pr)
        E = []
        C = []
        for j in range(len(T)):
            l = r * 0.5 if j == 0 else min((L[j] - L[j - 1]) / 2, r)
            u = r * 0.5 if j == len(T) - 1 else min((L[j + 1] - L[j]) / 2, r)
            if E and L[j] - l > E[-1] + 1e-6:
                E.append(L[j] - l)
                C.append(np.zeros(len(db)))
            if not E:
                E = [L[j] - l]
            E.append(L[j] + u)
            C.append(pr[:, j])
        a.pcolormesh(
            np.exp(E),
            np.append(db - 0.5, db[-1] + 0.5),
            np.ma.masked_less(np.array(C).T, 0.25),
            cmap="Greys" if grey else BLUE,
            vmin=0,
            vmax=14,
            rasterized=True,
            zorder=2,
        )
    model(a, h)
    stats = pd.read_csv(
        f"{P}/digitized/{name}.csv", keep_default_na=False
    ).statistic.unique()
    for s, lw in ((st, 1.5),) if grey else (("p05", 0.7), ("p95", 0.7), (st, 1.5)):
        if s in stats:
            t, y, ok = rd(name, s)
            a.plot(
                *gap(t, y, np.ones(len(t), bool)),
                color=INK,
                lw=lw * 0.7,
                ls=(0, (2, 2)),
                zorder=7,
            )
            a.plot(*gap(t, y, ok), color=INK, lw=lw, zorder=8)
    a.set_title(
        title, fontsize=8.3, fontweight="bold", loc="left", pad=10.5 if sub else 3
    )
    a.annotate(
        sub,
        (0, 1),
        xytext=(0, 2.5),
        xycoords="axes fraction",
        textcoords="offset points",
        fontsize=6.6,
        color=SEC,
    )


KEY = "Blue: share of windows per dB (white 0, dark 14 % or more). Black: median, thin 5 and 95 %; dotted where not reliable. Orange: ComPy low and high limits at that depth."


def grid(pdf, title, items, nr, nc, sub=KEY, xlim=None, ylim=None, top=0.86, **kw):
    f = new(pdf, title, sub)
    gs = f.add_gridspec(
        nr,
        nc,
        left=0.055,
        right=0.985,
        top=top,
        bottom=0.065,
        hspace=0.42 if nr > 3 else 0.34,
        wspace=0.08,
    )
    for i, (name, h, t, s, g) in enumerate(items):
        a = f.add_subplot(gs[i // nc, i % nc])
        axs(a, xl=i >= len(items) - nc, yl=i % nc == 0, fs=6.5)
        ppsd(a, name, h, t, s, g, **kw)
        if xlim:
            a.set_xlim(*xlim)
            a.set_ylim(*ylim)
        if i % nc == 0:
            a.set_ylabel("dB re 1 Pa²/Hz", fontsize=6.8)
        if i >= len(items) - nc:
            a.set_xlabel("Period (s)", fontsize=6.8)
    done(pdf, f)


os.makedirs(P + "/figures/atlas_pages", exist_ok=True)
[
    os.remove(P + "/figures/atlas_pages/" + q)
    for q in os.listdir(P + "/figures/atlas_pages")
]
inside = lambda no, k: SU[(SU.no == no) & (SU.curve == k)].inside_pct.fillna(-1).iloc[0]
pos = lambda no, k: ST[(ST.no == no) & (ST.station == k)]


def lab(no, k):
    p = pos(no, k)
    return (
        f"{abs(p.latitude.iloc[0]):.2f}°{'N' if p.latitude.iloc[0] > 0 else 'S'} {abs(p.longitude.iloc[0]):.2f}°{'E' if p.longitude.iloc[0] > 0 else 'W'}"
        if len(p)
        else "position not found"
    )


used = [
    (no, k, f, h, st)
    for no, _, _, _, fs in cat
    for k, f, h, st in fs
    if k not in FAILED + DOUBT
]
GR = len(
    [
        1
        for no, _, _, _, fs in cat
        for q in fs
        if os.path.exists(f"{P}/grids/{q[1]}.npz")
    ]
)
INFO = pd.read_csv(P + "/sources.csv", keep_default_na=False)
ES = pd.read_csv(
    P + "/earthscope.csv",
    keep_default_na=False,
    dtype={"net": str, "year": str, "sta": str},
)
ES["days"] = (
    pd.to_datetime(ES.end, errors="coerce").fillna(pd.Timestamp("2026-12-01"))
    - pd.to_datetime(ES.start)
).dt.days
ES["short"] = (ES.days < 60) & ~ES.net.isin(["H2", "KP", "NV", "9P", "X1", "ZT"])
EN = ES.drop_duplicates("no")
KIND = {
    "DPG": "#257de0",
    "hydrophone": "#f47230",
    "APG": "#00b894",
    "pressure sensor": "#6a4ce2",
}
kd = lambda s: s.split("/")[-1]


def emed(f, st="median"):
    t, y, ok = rd(f, st)
    return t[ok], y[ok]


with PdfPages(P + "/figures/PPSD_atlas.pdf") as pdf:
    # ---- 1 world map
    f = new(
        pdf,
        "Ocean pressure spectra published or archived outside the gauges of the models",
        f"20 papers or data sets, {len(used)} usable curves, {GR} heat maps rebuilt. Numbers are used on every page. Filled circle: position from a table or file. Open circle: read from a map or approximate. No. 16 has no published position in the source we could open.",
    )
    a = f.add_axes([0.045, 0.13, 0.92, 0.74])
    land(a, "110m", (-180, 180, -80, 84))
    dots(a, ST, 4.5)
    OFF = {
        1: (-139, 43),
        2: (-152, -31),
        3: (127, 25),
        4: (145, 41),
        5: (-137, 55),
        6: (-38, 58),
        7: (22, 81),
        8: (-27, -45),
        9: (8, 68),
        10: (-168, 29),
        11: (-130, 17),
        12: (9, 49),
        13: (68, -56),
        14: (0, 0),
        15: (-170, 79),
        17: (38, 34),
        18: (-48, 33),
        19: (92, -32),
        20: (-28, -66),
    }
    for n, (x, y) in OFF.items():
        q = ST[ST.no == n]
        if n == 14:
            for (_, r), (u, v) in zip(
                q.iterrows(), ((103, -43), (-92, -41), (60, -16))
            ):
                a.plot([u, r.longitude], [v, r.latitude], color=SEC, lw=0.7, zorder=4)
                badge(a, u, v, 14, OC[ocean(14, r.station)])
            continue
        for tx, ty in (
            [(q.longitude.mean(), q.latitude.mean())]
            if n != 20
            else list(zip(q.longitude, q.latitude))
        ):
            a.plot([x, tx], [y, ty], color=SEC, lw=0.7, zorder=4)
        badge(a, x, y, n, OC[ocean(n)])
    a.set_xticks(range(-180, 181, 60))
    a.set_yticks(range(-60, 81, 30))
    a.xaxis.set_major_formatter(
        FuncFormatter(
            lambda v, _: (
                f"{abs(v):.0f}°" + ("E" if 0 < v < 180 else "W" if -180 < v < 0 else "")
            )
        )
    )
    a.yaxis.set_major_formatter(
        FuncFormatter(
            lambda v, _: f"{abs(v):.0f}°" + ("N" if v > 0 else "S" if v < 0 else "")
        )
    )
    names = [f"{no}  {n}" for no, n, *_ in cat]
    for i, t in enumerate(names):
        f.text(0.045 + 0.185 * (i // 4), 0.093 - 0.0165 * (i % 4), t, fontsize=7.2)
    for i, (k, c) in enumerate(OC.items()):
        a.plot([], [], "o", color=c, label=k, ms=6)
    a.legend(loc="lower left", fontsize=7.2, framealpha=0.95, edgecolor="#d0d0d0")
    done(pdf, f)
    # ---- 1b archive map
    f = new(
        pdf,
        "Seafloor pressure stations we computed from open archives",
        f"{len(ES)} stations in {len(EN)} areas (EarthScope archive, formerly IRIS), up to 5 per deployment, none among the gauges of the models. Raw pressure downloaded, PPSD computed here. Numbers 21 and up are used on the next pages.",
    )
    a = f.add_axes([0.045, 0.2, 0.92, 0.68])
    land(a, "110m", (-180, 180, -80, 72))
    for q, c in [v for v in KIND.items() if (ES.sensor.map(kd) == v[0]).any()]:
        d = ES[ES.sensor.map(kd) == q]
        a.plot(
            d.lon,
            d.lat,
            "o",
            ms=3.6,
            color=c,
            mec="white",
            mew=0.4,
            zorder=5,
            label=q
            + (
                " (absolute quartz gauge)"
                if q == "APG"
                else " (differential gauge)"
                if q == "DPG"
                else ""
            ),
        )
    C0 = ES.groupby("no")[["lon", "lat"]].mean()
    X = C0.values.copy()
    L = X + np.array(
        [[4 * np.cos(i * 2.4), 4 * np.sin(i * 2.4)] for i in range(len(X))]
    )
    for _ in range(600):
        for i in range(len(L)):
            v = np.zeros(2)
            for Q, rr in ((np.delete(L, i, 0), 7.6), (X, 4.6)):
                dd = L[i] - Q
                n = np.hypot(*dd.T) + 1e-6
                k = n < rr
                v += ((dd[k].T / n[k]) * (rr - n[k])).sum(1) * 0.25
            v += (X[i] - L[i]) * 0.012
            L[i] += v
            L[i] = np.clip(L[i], [-176, -76], [176, 69])
    for (n, _), x, l in zip(C0.iterrows(), X, L):
        a.plot([l[0], x[0]], [l[1], x[1]], color=SEC, lw=0.5, zorder=4)
        badge(a, l[0], l[1], n, "#666666", 6.6)
    a.legend(loc="lower left", fontsize=7.2, framealpha=0.95, edgecolor="#d0d0d0")
    a.set_xticks(range(-180, 181, 60))
    a.set_yticks(range(-60, 61, 30))
    a.set_xlabel("Longitude (°)")
    a.set_ylabel("Latitude (°)")
    nr = -(-len(EN) // 5)
    for i, q in enumerate(EN.sort_values("no").itertuples()):
        f.text(
            0.045 + 0.185 * (i // nr),
            0.143 - 0.0122 * (i % nr),
            f"{q.no}  {q.name}",
            fontsize=6.4,
        )
    done(pdf, f)
    # ---- 2 regional maps
    f = new(
        pdf,
        "Station positions by region",
        "Station names as in the papers. Open circle: read from a map or approximate.",
    )
    REG = [
        ("NE Atlantic: 6, 9, 12", (-30, 0, 46, 64), "50m", (6, 9, 12)),
        ("Jøtul vent field: 7", (5.6, 9.2, 77.1, 77.8), "50m", (7,)),
        ("Tristan da Cunha: 8", (-16, -8, -40, -34.5), "10m", (8,)),
        ("Sea of Marmara: 17", (26.6, 30.2, 40.2, 41.3), "10m", (17,)),
        (
            "Off western North America: 1, 5, 11",
            (-129, -115, 26, 47),
            "50m",
            (1, 5, 11),
        ),
        ("Off Muroto, Japan: 3, 4", (133.6, 135.6, 32.6, 34.2), "10m", (3, 4)),
    ]
    for i, (t, b, r, ns) in enumerate(REG):
        a = f.add_axes([0.055 + 0.32 * (i % 3), 0.51 - 0.44 * (i // 3), 0.28, 0.355])
        land(a, r, b)
        d = ST[ST.no.isin(ns)]
        dots(a, d, 5)
        a.set_title(t, fontsize=9, fontweight="bold", loc="left")
        a.set_aspect(1 / np.cos(np.radians((b[2] + b[3]) / 2)), adjustable="datalim")
        a.set_xlim(b[0], b[1])
        for _, s in d.iterrows():
            up = s.station in ("JOT12", "FR1", "JOT07")
            a.annotate(
                s.station.replace("two sites", "two sites (11)"),
                (s.longitude, s.latitude),
                xytext=dict(
                    JOT11=(-26, -3),
                    JOT02=(5, 2),
                    JOT05=(-26, -3),
                    JOT04=(4, -8),
                    EVE=(-19, -2),
                    TOM=(5, -6),
                    FR6=(-20, -2),
                    FR4=(5, -7),
                    TDC26=(-28, -3),
                    TDC11=(3, 5),
                    TDC07=(5, -6),
                    LIGEA=(-25, -3),
                    QUAKY=(-30, 2),
                    LOCH=(3, 5),
                ).get(s.station, (4, 3)),
                textcoords="offset points",
                fontsize=6.6,
                zorder=8,
            )
    done(pdf, f)
    # ---- 3 overview
    f = new(
        pdf,
        "All usable curves together",
        f"Median (or mean, where only that is published). Left: on or near the seafloor. Right: floats, moorings and sound-channel hydrophones, not directly comparable with a seafloor model. Shaded: ComPy deep limits (>1000 m), low to high. Dashed: ComPy shallow limits (<500 m).",
    )
    MID = (2, 13, 14, 15, 20)
    LB = {
        0: [
            (1, 0.25, None),
            (3, 0.7, None),
            (4, 0.05, None),
            (5, 3, None),
            (6, 0.013, None),
            (7, 30, "JOT05"),
            (8, 150, "TDC05"),
            (9, 15, "FR1"),
            (10, 0.12, None),
            (11, 700, "south"),
            (12, 13, None),
            (16, 0.6, "Atlantic"),
            (17, 100, "BPR3"),
            (18, 900, None),
            (19, 300, None),
        ],
        1: [
            (2, 0.3, None),
            (13, 2, None),
            (14, 0.6, None),
            (15, 0.6, None),
            (20, 0.02, None),
        ],
    }
    XY = {
        1: (24, 20),
        3: (0.9, 17),
        4: (0.05, -12),
        5: (3.6, -13),
        6: (0.03, -27),
        7: (26, -21),
        8: (480, 14),
        9: (17, 40),
        10: (0.4, -62),
        11: (700, 72),
        12: (24, 69),
        16: (0.4, -3),
        17: (95, -4),
        18: (620, 31),
        19: (300, 59),
        2: (12, -32),
        13: (3, 52),
        14: (0.2, -46),
        15: (0.25, 8),
        20: (0.045, 8),
    }
    for s in (0, 1):
        a = f.add_axes([0.055 + 0.47 * s, 0.13, 0.445, 0.735])
        axs(a, yl=s == 0, fs=8)
        lo, hi = line(DEEP_LO, TT), line(DEEP_HI, TT)
        a.fill_between(TT, lo, hi, color="#e4e4e4", lw=0, zorder=1)
        [
            a.plot(TT, line(M, TT), color="#7a7a7a", lw=0.9, ls=(0, (5, 3)), zorder=2)
            for M in (SHAL_LO, SHAL_HI)
        ]
        for no, k, fn, h, st in used:
            if (no in MID) != bool(s):
                continue
            t, y, ok = rd(fn, st)
            ok = ok | (no == 18)
            a.plot(
                *gap(t, y, ok),
                color=OC[ocean(no, k)],
                lw=0.9 if no in (6, 7, 8, 2) else 1.4,
                alpha=0.8,
                zorder=3,
            )
        for no, tq, k in LB[s]:
            q = [v for v in used if v[0] == no and (k is None or v[1] == k)][0]
            t, y, ok = rd(q[2], q[4])
            ok = ok | (no == 18)
            x, yy = XY[no]
            tq = np.clip(tq, t[ok].min(), t[ok].max())
            a.plot(
                [x, tq],
                [yy, np.interp(np.log(tq), np.log(t[ok]), y[ok])],
                color=INK,
                lw=0.7,
                zorder=7,
            )
            badge(a, x, yy, no, OC[ocean(no, q[1])], 7.5)
        a.set_xlabel("Period (s)")
        a.set_title(
            ["On or near the seafloor", "In the water column"][s],
            fontsize=10,
            fontweight="bold",
            loc="left",
        )
        if not s:
            a.set_ylabel("Pressure PSD (dB re 1 Pa²/Hz)")
            a.legend(
                [plt.Line2D([], [], color=c, lw=2.4) for c in OC.values()],
                OC.keys(),
                loc="upper left",
                fontsize=7.2,
                framealpha=0.95,
                edgecolor="#d0d0d0",
            )
    done(pdf, f)
    f = new(
        pdf,
        "All curves computed from the archive",
        f"Medians, by water depth. Shaded: ComPy limits, low to high, at the middle depth of each class. Thick: median of all stations. Dotted thin: short deployments (< 60 days), mostly air-gun surveys, so not quiet ambient noise. Left out: doubtful stations, wrong gains, hydrophones beyond 50 s (they rise steeply there, probably sensor noise).",
    )
    CL = [
        (1000, 9999, "Deep: more than 1000 m", 3500),
        (500, 1000, "500 to 1000 m", 750),
        (0, 500, "Less than 500 m", 150),
    ]
    for i, (z0, z1, t, zm) in enumerate(CL):
        a = f.add_axes([0.055 + 0.315 * i, 0.13, 0.295, 0.735])
        axs(a, yl=i == 0, fs=7.5)
        lo, hi = anydepth(TT, zm, "lo"), anydepth(TT, zm, "hi")
        a.fill_between(TT, lo, hi, color="#dedede", lw=0, zorder=1)
        d = ES[(ES.depth >= z0) & (ES.depth < z1) & (ES.use == "yes")]
        G = np.geomspace(0.02, 500, 120)
        V = []
        for q in d.itertuples():
            tt, y = emed(q.file)
            a.plot(
                tt,
                y,
                color=KIND[kd(q.sensor)],
                lw=0.6,
                alpha=0.75,
                ls=(0, (1, 1.5)) if q.short else "-",
                zorder=3,
            )
            V.append(np.interp(np.log(G), np.log(tt), y, left=np.nan, right=np.nan))
        V = np.array(V)
        k = np.isfinite(V).sum(0) >= 5
        a.plot(G[k], np.nanmedian(V[:, k], 0), color=INK, lw=2, zorder=6)
        a.set_title(
            f"{t} ({len(d)} stations)", fontsize=9.5, fontweight="bold", loc="left"
        )
        a.set_xlabel("Period (s)")
        if i == 0:
            a.set_ylabel("Pressure PSD (dB re 1 Pa²/Hz)")
            KK = [k for k in KIND if (ES.sensor.map(kd) == k).any()]
            a.legend(
                [plt.Line2D([], [], color=KIND[k], lw=2) for k in KK],
                KK,
                loc="upper left",
                fontsize=7.2,
                framealpha=0.95,
                edgecolor="#d0d0d0",
            )
    done(pdf, f)
    C = {c[0]: c for c in cat}
    it = lambda no, sub: [
        (
            fn,
            h,
            f"{no}  {k}",
            sub(k, h)
            + (
                "  ·  failed sensor"
                if k in FAILED
                else "  ·  doubtful"
                if k in DOUBT
                else ""
            ),
            k in FAILED,
        )
        for k, fn, h, st in C[no][4]
    ]
    dep = lambda h: "deep" if h == "deep" else f"{h} m"
    grid(
        pdf,
        "6  SEA-SEIS, NE Atlantic: 13 hydrophones",
        it(6, lambda k, h: f"{dep(h)}, {lab(6, k)}"),
        4,
        4,
        KEY
        + '\nRebuilt from the colours of Fig. A4. The figure prints only "dB"; dB re 1 Pa²/Hz is our assumption.',
    )
    grid(
        pdf,
        "7  Jøtul vent field, Knipovich Ridge: 15 hydrophones",
        it(7, lambda k, h: f"{dep(h)}"),
        4,
        4,
        KEY
        + '\nRebuilt from the colours of Suppl. Figs S9–S10. The figure prints only "dB"; unit assumed. Grey: hydrophones we judge failed (the authors also report failures).',
    )
    grid(
        pdf,
        "8  Tristan da Cunha, South Atlantic: 20 hydrophones",
        it(
            8,
            lambda k, h: (
                f"{dep(h)}, {lab(8, k)}"
                if h != "deep"
                else "depth and position not found"
            ),
        ),
        4,
        5,
        KEY
        + "\nExact values from the authors' own PPSD files (Zenodo 7239034). Positions from their SAC headers. TDC20 has no live hydrophone data.",
    )
    grid(
        pdf,
        "2  MERMAID float P0023, South Pacific: 12 months",
        [(fn, h, f"2  {k}", "float at 1500 m", False) for k, fn, h, st in C[2][4]],
        3,
        4,
        KEY
        + "\nRebuilt from the colours of Fig. 6; black lines are the authors' own. Converted from counts with their 1.494×10⁵ counts/Pa. Sensor band 0.1–10 s.",
    )
    grid(
        pdf,
        "17, 18, 19  PPSDs we computed from open pressure archives",
        it(17, lambda k, h: f"Marmara, {dep(h)}, {lab(17, k)}")
        + it(18, lambda k, h: f"Lucky Strike, {dep(h)}, {lab(18, k)}")
        + it(19, lambda k, h: f"SE Indian Ridge, {dep(h)}, {lab(19, k)}"),
        2,
        4,
        KEY
        + "\nThese are NOT published figures: we computed them from the archived pressure. 17: 5 s samples, 3 h windows; dotted = gauge noise floor.\n18: one 30 s mean every 120 s, so short waves fold in: upper limit only. 19: 1 min samples, 6 h windows.",
        xlim=(5, 1500),
        ylim=(-32, 72),
        top=0.83,
    )
    grid(
        pdf,
        "10, 12, 13, 20  Observatory and spectrogram data",
        it(10, lambda k, h: f"ALOHA, {dep(h)}, hourly spectra")
        + it(12, lambda k, h: f"Iroise Sea, {dep(h)}, Sept 2011")
        + it(13, lambda k, h: "moored at 550 m, 2010")
        + it(
            20,
            lambda k, h: (
                "moored, "
                + ("Bransfield Strait" if k == "M2" else "Scotia Sea")
                + ", daily"
            ),
        ),
        2,
        3,
        KEY
        + "\n10: authors' archive. 12, 13, 20: rebuilt from spectrogram colours, so each window is one time column. 12: 80 dB added (figure is in m²/Hz, caption says Pa²/Hz).",
    )
    # ---- line-only
    f = new(
        pdf,
        "1, 3, 4, 5, 9, 11, 14, 15, 16  Published as lines only",
        "No distribution over windows is published for these, so no heat map can be rebuilt. Shaded where 5–95 % is given (5). Orange: ComPy low and high limits. Dotted: not reliable.",
    )
    gs = f.add_gridspec(
        3, 3, left=0.055, right=0.985, top=0.87, bottom=0.065, hspace=0.36, wspace=0.08
    )
    SB = {
        1: "900 m · two quiet stretches of 1.75 h",
        3: "852 m · 1 h, 2 Dec 2019",
        4: "1372 m · one short window",
        5: "about 600 m · 19–26 July 1991",
        9: "890–1380 m · about 2 days each, Nov–Dec 2004",
        11: "deep · 4 days, Sept 1984",
        14: "sound channel · yearly means",
        15: "moored 400–500 m · seasonal medians",
        16: "deep, positions not given in the source",
    }
    for i, no in enumerate(SB):
        a = f.add_subplot(gs[i // 3, i % 3])
        axs(a, xl=i > 5, yl=i % 3 == 0, fs=6.8)
        fs = C[no][4]
        model(a, fs[0][2])
        for q, (k, fn, h, st) in enumerate(fs):
            t, y, ok = rd(fn, st)
            c = ["#257de0", "#191919", "#00b894", "#ee7fac", "#6a4ce2"][q]
            a.plot(
                *gap(t, y, np.ones(len(t), bool)),
                color=c,
                lw=0.8,
                ls=(0, (1, 2)),
                zorder=7,
            )
            a.plot(*gap(t, y, ok), color=c, lw=1.5, zorder=8, label=k.replace("_", " "))
            if no == 5:
                t1, y1, o1 = rd(fn, "p05")
                t2, y2, o2 = rd(fn, "p95")
                y3 = np.interp(np.log(t1), np.log(t2), y2)
                a.fill_between(t1, y1, y3, color=c, alpha=0.18, lw=0, zorder=3)
        if len(fs) > 1:
            a.legend(
                fontsize=6.8,
                loc="lower right",
                frameon=False,
                ncol=2 if len(fs) > 3 else 1,
            )
        a.set_title(
            f"{no}  {C[no][1]}", fontsize=8.8, fontweight="bold", loc="left", pad=11
        )
        a.annotate(
            SB[no],
            (0, 1),
            xytext=(0, 2.5),
            xycoords="axes fraction",
            textcoords="offset points",
            fontsize=7,
            color=SEC,
        )
        if i % 3 == 0:
            a.set_ylabel("dB re 1 Pa²/Hz", fontsize=7)
        if i > 5:
            a.set_xlabel("Period (s)", fontsize=7)
    done(pdf, f)
    # ---- archive pages
    FL = {
        "yes": "",
        "gain_wrong": "   GAIN WRONG",
        "too_low": "   TOO LOW",
        "doubtful": "   DOUBTFUL",
    }
    it2 = [
        (
            q.file,
            q.depth,
            f"{q.no}  {q.net}.{q.sta}{FL[q.use]}",
            textwrap.shorten(q.name, 30, placeholder="")
            + f", {q.depth} m"
            + (", short" if q.short else ""),
            q.use != "yes",
        )
        for q in ES.sort_values(["no", "year", "depth"]).itertuples()
    ]
    for i in range(0, len(it2), 25):
        grid(
            pdf,
            f"{it2[i][2].split()[0]} to {it2[min(i + 24, len(it2) - 1)][2].split()[0]}  PPSDs computed from the EarthScope archive",
            it2[i : i + 25],
            5,
            5,
            KEY
            + '\nComputed here from raw pressure. "short": under 60 days, mostly air-gun surveys. Grey: doubtful sensor or wrong gain. Dotted: hydrophones beyond 50 s. Fewer windows below 4 s.',
            ylim=(-72, 82),
            xlim=(0.02, 600),
        )

    # ---- tables
    def table(title, sub, cols, rows, widths, fs=6.7, lh=0.0142, top=0.885):
        w = [int(x * W / (fs * 0.0089)) for x in widths]
        i = 0
        while i < len(rows):
            f = new(pdf, title + (" (continued)" if i else ""), sub)
            y = top
            x = np.cumsum([0.045] + [v * 0.91 for v in widths])
            for c, q in zip(cols, x):
                f.text(q, y, c, fontsize=fs + 0.5, fontweight="bold", va="top")
            y -= 0.022
            f.add_artist(
                plt.Line2D([0.045, 0.955], [y + 0.004] * 2, color="#9a9a9a", lw=0.8)
            )
            while i < len(rows):
                L = [
                    textwrap.wrap(str(v), max(4, n)) or [""] for v, n in zip(rows[i], w)
                ]
                n = max(map(len, L))
                if y - n * lh < 0.045:
                    break
                for v, q in zip(L, x):
                    f.text(q, y, "\n".join(v), fontsize=fs, va="top", linespacing=1.22)
                y -= n * lh + 0.006
                f.add_artist(
                    plt.Line2D([0.045, 0.955], [y + 0.003] * 2, color=GRID, lw=0.5)
                )
                i += 1
            done(pdf, f)

    g = lambda no: SU[(SU.no == no) & (SU.use == "yes") & SU.inside_pct.notna()]

    def res(no):
        q = g(no)
        if not len(q):
            return "not comparable"
        j = q.largest_db.abs().idxmax()
        return f"{q.inside_pct.median():.0f} %; {q.largest_db[j]:+.0f} dB at {q.at_s[j]:.3g} s"

    table(
        "Sources",
        "Last column: typical share of the curve (log period, 0.05–440 s) inside the ComPy low–high limits at that depth, then the largest departure among the usable curves.",
        [
            "No.",
            "Site",
            "Sensor, depth",
            "Statistic and time",
            "How we got the numbers",
            "Source",
            "Caution",
            "Against models",
        ],
        [
            [
                r.no,
                r.site,
                r.sensor,
                r.statistic,
                r.how,
                r.source,
                r.caution,
                res(int(r.no)),
            ]
            for r in INFO.itertuples()
        ],
        [0.03, 0.1, 0.1, 0.13, 0.13, 0.2, 0.18, 0.13],
        fs=6.3,
        lh=0.0134,
    )
    rows = []
    for no, nm, _, _, fs in cat:
        if no in (2, 16):
            continue
        for k, fn, h, st in fs:
            s = SU[(SU.no == no) & (SU.curve == k)].iloc[0]
            kk = {
                "MARS Oct 2010": "MARS",
                "MARS Mar 2011": "MARS",
                "north": "two sites",
                "south": "two sites",
                "H03N": "H03N/S",
                "H03S": "H03N/S",
                "H08N": "H08N/S",
                "H08S": "H08N/S",
            }.get(k, "NRS-01" if no == 15 else k)
            p = pos(no, kk)
            rows.append(
                [
                    no,
                    k.replace("_", " "),
                    f"{p.latitude.iloc[0]:.3f}" if len(p) else "not found",
                    f"{p.longitude.iloc[0]:.3f}" if len(p) else "not found",
                    h if h != "deep" else "-",
                    f"{s.tmin_s:g}–{s.tmax_s:g}"
                    if s.use != "no_unflagged_points"
                    else "flagged",
                    *[
                        f"{s[c]:.1f}" if pd.notna(s[c]) else "-"
                        for c in ("db_1s", "db_5s", "db_15s", "db_100s")
                    ],
                    f"{s.inside_pct:.0f}" if pd.notna(s.inside_pct) else "-",
                    s.use.replace("_", " "),
                    p.position_from.iloc[0] if len(p) else "-",
                ]
            )
    table(
        "Stations",
        "Levels are the median or mean, dB re 1 Pa²/Hz. FR4 depth assumed. No. 2 (drifting float, 24°S 141–143.5°W) and No. 16 (no position) are not listed.",
        [
            "No.",
            "Curve",
            "Lat.",
            "Lon.",
            "Depth m",
            "Periods s",
            "1 s",
            "5 s",
            "15 s",
            "100 s",
            "In %",
            "Use",
            "Position from",
        ],
        rows,
        [
            0.03,
            0.08,
            0.06,
            0.065,
            0.055,
            0.08,
            0.045,
            0.045,
            0.045,
            0.05,
            0.04,
            0.1,
            0.3,
        ],
        fs=6.5,
        lh=0.0136,
    )
    rows = []
    for q in ES.sort_values(["no", "year", "depth"]).itertuples():
        t, y = emed(q.file)
        v = lambda p: (
            f"{np.interp(np.log(p), np.log(t), y):.1f}" if t[0] <= p <= t[-1] else "-"
        )
        rows.append(
            [
                q.no,
                f"{q.net}.{q.sta}",
                q.name,
                f"{q.lat:.3f}",
                f"{q.lon:.3f}",
                q.depth,
                q.sensor,
                f"{q.start} to {q.end}",
                f"{q.n_long}/{q.n_short}",
                v(1),
                v(5),
                v(15),
                v(100),
                {"gain_wrong": "gain wrong", "too_low": "too low"}.get(
                    q.use, "doubtful"
                )
                if q.use != "yes"
                else "short"
                if q.short
                else "yes",
            ]
        )
    table(
        "Archive stations",
        "Median levels, dB re 1 Pa²/Hz. Windows: 3 h windows at long periods / 1 h windows at short periods.",
        [
            "No.",
            "Station",
            "Area",
            "Lat.",
            "Lon.",
            "Depth m",
            "Sensor",
            "Recording",
            "Windows",
            "1 s",
            "5 s",
            "15 s",
            "100 s",
            "Use",
        ],
        rows,
        [
            0.03,
            0.075,
            0.165,
            0.055,
            0.06,
            0.055,
            0.115,
            0.145,
            0.055,
            0.045,
            0.045,
            0.045,
            0.045,
            0.065,
        ],
        fs=6,
        lh=0.0122,
    )
    N = pd.read_csv(P + "/not_used.csv", keep_default_na=False)
    table(
        "Looked at and not used, or could not be opened",
        "",
        ["Group", "Paper or data", "Why"],
        [[r.group, r.item, r.why] for r in N.itertuples()],
        [0.14, 0.42, 0.44],
        fs=7,
        lh=0.0148,
    )
print("archive", len(ES), "pages", page[0], "curves", len(used), "heat maps", GR)
