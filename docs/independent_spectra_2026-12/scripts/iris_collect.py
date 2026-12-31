"""work-dir results -> project grids, curves and earthscope.csv. usage: iris_collect.py <work dir> <project>"""

import sys, glob, json, csv, os, numpy as np, warnings

warnings.simplefilter("ignore")
W, P = sys.argv[1:3]
NAME = {
    "12": "East Pacific Rise 9°50'N",
    "1B": "Gulf of Alaska",
    "1E": "Santorini",
    "1V": "Carolina Trough, Blake Plateau",
    "2A": "East Pacific Rise 12–16°S (GLIMPSE)",
    "2B": "Bering Sea",
    "2F": "Axial Seamount 2022–24",
    "2P": "Chain transform, eq. Atlantic",
    "3A": "Atlantis II Seamounts",
    "3B": "Puerto Rico Trench 2023",
    "3H": "Galápagos ridge",
    "3J": "Samoa–Tonga",
    "4U": "São Jorge, Azores",
    "7A": "Cascadia–Keck",
    "7S": "Mendocino 2024",
    "8A": "Gofar transform",
    "8Q": "NE Pacific 28°N",
    "9A": "Loihi",
    "9P": "Pressure test sites, US shelf",
    "9R": "Mid-Cayman ridge",
    "H2": "Hawaii-2 Observatory (H2O)",
    "KP": "Ross Sea",
    "NV": "NEPTUNE Canada",
    "X1": "Nootka test buoy",
    "X3": "Rainbow, Mid-Atlantic Ridge",
    "X4": "Guerrero, Mexico",
    "X6": "Juan de Fuca plate 2012",
    "X9": "Blanco transform",
    "XF": "Mariana Trench",
    "XJ": "Gulf of Mexico MC118",
    "XS": "Equatorial Mid-Atlantic (PI-LAB)",
    "XT": "SE Caribbean (BOLIVAR)",
    "XU": "Deception Island",
    "XW": "Iquique, Chile",
    "XZ": "Gulf of Mexico hydrates",
    "YB": "South Atlantic 30°S",
    "YD": "Tyrrhenian and Ionian Seas",
    "YL": "Lau Basin",
    "YM7": "Taiwan (TAIGER)",
    "YM2": "Andreanof, Aleutians",
    "YN": "Endeavour ridge",
    "YR": "Cascadia CASIE21",
    "YS": "Hawaii (PLUME)",
    "YY": "Mariana 2003",
    "Z69": "NW Pacific 28°N",
    "Z68": "Kilauea south flank",
    "ZA": "Central Pacific (NoMelt)",
    "ZD": "Quebrada–Discovery–Gofar",
    "ZF": "Alaska Peninsula (ALEUT)",
    "ZL5": "Gulf of California",
    "ZL0": "Shatsky Rise",
    "ZN": "Woodlark Rift, Papua",
    "ZT": "Buoy test, NW Atlantic",
    "ZV": "Augustine volcano, Alaska",
    "XB": "Costa Rica",
}
DROP = {
    ("NV", "perm"),
    ("6N", "2024"),
    ("XB", "2018"),
}  # a lake; a Mars mission record filed with ocean coordinates


def nm(n, y):
    return NAME.get(n) or NAME.get(
        {
            ("YM", "2007"): "YM7",
            ("YM", "2008"): "YM7",
            ("YM", "2020"): "YM2",
            ("Z6", "2009"): "Z69",
            ("Z6", "2018"): "Z68",
            ("ZL", "2005"): "ZL5",
            ("ZL", "2010"): "ZL0",
        }[(n, y)]
    )


R = []
F = []
db = np.arange(-100, 121.0)
for g in ("grids", "digitized"):
    [os.remove(f) for f in glob.glob(f"{P}/{g}/ES_*")]
for j in sorted(glob.glob(W + "/out/*.json")):
    i = json.load(open(j))
    if (i["net"], i["year"]) in DROP:
        continue
    d = np.load(j[:-4] + "npz")
    T = d["period"]
    L = d["L"] if "L" in d else None
    H = d["H"] if "H" in d else None
    k0 = f"{i['net']}_{i['year']}_{i['sta']}"
    if L is None and H is None:
        F.append(
            (
                k0,
                i["depth"],
                str(i.get("low", {}).get("result", ""))
                + " | "
                + str(i.get("high", {}).get("result", ""))
                + i.get("error", ""),
            )
        )
        continue
    n = len(T)
    pr = np.zeros((len(db), n))
    q = np.full((3, n), np.nan)
    nw = np.zeros(n, int)
    src = np.full(n, "-")
    for c in range(n):
        use = [
            M
            for M in ((L, H) if T[c] >= 4 else (H, L))
            if M is not None and np.isfinite(M[:, c]).sum() >= 6
        ]
        if not use:
            continue
        v = use[0][:, c]
        v = v[np.isfinite(v)]
        src[c] = "L" if use[0] is L else "H"
        q[:, c] = np.percentile(v, [5, 50, 95])
        nw[c] = len(v)
        pr[:, c] = 100 * np.histogram(v, np.append(db - 0.5, db[-1] + 0.5))[0] / len(v)
    g = np.isfinite(q[1])
    if g.sum() < 10:
        F.append((k0, i["depth"], "too few windows"))
        continue
    m = q[1]
    at = lambda a, b: m[(T >= a) & (T <= b) & g]
    use = "yes"
    pk, no = (
        at(3, 8),
        at(12, 22),
    )  # deep-water test that does not use the models: microseism peak must stand above the notch
    if len(pk) and len(no) and i["depth"] > 1000 and pk.max() - no.min() < 10:
        use = "doubtful"
    if np.nanmedian(q[2] - q[0]) < 1 or np.nanmax(m) - np.nanmin(m) < 10:
        use = "doubtful"
    if len(pk) and pk.max() < -15:
        use = (
            "gain_wrong" if i["depth"] > 1000 else "too_low"
        )  # microseism peak below -15 dB is not physical: archived response or gain
    s = i.get("low", {}).get("sensor", "")
    s2 = i.get("high", {}).get("sensor", s)
    kind = lambda s: (
        "APG"
        if "APG" in s or "aros" in s
        else "DPG"
        if "DPG" in s or "ifferential" in s
        else "hydrophone"
        if any(a in s for a in ("HTI", "ydrophone", "OAS", "High Tech"))
        else "pressure sensor"
    )
    f = "ES_" + k0
    np.savez_compressed(
        f"{P}/grids/{f}.npz", period=T[g], db=db, prob=pr[:, g], windows=nw[g]
    )
    w = csv.writer(open(f"{P}/digitized/{f}.csv", "w"))
    w.writerow(["frequency_hz", "period_s", "level_db", "statistic", "flag"])
    for a, b in enumerate(("p05", "median", "p95")):
        [
            w.writerow(
                [
                    f"{1 / T[c]:.6g}",
                    f"{T[c]:.6g}",
                    f"{q[a, c]:.2f}",
                    b,
                    "hydrophone_long_period"
                    if kind(s) == "hydrophone" and T[c] > 50
                    else "",
                ]
            )
            for c in range(n)
            if g[c]
        ]
    R.append(
        [
            nm(i["net"], i["year"]),
            i["net"],
            i["year"],
            i["sta"],
            i["lat"],
            i["lon"],
            round(i["depth"]),
            "/".join(dict.fromkeys((kind(s2), kind(s)))),
            int(nw[(T >= 8)].max(initial=0)),
            int(nw[(T < 4)].max(initial=0)),
            use,
            f,
            i.get("low", {}).get("t0", "")[:10],
            i.get("low", {}).get("t1", "")[:10],
        ]
    )
bad = {}
[bad.setdefault((r[1], r[2]), []).append(r[10] in ("gain_wrong", "too_low")) for r in R]
for r in R:
    if r[10] == "yes" and np.mean(bad[(r[1], r[2])]) > 0.5:
        r[10] = "doubtful"  # most of its deployment failed
first = {}
[first.setdefault(r[0], len(first)) for r in sorted(R, key=lambda r: r[0])]
w = csv.writer(open(P + "/earthscope.csv", "w"))
w.writerow(
    "no name net year sta lat lon depth sensor n_long n_short use file start end".split()
)
for r in sorted(R, key=lambda r: (r[0], r[2], r[6])):
    w.writerow([21 + first[r[0]]] + r)
csv.writer(open(P + "/earthscope_failed.csv", "w")).writerows(
    [("station", "depth_m", "why")] + F
)
print(len(R), "curves", len(first), "sites; no result", len(F))
print([(r[3], r[1]) for r in R if r[10] != "yes"])
