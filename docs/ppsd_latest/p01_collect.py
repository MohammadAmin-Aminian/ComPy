"""One PPSD per station, on one grid, from every spectrum that exists: measured gauges and wave buoys turned into pressure.

python docs/ppsd_latest/p01_collect.py OUT --independent DIR --places DIR --buoys DIR [--native DIR --log CSV] [--gauges CSV]
--independent  docs/independent_spectra_2026-12 (branch feature/independent-spectra)
--places       folder of ``compy-pressure-acquire ppsd`` (its ``ppsd/`` holds the coastal gauges)
--buoys        folder of docs/ocean_limits/o01_buoy_spectra.py (its ``buoys/`` holds one year of each buoy)
--native       folder(s) of ``compy-pressure-atlas native``: trial or new downloads; at IPGP also the 418 gauges
--gauges       table with seed_id, type, lat, lon, depth_m of the native gauges; --log: the download log, only kept gauges are read

Writes OUT/histograms.npz (share of the windows per dB, per station) and OUT/stations.csv. A buoy is a "virtual gauge": its
sea-surface spectra are sent down with linear waves to the water depth of the buoy itself (at most 500 m: swell goes no deeper).
"""

import argparse
import re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import urlopen

import numpy as np
import pandas as pd

from compy_pressure.acquisition import wave_ppsd as wp
from compy_pressure.acquisition import waves
from compy_pressure.atlas.ocean_limits import ocean_of

PERIOD = 2.0 ** (np.arange(-48, 72) / 8)  # s, 1/8 octave: 0.0156-470 s
LEVEL = np.arange(-100.0, 121.0)  # dB, centres
DEEPEST_BUOY = 500.0
CHOSEN = (30, 50, 100, 200, 300, 500)  # m, every buoy sent to the same depth
# sensors that the branch calls failed or doubtful, and one without position
PAPERS = {"SEASEIS": "hydrophone", "JOTUL": "hydrophone", "TRISTAN": "hydrophone", "ALOHA": "hydrophone", "IROISE": "APG", "SEIR": "APG"}  # fmt: skip
NOT_SOUND = {"TRISTAN_TDC02", "TRISTAN_TDC08", "TRISTAN_TDC19", *(f"JOTUL_JOT{n:02d}" for n in (1, 2, 3, 7, 8, 9, 10, 12, 14, 15))}  # fmt: skip


def on_grid(period, level_centres, prob):
    """Histogram of another grid at the nearest period (within 1/16 octave) and the nearest dB; columns sum to 1."""
    out = np.full((len(LEVEL), len(PERIOD)), np.nan, "f4")
    # a centre between two dB is shared by both: rounding x.5 would leave stripes
    x = np.clip(level_centres - LEVEL[0], 0, len(LEVEL) - 1)
    lower = np.minimum(x.astype(int), len(LEVEL) - 2)
    part = x - lower
    for j, p in enumerate(PERIOD):
        gap = np.abs(np.log2(period / p))
        k = int(gap.argmin())
        share = np.nan_to_num(prob[:, k])
        if gap[k] <= 0.0626 and share.sum() > 0:
            share = share / share.sum()
            out[:, j] = np.bincount(lower, share * (1 - part), len(LEVEL)) + np.bincount(lower + 1, share * part, len(LEVEL))  # fmt: skip
    return out


def of_levels(period, db):
    """Histogram of window levels (windows x periods). Values under the grid lower the sum of the column: they stay counted."""
    out = np.full((len(LEVEL), len(PERIOD)), np.nan, "f4")
    for j, p in enumerate(PERIOD):
        gap = np.abs(np.log2(period / p))
        k = int(gap.argmin())
        x = db[:, k][np.isfinite(db[:, k])]
        if gap[k] <= 0.0626 and len(x) >= wp.MIN_WINDOWS:
            out[:, j] = np.histogram(x, np.r_[LEVEL - 0.5, LEVEL[-1] + 0.5])[0] / len(x)
    return out


def usable(curve, period, limit=np.inf):
    """True at the periods whose median has no flag."""
    c = pd.read_csv(curve, keep_default_na=False)
    c = c[(c.statistic == "median") & (c.flag == "")]
    return np.array([len(c) > 0 and np.abs(np.log(c.period_s / t)).min() < 0.01 and t <= limit for t in period])  # fmt: skip


def independent(folder):
    e = pd.read_csv(folder / "earthscope.csv", dtype={"sta": str, "net": str})
    for r in e[e.use == "yes"].itertuples():
        with np.load(folder / "grids" / f"{r.file}.npz") as z:
            t, db, p = z["period"], z["db"], z["prob"].astype(float)
        kind = {"DPG": "DPG", "hydrophone": "Hydrophone"}.get(r.sensor, "APG or other")
        p[:, ~(usable(folder / "digitized" / f"{r.file}.csv", t, 300.0 if kind == "DPG" else np.inf) & (p.sum(axis=0) > 50))] = np.nan  # fmt: skip
        group = "archive, not in the limits" if r.in_archive == "yes" else "new, data centres"  # fmt: skip
        yield dict(id=f"{r.net}.{r.sta}", group=group, type=kind, lat=r.lat, lon=r.lon, depth_m=r.depth, windows=r.n_long), on_grid(t, db, p)  # fmt: skip
    s = pd.read_csv(folder / "stations.csv").set_index("station")
    numbers = {"SEASEIS": 6, "JOTUL": 7, "TRISTAN": 8, "ALOHA": 10, "IROISE": 12, "SEIR": 19}  # fmt: skip
    for f in sorted((folder / "grids").glob("*.npz")):
        name = f.stem.split("_")[0]
        if name not in PAPERS or f.stem in NOT_SOUND:
            continue
        r = s[(s.index == f.stem.split("_")[1]) & (s.no == numbers[name])].iloc[0]
        with np.load(f) as z:
            t, db, p = z["period"], z["db"], z["prob"].astype(float)
            n = int(np.max(z["windows"]))
        p[:, ~usable(folder / "digitized" / f"{f.stem}.csv", t)] = np.nan
        yield dict(id=f.stem, group="new, papers", type={"hydrophone": "Hydrophone", "APG": "APG or other"}[PAPERS[name]], lat=r.latitude, lon=r.longitude,
                   depth_m=float(r.sensor_depth_m), windows=n), on_grid(t, db, p)  # fmt: skip


def places(folder):
    t = waves.read_list("seafloor")
    t = t[t.reader != ""].sort_values("start", ascending=False).drop_duplicates(["source", "station"])  # fmt: skip
    t = t[t.setting != "lagoon"]
    data = wp.collect(list(t.itertuples()), folder / "ppsd", log=lambda *_: None)
    for r in t.itertuples():
        if r.id in data:
            yield dict(id=r.id, group="new, coast and other", type="APG or other", lat=r.lat, lon=r.lon, depth_m=r.depth_m, windows=len(data[r.id])), of_levels(1 / wp.FREQUENCY, data[r.id])  # fmt: skip


def native(folders, gauges, log):
    g = pd.read_csv(gauges).drop_duplicates("seed_id").set_index("seed_id")
    held = pd.read_csv(Path(waves.__file__).parents[1] / "reference_data" / "archive_holdings_2026-12.csv", dtype=str)  # fmt: skip
    held = set(held.net + "." + held.sta)
    keep = None
    if log:
        x = pd.read_csv(log)
        keep = set(x.seed_id[x.days_kept > 0])
    for f in sorted(x for d in folders for x in Path(d).rglob("*.npz")):
        if f.stem not in g.index or (keep is not None and f.stem not in keep):
            continue
        r = g.loc[f.stem]
        with np.load(f, allow_pickle=False) as z:
            period, db = z["periods"], z["levels_db"].astype(float)
        db[db < -200] = np.nan  # dead channel
        kind = r.type if r.type in ("DPG", "Hydrophone") else "APG or other"
        name = ".".join(f.stem.split(".")[:2])
        group = "archive" if name in held else "new, data centres"
        yield dict(id=name, group=group, type=kind, lat=r.lat, lon=r.lon, depth_m=r.depth_m, windows=len(db)), of_levels(period, db)  # fmt: skip


def ndbc_depth(station):
    """Water depth of the page of the buoy; NaN if it gives none."""
    try:
        page = urlopen(f"https://www.ndbc.noaa.gov/station_page.php?station={station}", timeout=40).read().decode("latin1")  # fmt: skip
    except OSError:
        return np.nan
    m = re.search(r"Water depth:</b>\s*([\d.]+)\s*(m|ft)", page)
    return float(m[1]) * (0.3048 if m[2] == "ft" else 1.0) if m else np.nan


def buoys(folder, total, count):
    """Each buoy at its own depth; ``total`` and ``count`` collect all buoys at the CHOSEN depths."""
    spectra = pd.read_csv(Path(waves.__file__).parents[1] / "reference_data" / "buoy_spectra_2026-12.csv")  # fmt: skip
    spectra = spectra[spectra.use]
    depth = waves.read_list("surface").drop_duplicates("id").set_index("id").depth_m
    with ThreadPoolExecutor(4) as pool:
        need = [i for i in spectra.id if i.startswith("NDBC")]
        depth = depth.astype(float).to_dict() | dict(zip(need, pool.map(lambda i: ndbc_depth(i[5:]), need), strict=True))  # fmt: skip
    for r in spectra.itertuples():
        h = depth[r.id]
        row = dict(id=r.id, group="buoy, as pressure", type="Wave buoy", lat=r.lat, lon=r.lon, depth_m=h)  # fmt: skip
        with np.load(folder / "buoys" / f"{r.id}.npz") as z:
            s = waves.Spectra(pd.DatetimeIndex([]), z["f"].astype(float), z["e"].astype(float))  # fmt: skip
        db = wp.levels(s)
        for i, d in enumerate(CHOSEN):
            x = of_levels(1 / wp.FREQUENCY, wp.at_depth(db, d))
            total[i] += np.nan_to_num(x)
            count[i] += np.isfinite(x[0])
        at_site = h <= DEEPEST_BUOY
        yield row | dict(windows=len(db)), of_levels(1 / wp.FREQUENCY, wp.at_depth(db, h)) if at_site else None  # fmt: skip


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("out", type=Path)
    for name in ("independent", "places", "buoys"):
        ap.add_argument(f"--{name}", type=Path)
    ap.add_argument("--native", type=Path, nargs="*", default=[])
    ap.add_argument("--gauges", type=Path)
    ap.add_argument("--log", type=Path)
    a = ap.parse_args()
    parts = []
    if a.native:
        parts += native(a.native, a.gauges, a.log)
    total = np.zeros((len(CHOSEN), len(LEVEL), len(PERIOD)))
    count = np.zeros((len(CHOSEN), len(PERIOD)), int)
    parts += independent(a.independent) if a.independent else []
    parts += places(a.places) if a.places else []
    parts += buoys(a.buoys, total, count) if a.buoys else []
    rows, seen = [], set()
    hist = []
    for row, h in parts:
        if row["id"] in seen or (h is not None and not np.isfinite(h).any()):
            continue  # the same station in two sources: the first one stays
        seen.add(row["id"])
        rows.append(
            row | dict(ocean=ocean_of(row["lat"], row["lon"]), ppsd=h is not None)
        )
        if h is not None:
            hist.append(h)
    t = pd.DataFrame(rows).round({"lat": 4, "lon": 4, "depth_m": 1})
    t.to_csv(a.out / "stations.csv", index=False)
    # share of the windows in 1/10000, 65535 = no value
    hist = np.array(hist)
    packed = np.where(np.isfinite(hist), np.round(np.nan_to_num(hist) * 10000), 65535).astype("u2")  # fmt: skip
    np.savez_compressed(a.out / "histograms.npz", id=t.id[t.ppsd].to_numpy(str), period_s=PERIOD, level_db=LEVEL, share=packed,
                        buoy_depth_m=CHOSEN, buoy_mean=(total / np.maximum(count, 1)[:, None]).astype("f4"), buoy_count=count)  # fmt: skip
    print(t.groupby(["group", "ppsd"]).size().to_string())


if __name__ == "__main__":
    main()
