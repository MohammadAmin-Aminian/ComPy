"""One median sea-surface spectrum per wave buoy (last year of its record), for the limits per ocean.

python docs/ocean_limits/o01_buoy_spectra.py $WORK compy_pressure/reference_data/buoy_spectra_2026-12.csv
Needs cartopy (land map) and h5py (Australian files). About 0.6 GB in $WORK, 5 minutes; resumable.

NDBC (141 buoys): hourly spectra of one year. CDIP (187): one spectrum every 3 h. Australian buoys (81): one every 3 h from
the open S3 bucket of the IMOS. A buoy is used if at least 60 degrees of its horizon are free of land up to 300 km, its record
has 120 days or more, and its units are right (the 22 files of New South Wales give wave heights of 65-96 m: left out).
"""

import io
import re
import sys
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import quote
from urllib.request import urlopen

import numpy as np
import pandas as pd

from compy_pressure.acquisition import wave_ppsd as wp
from compy_pressure.acquisition import waves
from compy_pressure.atlas.ocean_limits import BELOW_RESOLUTION, ocean_of

S3 = "https://imos-data.s3-ap-southeast-2.amazonaws.com/"
NAMES = {"ndbc": "NDBC", "cdip": "CDIP", "aodn": "AODN"}


def cdip(row):
    base = row.url.rsplit("_", 1)[0]
    for url in (base + "_historic.nc", row.url):  # some buoys have no joined file
        try:
            n = waves.dap_shapes(url)["waveEnergyDensity"][0][1]
        except Exception:  # noqa: BLE001
            continue
        t = waves.dap(url, "waveTime", (0, n - 1)).astype("int64")
        f = waves.dap(url, "waveFrequency", (0, 63)).astype(float)
        a = int(np.searchsorted(t, t[-1] - 366 * 86400))
        step = max(1, int(round(10800 / np.median(np.diff(t[a:])))))
        part = f"[{a}:{step}:{n - 1}]"
        e = waves.parse_dods(waves.http(f"{url}.dods?waveEnergyDensity.waveEnergyDensity{part}[0:1:63]", timeout=120)).astype(float)  # fmt: skip
        flag = waves.parse_dods(waves.http(f"{url}.dods?waveFlagPrimary{part}"))
        e[(flag != 1)] = np.nan
        return t[a::step][: len(e)], f, np.where(e < 0, np.nan, e)
    raise ValueError("no spectra")


def s3_list(prefix):
    x = ET.fromstring(urlopen(f"{S3}?list-type=2&prefix={quote(prefix)}", timeout=60).read())  # fmt: skip
    ns = x.tag.split("}")[0] + "}"
    return [(c.find(ns + "Key").text, int(c.find(ns + "Size").text)) for c in x.iter(ns + "Contents")]  # fmt: skip


def aodn(row, max_bytes=120e6):
    import h5py

    folder = row.url.split("/dodsC/")[1].rsplit("/", 1)[0].replace("WAVE-RAW-DISPLACEMENTS", "WAVE-SPECTRA") + "/"  # fmt: skip
    files = [x for x in s3_list(folder) if x[0].endswith(".nc")]
    files.sort(key=lambda x: re.search(r"_(\d{8})", x[0])[1], reverse=True)
    times, spectra, grid, end, size = [], [], None, None, 0
    for key, n in files:
        if times and size + n > max_bytes:
            break
        size += n
        d = h5py.File(io.BytesIO(urlopen(S3 + quote(key), timeout=120).read()))
        units = d["TIME"].attrs["units"]
        t = waves.cf_times(d["TIME"][:], units.decode() if isinstance(units, bytes) else str(units))  # fmt: skip
        e, f = d["ENERGY"][:].astype(float), d["FREQUENCY"][:].astype(float)
        e = e.T if e.shape[0] != len(t) and e.shape[1] == len(t) else e
        e[(e < 0) | (e > 1e4)] = np.nan
        grid, end = f if grid is None else grid, end or t[-1]
        inside = t >= end - pd.Timedelta("366D")
        step = max(1, round(pd.Timedelta("3h") / np.median(np.diff(t))))
        e = e[inside][::step]
        if len(f) != len(grid) or not np.allclose(f, grid):
            e = np.array([np.interp(grid, f, x) for x in e]).reshape(-1, len(grid))
        times.append(t[inside][::step].values.astype("datetime64[s]").astype("int64"))
        spectra.append(e)
        if t[0] < end - pd.Timedelta("360D"):
            break
    return np.concatenate(times), grid, np.concatenate(spectra)


def ndbc(row):
    s = waves.read(row, 366.0)
    return s.times.values.astype("datetime64[s]").astype("int64"), s.frequency, s.psd


def open_degrees(rows, reach_km=300.0):
    """Degrees of the horizon without land up to ``reach_km`` (72 directions)."""
    import cartopy.io.shapereader as shp
    import shapely
    from cartopy.geodesic import Geodesic

    file = shp.Reader(shp.natural_earth("10m", "physical", "land"))
    land = np.array([g for r in file.records() for g in getattr(r.geometry, "geoms", [r.geometry])])  # fmt: skip
    box, sphere = shapely.bounds(land), Geodesic()
    azimuth, distance = np.arange(0, 360, 5), np.geomspace(1, reach_km, 60) * 1e3
    out = []
    for r in rows:
        ends = np.asarray(sphere.direct(np.array([[r.lon, r.lat]] * (72 * 60)), np.repeat(azimuth, 60), np.tile(distance, 72)))  # fmt: skip
        hit = np.zeros(len(ends), bool)
        x0 = r.lon + (ends[:, 0] - r.lon + 180) % 360 - 180
        for shift in (-360, 0, 360):  # across the date line
            x, y = x0 + shift, ends[:, 1]
            a, b, c, d = x.min(), y.min(), x.max(), y.max()
            for p in land[(box[:, 0] <= c) & (box[:, 2] >= a) & (box[:, 1] <= d) & (box[:, 3] >= b)]:  # fmt: skip
                k = shapely.clip_by_rect(p, a - 0.1, b - 0.1, c + 0.1, d + 0.1)
                if not k.is_empty:
                    shapely.prepare(k)
                    hit |= shapely.contains_xy(k, x, y)
        out.append(5 * int((~hit.reshape(72, 60).any(axis=1)).sum()))
    return out


def main(work, path):
    raw = Path(work) / "buoys"
    raw.mkdir(parents=True, exist_ok=True)
    s = waves.read_list("surface")
    s = s[s.reader.isin(NAMES)].drop_duplicates(["source", "station"])
    rows = list(s.itertuples())

    def one(r):
        file = raw / f"{r.id}.npz"
        if not file.exists():
            try:
                t, f, e = {"cdip": cdip, "aodn": aodn, "ndbc": ndbc}[r.reader](r)
            except Exception as error:  # noqa: BLE001 - one bad buoy must not stop the others
                print(f"{r.id}: {type(error).__name__}: {str(error)[:120]}", flush=True)
                return None
            np.savez_compressed(file, t=t, f=f, e=np.asarray(e, "f4"))
        with np.load(file) as z:
            return z["t"], z["f"].astype(float), z["e"].astype(float)

    with ThreadPoolExecutor(6) as pool:
        data = list(pool.map(one, rows))
    period = 1 / wp.FREQUENCY
    keep = (period >= 2.9) & (period <= 30)
    out = []
    for r, angle, d in zip(rows, open_degrees(rows), data, strict=True):
        if d is None:
            continue
        t, f, e = d
        days = len(np.unique(t // 86400))
        db = np.nanmedian(wp.levels(waves.Spectra(pd.DatetimeIndex([]), f, e)), axis=0)[keep]  # fmt: skip
        db = np.where(db < -90, BELOW_RESOLUTION, db)
        why = "sheltered" if angle < 60 else "short" if days < 120 else "units" if r.id.startswith("AODN_NSW") else ""  # fmt: skip
        if not np.isfinite(db).all():
            why = why or "band"
        ocean = ocean_of(r.lat, r.lon)
        why = why or ("no set for this sea" if ocean == "none" else "")
        out.append(dict(id=r.id, source=NAMES[r.reader], lat=round(r.lat, 4), lon=round(r.lon, 4), ocean=ocean, open_deg=angle, days=days,
                        spectra=len(e), use=not why, why_not=why, **{f"T{p:.4g}": round(float(v), 2) for p, v in zip(period[keep], db, strict=True)}))  # fmt: skip
    out = pd.DataFrame(out).sort_values(["ocean", "id"])
    out.to_csv(path, index=False)
    print(out[out.use].groupby(["ocean", "source"]).size().to_string())
    print(out.why_not.value_counts().to_string())


if __name__ == "__main__":
    main(*sys.argv[1:3])
