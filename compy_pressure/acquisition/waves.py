# SPDX-License-Identifier: GPL-3.0-only
"""Pressure gauges and sea-surface sensors that no FDSN centre serves: the list, one reader per source, a partial download.

Two lists are shipped, never mixed:

* ``seafloor``: absolute pressure at the seabed (cabled gauges, moorings, tripods, reef loggers), in Pa after reading;
* ``surface``: height of the sea surface (wave buoys), in m, or its spectrum in m2/Hz. It is **not** pressure: it says what
  the waves above were, and linear theory (``atlas.depth_limits.surface_to_seafloor``) turns it into expected pressure.

Rows without a ``reader`` are open data in archives (zip, Matlab) that must be fetched whole and converted by hand.
"""

from __future__ import annotations

import gzip
import io
import re
import threading
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from importlib import resources
from pathlib import Path
from urllib.parse import quote, urlparse

import numpy as np
import pandas as pd

from .sources import http

LISTS = {"seafloor": "seafloor_pressure_other_2026-12.csv", "surface": "sea_surface_2026-12.csv"}  # fmt: skip
PSI, DBAR = 6894.757293168, 1e4
PA_PER_M = 1025.0 * 9.81  # metres of sea water -> Pa
PER_HOST = 2
SETTINGS = ("deep", "slope", "shelf", "nearshore", "lagoon")
TO_PA = {"mbar": 100.0, "millibar": 100.0, "millibars": 100.0, "dbar": DBAR, "decibar": DBAR, "decibars": DBAR, "pa": 1.0, "kpa": 1e3, "psi": PSI}  # fmt: skip


@dataclass
class Segment:
    """Evenly sampled values (Pa or m) from ``start`` (naive UTC)."""

    start: pd.Timestamp
    fs: float
    data: np.ndarray


@dataclass
class Spectra:
    """Spectra already computed by the provider: ``psd[time, frequency]`` in m2/Hz or Pa2/Hz."""

    times: pd.DatetimeIndex
    frequency: np.ndarray
    psd: np.ndarray


def read_list(kind="seafloor", path=None):
    path = path or resources.files("compy_pressure.reference_data") / LISTS[kind]
    text = {c: str for c in ("id", "source", "station", "sta", "sensor", "setting", "sampling", "reader", "variable", "url", "licence", "note")}  # fmt: skip
    t = pd.read_csv(str(path), dtype=text, parse_dates=["start", "end"])
    t[list(text)] = t[list(text)].fillna("")
    t["kind"] = kind
    return t


def select(t, sources=None, stations=None, settings=None, ready=False):
    if sources:
        t = t[t.source.isin(sources)]
    if stations:
        t = t[t.station.isin(stations) | t.id.isin(stations)]
    if settings:
        t = t[t.setting.isin(settings)]
    return t[t.reader != ""] if ready else t


def summary(t):
    """Stations (places) and sensors of each source; several rows of one place are deployments."""
    rows = []
    for source, g in t.groupby("source", sort=False):
        place = g.groupby("station").agg(sensors=("sensors", "max"))
        rows.append(dict(source=source, places=len(place), sensors=int(place.sensors.sum()), deployments=len(g),
                         by_program=int((g.reader != "").sum()), depth_min_m=g.depth_m.min(), depth_max_m=g.depth_m.max(),
                         fs=" / ".join(f"{x:g}" for x in sorted(g.fs.dropna().unique())),
                         first=g.start.min(), last=g.end.max(), whole_gb=round(g.size_gb.sum(), 1)))  # fmt: skip
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------------------------- OPeNDAP, without netCDF4

XDR = {"Float32": ">f4", "Float64": ">f8", "Int32": ">i4", "UInt32": ">u4", "Int16": ">i4", "UInt16": ">u4", "Byte": "u1"}  # fmt: skip


def dap_text(url, what):
    return http(f"{url}.{what}").decode("utf-8", "replace")


def dap_shapes(url):
    """``{variable: ((dimension, length), ...)}`` from the DDS."""
    found = re.findall(r"\b\w+ (\w+)((?:\[\w+ = \d+\])*);", dap_text(url, "dds"))
    return {name: tuple((d, int(n)) for d, n in re.findall(r"\[(\w+) = (\d+)\]", dims)) for name, dims in found}  # fmt: skip


def dap_attribute(das, variable, name):
    block = re.search(rf"^\s*{re.escape(variable)} \{{(.*?)^\s*\}}", das, re.S | re.M)
    value = re.search(rf'\b{name} "?([^";\n]+)', block[1]) if block else None
    return value[1].strip() if value else ""


def parse_dods(body):
    """First array of a DAP2 binary reply (the data come first even when the variable is a Grid)."""
    head, _, data = body.partition(b"\nData:\n")
    if not data:
        raise ValueError(head[:200].decode("utf-8", "replace") or "empty OPeNDAP reply")
    kind, dims = re.search(rb"\b(Float32|Float64|U?Int32|U?Int16|Byte) \w+((?:\[[^\]]*\])*);", head).groups()  # fmt: skip
    dtype, shape = np.dtype(XDR[kind.decode()]), [int(n) for n in re.findall(rb"(\d+)\]", dims)]  # fmt: skip
    if not shape:
        return np.frombuffer(data, dtype, 1).astype(dtype.newbyteorder("="))
    n = int.from_bytes(data[:4], "big")
    return (
        np.frombuffer(data, dtype, n, 8).reshape(shape).astype(dtype.newbyteorder("="))
    )


def dap(url, variable, *ranges):
    """Values of one variable; ``ranges`` are (first, last) indices, both included."""
    index = "".join(f"[{a}:1:{b}]" for a, b in ranges)
    return parse_dods(http(f"{url}.dods?{quote(variable + index)}", timeout=120))


def cf_times(values, units):
    """Times from CF units (``seconds since ...``)."""
    unit, origin = re.match(r"\s*(\w+?)s? since (.+)", units).groups()
    scale = {"day": 86400.0, "hour": 3600.0, "minute": 60.0, "min": 60.0, "second": 1.0, "sec": 1.0, "millisecond": 1e-3, "msec": 1e-3, "microsecond": 1e-6}[unit.lower()]  # fmt: skip
    t0 = pd.Timestamp(re.sub(r"\s*(UTC|GMT|Z|[+-]00:?00)\s*$", "", origin.strip()))
    # whole days apart from the rest: a float cannot hold nanoseconds over decades
    seconds = np.asarray(values, dtype=float) * scale
    return t0 + pd.to_timedelta(np.round(seconds * 1e3).astype("int64"), unit="ms")


# ------------------------------------------------------------------------------------------------------------- helpers


def split(start, fs, x, shortest=2.0):
    """Segments between missing samples; pieces shorter than ``shortest`` seconds are dropped."""
    ok = np.concatenate([[False], np.isfinite(x), [False]])
    edges = np.flatnonzero(ok[1:] != ok[:-1]).reshape(-1, 2)
    return [Segment(start + pd.Timedelta(a / fs, "s"), fs, np.asarray(x[a:b], dtype=float))
            for a, b in edges if (b - a) >= shortest * fs]  # fmt: skip


def under_water(segments, metres=5.0):
    """Without the bursts recorded on deck: their mean is far from that of the deployment."""
    if not segments:
        return segments
    level = np.array([s.data.mean() for s in segments])
    return [s for s, v in zip(segments, level, strict=True) if abs(v - np.median(level)) < metres * DBAR]  # fmt: skip


def smooth(f, p, width=0.06):
    """Mean PSD (last axis) in bins of ``width`` decades of frequency, and the number of frequencies in each bin."""
    edges = 10 ** np.arange(np.log10(f[0]), np.log10(f[-1]) + width, width)
    k = np.digitize(f, edges)
    bins = np.unique(k)
    mean = np.stack([p[..., k == i].mean(axis=-1) for i in bins], axis=-1)
    return np.array([f[k == i].mean() for i in bins]), mean, np.array([(k == i).sum() for i in bins])  # fmt: skip


def window_psds(record, window_s=3600.0):
    """Frequencies and one periodogram per window. The window is never longer than a typical burst of the record."""
    from scipy.signal import detrend, periodogram

    n = int(np.median([len(s.data) for s in record]))
    n = min(n, int(window_s * record[0].fs))
    out = []
    for s in record:
        for a in range(0, len(s.data) - n + 1, n):
            f, p = periodogram(detrend(s.data[a : a + n]), s.fs, window="hann")
            out.append(p[1:])
    return f[1:], np.array(out)


def spectrum(record, window_s=3600.0):
    """Frequency and median PSD of a record: whole windows of its bursts, or the provider's spectra."""
    if isinstance(record, Spectra):
        return record.frequency, np.nanmedian(record.psd, axis=0)
    f, p = window_psds(record, window_s)
    return f, np.median(p, axis=0) / np.log(2.0)  # median of a chi2 with 2 dof -> mean


def write_spectrum(row, record, folder, percentiles=(5, 50, 95)):
    """``<out>/spectra/<id>.csv``: percentiles over the windows, dB re 1 Pa2/Hz (seafloor) or 1 m2/Hz (sea surface).

    The atlas needs windows of 3 h without gaps, so bursts of a few minutes cannot go through it: use this table for
    them. ``lines`` is the number of frequencies averaged per window: with one or two, 5 % and 95 % spread by chance.
    """
    if isinstance(record, Spectra):
        f, p, lines, n = record.frequency, record.psd, np.nan, len(record.times)
    else:
        f, p = window_psds(record)
        n = len(p)
        f, p, lines = smooth(f, p)
    with np.errstate(divide="ignore", invalid="ignore"):
        level = 10 * np.log10(np.nanpercentile(p, percentiles, axis=0))
    table = pd.DataFrame(dict(period_s=1 / f, frequency_hz=f, lines=lines, windows=n))
    for q, x in zip(percentiles, level, strict=True):
        table[f"p{q:02d}_db"] = np.round(x, 2)
    path = Path(folder) / "spectra" / f"{row.id}.csv"
    path.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(path, index=False, float_format="%.6g")


def _window(row, days, start):
    """Period asked for, inside the record. Without ``start``: a tenth of the way in, after the deployment itself."""
    first = pd.Timestamp(start) if start else row.start + 0.1 * (row.end - row.start)
    last = min(first + pd.Timedelta(days=days), row.end)
    if first >= last:
        raise ValueError(f"{row.id}: nothing after {first} (record ends {row.end})")
    return first, last


# ------------------------------------------------------------------------------------------------------- one per source


def parse_wb(text):
    """OOI PRESF, SBE 26plus wave bursts: ``* index seconds_since_2000 interval count`` then psi absolute."""
    out = []
    for block in re.split(r"^\*", text, flags=re.M)[1:]:
        head, _, body = block.partition("\n")
        try:
            _, seconds, step, count = (float(x) for x in head.split()[:4])
            x = np.array(body.split(), dtype=float)
        except ValueError:  # text line, or a burst cut in transmission
            continue
        if len(x) == count and count * step >= 120:
            out.append(Segment(pd.Timestamp("2000-01-01") + pd.Timedelta(seconds, "s"), 1 / step, x * PSI))  # fmt: skip
    return out


def read_ooi_wb(row, days, start):
    bursts = under_water(parse_wb(http(row.url, timeout=180).decode("latin1")))
    if not bursts:
        return []
    first = pd.Timestamp(start) if start else bursts[0].start
    return [b for b in bursts if first <= b.start < first + pd.Timedelta(days=days)]


def _daily_files(url, first, last):
    """OOI raw server: ``<instrument>/<year>/<month>/..._<yyyymmdd>T<hhmm>_UTC.dat``."""
    out = []
    for month in pd.period_range(first, last, freq="M"):
        folder = f"{url}{month.year}/{month.month:02d}/"
        for name in re.findall(r'href="([^"/?]+\.dat)"', http(folder).decode("latin1")):
            day = re.search(r"_(\d{8}T\d{4})", name)
            if day and first.normalize() <= pd.Timestamp(day[1]) < last.normalize() + pd.Timedelta(days=1):  # fmt: skip
                out.append((pd.Timestamp(day[1]), folder + name))
    return [u for _, u in sorted(out)]


def _even(times_s, x, fs, origin, bridge_s=0.0):
    """Values put on an even time axis (nearest sample). Gaps up to ``bridge_s`` are interpolated, others left out."""
    i = np.round((times_s - times_s[0]) * fs).astype(int)
    keep = (i >= 0) & (i < 3 * 86400 * fs)
    grid = np.full(i[keep].max() + 1, np.nan)
    grid[i[keep]] = x[keep]
    hole = ~np.isfinite(grid)
    if bridge_s and hole.any():
        edges = np.flatnonzero(np.diff(np.concatenate([[0], hole.view(np.int8), [0]]))).reshape(-1, 2)  # fmt: skip
        full = np.interp(np.arange(len(grid)), np.flatnonzero(~hole), grid[~hole])
        for a, b in edges[(edges[:, 1] - edges[:, 0]) <= bridge_s * fs]:
            grid[a:b] = full[a:b]
    return split(origin + pd.Timedelta(times_s[0], "s"), fs, grid, shortest=60.0)


def slower(x, keep, pad=20):
    """Every ``keep``-th sample after an anti-alias filter. The ends are mirrored: the filter would ring there by kPa."""
    from scipy.signal import decimate

    n = min(pad * keep, (len(x) - 1) // keep * keep)
    long = np.pad(x, n, mode="reflect", reflect_type="odd")
    level = long.mean()
    y = decimate(long - level, keep, ftype="fir") + level
    return y[n // keep : n // keep + -(-len(x) // keep)]


def without_glitches(x, fs, limit=1000.0):
    """BOTPT gauges emit single pulses of about 32 kPa that die out in 0.4 s, all of one shape: bridged by a line.

    A pulse is a run above ``limit`` (Pa, from the running median) shorter than half a second with nothing else within
    2 s; an earthquake shakes longer and is kept.
    """
    from scipy.ndimage import median_filter

    hit = np.flatnonzero(
        np.abs(x - median_filter(x, int(2 * fs) + 1, mode="nearest")) > limit
    )
    if not len(hit):
        return x
    x = x.copy()
    k = np.arange(len(x))
    bad = np.zeros(len(x), dtype=bool)
    for group in np.split(hit, np.flatnonzero(np.diff(hit) > 2 * fs) + 1):
        if group[-1] - group[0] < fs / 2:
            bad[max(0, group[0] - 3) : group[-1] + int(0.8 * fs)] = True
    if bad.any() and not bad.all():
        x[bad] = np.interp(k[bad], k[~bad], x[~bad])
    return x


def parse_nano(text, keep=10):
    """BOTPT: ``NANO,P,2020/03/04 23:59:58.700,<psi>,<degC>`` at 20 Hz; averaged by ``keep`` after an anti-alias filter."""
    found = re.findall(r"^NANO,[PV],(\d{4})/(\d\d)/(\d\d) (\d\d):(\d\d):(\d\d\.\d+),([\d.]+),", text, re.M)  # fmt: skip
    if not found:
        return []
    a = np.array(found, dtype=float)
    day = pd.Timestamp(int(a[0, 0]), int(a[0, 1]), int(a[0, 2]))
    days = (a[:, 2] != a[0, 2]) * 1.0
    seconds = days * 86400 + a[:, 3] * 3600 + a[:, 4] * 60 + a[:, 5]
    return [Segment(s.start, s.fs / keep, slower(without_glitches(s.data, s.fs), keep))
            for s in _even(seconds, a[:, 6] * PSI, 20.0, day, bridge_s=1.0)]  # fmt: skip


def read_ooi_botpt(row, days, start):
    first, last = _window(row, days, start)
    files = _daily_files(row.url, first, last)
    for _ in range(
        12
    ):  # the instrument was off or being replaced: go on month by month
        if files or last >= row.end:
            break
        first, last = last, min(last + pd.Timedelta(days=31), row.end)
        files = _daily_files(row.url, first, last)
    out = []
    for url in files[: int(np.ceil(days))]:
        out += parse_nano(http(url, timeout=300).decode("latin1"))
    return out


def read_usgs(row, days, start):
    """USGS THREDDS: ``P[time]`` (continuous) or ``P[time][sample]`` (bursts), in mbar or dbar."""
    shape, das = dap_shapes(row.url), dap_text(row.url, "das")
    p = shape[row.variable]
    scale = TO_PA[dap_attribute(das, row.variable, "units").lower()]
    fill = dap_attribute(das, row.variable, "_FillValue")
    first, last = _window(row, days, start)
    n = p[0][1]
    span = (row.end - row.start) / pd.Timedelta("1s")
    a = int(n * ((first - row.start) / pd.Timedelta("1s")) / span)
    b = min(
        n - 1,
        a + max(0, int(np.ceil(n * ((last - first) / pd.Timedelta("1s")) / span)) - 1),
    )
    head = [(a, b)] + [(0, 0)] * (len(shape["time"]) - 1)
    units = dap_attribute(das, "time", "units")
    if len(p) == 1:
        head = [(a, a)]
    t = dap(row.url, "time", *head).ravel()
    if "since" in units:
        t = cf_times(t, units)
    else:  # EPIC: true Julian day + milliseconds since midnight
        day = pd.Timestamp("1968-05-23") + pd.to_timedelta(
            t.astype("int64") - 2440000, unit="D"
        )
        t = day + pd.to_timedelta(dap(row.url, "time2", *head).ravel().astype("int64"), unit="ms")  # fmt: skip
    if len(p) == 1:
        blocks = [dap(row.url, row.variable, (i, min(b, i + 1_999_999))) for i in range(a, b + 1, 2_000_000)]  # fmt: skip
        x = [np.concatenate(blocks)]
    else:
        step = max(1, 2_000_000 // p[1][1])
        blocks = [dap(row.url, row.variable, (i, min(b, i + step - 1)), (0, p[1][1] - 1)) for i in range(a, b + 1, step)]  # fmt: skip
        x = np.concatenate(blocks)
    out = []
    for t0, v in zip(t, x, strict=True):
        v = np.asarray(v, dtype=float)
        v[(np.abs(v) > 1e9) | (v == (float(fill) if fill else np.nan))] = np.nan
        out += split(t0, row.fs, v * scale, shortest=120.0)
    return under_water(out)


def read_cdip(row, days, start):
    """CDIP buoy: vertical displacement at 1.28 Hz of one deployment (m)."""
    n = dap_shapes(row.url)["xyzZDisplacement"][0][1]
    fs = round(float(dap(row.url, "xyzSampleRate")[0]), 4)
    t0 = pd.Timestamp(int(dap(row.url, "xyzStartTime")[0]) - float(dap(row.url, "xyzFilterDelay")[0]), unit="s")  # fmt: skip
    if start:
        firsts = [int(max(0.0, (pd.Timestamp(start) - t0) / pd.Timedelta("1s")) * fs)]
        if firsts[0] >= n:
            raise ValueError(f"{row.id}: nothing after {start}")
    else:
        firsts = [n // 10, 4 * n // 10, 7 * n // 10]  # the first may fall in a gap
    for a in firsts:
        part = (a, min(n - 1, a + int(days * 86400 * fs) - 1))
        z = dap(row.url, "xyzZDisplacement", part).astype(float)
        flag = dap(
            row.url, "xyzFlagPrimary", part
        )  # 1 good, 2 not evaluated, 3 questionable, 4 bad, 9 missing
        z[(np.abs(z) > 50) | (flag > 3)] = np.nan
        out = split(t0 + pd.Timedelta(a / fs, "s"), fs, z, shortest=600.0)
        if out:
            return out
    return []


def read_aodn(row, days, start):
    """Australian Spotter buoys: vertical displacement of one file (m)."""
    n = dap_shapes(row.url)["ZDIS"][0][1]
    units = dap_attribute(dap_text(row.url, "das"), "TIME", "units")
    if start:
        coarse = cf_times(dap(row.url, "TIME", (0, n - 1)), units)
        a = int(np.searchsorted(coarse, pd.Timestamp(start)))
    else:
        a = n // 10
    b = min(n - 1, a + int(days * 86400 * row.fs) - 1)
    if a > b:
        raise ValueError(f"{row.id}: nothing after {start}")
    t = cf_times(dap(row.url, "TIME", (a, b)), units)
    z = dap(row.url, "ZDIS", (a, b)).astype(float)
    z[np.abs(z) > 50] = np.nan
    seconds = ((t - t[0]) / pd.Timedelta("1s")).to_numpy()
    out = []
    cuts = np.flatnonzero(np.diff(seconds) > 1.5 / row.fs) + 1
    for i in np.split(np.arange(len(z)), cuts):
        out += split(t[i[0]], row.fs, z[i], shortest=600.0)
    return out


def parse_ndbc(text):
    """NDBC yearly file of hourly spectra (m2/Hz): ``#YY MM DD hh mm .0200 .0325 ...``."""
    lines = text.splitlines()
    names = lines[0].lstrip("#").split()
    k = next(i for i, x in enumerate(names) if x.startswith((".", "0.")))
    f = np.array(names[k:], dtype=float)
    a = np.array([x.split() for x in lines[1:] if not x.startswith("#") and len(x.split()) == len(names)], dtype=float)  # fmt: skip
    if not len(a):
        return Spectra(pd.DatetimeIndex([]), f, np.empty((0, len(f))))
    year = np.where(a[:, 0] < 100, a[:, 0] + 1900, a[:, 0]).astype(int)
    minute = a[:, 4] if k == 5 else 0
    t = pd.to_datetime(dict(year=year, month=a[:, 1], day=a[:, 2], hour=a[:, 3], minute=minute))  # fmt: skip
    p = a[:, k:]
    p[p >= 99] = np.nan  # 99.00 and 999.0 are missing values
    return Spectra(pd.DatetimeIndex(t), f, p)


def _cut(s, days, start):
    first = pd.Timestamp(start) if start else s.times[0]
    ok = (s.times >= first) & (s.times < first + pd.Timedelta(days=days))
    return Spectra(s.times[ok], s.frequency, s.psd[ok])


def read_ndbc(row, days, start):
    year = pd.Timestamp(start).year if start else row.end.year
    body = http(f"{row.url}{row.station}w{year}.txt.gz")
    if not body:
        raise ValueError(f"{row.id}: no file for {year}")
    return _cut(parse_ndbc(gzip.decompress(body).decode("latin1")), days, start)


def read_frf(row, days, start):
    """Duck pier (FRF): hourly or half-hourly spectra of one month; pressure spectra (m2/Hz of water) go to Pa2/Hz."""
    url = row.url
    if start:  # one file a month: .../<year>/..._<yyyymm>.nc
        url = re.sub(r"/\d{4}/([^/]+_)\d{6}\.nc$", f"/{pd.Timestamp(start):%Y}/\\g<1>{pd.Timestamp(start):%Y%m}.nc", url)  # fmt: skip
    n = dap_shapes(url)[row.variable]
    t = cf_times(dap(url, "time", (0, n[0][1] - 1)), dap_attribute(dap_text(url, "das"), "time", "units"))  # fmt: skip
    p = dap(url, row.variable, *((0, k - 1) for _, k in n)).astype(float)
    p[(p < 0) | (p > 1e12)] = np.nan
    if row.variable.startswith("pressure"):
        p *= PA_PER_M**2
    return _cut(Spectra(t, dap(url, "waveFrequency", (0, n[1][1] - 1)).astype(float), p), days, start)  # fmt: skip


def read_erddap(row, days, start):
    """Pressure in decibar from an ERDDAP table (INGV: SMART cable, NEMO-SN1), asked for two days at a time."""
    first, last = _window(row, days, start)
    times, values = [], []
    while first < last:
        stop = min(first + pd.Timedelta(days=2), last)
        span = f"&time%3E={first:%Y-%m-%dT%H:%M:%SZ}&time%3C={stop:%Y-%m-%dT%H:%M:%SZ}"
        body = http(f"{row.url}.csv?time,{row.variable}{span}", timeout=300)
        if body:
            t = pd.read_csv(io.BytesIO(body), skiprows=[1])
            times.append(pd.to_datetime(t.time, utc=True).dt.tz_localize(None))
            values.append(pd.to_numeric(t[row.variable], errors="coerce"))
        first = stop
    if not times:
        return []
    fs = 1.0 / round(
        1.0 / row.fs
    )  # the list has it rounded: 0.0667 Hz drifts by a sample in some weeks
    pressure = pd.concat(values).to_numpy(float) * DBAR
    return under_water(regular(pd.concat(times), pressure, fs))


def regular(times, x, fs, bridge=2):
    """Samples with (whole-second) time stamps on an even grid; at most ``bridge`` missing samples are interpolated."""
    times = pd.DatetimeIndex(times)
    # floor(x + 0.5), not round(): a clock that slips by half a sample must not send two samples to the same place
    i = np.floor((times - times[0]).total_seconds().to_numpy() * fs + 0.5).astype(int)
    keep = i >= 0
    grid = np.full(i[keep].max() + 1, np.nan)
    grid[i[keep]] = x[keep]
    hole = ~np.isfinite(grid)
    edges = np.flatnonzero(np.diff(np.concatenate([[0], hole, [0]]))).reshape(-1, 2)
    k = np.arange(len(grid))
    filled = np.interp(k, k[~hole], grid[~hole])
    for a, b in edges:
        if b - a <= bridge:
            grid[a:b] = filled[a:b]
    return split(times[0], fs, grid, shortest=20 / fs)


READERS = {"ooi_wb": read_ooi_wb, "ooi_botpt": read_ooi_botpt, "usgs": read_usgs,
           "cdip": read_cdip, "aodn": read_aodn, "ndbc": read_ndbc, "frf": read_frf, "erddap": read_erddap}  # fmt: skip


def read(row, days=14.0, start=None):
    """Record of one row of the list: a list of :class:`Segment` or a :class:`Spectra`."""
    if not row.reader:
        raise ValueError(f"{row.id}: fetch {row.url} by hand ({row.note})")
    return READERS[row.reader](row, days, start)


# -------------------------------------------------------------------------------------------------------------- output


def seed_id(row, fs):
    from .. import dart

    return "XX", row.sta, "", dart.channel_code(1.0 / fs)


def write_seafloor(row, record, folder):
    """SDS day files (integer counts) and StationXML (counts -> Pa), like the converted DART records.

    Network ``XX`` is the code reserved for data without a registered network: do not publish the files under it.
    """
    from obspy import Stream, Trace, UTCDateTime

    from .. import dart
    from .download import _write, sds_path

    fs = record[0].fs
    top = max(np.abs(s.data).max() for s in record)
    gain = next(g for g in (100.0, 40.0, 10.0) if top * g < 2**31)
    net, sta, loc, cha = seed_id(row, fs)
    settings = dict(dart.DEFAULTS, network=net, counts_per_pa=gain, sensor_description=row.sensor,
                    network_description="Not registered: open data outside the FDSN centres")  # fmt: skip
    end = record[-1].start + pd.Timedelta(len(record[-1].data) / fs, "s")
    meta = dart.DeploymentMeta(
        wmo=sta, deployment_id=row.id, location=loc, latitude=row.lat, longitude=row.lon, depth_m=float(row.depth_m),
        depth_source="list", start=record[0].start.isoformat(), end=end.isoformat(), interval_s=1.0 / fs,
        sensor_make="", sensor_model=row.sensor, provider=row.source, notes=[row.url, row.licence])  # fmt: skip
    inventory = dart.to_inventory(meta, settings)
    station = inventory[0][0]
    station.site.name, station.site.description = f"{row.source} {row.station}", row.id
    station[0].description = row.id
    path = Path(folder) / "StationXML" / f"{net}.{sta}.{loc}.{cha}.xml"
    path.parent.mkdir(parents=True, exist_ok=True)
    inventory.write(str(path), format="STATIONXML")
    header = dict(network=net, station=sta, location=loc, channel=cha, sampling_rate=fs)
    days = {}
    for s in record:
        counts, first = np.round(s.data * gain).astype(np.int32), 0
        while first < len(
            counts
        ):  # cut at midnight by sample number: no sample lost or written twice
            start = s.start + pd.Timedelta(first / fs, "s")
            day = start.normalize()
            left = (day + pd.Timedelta(days=1) - start).total_seconds() * fs
            last = first + max(1, int(np.ceil(left - 1e-3)))
            part = Trace(counts[first:last], dict(header, starttime=UTCDateTime(start.isoformat())))  # fmt: skip
            days.setdefault(day, Stream()).append(part)
            first = last
    size = 0
    for day, stream in days.items():
        buffer = io.BytesIO()
        stream.write(buffer, format="MSEED", encoding="STEIM2", reclen=4096)
        _write(sds_path(folder, net, sta, loc, cha, day), buffer.getvalue())
        size += buffer.tell()
    return size


def write_surface(row, record, folder):
    """Displacement as MiniSEED in metres (float), provider's spectra as CSV: ``<out>/surface/``, never in the SDS."""
    folder = Path(folder) / "surface"
    folder.mkdir(parents=True, exist_ok=True)
    if isinstance(record, Spectra):
        path = folder / f"{row.id}.csv"
        table = pd.DataFrame(
            record.psd, index=record.times, columns=np.round(record.frequency, 5)
        )
        table.index.name = "time_utc \\ frequency_hz"
        table.to_csv(path)
        return path.stat().st_size
    from obspy import Stream, Trace, UTCDateTime

    path = folder / f"{row.id}.mseed"
    Stream([Trace(s.data.astype(np.float32), dict(network="XX", station=row.sta, channel="BLZ", sampling_rate=s.fs,
                                                  starttime=UTCDateTime(s.start.isoformat()))) for s in record]
           ).write(str(path), format="MSEED")  # fmt: skip
    return path.stat().st_size


def fetch_one(row, folder, days, start=None):
    out = dict(
        kind=row.kind,
        id=row.id,
        source=row.source,
        station=row.station,
        verdict="",
        mb=0.0,
    )
    try:
        record = read(row, days, start)
        n = len(record.times) if isinstance(record, Spectra) else len(record)
        if not n:
            return dict(out, verdict="no data")
        if isinstance(record, Spectra):
            if not np.nanmax(record.psd, initial=0.0) > 0:
                return dict(out, verdict="empty spectra")
            out.update(first=record.times[0], last=record.times[-1], hours=n)
        else:
            if np.median([np.std(s.data) for s in record]) == 0:
                return dict(out, verdict="flat")
            seconds = sum(len(s.data) / s.fs for s in record)
            out.update(first=record[0].start, last=record[-1].start, hours=round(seconds / 3600, 1), fs=record[0].fs)  # fmt: skip
        # pressure spectra (Duck) are not a time series: they go with the other tables, not into the SDS
        table = row.kind == "surface" or isinstance(record, Spectra)
        size = (write_surface if table else write_seafloor)(row, record, folder)
        write_spectrum(row, record, folder)
        return dict(out, verdict="kept", mb=round(size / 1e6, 2))
    except Exception as error:  # noqa: BLE001 - one bad file must not stop the others
        return dict(out, verdict=f"error: {type(error).__name__}: {error}"[:200])


def fetch(
    t,
    folder,
    days=14.0,
    start=None,
    max_gb=None,
    min_free_gb=20.0,
    workers=6,
    log=print,
):
    """Download a selection, at most ``PER_HOST`` requests at a time per server. Writes ``fetch_log.csv``."""
    from .download import Budget

    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    budget = Budget(folder, max_gb, min_free_gb)
    gates = {
        h: threading.Semaphore(PER_HOST) for h in {urlparse(u).netloc for u in t.url}
    }
    path = folder / "fetch_log.csv"
    done = (
        pd.read_csv(path) if path.exists() else pd.DataFrame(columns=["id", "verdict"])
    )
    todo = t[~t.id.isin(done.id[done.verdict == "kept"])]

    def one(row):
        with gates[urlparse(row.url).netloc]:
            if budget.stop_reason():
                return dict(kind=row.kind, id=row.id, source=row.source, station=row.station, verdict=budget.stop_reason(), mb=0.0)  # fmt: skip
            result = fetch_one(row, folder, days, start)
            budget.add(result["mb"] * 1e6)
            return result

    results = []
    with ThreadPoolExecutor(workers) as pool:
        for job in as_completed([pool.submit(one, r) for r in todo.itertuples()]):
            results.append(job.result())
            log(
                f"{results[-1]['id']}: {results[-1]['verdict']} ({results[-1]['mb']} MB)"
            )
    table = pd.concat([done[~done.id.isin([r["id"] for r in results])], pd.DataFrame(results)], ignore_index=True)  # fmt: skip
    table.to_csv(path, index=False)
    return table
