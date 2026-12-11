# SPDX-License-Identifier: GPL-3.0-only
"""DART bottom-pressure-recorder (BPR) data: NOAA text files to ObsPy, miniSEED and StationXML.

DART tsunameters (NOAA/PMEL design, operated by NDBC and partners) carry a Paroscientific Digiquartz absolute pressure
gauge (APG) on the seafloor. Two kinds of data exist (FORMAT_ASSUMPTIONS.md has the details and every assumption):

Recovered BPR records (NCEI, https://www.ngdc.noaa.gov/hazard/dart/)
    One file per deployment, id ``<WMO>_<YYYYMMDD>to<YYYYMMDD>``, served by THREDDS as
    ``thredds/fileServer/dart_bpr/rawdata/<WMO>/<id>.csv.gz`` (raw, "unassessed") and ``.nc``, and as
    ``processed/<WMO>/<id>_qc.csv.gz`` (quality controlled, with a tide model and residual). The CSV has ``// key:
    value`` header lines, a ``// datetime [ISO8601], <name> [<unit>], ...`` column line, then tab-separated rows.
    High-rate deployments are sampled every 15 s. "LO-RES" deployments (BPR not recovered) hold only the data sent
    in real time: mostly 15-min values with 1-min blocks around events; they are useless for noise spectra.
NDBC real-time archive (https://www.ndbc.noaa.gov/data/historical/dart/<WMO>t<YYYY>.txt.gz)
    Columns ``#YY MM DD hh mm ss T HEIGHT``, height of the water column in m, T = 1 (15-min), 2 (1-min), 3 (15-s, event
    mode); 9999 = missing. NDBC converts the recorded psia with a constant 670 mm/psia. Also LO-RES. Indian Ocean
    DART stations (56001, 56003, owned by the Australian Bureau of Meteorology) are only found here.

Only regularly sampled high-rate records (``max_interval_s``, 15 s by default) are converted for the database; the
converter refuses anything else unless asked explicitly. Tides are NOT removed. Every unexpected line, unit, column
or timing raises :class:`DartFormatError` with the file and line.

Codes (agreed with M.-A. Aminian, 9 Dec 2026): network ``DA`` (not registered at the FDSN: internal to BRUIT-FM),
station = the 5-digit WMO id, location = the deployment number at that site (``01`` = first deployment in the NCEI
inventory), channel = band code of the sampling rate + ``DH`` (the ComPy APG convention, e.g. 7D/XO ``HDH``/``LDH``):
``UDH`` at 15 s. The response is a single gain from Pa to counts.

Physics caveat: the gauge integrates over each sample interval (assumed: Paroscientific period counting over the
15 s), a boxcar whose response ``sinc(f T)`` is -3.9 dB at the Nyquist period (30 s) and -0.3 dB at 100 s. It is NOT
in the StationXML response (which is a gain only, as agreed); see :func:`boxcar_attenuation_db`.

Resolution caveat (seen on real files, 10 Dec 2026): the values are printed to 1e-4 dbar (1 Pa) but move in steps of
about 14 Pa (21413, DART 4G) or 10-40 Pa (46404, 2012-2015), and many consecutive samples are identical. This sets a
floor far above that of a research APG: the spectra of both records are flat from 30 s to about 100 s. The usable band
by sampling (37.5 s) is therefore not the band with ocean signal; :func:`pressure_resolution` reports the step and the
equivalent white floor of each converted record. FORMAT_ASSUMPTIONS.md, A11.
"""

from __future__ import annotations

import copy
import gzip
import json
import re
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np

PA_PER_DBAR = 1.0e4
PA_PER_PSI = 6894.757293168
NDBC_M_PER_PSI = (
    0.670  # NDBC realtime: "constant 670.0 mm of water/PSIA conversion factor"
)
FILL_DBAR = 9999.0
FILL_NDBC_M = 9999.0

DEFAULTS: dict = {
    "network": "DA",
    "instrument_orientation": "DH",  # ComPy APG convention (7D/XO APGs: HDH, LDH)
    "counts_per_pa": 10.0,  # 1 count = 0.1 Pa; 6894 dbar * 1e4 * 10 = 6.9e8 counts < 2**31
    "encoding": "STEIM2",
    "record_length": 4096,
    "max_interval_s": 15.0,  # only records sampled at this interval or faster go into the database
    "on_bottom_tolerance_dbar": 50.0,  # samples further than this from the median on-bottom pressure are not on the bottom
    "spike_tolerance_dbar": 5.0,  # within the on-bottom span: further than this from a 1-h running median -> gap
    "trim_start_hours": 0.0,  # extra time removed after landing (sensor settling); 0 = keep all on-bottom data
    "trim_end_hours": 0.0,
    "nyquist_fraction": 0.4,  # highest usable frequency as a fraction of the sampling rate (atlas convention)
    "atmospheric_pressure_dbar": 10.1325,  # subtracted from absolute pressure before estimating a depth
    "gravity_m_s2": 9.81,
    "sensor_description": "Paroscientific Digiquartz absolute pressure gauge (APG), DART BPR",
    "network_description": "DART bottom pressure recorders (NOAA/NDBC and partners); code DA internal to BRUIT-FM, not FDSN-registered",
}


class DartFormatError(ValueError):
    """The file does not follow the documented NOAA format (FORMAT_ASSUMPTIONS.md)."""


# ------------------------------------------------------------------------------------------- identifiers
# DART I deployments (PMEL, 1998-2004) are named by the buoy, e.g. "d165_20000718to20010701"; their WMO station
# (here 46402) comes from the inventory, see :func:`convert` ``wmo``.
DEPLOYMENT_RE = re.compile(
    r"^(?P<wmo>\d{5}|[dD]\d{3})_(?P<start>\d{8})to(?P<end>\d{8})$"
)


def parse_deployment_id(deployment_id: str) -> dict:
    """``"21413_20230712to20240626"`` -> ``{"wmo": "21413", "start": datetime64[D], "end": datetime64[D]}``; for a
    DART I name (``"d165_..."``) ``wmo`` is the buoy name in upper case (``"D165"``)."""
    m = DEPLOYMENT_RE.match(deployment_id.strip())
    if not m:
        raise DartFormatError(
            f"not a DART deployment id (WMO_YYYYMMDDtoYYYYMMDD or dNNN_YYYYMMDDtoYYYYMMDD): {deployment_id!r}"
        )
    d = m.groupdict()

    def day(s):
        return np.datetime64(f"{s[:4]}-{s[4:6]}-{s[6:]}", "D")

    return dict(wmo=d["wmo"].upper(), start=day(d["start"]), end=day(d["end"]))


def band_code(sample_rate_hz: float) -> str:
    """FDSN band code of a sampling rate (FDSN source identifiers, band codes for long-period sensors).

    ``U`` for 0.01 <= fs < 0.1 Hz (15 s and 1 min), ``V`` 0.1-1 Hz, ``L`` 1 Hz, ``M`` 1-10 Hz, ``B`` 10-80 Hz,
    ``W`` 0.001-0.01 Hz (15 min), ``R`` 0.0001-0.001 Hz.
    """
    fs = float(sample_rate_hz)
    if abs(fs - 1.0) <= 1e-6:
        return "L"
    for code, lo, hi in (("B", 10.0, 80.0), ("M", 1.0, 10.0), ("V", 0.1, 1.0), ("U", 0.01, 0.1), ("W", 0.001, 0.01),
                         ("R", 0.0001, 0.001)):  # fmt: skip
        if lo <= fs < hi:
            return code
    raise ValueError(f"no band code configured for a sampling rate of {fs} Hz")


# ------------------------------------------------------------------------------------------- records
@dataclass
class DartRecord:
    """One NOAA file: header, columns with units, times (datetime64[ms], UTC) and one float array per column."""

    path: str
    kind: str  # "ncei_raw", "ncei_qc" or "ndbc_realtime"
    header: dict
    columns: list  # [(name, unit), ...] without the time column
    times: np.ndarray
    data: dict
    sample_type: np.ndarray | None = None  # NDBC T column

    @property
    def pressure_column(self) -> str:
        for name in (
            "seafloor_pressure_abs_raw",
            "seafloor_pressure_abs_quality_controlled",
        ):
            if name in self.data:
                return name
        raise DartFormatError(
            f"{self.path}: no absolute seafloor pressure column in {list(self.data)}"
        )

    def pressure_dbar(self) -> np.ndarray:
        """Absolute seafloor pressure (dbar); fill values (9999) are NaN."""
        if self.kind == "ndbc_realtime":
            h = self.data["height_m"]
            return np.where(
                h == FILL_NDBC_M, np.nan, h / NDBC_M_PER_PSI * PA_PER_PSI / PA_PER_DBAR
            )
        p = self.data[self.pressure_column]
        return np.where(p == FILL_DBAR, np.nan, p)


def _open_text(path):
    path = Path(path)
    raw = path.read_bytes()
    if raw[:2] == b"\x1f\x8b":
        raw = gzip.decompress(raw)
    try:
        return raw.decode("ascii")
    except UnicodeDecodeError as exc:
        raise DartFormatError(f"{path}: not an ASCII text file ({exc})") from None


_COLUMN_RE = re.compile(r"^\s*([A-Za-z0-9_]+)\s*\[([^\]]+)\]\s*$")
_ISO_RE = re.compile(r"^\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}(\.\d+)?Z$")
KNOWN_UNITS = {
    "seafloor_pressure_abs_raw": "dbar",
    "seafloor_pressure_abs_quality_controlled": "dbar",
    "seafloor_pressure_abs_modelled": "dbar",
    "seafloor_pressure_residual": "dbar",
    "temperature": "K",
}


def read_ncei_csv(path) -> DartRecord:
    """Read an NCEI DART BPR CSV (raw ``<id>.csv[.gz]`` or quality-controlled ``<id>_qc.csv[.gz]``).

    Raises :class:`DartFormatError` for: a header line that is not ``// key: value`` before the column line; no
    column line; a first column other than ``datetime [ISO8601]``; a known column with another unit; a row whose
    number of tab-separated fields differs from the columns; a time not in ``YYYY-MM-DDThh:mm:ss[.f]Z``; a value
    that is not a number; no pressure column. The ``// key: value`` header lines are optional: files of 2012-2015
    were seen with the column line only (no ``Latitude`` / ``Longitude``); :func:`convert` then needs the position
    from the netCDF file or from the caller.
    """
    text = _open_text(path)
    header, columns, rows, times = {}, None, [], []
    for n, line in enumerate(text.splitlines(), start=1):
        if not line.strip():
            continue
        if line.startswith("//"):
            body = line[2:].strip()
            if columns is not None:
                raise DartFormatError(
                    f"{path}:{n}: header line after the column line: {line!r}"
                )
            if body.startswith("datetime"):
                fields = [f.strip() for f in body.split(",")]
                if fields[0] != "datetime [ISO8601]":
                    raise DartFormatError(
                        f"{path}:{n}: first column must be 'datetime [ISO8601]', got {fields[0]!r}"
                    )
                columns = []
                for f in fields[1:]:
                    m = _COLUMN_RE.match(f)
                    if not m:
                        raise DartFormatError(
                            f"{path}:{n}: column not in 'name [unit]' form: {f!r}"
                        )
                    name, unit = m.group(1), m.group(2)
                    if name in KNOWN_UNITS and unit != KNOWN_UNITS[name]:
                        raise DartFormatError(
                            f"{path}:{n}: column {name} in {unit!r}, expected {KNOWN_UNITS[name]!r}"
                        )
                    columns.append((name, unit))
                continue
            if ":" not in body:
                raise DartFormatError(
                    f"{path}:{n}: header line not in '// key: value' form: {line!r}"
                )
            key, value = body.split(":", 1)
            header[key.strip()] = value.strip()
            continue
        if columns is None:
            raise DartFormatError(f"{path}:{n}: data before the column line")
        parts = line.rstrip("\r\n").split("\t")
        if len(parts) != len(columns) + 1:
            raise DartFormatError(
                f"{path}:{n}: {len(parts)} tab-separated fields, expected {len(columns) + 1}: {line!r}"
            )
        if not _ISO_RE.match(parts[0]):
            raise DartFormatError(
                f"{path}:{n}: time not ISO 8601 UTC ('...Z'): {parts[0]!r}"
            )
        times.append(parts[0][:-1])
        try:
            rows.append([float(x) for x in parts[1:]])
        except ValueError:
            raise DartFormatError(
                f"{path}:{n}: non-numeric value in {line!r}"
            ) from None
    if columns is None:
        raise DartFormatError(f"{path}: no '// datetime [ISO8601], ...' column line")
    if not rows:
        raise DartFormatError(f"{path}: no data rows")
    values = np.array(rows, dtype=float)
    data = {name: values[:, i] for i, (name, _) in enumerate(columns)}
    names = {c[0] for c in columns}
    if "seafloor_pressure_abs_raw" in names:
        kind = "ncei_raw"
    elif "seafloor_pressure_abs_quality_controlled" in names:
        kind = "ncei_qc"
    else:
        raise DartFormatError(
            f"{path}: no absolute seafloor pressure column in {sorted(names)}"
        )
    return DartRecord(
        str(path), kind, header, columns, np.array(times, dtype="datetime64[ms]"), data
    )


def read_ndbc_realtime(path) -> DartRecord:
    """Read an NDBC real-time DART archive file (``<WMO>t<YYYY>.txt[.gz]``, LO-RES water-column heights).

    Two ``#`` header lines (``#YY MM DD hh mm ss T HEIGHT`` and ``#yr mo dy hr mn s - m``) then 8 whitespace-separated
    fields per row; ``T`` must be 1, 2 or 3; anything else raises :class:`DartFormatError`.
    """
    text = _open_text(path)
    lines = [ln for ln in text.splitlines() if ln.strip()]
    if len(lines) < 3 or lines[0].split() != [
        "#YY",
        "MM",
        "DD",
        "hh",
        "mm",
        "ss",
        "T",
        "HEIGHT",
    ]:
        raise DartFormatError(
            f"{path}:1: expected '#YY MM DD hh mm ss T HEIGHT', got {lines[0] if lines else ''!r}"
        )
    if lines[1].split() != ["#yr", "mo", "dy", "hr", "mn", "s", "-", "m"]:
        raise DartFormatError(
            f"{path}:2: expected units line '#yr mo dy hr mn s - m', got {lines[1]!r}"
        )
    times, kinds, heights = [], [], []
    for n, line in enumerate(lines[2:], start=3):
        parts = line.split()
        if len(parts) != 8 or not all(p.isdigit() for p in parts[:7]):
            raise DartFormatError(
                f"{path}:{n}: expected 8 fields 'YYYY MM DD hh mm ss T HEIGHT': {line!r}"
            )
        if parts[6] not in ("1", "2", "3"):
            raise DartFormatError(
                f"{path}:{n}: unknown measurement type T={parts[6]!r} (expected 1, 2 or 3)"
            )
        y, mo, d, h, mi, s = parts[:6]
        times.append(f"{y}-{mo}-{d}T{h}:{mi}:{s}")
        kinds.append(int(parts[6]))
        try:
            heights.append(float(parts[7]))
        except ValueError:
            raise DartFormatError(
                f"{path}:{n}: non-numeric height {parts[7]!r}"
            ) from None
    wmo = re.match(r"^(\d{5})", Path(path).name)
    header = {
        "Station": wmo.group(1) if wmo else "",
        "Source": "NDBC real-time archive (LO-RES)",
    }
    return DartRecord(str(path), "ndbc_realtime", header, [("height_m", "m")],
                      np.array(times, dtype="datetime64[ms]"), {"height_m": np.array(heights)},
                      sample_type=np.array(kinds))  # fmt: skip


def read_netcdf_metadata(path) -> dict:
    """Deployment metadata from an NCEI DART netCDF-4 file (needs ``h5py``; the data themselves are read from CSV).

    Returns ``depth_m`` (variable ``depth``: "Depth as determined at time of initial deployment"), ``wmo``,
    ``latitude``, ``longitude``, ``sensor_make``, ``sensor_model``, ``serial_number``, ``bpr_type``,
    ``time_coverage_resolution``, ``title`` and the ``comment`` of the pressure variable.
    """
    try:
        import h5py
    except ImportError as exc:  # pragma: no cover - depends on the environment
        raise ImportError(
            "reading DART netCDF metadata needs h5py: pip install h5py"
        ) from exc

    def s(v):
        if isinstance(v, bytes):
            return v.decode("utf-8", "replace")
        if isinstance(v, np.ndarray) and v.size == 1:
            return v.item()
        return v

    with h5py.File(path, "r") as f:
        ga = {k: s(v) for k, v in f.attrs.items()}
        need = (
            "depth",
            "lat",
            "lon",
            "pressure_sensor_info",
            "bottom_pressure_recorder_info",
        )
        missing = [k for k in need if k not in f]
        if missing:
            raise DartFormatError(f"{path}: netCDF variables missing: {missing}")
        sensor = {k: s(v) for k, v in f["pressure_sensor_info"].attrs.items()}
        bpr = {k: s(v) for k, v in f["bottom_pressure_recorder_info"].attrs.items()}
        pvar = next(
            (
                f[k]
                for k in (
                    "seafloor_pressure_abs_raw",
                    "seafloor_pressure_abs_quality_controlled",
                )
                if k in f
            ),
            None,
        )
        units = s(f["depth"].attrs.get("units", b""))
        if units != "m":
            raise DartFormatError(f"{path}: depth units {units!r}, expected 'm'")
        return dict(
            depth_m=float(np.asarray(f["depth"][()]).ravel()[0]),
            latitude=float(np.asarray(f["lat"][()]).ravel()[0]),
            longitude=float(np.asarray(f["lon"][()]).ravel()[0]),
            wmo=str(bpr.get("wmo_code", "")),
            bpr_type=str(bpr.get("type", "")),
            sensor_make=str(sensor.get("make", "")),
            sensor_model=str(sensor.get("model", "")),
            serial_number=str(sensor.get("serial_number", "")),
            time_coverage_resolution=str(ga.get("time_coverage_resolution", "")),
            title=str(ga.get("title", "")),
            pressure_comment=str(s(pvar.attrs.get("comment", b"")))
            if pvar is not None
            else "",
        )


# ------------------------------------------------------------------------------------------- timing and QC
def sampling_interval_s(times) -> tuple[float, float]:
    """Dominant sampling interval (s) and the fraction of consecutive pairs that have it."""
    t = np.sort(np.asarray(times, dtype="datetime64[ms]"))
    if t.size < 3:
        raise DartFormatError("fewer than three samples")
    d = np.diff(t).astype("int64") / 1000.0
    d = d[d > 0]
    values, counts = np.unique(d, return_counts=True)
    k = int(np.argmax(counts))
    return float(values[k]), float(counts[k] / d.size)


def regularise(
    times, values, interval_s: float
) -> tuple[np.datetime64, np.ndarray, dict]:
    """Put samples on a regular grid ``t0 + n * interval_s``; missing samples become NaN.

    Exact duplicates (same time, same value) are dropped; duplicates with different values, or samples off the
    grid, raise :class:`DartFormatError` (timing is critical: nothing is shifted silently).

    Returns ``(t0, values_on_grid, report)`` with the counts of duplicates and missing samples.
    """
    t = np.asarray(times, dtype="datetime64[ms]")
    v = np.asarray(values, dtype=float)
    order = np.argsort(t, kind="stable")
    t, v = t[order], v[order]
    same = np.diff(t) == np.timedelta64(0, "ms")
    if same.any():
        clash = same & ~((v[1:] == v[:-1]) | (np.isnan(v[1:]) & np.isnan(v[:-1])))
        if clash.any():
            i = int(np.flatnonzero(clash)[0])
            raise DartFormatError(
                f"{int(clash.sum())} duplicated times with different values, first at {t[i]}"
            )
        keep = np.concatenate([[True], ~same])
        t, v = t[keep], v[keep]
    step = int(round(interval_s * 1000))
    offset = (t - t[0]).astype("int64")
    off_grid = offset % step != 0
    if off_grid.any():
        raise DartFormatError(
            f"{int(off_grid.sum())} samples are not on the {interval_s:g}-s grid of the first sample "
            f"(first at {t[np.flatnonzero(off_grid)[0]]}); mixed sampling or timing jumps"
        )
    index = offset // step
    grid = np.full(int(index[-1]) + 1, np.nan)
    grid[index] = v
    report = dict(duplicates_dropped=int(same.sum()), samples=int(t.size), grid_samples=int(grid.size),
                  missing_on_grid=int(grid.size - t.size))  # fmt: skip
    return t[0], grid, report


def _on_bottom_rows(times, pressure_dbar, settings=None):
    """Rows from the first to the last sample near the median pressure, in file order.

    Some recovered files go on after the recovery: 52406_20230821to20240806 repeats the hour 11:00-11:59 of the
    recovery day 448 times with on-deck values (10.8 dbar, 27 C) and zeros (seen 10 Dec 2026), so its times clash.
    Those rows are off the bottom and would be removed by :func:`on_bottom` anyway; cutting them before
    :func:`regularise` keeps its strict checks (duplicates, off-grid times) for the on-bottom part only.
    Returns ``(times, pressure, rows_cut)``.
    """
    cfg = settings or DEFAULTS
    p = np.asarray(pressure_dbar, dtype=float)
    t = np.asarray(times)
    if not np.isfinite(p).any():
        return t, p, 0
    near = np.abs(p - float(np.nanmedian(p))) <= cfg["on_bottom_tolerance_dbar"]
    if not near.any():
        return t, p, 0
    first, last = int(np.argmax(near)), int(p.size - 1 - np.argmax(near[::-1]))
    return t[first : last + 1], p[first : last + 1], int(p.size - (last - first + 1))


def on_bottom(
    pressure_dbar, interval_s: float, settings=None
) -> tuple[slice, np.ndarray, dict]:
    """The on-bottom span of a record and its pressures with gaps (NaN) where samples are not trusted.

    The span runs from the first to the last sample within ``on_bottom_tolerance_dbar`` of the median pressure
    (removes pre-deployment zeros, the descent, the ascent and on-deck values), shortened by ``trim_start_hours``
    and ``trim_end_hours``. Inside it, samples further than that tolerance from the median, or further than
    ``spike_tolerance_dbar`` from a one-hour running median, become NaN. Tides (about 1 dbar) are far below both.
    """
    cfg = settings or DEFAULTS
    p = np.asarray(pressure_dbar, dtype=float)
    if not np.isfinite(p).any():
        raise DartFormatError("no finite pressure")
    median = float(np.nanmedian(p))
    near = np.abs(p - median) <= cfg["on_bottom_tolerance_dbar"]
    if not near.any():
        raise DartFormatError("no sample near the median pressure")
    first, last = int(np.argmax(near)), int(p.size - 1 - np.argmax(near[::-1]))
    first += int(round(cfg["trim_start_hours"] * 3600 / interval_s))
    last -= int(round(cfg["trim_end_hours"] * 3600 / interval_s))
    if last <= first:
        raise DartFormatError("nothing left after trimming the on-bottom span")
    span = slice(first, last + 1)
    q = p[span].copy()
    bad = ~(np.abs(q - median) <= cfg["on_bottom_tolerance_dbar"])
    q[bad] = np.nan
    w = max(3, int(round(3600 / interval_s)) | 1)
    run = _running_median(q, w)
    spikes = np.abs(q - run) > cfg["spike_tolerance_dbar"]
    q[spikes] = np.nan
    report = dict(span_start_index=first, span_end_index=last, median_dbar=median,
                  off_bottom_in_span=int(bad.sum()), spikes=int(spikes.sum()),
                  gaps_in_span=int(np.isnan(q).sum()))  # fmt: skip
    return span, q, report


def _running_median(x, width):
    """Running median over ``width`` samples (odd), NaN-aware, computed on non-overlapping blocks and interpolated."""
    n = x.size
    if n < width:
        return np.full(n, np.nanmedian(x))
    nb = n // width
    blocks = x[: nb * width].reshape(nb, width)
    with np.errstate(all="ignore"):
        import warnings

        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            med = np.nanmedian(blocks, axis=1)
    centres = np.arange(nb) * width + width // 2
    ok = np.isfinite(med)
    if not ok.any():
        return np.full(n, np.nan)
    return np.interp(np.arange(n), centres[ok], med[ok])


def depth_from_pressure(pressure_dbar: float, settings=None) -> float:
    """Water depth (m) from the mean absolute seafloor pressure: ``h = (p - p_atm) / (rho_mean(h) g)``.

    ``rho_mean`` is :func:`compy_pressure.water_layer.column_mean_density` (uniform potential density, compressed);
    a fixed point in ``h``. Accurate to about 1 % (warm upper ocean, gravity with latitude): a fallback only, flagged
    ``depth_source = "pressure estimate"``.
    """
    from .water_layer import column_mean_density

    cfg = settings or DEFAULTS
    g = cfg["gravity_m_s2"]
    p = (float(pressure_dbar) - cfg["atmospheric_pressure_dbar"]) * PA_PER_DBAR
    h = p / (1028.0 * g)
    for _ in range(20):
        h = p / (float(column_mean_density(h, gravity=g)) * g)
    return float(h)


def usable_band(interval_s: float, record_days: float, settings=None) -> dict:
    """Usable period band of a record and the atlas bands it covers.

    Shortest period ``1 / (nyquist_fraction / interval_s)`` (37.5 s at 15 s); longest: the atlas estimator limit
    (1260 s) or a tenth of the record. At 15 s this is IG and longer periods only: no swell, no microseism.
    """
    cfg = settings or DEFAULTS
    shortest = interval_s / cfg["nyquist_fraction"]
    longest = min(1260.0, record_days * 86400.0 / 10.0)
    bands = {"secondary microseism (3-10 s)": (3, 10), "primary microseism (10-15 s)": (10, 15),
             "swell (8-30 s)": (8, 30), "notch (15-50 s)": (15, 50), "compliance (50-100 s)": (50, 100),
             "infragravity (100-300 s)": (100, 300), "long (300-1000 s)": (300, 1000)}  # fmt: skip
    covered = {name: ("full" if a >= shortest and b <= longest else "partial" if b > shortest and a < longest else "none")
               for name, (a, b) in bands.items()}  # fmt: skip
    return dict(interval_s=interval_s, shortest_period_s=shortest, longest_period_s=longest,
                boxcar_db_at_shortest=boxcar_attenuation_db(shortest, interval_s), bands=covered)  # fmt: skip


def boxcar_attenuation_db(period_s, interval_s: float):
    """Power attenuation (dB) of an average over ``interval_s`` at ``period_s``: ``20 log10|sinc(T_s / T)|``."""
    x = np.asarray(interval_s / np.asarray(period_s, dtype=float))
    return 20.0 * np.log10(np.abs(np.sinc(x)))


def pressure_resolution(pressure_dbar, interval_s: float) -> dict:
    """Resolution of a record estimated from its own values, and the white floor that it would give.

    ``step_pa``: the most frequent non-zero difference between consecutive samples (Pa, rounded to 0.1 Pa): the
    recorder's step when the pressure changes slowly (tides move it by less than a step per sample).
    ``zero_step_fraction``: the fraction of consecutive samples that are identical. ``white_floor_pa2_hz`` and
    ``white_floor_db``: ``step_pa**2 / 12`` spread over 0 to the Nyquist frequency, ``step_pa**2 * interval_s / 6``
    (one-sided PSD of an uncorrelated quantisation error). An estimate to compare with the measured spectrum, not a
    measurement of the noise: the error of a slowly varying signal is not white, and steps of several sizes were
    seen in real files.
    """
    p = np.asarray(pressure_dbar, dtype=float) * PA_PER_DBAR
    d = np.abs(np.diff(p))
    d = np.round(d[np.isfinite(d)], 1)
    if d.size == 0 or not (d > 0).any():
        return dict(step_pa=np.nan, zero_step_fraction=float(np.mean(d == 0)) if d.size else np.nan,
                    white_floor_pa2_hz=np.nan, white_floor_db=np.nan)  # fmt: skip
    values, counts = np.unique(d[d > 0], return_counts=True)
    step = float(values[int(np.argmax(counts))])
    floor = step**2 * float(interval_s) / 6.0
    return dict(step_pa=step, zero_step_fraction=float(np.mean(d == 0)), white_floor_pa2_hz=floor,
                white_floor_db=float(10.0 * np.log10(floor)))  # fmt: skip


# ------------------------------------------------------------------------------------------- metadata, ObsPy
@dataclass
class DeploymentMeta:
    """What the StationXML needs about one deployment."""

    wmo: str
    deployment_id: str
    location: str  # deployment number, "01".."99"
    latitude: float
    longitude: float
    depth_m: float
    depth_source: str  # "netcdf", "ndbc station page", "pressure estimate", "given"
    start: str  # ISO 8601 UTC of the first converted sample
    end: str
    interval_s: float
    sensor_make: str = "Paroscientific, Inc."
    sensor_model: str = "Digiquartz (model not given)"
    serial_number: str = ""
    provider: str = ""
    notes: list = field(default_factory=list)

    def seed_id(self, settings=None) -> str:
        cfg = settings or DEFAULTS
        return f"{cfg['network']}.{self.wmo}.{self.location}.{channel_code(self.interval_s, cfg)}"


def channel_code(interval_s: float, settings=None) -> str:
    """Band code of the sampling rate + ``instrument_orientation`` (``UDH`` at 15 s)."""
    cfg = settings or DEFAULTS
    return band_code(1.0 / interval_s) + cfg["instrument_orientation"]


def to_stream(t0, pressure_dbar, meta: DeploymentMeta, settings=None):
    """ObsPy Stream of integer counts (``counts_per_pa`` counts per Pa), split at gaps (NaN samples)."""
    from obspy import Stream, Trace, UTCDateTime

    cfg = settings or DEFAULTS
    p = np.asarray(pressure_dbar, dtype=float)
    counts = np.round(p * PA_PER_DBAR * cfg["counts_per_pa"])
    if np.nanmax(np.abs(counts)) >= 2**31:
        raise ValueError("counts exceed int32: lower counts_per_pa")
    good = np.isfinite(counts)
    data = np.ma.masked_array(np.where(good, counts, 0).astype(np.int32), mask=~good)
    tr = Trace(data=data)
    tr.stats.network, tr.stats.station = cfg["network"], meta.wmo
    tr.stats.location, tr.stats.channel = (
        meta.location,
        channel_code(meta.interval_s, cfg),
    )
    tr.stats.delta = meta.interval_s
    tr.stats.starttime = UTCDateTime(str(np.datetime64(t0, "ms")) + "Z")
    st = Stream([tr]).split()
    for x in st:
        x.data = np.ascontiguousarray(x.data, dtype=np.int32)
    return st


def to_inventory(meta: DeploymentMeta, settings=None):
    """StationXML inventory: one station (WMO id), one channel, a gain-only response Pa -> counts."""
    from obspy import UTCDateTime
    from obspy.core.inventory import (
        Channel,
        CoefficientsTypeResponseStage,
        Equipment,
        InstrumentSensitivity,
        Inventory,
        Network,
        Response,
        Site,
        Station,
    )

    cfg = settings or DEFAULTS
    gain = float(cfg["counts_per_pa"])
    f_ref = 0.01  # Hz: inside the usable band of a 15-s record; the gain is flat (DC-coupled APG)
    start, end = UTCDateTime(meta.start), UTCDateTime(meta.end)
    stage = CoefficientsTypeResponseStage(
        stage_sequence_number=1, stage_gain=gain, stage_gain_frequency=f_ref, input_units="PA",
        output_units="COUNTS", cf_transfer_function_type="DIGITAL", numerator=[], denominator=[],
        input_units_description="Pascal", output_units_description="Digital counts",
        description="DART dbar values stored as integer counts of 1/counts_per_pa Pa",
        decimation_input_sample_rate=1.0 / meta.interval_s, decimation_factor=1, decimation_offset=0,
        decimation_delay=0.0, decimation_correction=0.0,
    )  # fmt: skip
    response = Response(
        instrument_sensitivity=InstrumentSensitivity(gain, f_ref, input_units="PA", output_units="COUNTS",
                                                     input_units_description="Pascal",
                                                     output_units_description="Digital counts"),
        response_stages=[stage],
    )  # fmt: skip
    sensor = Equipment(type="Absolute pressure gauge (APG)", description=cfg["sensor_description"],
                       manufacturer=meta.sensor_make, model=meta.sensor_model,
                       serial_number=meta.serial_number or None)  # fmt: skip
    cha = Channel(
        code=channel_code(meta.interval_s, cfg), location_code=meta.location, latitude=meta.latitude,
        longitude=meta.longitude, elevation=-meta.depth_m, depth=0.0, water_level=0.0, azimuth=0.0, dip=0.0,
        sample_rate=1.0 / meta.interval_s, start_date=start, end_date=end, sensor=sensor, response=response,
        types=["CONTINUOUS", "GEOPHYSICAL"], description=f"DART deployment {meta.deployment_id}",
    )  # fmt: skip
    comments = [
        f"depth_source={meta.depth_source}",
        f"provider={meta.provider}",
        *meta.notes,
    ]
    from obspy.core.inventory.util import Comment

    sta = Station(
        code=meta.wmo, latitude=meta.latitude, longitude=meta.longitude, elevation=-meta.depth_m,
        start_date=start, end_date=end, channels=[cha], water_level=0.0,
        site=Site(name=f"DART {meta.wmo}", description=f"DART BPR site {meta.wmo}, deployment {meta.deployment_id}"),
        comments=[Comment(c) for c in comments if c],
    )  # fmt: skip
    net = Network(
        code=cfg["network"], stations=[sta], description=cfg["network_description"]
    )
    return Inventory(networks=[net], source="ComPy compy_pressure.dart")


# ------------------------------------------------------------------------------------------- conversion
@dataclass
class ConversionResult:
    seed_id: str
    meta: dict
    timing: dict
    qc: dict
    band: dict
    traces: int
    files: list
    refused: str = ""


def convert(
    csv_path,
    out_dir,
    *,
    location: str,
    netcdf_path=None,
    depth_m: float | None = None,
    latitude: float | None = None,
    longitude: float | None = None,
    wmo: str | None = None,
    provider: str = "",
    allow_low_rate: bool = False,
    dry_run: bool = False,
    settings=None,
) -> ConversionResult:
    """Convert one NCEI BPR CSV (raw or QC) to miniSEED + StationXML + a JSON report.

    Depth: ``depth_m`` if given, else the netCDF ``depth`` variable, else an estimate from the pressure (flagged).
    Position: the ``Latitude`` / ``Longitude`` header lines of the CSV, else the netCDF ``lat`` / ``lon``, else
    ``latitude`` / ``longitude`` (for example from the inventory); none of them raises :class:`DartFormatError`.
    Station: the WMO number of the file name; a DART I file (``dNNN_...``) needs ``wmo`` (the inventory has it).
    A record whose dominant interval exceeds ``max_interval_s`` (LO-RES) or is not regular is refused (nothing
    written) unless ``allow_low_rate``. With ``dry_run`` everything is read and checked, nothing is written.
    Output names: ``<seed_id>__<first>_<last>.mseed``, ``<NET>.<STA>.<LOC>.xml``, ``<seed_id>.json``.
    """
    cfg = settings or DEFAULTS
    rec = read_ncei_csv(csv_path)
    name = Path(csv_path).name.split(".")[0].removesuffix("_qc")
    ident = parse_deployment_id(name)
    dart1 = not ident["wmo"].isdigit()
    if dart1 and not (wmo and str(wmo).isdigit()):
        raise DartFormatError(
            f"{name}: DART I deployment; give its 5-digit WMO station (wmo=, from the inventory)"
        )
    interval, regular = sampling_interval_s(rec.times)
    notes = []
    refused = ""
    if interval > cfg["max_interval_s"]:
        refused = f"dominant interval {interval:g} s > max_interval_s {cfg['max_interval_s']:g} s (LO-RES)"
    elif regular < 0.99:
        refused = (
            f"only {regular:.1%} of the intervals are {interval:g} s (mixed sampling)"
        )
    if refused and not allow_low_rate:
        return ConversionResult(
            "", dict(deployment_id=name), {}, {}, {}, 0, [], refused
        )
    if refused:
        notes.append(f"converted although refused: {refused}")
    times, pres, n_cut = _on_bottom_rows(rec.times, rec.pressure_dbar(), cfg)
    t0, grid, timing = regularise(times, pres, interval)
    timing["rows_off_bottom_cut_before_grid"] = n_cut
    if n_cut:
        notes.append(
            f"{n_cut} rows before the first or after the last on-bottom sample (file order) dropped before the grid check"
        )
    span, p, qc = on_bottom(grid, interval, cfg)
    good = np.flatnonzero(np.isfinite(p))
    if good.size == 0:
        raise DartFormatError(f"{csv_path}: no usable on-bottom sample")
    p = p[good[0] : good[-1] + 1]  # first and last samples are good ones
    step = np.timedelta64(int(round(interval * 1000)), "ms")
    t_first = t0 + (span.start + int(good[0])) * step
    t_last = t_first + (p.size - 1) * step
    nc = read_netcdf_metadata(netcdf_path) if netcdf_path else {}
    if depth_m is not None:
        depth, source = float(depth_m), "given"
    elif nc.get("depth_m") is not None and np.isfinite(nc["depth_m"]):
        depth, source = nc["depth_m"], "netcdf"
    else:
        depth, source = depth_from_pressure(np.nanmedian(p), cfg), "pressure estimate"
    if nc and nc.get("wmo") and nc["wmo"].upper() != ident["wmo"]:
        raise DartFormatError(
            f"netCDF WMO {nc['wmo']} differs from file name {ident['wmo']}"
        )
    if nc.get("pressure_comment"):
        notes.append("netCDF comment: " + nc["pressure_comment"])
    if "Latitude" in rec.header and "Longitude" in rec.header:
        lat, lon, position_source = (
            float(rec.header["Latitude"]),
            float(rec.header["Longitude"]),
            "csv header",
        )
    elif nc and np.isfinite(nc["latitude"]) and np.isfinite(nc["longitude"]):
        lat, lon, position_source = nc["latitude"], nc["longitude"], "netcdf"
    elif latitude is not None and longitude is not None:
        lat, lon, position_source = float(latitude), float(longitude), "given"
    else:
        raise DartFormatError(
            f"{csv_path}: no position (no Latitude/Longitude header lines): give the netCDF file or "
            "latitude and longitude (the inventory has them)"
        )
    if not (-90.0 <= lat <= 90.0 and -180.0 <= lon <= 360.0):
        raise DartFormatError(f"{csv_path}: position out of range: {lat}, {lon}")
    notes.append(f"position_source={position_source}")
    meta = DeploymentMeta(
        wmo=str(wmo) if dart1 else ident["wmo"], deployment_id=name, location=f"{int(location):02d}",
        latitude=float(lat), longitude=float(lon),
        depth_m=float(depth), depth_source=source, start=str(t_first) + "Z", end=str(t_last) + "Z",
        interval_s=interval, sensor_make=nc.get("sensor_make") or "Paroscientific, Inc.",
        sensor_model=nc.get("sensor_model") or "Digiquartz (model not given)",
        serial_number=nc.get("serial_number", ""), provider=provider or rec.header.get("Operator", ""),
        notes=notes + [f"source file {Path(csv_path).name} ({rec.kind})", "tides not removed"],
    )  # fmt: skip
    record_days = (p.size * interval) / 86400.0
    band = usable_band(interval, record_days, cfg)
    sid = meta.seed_id(cfg)
    qc.update(timing_report=timing, record_days=record_days, gap_fraction=float(np.isnan(p).mean()),
              file_kind=rec.kind, interval_regular_fraction=regular,
              resolution=pressure_resolution(p, interval))  # fmt: skip
    st = to_stream(t_first, p, meta, cfg)
    files = []
    if not dry_run:
        out = Path(out_dir)
        out.mkdir(parents=True, exist_ok=True)
        stamp = lambda t: str(np.datetime64(t, "s")).replace("-", "").replace(":", "")  # noqa: E731
        mseed = out / f"{sid}__{stamp(t_first)}_{stamp(t_last)}.mseed"
        st.write(
            str(mseed),
            format="MSEED",
            encoding=cfg["encoding"],
            reclen=cfg["record_length"],
        )
        xml = out / f"{cfg['network']}.{meta.wmo}.{meta.location}.xml"
        to_inventory(meta, cfg).write(str(xml), format="STATIONXML", validate=True)
        rep = out / f"{sid}.json"
        files = [str(mseed), str(xml), str(rep)]
        rep.write_text(json.dumps(dict(seed_id=sid, meta=asdict(meta), qc=qc, band=band, traces=len(st),
                                       refused=refused), indent=2, default=str))  # fmt: skip
    return ConversionResult(
        sid, asdict(meta), timing, qc, band, len(st), files, refused
    )


def settings(path=None, **overrides) -> dict:
    """DART settings: :data:`DEFAULTS`, then a JSON file, then keyword overrides."""
    from .atlas.config import _merge

    cfg = copy.deepcopy(DEFAULTS)
    if path:
        cfg = _merge(cfg, json.loads(Path(path).read_text()))
    return _merge(cfg, overrides)


def read_any(path) -> DartRecord:
    """Read an NCEI CSV or an NDBC real-time file, by its first line."""
    head = _open_text(path)[:200]
    if head.startswith("//"):
        return read_ncei_csv(path)
    if head.startswith("#YY"):
        return read_ndbc_realtime(path)
    raise DartFormatError(
        f"{path}: neither an NCEI DART CSV ('//' header) nor an NDBC real-time file ('#YY')"
    )
