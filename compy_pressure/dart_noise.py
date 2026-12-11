# SPDX-License-Identifier: GPL-3.0-only
"""Noise spectra of converted DART records, and how a DART record compares with a nearby high-rate APG.

A DART bottom-pressure recorder stores one value every 15 s, rounded to a step of 2, 5 or 10 Pa (FORMAT_ASSUMPTIONS.md
section 8). Two things limit its spectrum at short periods: the rounding (a white floor of ``step^2 * dt / 6``
Pa^2/Hz) and the microseism energy (2-10 s) folded back into 30-60 s if the 15-s values are not low-pass filtered.

* :func:`record_spectra`: per converted record, 3-h windows (50 % overlap, demeaned, linear detrend), Welch PSD with
  1-h Hann segments, averaged onto the atlas period grid; 5/50/95 % over windows; the recorder floor (median 30.5-45 s
  level) and the shortest usable period (from there to 300 s the median stays >= 10 dB above the floor, the SNR rule of
  the depth limits).
* :func:`dart_like_versions`: from one stretch of a high-rate APG record, what a DART would record under each reading
  of the sampling: anti-aliased ``truth`` (FIR to 1 Hz), ``proper`` (FIR to 1/15 Hz), ``boxcar`` (15-s means),
  ``point`` (one sample every 15 s), and the same rounded to the step (``*_q``; rounding acts on absolute pressure).
* :func:`alias_check`: those versions over whole months, next to the real DART record of the same months.

Commands (``compy-pressure-dart``)::

    compy-pressure-dart validate converted/ --raw raw/ --out validation.json
    compy-pressure-dart spectra converted/ --out spectra/
    compy-pressure-dart alias --sds /Volumes/DATA_bruitfm/SDS --inventory XO.xml --apg XO.LA23.00.HDH \\
        --dart-spectra spectra/ --dart DA.46414.01.UDH --step-pa 2 \\
        --month "quiet 2018-07=2018-07-01:31" --month "stormy 2019-01=2019-01-01:31" --out spectra/
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import signal

DART_DT_S = 15.0
WINDOW_S = 3 * 3600
SEGMENT_S = 3600
FLOOR_BAND_S = (30.5, 45.0)
SNR_DB = 10.0
USABLE_UP_TO_S = 300.0
VERSIONS = ("truth", "proper", "boxcar", "boxcar_q", "point", "point_q")


def atlas_grid() -> np.ndarray:
    from .atlas import native

    return np.asarray(native.GRID, float)


# ------------------------------------------------------------------------------------------- spectra
def window_psds(x, fs, window_s=WINDOW_S, segment_s=SEGMENT_S):
    """PSD (unit^2/Hz) per window (50 % overlap) of a gap-free series; each window demeaned and linearly detrended,
    then Welch with Hann segments (50 % overlap). Returns ``(f, psd[n_windows, n_f])``; ``f`` is None if the series is
    shorter than one window."""
    x = np.asarray(x, float)
    n, seg = int(window_s * fs), int(segment_s * fs)
    out, f = [], None
    for s in range(0, x.size - n + 1, n // 2):
        w = signal.detrend(x[s : s + n], type="linear")
        f, p = signal.welch(
            w, fs=fs, window="hann", nperseg=seg, noverlap=seg // 2, detrend=False
        )
        out.append(p)
    return f, np.array(out)


def to_grid(f, psd, grid=None):
    """Mean PSD in log-period bins centred on ``grid`` (half-way edges); NaN where no frequency falls (zero frequency
    left out)."""
    grid = atlas_grid() if grid is None else np.asarray(grid, float)
    T = 1 / f[1:]
    P = np.asarray(psd)[..., 1:]
    edges = np.sqrt(grid[1:] * grid[:-1])
    edges = np.concatenate(
        [[grid[0] ** 2 / edges[0]], edges, [grid[-1] ** 2 / edges[-1]]]
    )
    idx = np.digitize(T, edges) - 1
    res = np.full(P.shape[:-1] + (grid.size,), np.nan)
    for j in range(grid.size):
        m = idx == j
        if m.any():
            res[..., j] = P[..., m].mean(axis=-1)
    return res


def percentiles_db(windows, q=(5, 50, 95)):
    """Percentiles over windows of the PSD in dB (NaN where no window has a value)."""
    import warnings

    with np.errstate(divide="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.nanpercentile(10 * np.log10(windows), q, axis=0)


def white_floor_db(step_pa, dt_s=DART_DT_S):
    """Level of the rounding noise of a step ``q`` sampled every ``dt``: q^2 dt / 6 Pa^2/Hz (uniform error of variance
    q^2/12 spread over 0..1/(2 dt) one-sided)."""
    return float(10 * np.log10(step_pa**2 * dt_s / 6))


def pressure_quantum(pressure_pa, q_range_pa=(1.1, 16.0), dq_pa=0.005, min_score=0.3):
    """Recorder quantum: the spacing ``q`` of the grid the values sit on, from ``|mean(exp(2 pi i p / q))|``.

    The values of a record quantised at ``q`` (then written to the CSV at 0.0001 dbar = 1 Pa) line up in phase
    for the true ``q`` and its sub-multiples, and average out for any other spacing. The largest ``q`` scoring at
    least 0.8 of the best is returned with its score; ``quantum_pa`` is NaN (resolution finer than the 1-Pa CSV
    precision, nothing to see) when the best score is below ``min_score``. Unlike the most frequent difference
    (``dart.pressure_resolution``), this does not depend on how fast the signal moves between samples.
    """
    p = np.asarray(pressure_pa, dtype=float)
    p = p[np.isfinite(p)]
    k = np.round(p - np.round(np.median(p))).astype(
        np.int64
    )  # an x.5 median would make every k even
    values, counts = np.unique(k, return_counts=True)
    qs = np.arange(q_range_pa[0], q_range_pa[1] + dq_pa / 2, dq_pa)
    score = np.empty(qs.size)
    for i in range(0, qs.size, 256):  # blocks: bounded memory
        e = np.exp(2j * np.pi * np.outer(1 / qs[i : i + 256], values))
        score[i : i + 256] = np.abs(e @ counts) / counts.sum()
    best = float(score.max())
    q = float(qs[score >= 0.8 * best].max())
    return dict(quantum_pa=q if best >= min_score else np.nan, score=round(best, 3))


def floor_and_usable(
    periods, median_db, floor_band_s=FLOOR_BAND_S, snr_db=SNR_DB, up_to_s=USABLE_UP_TO_S
):
    """Recorder floor (median level in ``floor_band_s``) and the shortest period above ``floor_band_s[0]`` from which
    the median stays >= ``snr_db`` above it up to ``up_to_s`` (NaN if none)."""
    P, m = np.asarray(periods, float), np.asarray(median_db, float)
    band = (P >= floor_band_s[0]) & (P <= floor_band_s[1])
    floor = float(np.nanmedian(m[band]))
    for j in np.where((m - floor >= snr_db) & (P > floor_band_s[0] - 0.5))[0]:
        sel = (P >= P[j]) & (P <= up_to_s) & np.isfinite(m)
        if (m[sel] - floor >= snr_db).all():
            return floor, float(P[j])
    return floor, np.nan


def record_spectra(stream, inventory, grid=None):
    """Window spectra of one converted record (traces = gap-free pieces): ``(window start times [s], psd[n, grid])``.
    ``remove_sensitivity`` is a gain; the windows are demeaned and detrended."""
    grid = atlas_grid() if grid is None else grid
    wins, starts = [], []
    for tr in stream:
        tr = tr.copy()
        tr.data = tr.data.astype(float)
        tr.remove_sensitivity(inventory)
        fs = tr.stats.sampling_rate
        f, p = window_psds(tr.data, fs)
        if len(p):
            wins.append(to_grid(f, p, grid))
            hop = int(WINDOW_S * fs) // 2 / fs
            starts += [tr.stats.starttime.timestamp + k * hop for k in range(len(p))]
    if not wins:
        return np.array([]), np.empty((0, len(grid)))
    return np.array(starts), np.vstack(wins)


def spectra_of_converted(converted_dir, out_dir, grid=None) -> pd.DataFrame:
    """Spectra of every converted record in ``converted_dir`` (``<seed>__*.mseed`` + ``<net.sta.loc>.xml`` +
    ``<seed>.json`` from ``compy-pressure-dart convert``): one ``<seed>_spectra.npz`` each and ``dart_summary.csv``."""
    from obspy import read, read_inventory

    converted_dir, out_dir = Path(converted_dir), Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    grid = atlas_grid() if grid is None else grid
    rows = []
    for rep_file in sorted(converted_dir.glob("*.UDH.json")):
        rep = json.loads(rep_file.read_text())
        sid = rep_file.name[: -len(".json")]
        st = read(str(converted_dir / f"{sid}__*.mseed"))
        inv = read_inventory(str(converted_dir / f"{sid.rsplit('.', 1)[0]}.xml"))
        starts, W = record_spectra(st, inv, grid)
        step = rep["qc"]["resolution"]["step_pa"]
        if len(W) == 0:  # no gap-free piece as long as one window: listed, no spectra
            rows.append(dict(seed_id=sid, deployment=rep["meta"]["deployment_id"], depth_m=-inv[0][0][0].elevation,
                             days=round(sum(tr.stats.npts for tr in st) * DART_DT_S / 86400, 1), windows=0,
                             step_pa=step, step_white_floor_db=round(white_floor_db(step), 1), median_30_45s_db=np.nan,
                             p5_30_45s_db=np.nan, median_100s_db=np.nan, median_300s_db=np.nan,
                             shortest_usable_s=np.nan))  # fmt: skip
            continue
        q5, q50, q95 = percentiles_db(W)
        floor, usable = floor_and_usable(grid, q50)
        band = (grid >= FLOOR_BAND_S[0]) & (grid <= FLOOR_BAND_S[1])
        npts = sum(tr.stats.npts for tr in st)
        rows.append(dict(seed_id=sid, deployment=rep["meta"]["deployment_id"], depth_m=-inv[0][0][0].elevation,
                         days=round(npts * DART_DT_S / 86400, 1), windows=len(W), step_pa=step,
                         step_white_floor_db=round(white_floor_db(step), 1), median_30_45s_db=round(floor, 1),
                         p5_30_45s_db=round(float(np.nanmedian(q5[band])), 1),
                         median_100s_db=round(float(q50[np.argmin(abs(grid - 100))]), 1),
                         median_300s_db=round(float(q50[np.argmin(abs(grid - 300))]), 1), shortest_usable_s=usable))  # fmt: skip
        np.savez_compressed(out_dir / f"{sid}_spectra.npz", periods_s=grid, p5_db=q5, p50_db=q50, p95_db=q95,
                            n_windows=len(W), window_start_s=starts, windows_psd=W)  # fmt: skip
    summary = pd.DataFrame(rows)
    summary.to_csv(out_dir / "dart_summary.csv", index=False)
    return summary


# ------------------------------------------------------------------------------------------- validation
def validate_converted(converted_dir, raw_dir, n_compare=1000) -> list[dict]:
    """Per converted record: StationXML schema, traces, response at 1-30 mHz, and the largest difference between
    ``remove_sensitivity`` and the CSV values (dbar) over ``n_compare`` samples from the middle of the first trace."""
    import gzip

    from obspy import UTCDateTime, read, read_inventory
    from obspy.io.stationxml.core import validate_stationxml

    converted_dir, raw_dir = Path(converted_dir), Path(raw_dir)
    rows = []
    for x in sorted(converted_dir.glob("*.xml")):
        ok, _ = validate_stationxml(str(x))
        inv = read_inventory(str(x))
        sid = x.stem + ".UDH"
        rep = json.loads((converted_dir / f"{sid}.json").read_text())
        st = read(str(converted_dir / f"{sid}__*.mseed"))
        tr = st[0].copy()
        tr.remove_sensitivity(inv)
        dt = tr.stats.delta
        t0 = tr.stats.starttime + (tr.stats.npts // 2) * dt
        want = {}
        with gzip.open(raw_dir / f"{rep['meta']['deployment_id']}.csv.gz", "rt") as fh:
            for line in fh:
                if line.startswith("//"):
                    continue
                t, p = line.split("\t")[:2]
                tt = UTCDateTime(t)
                if t0 <= tt < t0 + n_compare * dt:
                    want[tt.ns] = float(p)
                elif tt >= t0 + n_compare * dt:
                    break
        i0 = tr.stats.npts // 2
        got = {
            (tr.stats.starttime + i * dt).ns: tr.data[i] / 1e4
            for i in range(i0, min(i0 + n_compare, tr.stats.npts))
        }
        diff = max(
            (abs(got[k] - v) for k, v in want.items() if k in got), default=np.nan
        )
        resp = inv.get_response(sid, tr.stats.starttime)
        amp = np.abs(
            resp.get_evalresp_response_for_frequencies(
                np.array([1e-3, 1e-2, 3e-2]), output="DEF"
            )
        )
        cha = inv[0][0][0]
        rows.append(dict(seed_id=sid, deployment=rep["meta"]["deployment_id"], schema_valid=bool(ok), traces=len(st),
                         npts=sum(t.stats.npts for t in st), start=str(st[0].stats.starttime)[:19],
                         end=str(st[-1].stats.endtime)[:19], depth_m=-cha.elevation,
                         resp_counts_per_pa=[round(float(a), 6) for a in amp], max_diff_dbar_vs_csv=float(diff),
                         compared=len(want), step_pa=rep["qc"]["resolution"]["step_pa"], sensor=cha.sensor.description))  # fmt: skip
    return rows


# ------------------------------------------------------------------------------------------- DART-like APG
def _prime_factors(n: int) -> list[int]:
    """Prime factors of ``n``, largest first (the order of the FIR decimation stages)."""
    out, k = [], 2
    while n > 1:
        while n % k == 0:
            out.append(k)
            n //= k
        k += 1
    out = sorted(out, reverse=True)
    if out and out[0] > 13:
        raise ValueError(f"decimation by a prime factor {out[0]} > 13 is not supported")
    return out


def fir_decimate(x, factor: int):
    """Zero-phase FIR anti-alias decimation by an integer factor, one prime factor per stage."""
    for q in _prime_factors(int(factor)):
        x = signal.decimate(x, q, ftype="fir", zero_phase=True)
    return x


def dart_like_versions(x_pa, fs, step_pa, offset_pa=0.0, dt_s=DART_DT_S) -> dict:
    """What a DART would record from a demeaned APG stretch ``x_pa`` sampled at an integer ``fs``.

    Returns ``{name: (series, sampling rate)}`` for :data:`VERSIONS`. ``offset_pa`` is the mean that was removed: the
    rounding to ``step_pa`` acts on the absolute pressure. ``truth`` is at 1 Hz; all others at ``1/dt_s``.
    """
    if abs(fs - round(fs)) > 1e-6:
        raise ValueError("the APG sampling rate must be an integer number of Hz")
    fs = int(round(fs))
    block = int(round(dt_s * fs))
    truth = fir_decimate(x_pa, fs)
    proper = fir_decimate(truth, int(round(dt_s)))
    nb = x_pa.size // block
    box = x_pa[: nb * block].reshape(nb, block).mean(axis=1)
    point = x_pa[::block]

    def rounded(v):
        return np.round((v + offset_pa) / step_pa) * step_pa - offset_pa

    r = 1 / dt_s
    return dict(truth=(truth, 1.0), proper=(proper, r), boxcar=(box, r), boxcar_q=(rounded(box), r),
                point=(point, r), point_q=(rounded(point), r))  # fmt: skip


def alias_check(apg_files_by_month: dict, inventory, step_pa, dart_starts=None, dart_windows=None, grid=None,
                microseism=True, progress=True):  # fmt: skip
    """Spectra of the DART-like versions of an APG record month by month, with the real DART windows of the same
    months. ``apg_files_by_month`` maps a label to ``(first day as UTCDateTime, list of day files)``.

    Returns ``(table, curves)``: ``table`` has the medians at chosen periods and ``alias_db = boxcar - proper``,
    ``quant_db = boxcar_q - boxcar``, ``dart_minus_boxcar_q`` and ``dart_minus_point_q``; ``curves[label][name]`` the
    5/50/95 % curves (dB re 1 Pa^2/Hz).
    """
    import time

    from obspy import read

    grid = atlas_grid() if grid is None else grid
    res, t00 = {}, time.time()
    for label, (day0, files) in apg_files_by_month.items():
        acc = {k: [] for k in (*VERSIONS, "micro")}
        for d, fn in enumerate(files):
            st = read(str(fn))
            st.merge(method=0)
            for tr in st.split():
                fs = tr.stats.sampling_rate
                if tr.stats.npts < WINDOW_S * fs:
                    continue
                tr.data = tr.data.astype(float)
                tr.remove_sensitivity(inventory)
                mean = float(np.mean(tr.data))
                x = tr.data - mean
                for k, (arr, f_s) in dart_like_versions(
                    x, fs, step_pa, offset_pa=mean
                ).items():
                    f, p = window_psds(arr, f_s)
                    if len(p):
                        acc[k].append(to_grid(f, p, grid))
                if microseism:
                    f, p = window_psds(x[: int(86400 * fs) // 8 * 8], fs)
                    if len(p):
                        acc["micro"].append(to_grid(f, p, grid))
            if progress:
                print(label, d, f"{time.time() - t00:.0f}s", flush=True)
        res[label] = {k: np.vstack(v) for k, v in acc.items() if v}
        if dart_windows is not None:
            t0 = day0.timestamp
            m = (
                (dart_starts >= t0) & (dart_starts < t0 + len(files) * 86400)
                if files
                else np.zeros(len(dart_starts), bool)
            )
            res[label]["dart"] = dart_windows[m]
    rows, curves = [], {}
    for label, dct in res.items():
        curves[label] = {k: percentiles_db(v) for k, v in dct.items() if len(v)}
        med = {k: c[1] for k, c in curves[label].items()}
        for T in (30.5, 35, 40, 45, 50, 60, 80, 100, 150, 300):
            j = int(np.argmin(abs(grid - T)))
            row = dict(month=label, period_s=round(float(grid[j]), 1))
            for k in ("truth", "proper", "boxcar", "boxcar_q", "dart"):
                row[k] = med[k][j] if k in med else np.nan
            row.update(alias_db=med["boxcar"][j] - med["proper"][j], quant_db=med["boxcar_q"][j] - med["boxcar"][j],
                       point=med["point"][j], point_q=med["point_q"][j],
                       dart_minus_boxcar_q=row["dart"] - med["boxcar_q"][j], dart_minus_point_q=row["dart"] - med["point_q"][j],
                       windows_apg=len(dct["proper"]), windows_dart=len(dct.get("dart", [])))  # fmt: skip
            rows.append(row)
    return pd.DataFrame(rows).round(2), curves


def shortest_clean_period(table: pd.DataFrame, alias_db=0.6, dart_db=2.0):
    """Shortest period of the alias table from which, in every month, the alias stays below ``alias_db`` and the DART
    stays within ``dart_db`` of the anti-aliased APG (``proper``)."""
    t = table.assign(
        ok=(table.alias_db.abs() < alias_db)
        & ((table.dart - table.proper).abs() <= dart_db)
    )
    ok = t.groupby("period_s").ok.all().sort_index()
    for T in ok.index:
        if ok[ok.index >= T].all():
            return float(T)
    return np.nan


# ------------------------------------------------------------------------------------------- figures
def figure_dart_vs_apg(
    curves,
    summary,
    spectra_dir,
    usable_s=80.0,
    atlas_median=None,
    grid=None,
    labels=None,
):
    """(a, b) two months: APG anti-aliased, DART models and the real DART; (c) median of every converted record."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from .atlas import figures

    P = atlas_grid() if grid is None else grid
    labels = labels or {}
    months = list(curves)
    fig, axes = plt.subplots(1, len(months) + 1, figsize=(5.2 * (len(months) + 1), 5.0),
                             gridspec_kw=dict(width_ratios=[1] * len(months) + [1.05]))  # fmt: skip
    style = {"truth": (labels.get("truth", "APG, 1 Hz, anti-aliased"), "k", "-", 2.0),
             "boxcar_q": (labels.get("boxcar_q", "APG averaged over 15 s + steps (DART model)"), "#d95f02", "--", 1.6),
             "point_q": (labels.get("point_q", "APG point samples every 15 s + steps"), "#7570b3", ":", 1.6),
             "dart": (labels.get("dart", "DART, real"), "#1b9e77", "-", 2.2)}  # fmt: skip
    for n, (ax, month) in enumerate(zip(axes[:-1], months)):
        ax.axvspan(usable_s, 1300, color="#1b9e77", alpha=0.08, lw=0)
        for k, (lab, c, ls, lw) in style.items():
            if k not in curves[month]:
                continue
            q5, q50, q95 = curves[month][k]
            if k in ("truth", "dart"):
                ax.fill_between(P, q5, q95, color=c, alpha=0.10, lw=0)
            ax.plot(P, q50, color=c, ls=ls, lw=lw, label=lab)
        if atlas_median is not None:
            ax.plot(
                P,
                atlas_median,
                color="0.55",
                lw=1.0,
                ls="-.",
                label=labels.get("atlas", "APG, atlas median"),
            )
        figures.period_axis(ax, lo=2, hi=1300)
        ax.set_ylim(-20, 70)
        ax.set_title(
            f"({'abcdefg'[n]}) {month}: medians, 5-95 % shaded", loc="left", fontsize=10
        )
        ax.text(
            usable_s * 1.08,
            64,
            f"usable DART band (> {usable_s:.0f} s)",
            color="#1b9e77",
            fontsize=8.5,
        )
    axes[0].set_ylabel("Pressure PSD (dB re 1 Pa$^2$/Hz)")
    axes[0].legend(loc="lower left", fontsize=7.6, frameon=False)
    ax = axes[-1]
    summ = summary.sort_values("depth_m")
    cm = plt.get_cmap("viridis")
    for i, r in enumerate(summ.itertuples()):
        s = np.load(Path(spectra_dir) / f"{r.seed_id}_spectra.npz")
        c = cm(0.05 + 0.85 * i / max(len(summ) - 1, 1))
        ax.plot(s["periods_s"], s["p50_db"], color=c, lw=1.8,
                label=f"{r.deployment.split('_')[0]}, {r.depth_m:.0f} m, step {r.step_pa:.0f} Pa, usable > {r.shortest_usable_s:.0f} s")  # fmt: skip
        ax.axhline(r.step_white_floor_db, color=c, lw=0.8, ls=":", xmax=0.12)
    ax.axvspan(usable_s, 1300, color="#1b9e77", alpha=0.08, lw=0)
    figures.period_axis(ax, lo=30, hi=1300)
    ax.set_ylim(10, 45)
    ax.set_title(
        f"({'abcdefg'[len(months)]}) DART records: median; dotted = white floor of the step",
        loc="left",
        fontsize=10,
    )
    ax.legend(loc="lower right", fontsize=7.4, frameon=False)
    fig.tight_layout()
    return fig


def figure_map(gauges: pd.DataFrame, dart_inventory: pd.DataFrame, converted_wmo=()):
    """Atlas gauges by sensor type, DART sites with recovered 15-s data, the converted deployments (needs cartopy)."""
    import cartopy.crs as ccrs
    import cartopy.feature as cfeature
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    sites = (dart_inventory[(~dart_inventory.lo_res) & (dart_inventory.ncei_class == "report_15sec")]
             .groupby("wmo").agg(lat=("latitude", "median"), lon=("longitude", "median"), n=("deployment_id", "size"))
             .dropna())  # fmt: skip
    fig = plt.figure(figsize=(12, 6.2))
    ax = plt.axes(projection=ccrs.Robinson(central_longitude=-155))
    ax.set_global()
    ax.add_feature(cfeature.LAND.with_scale("110m"), color="0.88")
    ax.coastlines("110m", lw=0.4, color="0.5")
    pc = ccrs.PlateCarree()
    for t, c in {"DPG": "#1f78b4", "APG": "#e31a1c", "Hydrophone": "#33a02c"}.items():
        m = gauges.type == t
        ax.scatter(
            gauges.lon[m],
            gauges.lat[m],
            s=10,
            c=c,
            transform=pc,
            label=f"atlas {t} ({m.sum()})",
            zorder=3,
            lw=0,
        )
    ax.scatter(sites.lon, sites.lat, s=26, marker="^", facecolor="none", edgecolor="k", lw=0.8, transform=pc, zorder=4,
               label=f"DART sites with recovered 15-s data ({len(sites)} sites, {int(sites.n.sum())} deployments)")  # fmt: skip
    dd = sites[sites.index.isin(set(converted_wmo))]
    ax.scatter(dd.lon, dd.lat, s=70, marker="^", color="#ff7f00", edgecolor="k", lw=0.8, transform=pc, zorder=5,
               label=f"DART deployments converted and checked ({len(dd)})")  # fmt: skip
    ax.legend(loc="lower left", fontsize=8, frameon=True, framealpha=0.9)
    ax.set_title(f"Pressure gauges of the atlas ({len(gauges)}) and DART bottom-pressure sites (Natural Earth 110 m, Robinson)",
                 fontsize=10.5)  # fmt: skip
    fig.tight_layout()
    return fig
