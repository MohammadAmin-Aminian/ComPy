# SPDX-License-Identifier: GPL-3.0-only
"""PPSDs of the gauges outside the FDSN centres, and of the seafloor pressure that wave buoys predict at chosen depths.

A PPSD here is the share of windows per 1-dB step, for each period. Windows are as long as the bursts of the record (3 h at
most). Averages are over a quarter of an octave: the wave band falls by 100 dB and more per decade, and the usual full
octave would smear it. In a figure of many places each place has the same weight, however long its record is.
"""

from __future__ import annotations

import threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import urlparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

from . import waves  # noqa: E402
from .wave_figures import BAND, to_seafloor  # noqa: E402

FREQUENCY = 2.0 ** np.arange(-9.5, 3.01, 0.125)  # Hz, steps of 1/8 octave (0.0014-8 Hz)
HALF_WIDTH = 2.0**0.125  # average over 1/4 octave
MIN_LINES = 3  # frequencies in a bin, else the bin stays empty
MIN_WINDOWS = 10  # per place
LOWEST = (
    -999.0
)  # dB: energy below the resolution of the provider (zeros), counted but not drawn
LEVELS = np.arange(-80.0, 101.0, 1.0)
DAYS = {
    "OOI moorings": 30.0,
    "EMSO Western Ionian Sea": 14.0,
    "OOI cabled": 2.0,
}  # 100 MB of text per day there
CMAP = LinearSegmentedColormap.from_list("ppsd", ["#ffffff", "#bcd6f5", "#6aa5ea", "#257de0", "#154a8c", "#0a2447"])  # fmt: skip
DEPTHS = (0.0, 30.0, 50.0, 100.0, 200.0, 300.0, 500.0, 1000.0)
CLASSES = (
    (0, 5),
    (5, 15),
    (15, 100),
    (100, 1000),
    (1000, 6000),
)  # m; lagoons and estuaries are a class of their own
BUOYS = (("CDIP_036p1", "Grays Harbor, Washington", 30), ("CDIP_166p1", "Ocean Station Papa", 30),
         ("NDBC_51001", "NW Hawaii", 366))  # fmt: skip


def levels(record):
    """Level (dB) of every window at ``FREQUENCY``; NaN where the record says nothing."""
    if isinstance(record, waves.Spectra):
        f, p = record.frequency, record.psd
        inside = (FREQUENCY >= f[0]) & (FREQUENCY <= f[-1])
        out = np.full((len(p), len(FREQUENCY)), np.nan)
        for i, s in enumerate(p):
            ok = np.isfinite(s)
            if ok.sum() > len(s) // 2:
                out[i, inside] = np.interp(FREQUENCY[inside], f[ok], s[ok])
    else:
        f, p = waves.window_psds(record, 10800.0)
        out = np.full((len(p), len(FREQUENCY)), np.nan)
        for j, c in enumerate(FREQUENCY):
            k = (f >= c / HALF_WIDTH) & (f < c * HALF_WIDTH)
            if (
                (f < c / HALF_WIDTH).any()
                and k.sum() >= MIN_LINES
                and c * HALF_WIDTH <= 0.45 * record[0].fs
            ):
                out[:, j] = p[:, k].mean(axis=1)
            else:  # the number of lines goes up and down by one: no holes, the band starts after the last thin bin
                out[:, : j + 1 if c < 0.2 * record[0].fs else 0] = np.nan
    with np.errstate(divide="ignore", invalid="ignore"):
        db = 10 * np.log10(out)
    return np.where(np.isneginf(db), LOWEST, db).astype(np.float32)


def collect(rows, folder, days=None, workers=8, log=print):
    """Levels per record, cached in ``folder``. Reads a short piece of each; no waveform is written."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    rows = list(rows)
    gates = {h: threading.Semaphore(waves.PER_HOST) for h in {urlparse(r.url).netloc for r in rows}}  # fmt: skip

    def one(row):
        path = folder / f"{row.id}.npy"
        if not path.exists():
            with gates[urlparse(row.url).netloc]:
                try:
                    db = levels(waves.read(row, days or DAYS.get(row.source, 7.0)))
                except Exception as error:  # noqa: BLE001 - one bad file must not stop the others
                    log(f"{row.id}: {type(error).__name__}: {str(error)[:120]}")
                    return None
            np.save(path, db)
        db = np.load(path)
        return db if len(db) >= MIN_WINDOWS and np.isfinite(db).any() else None

    with ThreadPoolExecutor(workers) as pool:
        return {r.id: db for r, db in zip(rows, pool.map(one, rows), strict=True) if db is not None}  # fmt: skip


def at_depth(db, depth):
    """Sea-surface levels (dB re 1 m2/Hz) -> seafloor pressure (dB re 1 Pa2/Hz) at ``depth``, inside the band of the buoys."""
    band = (FREQUENCY >= BAND[0]) & (FREQUENCY <= BAND[1])
    gain = np.full(len(FREQUENCY), np.nan)
    if depth:
        with np.errstate(divide="ignore"):
            gain[band] = 10 * np.log10(to_seafloor(FREQUENCY[band], np.ones(band.sum()), depth))  # fmt: skip
    else:
        gain[band] = 0.0
    return np.where(db <= LOWEST, LOWEST, db + gain)


def histogram(places):
    """Share of the windows (%) per level and frequency; the mean over the places that have the frequency."""
    total, count = np.zeros((len(LEVELS) - 1, len(FREQUENCY))), np.zeros(len(FREQUENCY))
    for db in places:
        n = np.isfinite(db).sum(axis=0)
        for j in np.flatnonzero(n):
            total[:, j] += np.histogram(db[:, j], LEVELS)[0] / n[j]
        count += n > 0
    enough = (count > 0) & (
        count >= count.max() / 2
    )  # else the curves jump where places drop out
    with np.errstate(invalid="ignore"):
        return np.where(enough, 100 * total / np.maximum(count, 1), np.nan), count


def percentiles(hist, q=(5, 50, 95)):
    """Percentiles from the histogram: with several places, those of the equally weighted mixture."""
    missing = 100 - np.nansum(hist, axis=0)  # below the lowest level
    cum = missing + np.nancumsum(hist, axis=0)
    out = np.full((len(q), hist.shape[1]), np.nan)
    for i, v in enumerate(q):
        k = np.argmax(cum >= v, axis=0)
        good = np.isfinite(hist).any(axis=0) & (missing < v)
        out[i, good] = LEVELS[k[good]] + 0.5
    return out


def panel(ax, places, title, depth=None, xlim=(2.0, 300.0), ylim=(-40, 90), top=20.0):
    """One PPSD with its 5, 50 and 95 % lines and the ComPy limits at ``depth`` (none for the sea surface)."""
    from ..atlas.depth_limits_formulas import pressure_noise_limits

    hist, count = histogram(places)
    edges = 1 / (FREQUENCY[0] * 2.0 ** (np.arange(len(FREQUENCY) + 1) / 8 - 1 / 16))
    mesh = ax.pcolormesh(edges, LEVELS, hist, cmap=CMAP, vmin=0, vmax=top, rasterized=True)  # fmt: skip
    for line, width in zip(percentiles(hist), (0.9, 1.8, 0.9), strict=True):
        ax.plot(1 / FREQUENCY, line, color="#191919", linewidth=width)
    if depth:
        period = np.geomspace(2.5, 300, 300)
        for kind in ("low", "high"):
            limit = pressure_noise_limits(period, depth=depth, kind=kind, set="depth")
            ax.plot(period, limit, color="#f47230", linewidth=1.5, linestyle="--")
    ax.set_xscale("log")
    ax.set_xlim(*xlim)
    ticks = [x for x in (2, 5, 10, 20, 50, 100, 300) if xlim[0] <= x <= xlim[1]]
    ax.set_xticks(ticks, [str(x) for x in ticks])
    ax.minorticks_off()
    ax.set_ylim(*ylim)
    ax.grid(color="#dcdbd4", linewidth=0.6)
    ax.set_axisbelow(False)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title(title, loc="left", fontsize=9.5)
    return mesh


def _finish(fig, axes, mesh, title, path, ylabel="Pressure PSD (dB re 1 Pa$^2$/Hz)", limits=True):  # fmt: skip
    from matplotlib.lines import Line2D

    for ax in axes[-1]:
        ax.set_xlabel("Period (s)")
    for ax in axes[:, 0]:
        ax.set_ylabel(ax.get_ylabel() or ylabel)
    handles = [Line2D([], [], color="#191919", linewidth=1.8, label="median (thin: 5 and 95 %)")]  # fmt: skip
    if limits:
        handles.append(Line2D([], [], color="#f47230", linewidth=1.5, linestyle="--", label="ComPy low and high limits at this depth"))  # fmt: skip
    fig.suptitle(title, x=0.01, ha="left", fontsize=13)
    fig.legend(handles=handles, loc="upper right", ncol=2, fontsize=9.5, frameon=False)
    fig.colorbar(mesh, ax=axes, label="Share of the windows (%)", fraction=0.02, pad=0.01, extend="max")  # fmt: skip
    fig.savefig(path, dpi=160)
    plt.close(fig)


def _grid(rows, columns, height=2.7):
    fig, axes = plt.subplots(rows, columns, figsize=(3.6 * columns + 0.8, height * rows + 0.7), sharex=True, sharey=True,
                             squeeze=False, layout="constrained")  # fmt: skip
    fig.get_layout_engine().set(rect=(0, 0, 1, 0.985))
    return fig, axes


def single_gauges(rows, data, path, number=16):
    """PPSDs of single places, spread over the depths of the list; at least one per source."""
    rows = sorted((r for r in rows if r.id in data and len(data[r.id]) >= MIN_WINDOWS and r.depth_m == r.depth_m), key=lambda r: r.depth_m)  # fmt: skip
    chosen = {r.id: r for r in {r.source: r for r in rows}.values()}
    for i in np.linspace(0, len(rows) - 1, 400).astype(int)[:: max(1, 400 // number)]:
        if len(chosen) < number:
            chosen[rows[i].id] = rows[i]
    for r in reversed(rows):  # deepest first
        if len(chosen) < number:
            chosen[r.id] = r
    chosen = sorted(chosen.values(), key=lambda r: r.depth_m)
    columns = 4
    fig, axes = _grid(int(np.ceil(len(chosen) / columns)), columns)
    for ax, r in zip(axes.flat, chosen, strict=False):
        name = r.id.replace("OOI_", "").replace("EMSO_", "").replace("USGS_", "USGS ")
        mesh = panel(ax, [data[r.id]], f"{name}, {r.depth_m:.{1 if r.depth_m < 10 else 0}f} m", max(r.depth_m, 1.0))  # fmt: skip
    for ax in axes.flat[len(chosen) :]:
        ax.set_visible(False)
    _finish(fig, axes, mesh, "PPSD of single new gauges, from shallow to deep", path)


def classes(rows, data):
    """(name, rows with data) of the lagoons and of every class of depth outside them."""
    rows = [r for r in rows if r.id in data]
    out = [("Lagoons and estuaries", [r for r in rows if r.setting == "lagoon"])]
    out += [(f"Open coast, {a}-{b} m" if b <= 100 else f"{a}-{b} m", [r for r in rows if r.setting != "lagoon" and a <= r.depth_m < b]) for a, b in CLASSES]  # fmt: skip
    return [(name, group) for name, group in out if group]


def by_depth(rows, data, path):
    """All new places together, in classes of depth."""
    fig, axes = _grid(2, 3, 3.6)
    used = []
    for ax, (name, group) in zip(axes.flat, classes(rows, data), strict=False):
        used += group
        depth = float(np.median([r.depth_m for r in group]))
        mesh = panel(ax, [data[r.id] for r in group], f"{name}: {len(group)} places (median {depth:.0f} m)", depth)  # fmt: skip
    _finish(fig, axes, mesh, f"PPSD of the {len(used)} new places by water depth", path)
    return len(used)


def buoys_at_depths(places, title, path, depths=DEPTHS):
    """The spectra of many buoys at the sea surface, then as seafloor pressure at each depth."""
    fig, axes = plt.subplots(2, len(depths) // 2, figsize=(3.6 * len(depths) // 2 + 1.0, 7.4), sharex=True, layout="constrained")  # fmt: skip
    for ax, depth in zip(axes.flat, depths, strict=True):
        name = f"seafloor at {depth:.0f} m" if depth else "sea surface"
        mesh = panel(ax, [at_depth(db, depth) for db in places], name, depth, (2.5, 50), (-60, 100) if depth else (-50, 30), 10)  # fmt: skip
        ax.xaxis.set_tick_params(labelbottom=True)
    axes[0, 0].set_ylabel("Height PSD (dB re 1 m$^2$/Hz)")
    _finish(fig, axes, mesh, title, path)


def single_buoys(data, names, path, depths=(0.0, 30.0, 100.0, 300.0, 1000.0)):
    fig, axes = plt.subplots(len(names), len(depths), figsize=(3.3 * len(depths) + 0.8, 2.9 * len(names) + 0.7), sharex=True,
                             layout="constrained", squeeze=False)  # fmt: skip
    for row, (i, name) in zip(axes, names, strict=True):
        for ax, depth in zip(row, depths, strict=True):
            where = f"at {depth:.0f} m" if depth else "sea surface (m$^2$/Hz)"
            mesh = panel(ax, [at_depth(data[i], depth)], f"{name}, {where}" if not depth else where, depth, (2.5, 50),
                         (-60, 100) if depth else (-50, 30), 20)  # fmt: skip
    _finish(
        fig,
        axes,
        mesh,
        "PPSD of single buoys, carried down to the seafloor",
        path,
        "PSD (dB)",
    )


def table(rows, data, buoys, path):
    """5, 50 and 95 % of every class of gauges and of the buoys at every depth, as CSV."""
    import pandas as pd

    out = []

    def add(kind, name, places):
        p = percentiles(histogram(places)[0])
        for j in np.flatnonzero(np.isfinite(p[1])):
            out.append(dict(kind=kind, depth=name, places=len(places), period_s=round(1 / FREQUENCY[j], 3), p05_db=p[0, j], p50_db=p[1, j], p95_db=p[2, j]))  # fmt: skip

    for name, group in classes(rows, data):
        add("gauges, measured", name, [data[r.id] for r in group])
    for depth in DEPTHS:
        add("buoys, predicted" if depth else "buoys, sea surface", f"{depth:.0f} m", [at_depth(db, depth) for db in buoys])  # fmt: skip
    pd.DataFrame(out).to_csv(path, index=False)


def run(out, days=None, log=print):
    """Read a short piece of every place, then draw the four figures and the table."""
    out = Path(out)
    figures = out / "figures"
    figures.mkdir(parents=True, exist_ok=True)
    t = waves.read_list("seafloor")
    t = t[t.reader != ""].sort_values("start", ascending=False).drop_duplicates(["source", "station"])  # fmt: skip
    rows = list(t.itertuples())
    data = collect(rows, out / "ppsd", days, log=log)
    log(f"seafloor: {len(data)} of {len(rows)} places read")
    s = waves.read_list("surface")
    ndbc = collect(s[s.reader == "ndbc"].itertuples(), out / "ppsd", 366.0, log=log)
    log(f"sea surface: {len(ndbc)} NDBC buoys, one year each")
    single_gauges(rows, data, figures / "ppsd_new_gauges.png")
    by_depth(rows, data, figures / "ppsd_new_by_depth.png")
    buoys_at_depths(list(ndbc.values()), f"PPSD of {len(ndbc)} buoys (NDBC, one year), carried down to the seafloor by linear theory",
                    figures / "ppsd_buoys_at_depths.png")  # fmt: skip
    few = {}
    for i, _, n in BUOYS:
        few.update(collect(s[s.id == i].itertuples(), out / "ppsd", n, log=log))
    single_buoys(few, [(i, name) for i, name, _ in BUOYS if i in few], figures / "ppsd_single_buoys.png")  # fmt: skip
    table(rows, data, list(ndbc.values()), out / "ppsd_percentiles.csv")
    return data, ndbc
