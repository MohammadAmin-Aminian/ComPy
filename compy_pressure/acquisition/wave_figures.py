# SPDX-License-Identifier: GPL-3.0-only
"""Plots of a few sea-surface records: the waves, their spectra, and the pressure they predict at the seafloor."""

from __future__ import annotations

from types import SimpleNamespace

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from . import waves  # noqa: E402

DENSITY, GRAVITY = 1025.0, 9.81
INK, MUTED = "#3d3d3a", "#8b8b84"
# id in the list, name in the plots, colour
DISPLACEMENT = (
    ("CDIP_036p1", "Grays Harbor, Washington (39 m)", "#2a78d6"),
    ("AODN_IMOS_APOLLO-BAY", "Apollo Bay, Australia (30 m)", "#eb6834"),
    ("CDIP_166p1", "Ocean Station Papa, Pacific (4250 m)", "#1baf7a"),
)
SPECTRA = (
    ("NDBC_51001", "NW Hawaii (NDBC 51001)", "#7a5cc7"),
    ("NDBC_41002", "South Hatteras (NDBC 41002)", "#c2478f"),
)
# a wave buoy and a seafloor gauge of the same shelf at the same time, 31 km apart
PAIR = dict(gauge="OOI_CE06ISSM_R00004", start="2016-06-01", buoy="CDIP_036p1",
            files="https://thredds.cdip.ucsd.edu/thredds/dodsC/cdip/archive/036p1/036p1_d{:02d}.nc", numbers=range(30, 45))  # fmt: skip
BAND = (
    0.04,
    0.4,
)  # Hz: below, the noise and filters of the buoys; above, the response of the hull


def _row(kind, name):
    t = waves.read_list(kind)
    return next(t[t.id == name].itertuples())


def _axes(ax, ylabel):
    ax.set_xscale("log")
    ax.set_xticks([2.5, 5, 10, 20, 50, 100, 300], ["2.5", "5", "10", "20", "50", "100", "300"])  # fmt: skip
    ax.minorticks_off()
    ax.set_xlabel("Period (s)")
    ax.set_ylabel(ylabel)
    ax.grid(color="#e8e7e1", linewidth=0.8)
    ax.spines[["top", "right"]].set_visible(False)


def waveforms(records, path, minutes=5.0):
    fig, axes = plt.subplots(len(records), 1, figsize=(9.5, 1.9 * len(records) + 0.6), sharex=True, sharey=True)  # fmt: skip
    for ax, (name, color, record) in zip(np.atleast_1d(axes), records, strict=True):
        s = max(record, key=lambda x: len(x.data))
        n = int(minutes * 60 * s.fs)
        a = len(s.data) // 2
        z = s.data[a : a + n]
        ax.plot(np.arange(len(z)) / s.fs / 60, z, color=color, linewidth=1.2)
        when = s.start + pd.Timedelta(a / s.fs, "s")
        hs = 4 * np.std(np.concatenate([x.data for x in record]))
        ax.set_title(f"{name}, {when:%d %b %Y %H:%M} UTC, significant wave height {hs:.1f} m, {s.fs:g} Hz", loc="left", fontsize=10, color=INK)  # fmt: skip
        ax.axhline(0, color="#c9c8c0", linewidth=0.8, zorder=0)
        ax.set_ylabel("Height (m)")
        ax.spines[["top", "right"]].set_visible(False)
    np.atleast_1d(axes)[-1].set_xlabel("Time (minutes)")
    fig.tight_layout()
    fig.savefig(path, dpi=170)
    plt.close(fig)


def spectra(curves, path):
    """``curves``: (name, colour, frequency, PSD in m2/Hz)."""
    fig, ax = plt.subplots(figsize=(8.8, 5.4))
    for name, color, f, p in curves:
        ax.plot(1 / f, 10 * np.log10(p), color=color, linewidth=2, label=name)
    _axes(ax, "Sea-surface height PSD (dB re 1 m$^2$/Hz)")
    ax.set_xlim(1 / BAND[1], 1 / BAND[0])
    ax.legend(fontsize=9, frameon=False)
    ax.set_title("Sea-surface spectra of five buoys (median)", loc="left", fontsize=12)
    fig.tight_layout()
    fig.savefig(path, dpi=170)
    plt.close(fig)


def _limits(ax, depth):
    from ..atlas.depth_limits_formulas import pressure_noise_limits

    set_ = "shallow" if depth < 500 else "deep"
    period = np.geomspace(2.5, 300, 300)
    for kind in ("low", "high"):
        ax.plot(period, pressure_noise_limits(period, kind=kind, set=set_), color=MUTED, linewidth=1.4,
                linestyle="--", label="ComPy noise limits (shallow or deep set)" if kind == "low" else None)  # fmt: skip


def to_seafloor(f, p, depth):
    from ..atlas.depth_limits import surface_to_seafloor

    return surface_to_seafloor(1 / f, p, depth, density=DENSITY, gravity=GRAVITY)


def seafloor(curves, path, depths=(30.0, 100.0, 300.0, 1000.0)):
    """The same buoy spectra carried down to several depths by linear theory."""
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.6), sharex=True, sharey=True)
    for ax, depth in zip(axes.flat, depths, strict=True):
        _limits(ax, depth)
        for name, color, f, p in curves:
            with np.errstate(divide="ignore"):
                ax.plot(1 / f, 10 * np.log10(to_seafloor(f, p, depth)), color=color, linewidth=1.8, label=name)  # fmt: skip
        _axes(ax, "Pressure PSD (dB re 1 Pa$^2$/Hz)")
        ax.set_xlim(2.5, 300)
        ax.set_ylim(-60, 90)
        ax.set_title(f"At {depth:.0f} m depth", loc="left", fontsize=11)
        ax.label_outer()
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.suptitle("Seafloor pressure expected under the buoy spectra (linear waves)", x=0.01, ha="left", fontsize=12)  # fmt: skip
    fig.legend(handles, labels, loc="lower center", ncol=3, fontsize=9, frameon=False)
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    fig.savefig(path, dpi=170)
    plt.close(fig)


def pair_records(days):
    """Seafloor gauge and buoy displacement of the same days."""
    gauge = _row("seafloor", PAIR["gauge"])
    bottom = waves.read(gauge, days, PAIR["start"])
    row = _row("surface", PAIR["buoy"])
    first = pd.Timestamp(PAIR["start"])
    for number in PAIR["numbers"]:
        url = PAIR["files"].format(number)
        try:
            t0 = pd.Timestamp(int(waves.dap(url, "xyzStartTime")[0]), unit="s")
            n = waves.dap_shapes(url)["xyzZDisplacement"][0][1]
            fs = float(waves.dap(url, "xyzSampleRate")[0])
        except (ValueError, KeyError, AttributeError):  # no such deployment
            continue
        if t0 <= first and t0 + pd.Timedelta(n / fs, "s") >= first + pd.Timedelta(days=days):  # fmt: skip
            top = waves.read_cdip(SimpleNamespace(**dict(row._asdict(), url=url)), days, first)  # fmt: skip
            if top:
                return gauge, bottom, top
    raise ValueError("no buoy deployment covers the days of the gauge")


def comparison(gauge, bottom, top, path):
    f, p = waves.smooth(*waves.spectrum(bottom, 1024.0))[:2]
    g, z = waves.smooth(*waves.spectrum(top, 1024.0))[:2]
    band = (g >= BAND[0]) & (g <= BAND[1])
    fig, ax = plt.subplots(figsize=(8.8, 5.4))
    _limits(ax, gauge.depth_m)
    ax.plot(1 / f, 10 * np.log10(p), color="#1baf7a", linewidth=2.2, label=f"measured on the seafloor, {gauge.station} ({gauge.depth_m:.0f} m)")  # fmt: skip
    ax.plot(1 / g[band], 10 * np.log10(to_seafloor(g[band], z[band], gauge.depth_m)), color="#2a78d6", linewidth=2.2,
            label="predicted from the wave buoy CDIP 036")  # fmt: skip
    _axes(ax, "Pressure PSD (dB re 1 Pa$^2$/Hz)")
    ax.set_xlim(2.5, 300)
    ax.set_ylim(-20, 80)
    ax.legend(fontsize=9, frameon=False, loc="lower right")
    days = f"{bottom[0].start:%d %b} to {bottom[-1].start:%d %b %Y}"
    ax.set_title(f"Same shelf, same days ({days}): buoy against seafloor gauge", loc="left", fontsize=12)  # fmt: skip
    fig.tight_layout()
    fig.savefig(path, dpi=170)
    plt.close(fig)
    common = (f >= 1 / 20) & (
        f <= 1 / 7
    )  # swell and wind sea, above the noise of the gauge
    predicted = to_seafloor(g[band], z[band], gauge.depth_m)
    return float(np.median(10 * np.log10(p[common]) - np.interp(f[common], g[band], 10 * np.log10(predicted))))  # fmt: skip


def examples(folder, days=7.0, log=print):
    records = [(name, color, waves.read(_row("surface", i), days)) for i, name, color in DISPLACEMENT]  # fmt: skip
    waveforms(records, folder / "surface_waveforms.png")
    curves = [(name, color, *waves.smooth(*waves.spectrum(r, 1024.0))[:2]) for name, color, r in records]  # fmt: skip
    curves += [(name, color, *waves.spectrum(waves.read(_row("surface", i), 366))) for i, name, color in SPECTRA]  # fmt: skip
    cut = []
    for name, color, f, p in curves:
        ok = (f >= BAND[0]) & (f <= BAND[1]) & (p > 0)
        cut.append((name, color, f[ok], p[ok]))
    spectra(cut, folder / "surface_spectra.png")
    seafloor(cut, folder / "surface_to_seafloor.png")
    step = comparison(*pair_records(days), folder / "surface_against_seafloor.png")
    log(f"measured minus predicted, 7-20 s: {step:+.1f} dB (median)")
    return step
