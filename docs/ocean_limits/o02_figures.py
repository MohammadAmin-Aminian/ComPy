"""Figures, numbers and test of the limits per ocean.

python docs/ocean_limits/o02_figures.py TABLES WORK docs/ocean_limits
TABLES: folder written by ``python -m compy_pressure.atlas.ocean_limits --out TABLES``.
WORK: folder of ``compy-pressure-acquire ppsd --out WORK``; its seafloor gauges were not used to make the limits.
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from compy_pressure.acquisition import wave_ppsd as wp
from compy_pressure.acquisition import waves
from compy_pressure.atlas import ocean_limits as ol
from compy_pressure.atlas.depth_limits_formulas import load_formulas
from compy_pressure.atlas.depth_limits_formulas import pressure_noise_limits as limits

INK, GRID, MUTED = "#191919", "#dcdbd4", "#77766f"
COLOURS = dict(zip(ol.OCEANS, ("#257de0", "#f47230", "#1baf7a", "#8a4fd0"), strict=True))  # fmt: skip
NAMES = {"Gulf-Caribbean": "Gulf of Mexico and Caribbean"}
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})  # fmt: skip


def style(ax, ticks=(3, 5, 10, 20, 50, 100, 200)):
    ax.set_xscale("log")
    ax.set_xticks(ticks, [f"{t:g}" for t in ticks])
    ax.minorticks_off()
    ax.grid(color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)


def surface(tables, path):
    table, periods, levels = ol.read_spectra()
    base, p = load_formulas(), np.geomspace(2.9, 280, 400)
    fig, axes = plt.subplots(2, 2, figsize=(11, 8), sharex=True, sharey=True, layout="constrained")  # fmt: skip
    for ax, o in zip(axes.flat, ol.OCEANS, strict=True):
        c, inside = pd.read_csv(tables / o / "surface_spectra.csv"), (table.ocean == o).to_numpy()  # fmt: skip
        for y in levels[inside]:
            ax.plot(periods, np.where(y < -90, np.nan, y), color=MUTED, linewidth=0.4, alpha=0.45)  # fmt: skip
        ax.axvspan(ol.SWELL_MAX_S, ol.INFRAGRAVITY_MIN_S, color="#f1f0ea", zorder=0)
        for kind in ("low", "high"):
            y, e = c[f"{kind}_db"], c[f"{kind}_se_db"]
            ax.fill_between(c.period_s, y - 2 * e, y + 2 * e, color=COLOURS[o], alpha=0.25, linewidth=0)  # fmt: skip
            ax.plot(c.period_s, y, color=COLOURS[o], linewidth=2.2)
            ax.plot(p, base.surface_db(p, kind), color=INK, linewidth=1.4, linestyle="--")  # fmt: skip
        ax.set_title(f"{NAMES.get(o, o)}: {inside.sum()} buoys", loc="left")
        ax.set_ylim(-60, 15)
        style(ax)
    for ax in axes[-1]:
        ax.set_xlabel("Period (s)")
    for ax in axes[:, 0]:
        ax.set_ylabel("Sea-surface PSD (dB re 1 m$^2$/Hz)")
    fig.legend(handles=[Line2D([], [], color=MUTED, linewidth=2.2, label="colour: low and high of the ocean (shade: 2 standard errors)"),
                        Line2D([], [], color=INK, linestyle="--", label="global set (swell from 50 Pacific gauges)"),
                        Line2D([], [], color=MUTED, linewidth=0.5, label="median of one buoy"),
                        Patch(color="#f1f0ea", label="18-25 s: not measured, joined")],
               loc="outside lower center", ncol=2, frameon=False)  # fmt: skip
    fig.savefig(path, dpi=200)
    plt.close(fig)


def by_depth(path, depths=(30, 100, 250, 4000)):
    p = np.geomspace(1, 280, 700)
    fig, axes = plt.subplots(len(depths), 4, figsize=(13, 12), sharex=True, sharey=True, layout="constrained")  # fmt: skip
    for row, h in zip(axes, depths, strict=True):
        for ax, o in zip(row, ol.OCEANS, strict=True):
            lo, hi = (limits(p, depth=h, kind=k, set="depth", ocean=o) for k in ("low", "high"))  # fmt: skip
            ax.fill_between(p, lo, hi, color=COLOURS[o], alpha=0.22, linewidth=0)
            for y in (lo, hi):
                ax.plot(p, y, color=COLOURS[o], linewidth=2)
            for k in ("low", "high"):
                ax.plot(p, limits(p, depth=h, kind=k, set="depth"), color=INK, linewidth=1.2, linestyle="--")  # fmt: skip
            if h == depths[0]:
                ax.set_title(NAMES.get(o, o), loc="left", fontsize=11)
            if o == ol.OCEANS[0]:
                ax.set_ylabel(f"{h} m deep\nPressure PSD (dB)")
            style(ax, (1, 3, 10, 30, 100))
            ax.set_ylim(-45, 95)
    for ax in axes[-1]:
        ax.set_xlabel("Period (s)")
    fig.legend(handles=[Patch(color=MUTED, alpha=0.5, label="limits of the ocean, low to high"), Line2D([], [], color=INK, linestyle="--", label="global depth limits (before)")],
               loc="outside lower center", ncol=2, frameon=False)  # fmt: skip
    fig.savefig(path, dpi=200)
    plt.close(fig)


def test_gauges(work, periods=(8.0, 12.0, 16.0)):
    """Median level of the new open-coast gauges (5-150 m, 7 days) against both sets."""
    t = waves.read_list("seafloor")
    t = t[t.reader != ""].sort_values("start", ascending=False).drop_duplicates(["source", "station"])  # fmt: skip
    t = t[(t.setting != "lagoon") & t.depth_m.between(5, 150)]
    data, out = wp.collect(list(t.itertuples()), work / "ppsd", log=lambda *_: None), []
    for r in t.itertuples():
        o = ol.ocean_of(r.lat, r.lon)
        if r.id not in data or o == "none":
            continue
        for p in periods:
            x = data[r.id][:, int(np.abs(np.log(wp.FREQUENCY * p)).argmin())]
            if np.isfinite(x).sum() < wp.MIN_WINDOWS:
                continue
            row = dict(id=r.id, ocean=o, depth_m=r.depth_m, period_s=p, median_db=float(np.nanmedian(x)))  # fmt: skip
            for name, extra in (("global", {}), ("ocean", {"ocean": o})):
                for k in ("low", "high"):
                    row[f"{name}_{k}"] = float(limits(p, depth=r.depth_m, kind=k, set="depth", **extra))  # fmt: skip
            out.append(row)
    d = pd.DataFrame(out)
    for name in ("global", "ocean"):
        low, high = d[f"{name}_low"], d[f"{name}_high"]
        d[f"in_{name}"] = np.select([low.isna() | high.isna(), d.median_db < low, d.median_db > high], ["no limit", "below", "above"], "inside")  # fmt: skip
    return d


def test_figure(d, path, period=12.0):
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.4), sharey=True, layout="constrained")
    h = np.geomspace(5, 150, 200)
    for ax, o in zip(axes, ("Pacific", "Atlantic", "Gulf-Caribbean"), strict=True):
        lo, hi = (limits(period, depth=h, kind=k, set="depth", ocean=o) for k in ("low", "high"))  # fmt: skip
        ax.fill_between(h, lo, hi, color=COLOURS[o], alpha=0.22, linewidth=0)
        for k in ("low", "high"):
            ax.plot(h, limits(period, depth=h, kind=k, set="depth"), color=INK, linewidth=1.3, linestyle="--")  # fmt: skip
        g = d[(d.period_s == period) & (d.ocean == o)]
        ax.plot(g.depth_m, g.median_db, "o", color=INK, markersize=6, markeredgecolor="white", markeredgewidth=0.8)  # fmt: skip
        ax.set_title(f"{NAMES.get(o, o)}: {len(g)} gauges", loc="left")
        ax.text(0.03, 0.04, f"inside: {(g.in_global == 'inside').sum()} with the global set, {(g.in_ocean == 'inside').sum()} with this one", transform=ax.transAxes)  # fmt: skip
        style(ax, (5, 10, 20, 50, 100))
        ax.set_xlabel("Water depth (m)")
    axes[0].set_ylabel(f"Pressure PSD at {period:g} s (dB re 1 Pa$^2$/Hz)")
    fig.legend(handles=[Patch(color=MUTED, alpha=0.5, label="limits of the ocean"), Line2D([], [], color=INK, linestyle="--", label="global depth limits"),
                        Line2D([], [], color=INK, marker="o", linestyle="", label="median of one new seafloor gauge (not used for the limits)")],
               loc="outside lower center", ncol=3, frameon=False)  # fmt: skip
    fig.savefig(path, dpi=200)
    plt.close(fig)


def buoy_map(path):
    import cartopy.crs as ccrs
    import cartopy.feature as cf

    t = ol.read_spectra()[0]
    fig = plt.figure(figsize=(11, 5.6), layout="constrained")
    ax = fig.add_subplot(projection=ccrs.Robinson(central_longitude=-150))
    ax.set_global()
    ax.add_feature(cf.LAND, facecolor="#e4e3dc")
    for o in ol.OCEANS:
        g = t[t.ocean == o]
        ax.plot(g.lon, g.lat, "o", color=COLOURS[o], markersize=5, markeredgecolor="white", markeredgewidth=0.5, transform=ccrs.PlateCarree(),
                label=f"{NAMES.get(o, o)} ({len(g)})")  # fmt: skip
    fig.legend(loc="outside lower center", ncol=4, frameon=False)
    fig.savefig(path, dpi=200)
    plt.close(fig)


def main(tables, work, out):
    tables, work, out = Path(tables), Path(work), Path(out)
    surface(tables, out / "O1_sea_surface.png")
    by_depth(out / "O2_limits_by_ocean.png")
    d = test_gauges(work)
    test_figure(d, out / "O3_test.png")
    buoy_map(out / "O4_buoys.png")
    d.round(2).to_csv(out / "test_gauges.csv", index=False)
    rows = []
    for h in (30, 100, 250, 1000):
        for p in (5.0, 8.0, 12.0, 16.0, 60.0):
            for k in ("low", "high"):
                rows.append(dict(depth_m=h, period_s=p, kind=k, **{"global": limits(p, depth=h, kind=k, set="depth")},
                                 **{o: limits(p, depth=h, kind=k, set="depth", ocean=o) for o in ol.OCEANS}))  # fmt: skip
    rows = pd.DataFrame(rows).round(1)
    rows.to_csv(out / "limits_by_ocean.csv", index=False)
    print(rows.to_string())
    for name in ("in_global", "in_ocean"):
        print(name, d.groupby(["period_s", "ocean", name]).size().unstack(fill_value=0).to_string(), sep="\n")  # fmt: skip


if __name__ == "__main__":
    main(*sys.argv[1:4])
