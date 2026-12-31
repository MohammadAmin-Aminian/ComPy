"""PPSDs of everything that has a spectrum, maps of now and later, and their numbers.

python docs/ppsd_latest/p02_figures.py docs/ppsd_latest     (reads histograms.npz and stations.csv of p01_collect.py)
"""

import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

from compy_pressure.acquisition import figures as maps
from compy_pressure.acquisition import waves
from compy_pressure.acquisition.cli import downloadable, read_catalogue
from compy_pressure.acquisition.wave_ppsd import CMAP
from compy_pressure.atlas import ocean_limits as ol
from compy_pressure.atlas.depth_limits_formulas import pressure_noise_limits as limits

REF = Path(waves.__file__).parents[1] / "reference_data"
INK, ORANGE, GRID = "#191919", "#e0591a", "#dcdbd4"
BUOY = "Wave buoy, as pressure"
PAPER = "Published PPSD"
STYLE = {"Hydrophone": ("#f47230", "s", 13), "DPG": ("#257de0", "o", 13), "APG": ("#1baf7a", "^", 16), "DART": (INK, "^", 16), "Unverified": ("#8a4fd0", "o", 13),
         PAPER: ("#c2307a", "P", 26), "Coast and other": ("#d6a400", "D", 13), BUOY: ("#0fb5c4", "o", 12)}  # fmt: skip
DEPTHS = [0, 30, 100, 500, 1000, 2000, 3000, 4000, 5000, 9000]
DEPTH_NAMES = ["< 30", "30-100", "100-500", "500-1000", "1000-2000", "2000-3000", "3000-4000", "4000-5000", "> 5000"]  # fmt: skip
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})  # fmt: skip


def pool(h, least=3, part=0.3):
    """Mean of the stations (same weight each) and its 5, 50, 95 %; empty where fewer than ``least`` stations or ``part`` of them."""
    n = np.isfinite(h[:, 0]).sum(axis=0)
    good = n >= max(least, n.max() * part)
    with np.errstate(invalid="ignore"):
        mean = np.where(good, np.nansum(h, axis=0) / np.maximum(n, 1), np.nan)
    below = 1 - np.nansum(mean, axis=0)  # windows under the grid
    c = below + np.nancumsum(mean, axis=0)
    q = np.full((3, h.shape[2]), np.nan)
    for i, v in enumerate((0.05, 0.5, 0.95)):
        k = np.argmax(c >= v, axis=0)
        ok = good & (below < v)
        q[i, ok] = LEVEL[k[ok]]
    return mean, q, n


def panel(
    ax,
    h,
    depth,
    title,
    ocean=None,
    xlim=(0.05, 400),
    ylim=(-60, 90),
    top=12,
    least=3,
    part=0.3,
):
    mean, q, _ = pool(h, least, part)
    edge = np.r_[PERIOD * 2 ** (-1 / 16), PERIOD[-1] * 2 ** (1 / 16)]
    m = ax.pcolormesh(edge, np.r_[LEVEL - 0.5, LEVEL[-1] + 0.5], np.ma.masked_less(np.nan_to_num(100 * mean), 0.05), cmap=CMAP, vmin=0, vmax=top, rasterized=True)  # fmt: skip
    for y, w in zip(q, (1.0, 2.2, 1.0), strict=True):
        ax.plot(PERIOD, y, color=INK, linewidth=w)
    p = np.geomspace(max(xlim[0], 0.03), xlim[1], 500)
    for kind in ("low", "high"):
        ax.plot(p, limits(p, depth=depth, kind=kind, set="depth", ocean=ocean), color=ORANGE, linewidth=1.6, linestyle="--")  # fmt: skip
    ax.set_xscale("log")
    ticks = [t for t in (0.1, 1, 10, 100) if xlim[0] <= t <= xlim[1]] if xlim[0] < 1 else [3, 5, 10, 20]  # fmt: skip
    ax.set_xticks(ticks, [f"{t:g}" for t in ticks])
    ax.minorticks_off()
    ax.set(xlim=xlim, ylim=ylim)
    ax.grid(color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)
    ax.set_title(title, loc="left", fontsize=10.5)
    return m


def finish(
    fig, axes, mesh, path, note="limits of ComPy (low, high) at the middle depth"
):
    axes = np.atleast_2d(axes)
    for ax in axes[-1]:
        ax.set_xlabel("Period (s)")
    for ax in axes[:, 0]:
        ax.set_ylabel("Pressure PSD\n(dB re 1 Pa$^2$/Hz)")
    fig.colorbar(mesh, ax=axes, pad=0.01, aspect=35, extend="max", label="Share of the 3-h windows per dB (%)" if "buoy" not in Path(path).stem else "Share of the spectra per dB (%)")  # fmt: skip
    fig.legend(handles=[Line2D([], [], color=INK, linewidth=2.2, label="median"), Line2D([], [], color=INK, linewidth=1, label="5 and 95 %"), Line2D([], [], color=ORANGE, linestyle="--", label=note)],
               loc="outside lower center", ncol=3, frameon=False)  # fmt: skip
    fig.savefig(path, dpi=200)
    plt.close(fig)


def ppsd_by_depth(t, h, path):
    classes = [(5, 30), (30, 100), (100, 1000), (1000, 2500), (2500, 4000), (4000, 9000)]  # fmt: skip
    fig, axes = plt.subplots(2, 3, figsize=(13, 8.2), sharex=True, sharey=True, layout="constrained")  # fmt: skip
    for ax, (a, b) in zip(axes.flat, classes, strict=True):
        g = (t.type != "Wave buoy") & (t.depth_m >= a) & (t.depth_m < b)
        d = float(t.depth_m[g].median())
        mesh = panel(ax, h[g], d, f"{a}-{b} m: {g.sum()} stations (middle {d:.0f} m)")
    finish(fig, axes, mesh, path)


def ppsd_by_type(t, h, path):
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.8), sharex=True, sharey=True, layout="constrained")  # fmt: skip
    for ax, kind in zip(axes, ("DPG", "Hydrophone", "APG or other"), strict=True):
        g = (t.type == kind) & (t.depth_m >= 1000)
        d = float(t.depth_m[g].median())
        mesh = panel(
            ax, h[g], d, f"{kind}, deeper than 1000 m: {g.sum()} stations", part=0.5
        )
    finish(fig, axes, mesh, path)


def buoys_and_gauges(t, h, path):
    classes = [(5, 15), (15, 30), (30, 100), (100, 500)]
    fig, axes = plt.subplots(2, 4, figsize=(14, 7.8), sharex=True, sharey=True, layout="constrained")  # fmt: skip
    for j, (a, b) in enumerate(classes):
        inside = (t.depth_m >= a) & (t.depth_m < b)
        for i, (g, name) in enumerate(((inside & (t.type != "Wave buoy"), "gauges, measured"), (inside & (t.type == "Wave buoy"), "buoys, as pressure"))):  # fmt: skip
            d = float(t.depth_m[g].median())
            mesh = panel(axes[i, j], h[g], d, f"{a}-{b} m: {g.sum()} {name}", xlim=(2.6, 28), ylim=(-40, 95))  # fmt: skip
    finish(fig, axes, mesh, path)


def buoys_by_ocean(t, h, path):
    fig, axes = plt.subplots(1, 4, figsize=(14, 4.6), sharex=True, sharey=True, layout="constrained")  # fmt: skip
    for ax, o in zip(axes, ol.OCEANS, strict=True):
        g = (t.type == "Wave buoy") & (t.ocean == o) & t.depth_m.between(10, 200)
        d = float(t.depth_m[g].median())
        mesh = panel(ax, h[g], d, f"{o}: {g.sum()} buoys (middle {d:.0f} m)", ocean=o, xlim=(2.6, 28), ylim=(-40, 95))  # fmt: skip
    finish(fig, axes, mesh, path, "limits of the same ocean at the middle depth")


def buoys_at_chosen_depths(z, path):
    fig, axes = plt.subplots(2, 3, figsize=(13, 8.2), sharex=True, sharey=True, layout="constrained")  # fmt: skip
    for ax, d, mean, n in zip(axes.flat, z["buoy_depth_m"], z["buoy_mean"], z["buoy_count"], strict=True):  # fmt: skip
        h = np.where(n >= 0.5 * n.max(), mean, np.nan)[None]
        mesh = panel(ax, h, float(d), f"{n.max()} buoys, as if the seafloor were at {d} m", xlim=(2.6, 28), ylim=(-40, 95), least=1)  # fmt: skip
    finish(fig, axes, mesh, path, "limits of ComPy (low, high) at that depth")


def tables(t):
    """Everything on the maps: now, and what comes; one row per gauge or place."""
    now = pd.read_csv(REF / "archive_holdings_2026-12.csv")
    now = now.drop_duplicates(["net", "sta", "type"])
    kind = now.type.where(now.type.isin(STYLE), "Unverified")
    now = now.assign(kind=np.where(now.net == "DA", "DART", kind))
    new = downloadable(read_catalogue(REF / "acquisition_catalogue_2026-12.csv")).drop_duplicates(["net", "sta", "type", "start"])  # fmt: skip
    kind = new.type.where(new.type.isin(STYLE), "Unverified")
    new = new.assign(kind=np.where(new.net == "DA", "DART", kind))
    other = waves.read_list("seafloor").drop_duplicates(["source", "station"]).assign(kind="Coast and other")  # fmt: skip
    buoys = t[t.type == "Wave buoy"].assign(kind=BUOY)
    papers = t[t.group == "new, papers"].assign(kind=PAPER)
    keep = ["kind", "lat", "lon", "depth_m"]
    return {k: v[keep].assign(depth_m=v.depth_m.abs()) for k, v in dict(now=now, new=new, other=other, papers=papers, buoys=buoys).items()}  # fmt: skip


def draw(ax, t, names):
    import cartopy.crs as ccrs

    for kind, (colour, marker, size) in STYLE.items():
        g = t[t.kind == kind].dropna(subset=["lat", "lon"])
        if len(g):
            hollow = kind in ("DART", BUOY)
            ax.scatter(g.lon, g.lat, s=size, marker=marker, facecolor="none" if hollow else colour, edgecolor=colour if hollow else "white", linewidth=0.9 if hollow else 0.35,
                       transform=ccrs.PlateCarree(), zorder=4 if hollow else 3, label=f"{names.get(kind, kind)} ({len(g)})")  # fmt: skip
    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.01),
        ncol=4,
        fontsize=9,
        frameon=False,
    )


def map_figure(parts, title, path, names=None):
    t = pd.concat(parts, ignore_index=True)
    fig = plt.figure(figsize=(12, 6.9))
    ax = maps.world(fig, fig.add_gridspec(1, 1, left=0.01, right=0.99, top=0.94, bottom=0.09)[0])  # fmt: skip
    draw(ax, t, names or {})
    ax.set_title(title, loc="left", fontweight="bold", fontsize=12.5)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def numbers_figure(d, path):
    """Depth of what we have, of what comes, and of the buoys."""
    groups = {"have now": (d["now"], "#a5a49c"), "new gauges and places": (pd.concat([d["new"], d["other"]]), "#257de0"), "buoys, as pressure (now)": (d["buoys"][d["buoys"].depth_m <= 500], "#0fb5c4")}  # fmt: skip
    fig, ax = plt.subplots(figsize=(11, 4.4), layout="constrained")
    x, out = np.arange(len(DEPTH_NAMES)), {}
    for i, (name, (g, colour)) in enumerate(groups.items()):
        n = np.histogram(g.depth_m.dropna(), DEPTHS)[0]
        out[name] = n
        bars = ax.bar(x + (i - 1) * 0.29, n, 0.27, color=colour, label=f"{name}: {n.sum()}")  # fmt: skip
        ax.bar_label(bars, [str(v) if v else "" for v in n], fontsize=8.5, color="#55544e")  # fmt: skip
    ax.set_xticks(x, DEPTH_NAMES)
    ax.set(xlabel="Water depth (m)", ylabel="Stations with a known depth")
    ax.grid(axis="y", color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)
    ax.legend(frameon=False)
    fig.savefig(path, dpi=200)
    plt.close(fig)
    return pd.DataFrame(out, index=DEPTH_NAMES)


def main(folder):
    global PERIOD, LEVEL
    folder = Path(folder)
    t = pd.read_csv(folder / "stations.csv")
    with np.load(folder / "histograms.npz") as z:
        PERIOD, LEVEL, name = z["period_s"], z["level_db"], z["id"].astype(str)
        h = np.where(z["share"] == 65535, np.nan, z["share"] / 10000)
    s = t[t.ppsd].reset_index(drop=True)
    assert list(s.id) == list(name)
    ppsd_by_depth(s, h, folder / "ppsd_1_by_depth.png")
    ppsd_by_type(s, h, folder / "ppsd_2_by_type.png")
    buoys_and_gauges(s, h, folder / "ppsd_3_buoys_and_gauges.png")
    buoys_by_ocean(s, h, folder / "ppsd_4_buoys_by_ocean.png")
    with np.load(folder / "histograms.npz") as z:
        buoys_at_chosen_depths(z, folder / "ppsd_5_buoys_at_chosen_depths.png")
    d = tables(t)
    has = s.assign(
        kind=s.type.map(
            {
                "DPG": "DPG",
                "Hydrophone": "Hydrophone",
                "APG or other": "APG",
                "Wave buoy": BUOY,
            }
        )
    )
    map_figure(
        [has],
        f"Where these PPSDs come from: {(s.type != 'Wave buoy').sum()} gauges and {(s.type == 'Wave buoy').sum()} buoys as pressure",
        folder / "map_3_ppsds.png",
        {"APG": "APG or other"},
    )
    n = {k: len(v) for k, v in d.items()}
    on = {k: int(v.dropna(subset=["lat", "lon"]).shape[0]) for k, v in d.items()}
    map_figure([d["now"], d["papers"], d["buoys"]], f"What we have now: {n['now']} gauges ({on['now']} with a position), {n['papers']} published PPSDs, {n['buoys']} buoys as pressure", folder / "map_1_now.png")  # fmt: skip
    map_figure([d["now"], d["new"], d["other"], d["papers"], d["buoys"]], f"What we will have: {n['now'] + n['new'] + n['other']} gauges and places, {n['papers']} published PPSDs, {n['buoys']} buoys as pressure", folder / "map_2_later.png")  # fmt: skip
    depth = numbers_figure(d, folder / "numbers_by_depth.png")
    depth.to_csv(folder / "numbers_by_depth.csv")
    kinds = pd.DataFrame({k: v.kind.value_counts() for k, v in d.items()}).fillna(0).astype(int)  # fmt: skip
    kinds.to_csv(folder / "numbers_by_type.csv")
    out = dict(rows=n, with_position=on, ppsd_groups=s.groupby("group").size().to_dict(), ppsd_types=s.groupby("type").size().to_dict())  # fmt: skip
    ocean = pd.DataFrame({k: pd.Series([ol.ocean_of(a, b) for a, b in v[["lat", "lon"]].dropna().to_numpy()]).value_counts() for k, v in d.items()}).fillna(0).astype(int)  # fmt: skip
    ocean.to_csv(folder / "numbers_by_ocean.csv")
    (folder / "numbers.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out), kinds.to_string(), depth.to_string(), ocean.to_string(), sep="\n")  # fmt: skip


if __name__ == "__main__":
    main(sys.argv[1])
