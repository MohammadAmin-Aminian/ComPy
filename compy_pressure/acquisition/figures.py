# SPDX-License-Identifier: GPL-3.0-only
"""Maps in the style of the pressure atlas: what the archive holds, and what it would hold after the download."""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

STYLE = {
    "Hydrophone": dict(color="#eb6834", marker="s", size=15, hatch="oo"),
    "DPG": dict(color="#2a78d6", marker="o", size=17, hatch=""),
    "APG": dict(color="#1baf7a", marker="^", size=22, hatch="//"),
    "DART (APG, 15 s)": dict(color="#222222", marker="^", size=30, hatch="xx"),
    "Unverified": dict(color="#8b8b8b", marker="D", size=14, hatch=".."),
}
DEPTH_EDGES = np.arange(0, 6501, 500)


def with_kind(t):
    t = t.copy()
    kind = t.type.where(t.type.isin(STYLE), "Unverified")
    t["kind"] = np.where(t.net.isin(["DA"]), "DART (APG, 15 s)", kind)
    return t


def world(fig, position):
    import cartopy.crs as ccrs
    import cartopy.feature as cfeature

    ax = fig.add_subplot(position, projection=ccrs.Robinson(central_longitude=-155))
    ax.set_global()
    ax.add_feature(cfeature.LAND.with_scale("110m"), color="#e6e5df", zorder=0)
    ax.spines["geo"].set(edgecolor="#b4b3ab", linewidth=1.2)
    return ax


def scatter(ax, t, legend=True, alpha=1.0):
    import cartopy.crs as ccrs

    for kind, s in STYLE.items():
        g = t[t.kind == kind]
        if g.empty:
            continue
        hollow = kind.startswith("DART")
        ax.scatter(g.lon, g.lat, s=s["size"], marker=s["marker"], transform=ccrs.PlateCarree(), zorder=4 if hollow else 3,
                   facecolor="none" if hollow else s["color"], edgecolor=s["color"] if hollow else "white",
                   linewidth=0.9 if hollow else 0.35, alpha=alpha, label=f"{kind} ({len(g)})")  # fmt: skip
    if legend:
        ax.legend(loc="lower left", fontsize=8.5, framealpha=0.95, edgecolor="#deddd5")


def _bars(ax, table, keys, column, horizontal=False):
    base = np.zeros(len(keys))
    for kind, s in STYLE.items():
        n = table[table.kind == kind].groupby(column).size().reindex(keys, fill_value=0).to_numpy()  # fmt: skip
        if not n.sum():
            continue
        args = dict(color=s["color"], edgecolor="white", linewidth=0.8, label=kind)
        x = np.arange(len(keys))
        if horizontal:
            ax.barh(x, n, left=base, height=0.74, **args)
        else:
            ax.bar(x, n, bottom=base, width=0.9, **args)
        base += n
    return base


def _spines(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_axisbelow(True)


def overview(table, title, path, networks=24):
    """Three panels like the atlas figure: map, depth by sensor type, gauges per network."""
    t = with_kind(table)
    fig = plt.figure(figsize=(12, 10.6))
    grid = fig.add_gridspec(
        2, 2, height_ratios=[1.32, 1], hspace=0.16, wspace=0.17, left=0.065, right=0.975, top=0.955, bottom=0.06
    )  # fmt: skip
    ax = world(fig, grid[0, :])
    scatter(ax, t)
    ax.set_title(f"(a) {title}", loc="left", fontweight="bold", fontsize=13)
    ax = fig.add_subplot(grid[1, 0])
    depth = t.dropna(subset=["depth_m"]).copy()
    depth["bin"] = np.clip((depth.depth_m // 500).astype(int), 0, len(DEPTH_EDGES) - 2)
    _bars(ax, depth, list(range(len(DEPTH_EDGES) - 1)), "bin")
    ax.set_xticks(np.arange(0, len(DEPTH_EDGES), 2) - 0.5, [f"{d}" for d in DEPTH_EDGES[::2]])  # fmt: skip
    ax.set(xlabel="Water depth (m)", ylabel="Gauges")
    ax.grid(axis="y", color="#e2e1da")
    ax.legend(fontsize=8.5, framealpha=0.95, edgecolor="#deddd5")
    ax.set_title("(b) Depth by sensor type", loc="left", fontweight="bold")
    _spines(ax)
    ax = fig.add_subplot(grid[1, 1])
    counts = t.groupby("net").size().sort_values(ascending=False)
    keys = list(counts.index[:networks])
    total = _bars(ax, t, keys, "net", horizontal=True)
    for i, n in enumerate(total):
        ax.text(n + total.max() * 0.01, i, int(n), va="center", fontsize=8, color="#555555")  # fmt: skip
    ax.set_yticks(range(len(keys)), keys, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel("Gauges per network")
    ax.grid(axis="x", color="#e2e1da")
    more = f", first {networks} of {len(counts)}" if len(counts) > networks else ""
    ax.set_title(f"(c) Gauges by network{more}", loc="left", fontweight="bold")
    _spines(ax)
    fig.savefig(path, dpi=170)
    plt.close(fig)


def before_after(now, after, path):
    """Two maps with the same scale: now, and after the download."""
    fig = plt.figure(figsize=(11, 12.2))
    grid = fig.add_gridspec(2, 1, hspace=0.08, left=0.01, right=0.99, top=0.965, bottom=0.01)  # fmt: skip
    for i, (name, t) in enumerate((("(a) Now", now), ("(b) After the download", after))):  # fmt: skip
        ax = world(fig, grid[i])
        scatter(ax, with_kind(t))
        ax.set_title(f"{name}: {len(t)} gauges, {t.net.nunique()} networks", loc="left", fontweight="bold",
                     fontsize=13)  # fmt: skip
    fig.savefig(path, dpi=170)
    plt.close(fig)


def additions(now, new, path):
    """What we have in grey, what would be added in colour."""
    import cartopy.crs as ccrs

    fig = plt.figure(figsize=(12, 6.6))
    grid = fig.add_gridspec(1, 1, left=0.01, right=0.99, top=0.94, bottom=0.01)
    ax = world(fig, grid[0])
    ax.scatter(now.lon, now.lat, s=9, color="#a9a8a0", transform=ccrs.PlateCarree(), zorder=2, lw=0,
               label=f"already in the archive ({len(now)})")  # fmt: skip
    scatter(ax, with_kind(new))
    ax.set_title(f"New gauges that can be downloaded ({len(new)})", loc="left", fontweight="bold", fontsize=13)  # fmt: skip
    fig.savefig(path, dpi=170)
    plt.close(fig)


def sampling_error(table, path):
    """Error of the median spectrum against the number of days, one piece or several (docs/ACQUISITION.md)."""
    bands = list(pd.unique(table.band))
    fig, axes = plt.subplots(1, len(bands), figsize=(4 * len(bands), 3.7), sharey=True, layout="constrained")  # fmt: skip
    colours = {1: "#eb6834", 2: "#c9a227", 4: "#1baf7a", 7: "#2a78d6"}
    for ax, band in zip(axes, bands):
        for blocks, g in table[table.band == band].groupby("blocks"):
            g = g.sort_values("days")
            ax.plot(g.days, g.p50_db, "o-", ms=4, color=colours[blocks],
                    label="1 piece" if blocks == 1 else f"{blocks} pieces over the year")  # fmt: skip
        ax.axvline(14, color="#888888", lw=0.8, ls=":")
        ax.set(xscale="log", title=band, xlabel="Days downloaded")
        ax.set_xticks([2, 7, 14, 30, 60, 120], ["2", "7", "14", "30", "60", "120"])
        ax.minorticks_off()
        ax.grid(color="#e2e1da")
        ax.set_ylim(bottom=0)
        _spines(ax)
    axes[0].set_ylabel("RMS error of the median (dB)")
    axes[-1].legend(fontsize=8.5, frameon=False)
    fig.savefig(path, dpi=170)
    plt.close(fig)


OTHERS = {  # marker shape separates the two lists, colour only repeats it
    "seafloor": ("Seafloor pressure outside the FDSN centres", "#1baf7a", "^", 34),
    "surface": ("Sea surface (wave buoys and spectra)", "#2a78d6", "o", 16),
}


def other_sources(t, path):
    """World map of the two lists of :mod:`waves` (one mark per place), and the number of places per source."""
    import cartopy.crs as ccrs

    places = t.dropna(subset=["lat", "lon"]).drop_duplicates(["kind", "source", "station"])  # fmt: skip
    fig = plt.figure(figsize=(11, 9))
    grid = fig.add_gridspec(2, 1, height_ratios=(2.1, 1), hspace=0.16)
    ax = world(fig, grid[0])
    for kind in ("surface", "seafloor"):
        g = places[places.kind == kind]
        name, color, marker, size = OTHERS[kind]
        if len(g):
            ax.scatter(g.lon, g.lat, s=size, marker=marker, color=color, edgecolor="white", linewidth=0.4,
                       transform=ccrs.PlateCarree(), zorder=3 + (kind == "seafloor"), label=f"{name}: {len(g)} places")  # fmt: skip
    ax.legend(loc="lower left", fontsize=9, framealpha=0.95, edgecolor="#deddd5")
    ax.set_title("Open records outside the FDSN data centres", loc="left", fontsize=13)
    bars = fig.add_subplot(grid[1])
    n = places.groupby(["kind", "source"], sort=False).size().reset_index(name="n")
    n = n.sort_values(["kind", "n"], ascending=[False, True]).reset_index(drop=True)
    bars.barh(n.index, n.n, height=0.62, color=[OTHERS[k][1] for k in n.kind])
    bars.set_yticks(n.index, [f"{s} ({k})" for s, k in zip(n.source, n.kind, strict=True)], fontsize=9)  # fmt: skip
    for i, v in enumerate(n.n):
        bars.text(v + 1.5, i, str(v), va="center", fontsize=9, color="#3d3d3a")
    bars.set_xlabel("places")
    bars.spines[["top", "right"]].set_visible(False)
    fig.savefig(path, dpi=170, bbox_inches="tight")
    plt.close(fig)
