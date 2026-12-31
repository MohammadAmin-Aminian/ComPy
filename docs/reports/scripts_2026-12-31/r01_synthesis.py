"""Figures and numbers of the report of 31 Dec 2026 that join the limits, the new gauges and the buoys.

python docs/reports/scripts_2026-12-31/r01_synthesis.py $WORK docs/figures/report_2026-12-31
WORK is the folder of ``compy-pressure-acquire ppsd --out $WORK`` (its ``ppsd/`` holds the levels of every place).
"""

import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from compy_pressure.acquisition import wave_ppsd as wp
from compy_pressure.acquisition import waves
from compy_pressure.atlas.depth_limits_formulas import pressure_noise_limits as limits

INK, ORANGE, GRID = "#191919", "#f47230", "#dcdbd4"
BLUE, GREEN, GREY = "#257de0", "#1baf7a", "#a5a49c"
PERIODS = (12.0, 16.0, 60.0, 100.0)
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})  # fmt: skip


def places(work):
    """5, 50 and 95 % of every new place, and of the buoys together at many depths, at the periods of the figure."""
    t = waves.read_list("seafloor")
    t = t[t.reader != ""].sort_values("start", ascending=False).drop_duplicates(["source", "station"])  # fmt: skip
    rows, out = list(t.itertuples()), []
    data = wp.collect(rows, work / "ppsd")
    index = [int(np.abs(np.log(wp.FREQUENCY * p)).argmin()) for p in PERIODS]
    for r in rows:
        if r.id not in data:
            continue
        for p, j in zip(PERIODS, index, strict=True):
            x = data[r.id][:, j]
            if np.isfinite(x).sum() >= wp.MIN_WINDOWS:
                q = np.nanpercentile(x, (5, 50, 95))
                out.append(dict(id=r.id, source=r.source, setting=r.setting, lat=r.lat, lon=r.lon, depth_m=r.depth_m, period_s=p, p05=q[0], p50=q[1], p95=q[2]))  # fmt: skip
    s = waves.read_list("surface")
    buoys = list(wp.collect(s[s.reader == "ndbc"].itertuples(), work / "ppsd", 366.0).values())  # fmt: skip
    b = []
    for depth in np.geomspace(20, 1000, 30):
        q = wp.percentiles(wp.histogram([wp.at_depth(x, depth) for x in buoys])[0])
        b += [dict(depth_m=depth, period_s=p, p05=q[0, j], p50=q[1, j], p95=q[2, j]) for p, j in zip(PERIODS[:2], index[:2], strict=True)]  # fmt: skip
    return pd.DataFrame(out), pd.DataFrame(b)


def pacific(lat, lon):
    """Rough side of the Americas: west of them, or east of 120 E."""
    return (
        (lon < -100)
        | (lon > 120)
        | ((lon < -82) & (lat < 15))
        | ((lon < -70) & (lat < 0))
    )


def buoys_by_ocean(work, depths=(30.0, 100.0)):
    """Median level of each buoy sent down, against the depth limits, on the two sides of America."""
    s = waves.read_list("surface")
    rows = {r.id: r for r in s[s.reader == "ndbc"].itertuples()}
    data = wp.collect(rows.values(), work / "ppsd", 366.0)
    out = []
    for depth in depths:
        for p in PERIODS[:2]:
            j = int(np.abs(np.log(wp.FREQUENCY * p)).argmin())
            lo, hi = (float(limits(p, depth=depth, kind=k, set="depth")) for k in ("low", "high"))  # fmt: skip
            m = pd.DataFrame([dict(pacific=bool(pacific(rows[i].lat, rows[i].lon)), level=np.nanmedian(wp.at_depth(x, depth)[:, j])) for i, x in data.items()])  # fmt: skip
            for side, g in m.groupby("pacific"):
                out.append(dict(depth_m=depth, period_s=p, ocean="Pacific" if side else "Atlantic side", buoys=len(g), median_db=round(float(g.level.median()), 1),
                                low_limit=round(lo, 1), high_limit=round(hi, 1), below=int((g.level < lo).sum()), above=int((g.level > hi).sum())))  # fmt: skip
    return pd.DataFrame(out)


def against_depth(new, buoys, path):
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.6), sharex=True, sharey=True, layout="constrained")  # fmt: skip
    depth = np.geomspace(1, 6000, 500)
    for ax, period in zip(axes.flat, PERIODS, strict=True):
        ax.fill_between(depth, limits(period, depth=depth, kind="low", set="depth"), limits(period, depth=depth, kind="high", set="depth"),
                        color=ORANGE, alpha=0.18, linewidth=0, label="depth limits, low to high")  # fmt: skip
        for i, (name, span) in enumerate(
            (("shallow", (1, 500)), ("deep", (1000, 6000)))
        ):
            for kind in ("low", "high"):
                y = limits(period, kind=kind, set=name)
                ax.plot(span, [y, y], color=INK, linewidth=1.3, linestyle="--", label="static limits (< 500 m, > 1000 m)" if not i and kind == "low" else None)  # fmt: skip
        b = buoys[buoys.period_s == period]
        if len(b):
            ax.plot(b.depth_m, b.p50, color=GREEN, linewidth=2, label="141 buoys sent down: median")  # fmt: skip
            ax.plot(b.depth_m, b.p95, color=GREEN, linewidth=1, label="141 buoys sent down: 95 %")  # fmt: skip
        n = new[new.period_s == period]
        for calm, colour, name in ((True, GREY, "new place in a lagoon or estuary"), (False, BLUE, "new place, open sea")):  # fmt: skip
            g = n[(n.setting == "lagoon") == calm]
            ax.vlines(g.depth_m.clip(1), g.p05, g.p95, color=colour, linewidth=0.7, alpha=0.6)  # fmt: skip
            ax.plot(g.depth_m.clip(1), g.p50, "o", color=colour, markersize=5, markeredgecolor="white", markeredgewidth=0.6, label=name + ": median, 5-95 %")  # fmt: skip
        ax.set_title(f"Period {period:.0f} s", loc="left")
        ax.set_xscale("log")
        ax.set_xlim(0.9, 6000)
        ax.set_ylim(-45, 95)
        ax.set_xticks([1, 10, 100, 1000], ["1", "10", "100", "1000"])
        ax.grid(color=GRID, linewidth=0.6)
        ax.set_axisbelow(True)
    for ax in axes[-1]:
        ax.set_xlabel("Water depth (m)")
    for ax in axes[:, 0]:
        ax.set_ylabel("Pressure PSD (dB re 1 Pa$^2$/Hz)")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", ncol=3, frameon=False, fontsize=9.5)  # fmt: skip
    fig.savefig(path, dpi=200)
    plt.close(fig)


def oceans_figure(work, path, depths=(30.0, 100.0, 200.0)):
    """The buoys of the two sides of America, sent down, over the depth limits."""
    s = waves.read_list("surface")
    rows = {r.id: r for r in s[s.reader == "ndbc"].itertuples()}
    data = wp.collect(rows.values(), work / "ppsd", 366.0)
    fig, axes = plt.subplots(1, 3, figsize=(11, 4.1), sharey=True, layout="constrained")  # fmt: skip
    period = np.geomspace(9.1, 30, 200)
    for ax, depth in zip(axes, depths, strict=True):
        ax.fill_between(period, limits(period, depth=depth, kind="low", set="depth"), limits(period, depth=depth, kind="high", set="depth"),
                        color=ORANGE, alpha=0.18, linewidth=0, label="depth limits, low to high")  # fmt: skip
        for side, colour, name in ((True, BLUE, "Pacific"), (False, INK, "Atlantic side")):  # fmt: skip
            group = [x for i, x in data.items() if pacific(rows[i].lat, rows[i].lon) == side]  # fmt: skip
            q = wp.percentiles(wp.histogram([wp.at_depth(x, depth) for x in group])[0])
            ax.plot(1 / wp.FREQUENCY, q[1], color=colour, linewidth=2, label=f"{name}, {len(group)} buoys: median")  # fmt: skip
            ax.plot(1 / wp.FREQUENCY, q[2], color=colour, linewidth=1, linestyle=":", label=f"{name}: 95 %")  # fmt: skip
        ax.set_title(f"{depth:.0f} m", loc="left")
        ax.set_xscale("log")
        ax.set_xlim(5, 28)
        ax.set_xticks([5, 7, 10, 15, 20, 25], ["5", "7", "10", "15", "20", "25"])
        ax.minorticks_off()
        ax.set_ylim(0, 95)
        ax.set_xlabel("Period (s)")
        ax.grid(color=GRID, linewidth=0.6)
        ax.set_axisbelow(True)
    axes[0].set_ylabel("Pressure PSD (dB re 1 Pa$^2$/Hz)")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="outside lower center", ncol=3, frameon=False, fontsize=9.5)  # fmt: skip
    fig.savefig(path, dpi=200)
    plt.close(fig)


def depths_now_and_after(path):
    ref = Path(waves.__file__).parents[1] / "reference_data"
    have = pd.read_csv(ref / "archive_holdings_2026-12.csv").depth_m
    cat = pd.read_csv(ref / "acquisition_catalogue_2026-12.csv")
    new = cat[
        (cat.status != "held") & (cat.access == "ok") & (cat.dead != True)
    ].depth_m  # noqa: E712
    t = waves.read_list("seafloor").drop_duplicates(["source", "station"])
    edges = [0, 100, 500, 1000, 2000, 3000, 4000, 5000, 9000]
    names = ["< 100", "100-500", "500-1000", "1000-2000", "2000-3000", "3000-4000", "4000-5000", "> 5000"]  # fmt: skip
    count = pd.DataFrame({k: np.histogram(v.abs().dropna(), edges)[0] for k, v in (("now", have), ("new", new), ("other", t.depth_m))}, index=names)  # fmt: skip
    fig, ax = plt.subplots(figsize=(9, 3.6), layout="constrained")
    x, w = np.arange(len(names)), 0.27
    for i, (k, colour, label) in enumerate((("now", GREY, "now, in the archive lists"), ("new", BLUE, "new, data centres"), ("other", GREEN, "new, other sources"))):  # fmt: skip
        bars = ax.bar(x + (i - 1) * (w + 0.02), count[k], w, color=colour, label=f"{label} ({count[k].sum()})")  # fmt: skip
        ax.bar_label(bars, fontsize=8, color="#55544e")
    ax.set_xticks(x, names)
    ax.set_xlabel("Water depth (m)")
    ax.set_ylabel("Gauges or places")
    ax.legend(frameon=False)
    fig.savefig(path, dpi=200)
    plt.close(fig)
    return count, {"now": int(have.isna().sum()), "new": int(new.isna().sum()), "other": int(t.depth_m.isna().sum()), "new_total": len(new)}  # fmt: skip


def main(work, out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    new, buoys = places(Path(work))
    new.round(2).to_csv(out / "new_places_levels.csv", index=False)
    buoys.round(2).to_csv(out / "buoys_levels.csv", index=False)
    against_depth(new, buoys, out / "R1_limits_against_depth.png")
    count, unknown = depths_now_and_after(out / "R2_depths.png")
    count.to_csv(out / "depth_counts.csv")
    numbers = {"depth unknown": unknown, "inside the depth limits": {}, "limits": []}
    for p in PERIODS:
        n = new[(new.period_s == p) & (new.setting != "lagoon")]
        lo, hi = (limits(p, depth=n.depth_m.clip(1).to_numpy(), kind=k, set="depth") for k in ("low", "high"))  # fmt: skip
        ok = np.isfinite(lo) & np.isfinite(hi)
        x = n.p50.to_numpy()
        for name, sel in (("< 5 m", n.depth_m < 5), ("5-100 m", (n.depth_m >= 5) & (n.depth_m < 100)), ("> 100 m", n.depth_m >= 100)):  # fmt: skip
            m = ok & sel.to_numpy()
            numbers["inside the depth limits"][f"{p:.0f} s, {name}"] = dict(places=int(m.sum()), below=int((x < lo)[m].sum()), inside=int(((x >= lo) & (x <= hi))[m].sum()), above=int((x > hi)[m].sum()))  # fmt: skip
    coast = new[
        (new.setting != "lagoon") & new.depth_m.between(5, 100) & (new.period_s <= 16)
    ]
    for (p, side), n in coast.groupby(["period_s", pacific(coast.lat, coast.lon).map({True: "Pacific", False: "Atlantic side"})]):  # fmt: skip
        lo = limits(p, depth=n.depth_m.to_numpy(), kind="low", set="depth")
        numbers.setdefault("coast 5-100 m by ocean", {})[f"{p:.0f} s, {side}"] = dict(places=len(n), below=int((n.p50 < lo).sum()), median_minus_low_db=round(float((n.p50 - lo).median()), 1))  # fmt: skip
    ocean = buoys_by_ocean(Path(work))
    oceans_figure(Path(work), out / "R3_oceans.png")
    ocean.to_csv(out / "buoys_by_ocean.csv", index=False)
    print(ocean.to_string())
    for p in (5, 12, 16, 25, 50, 100, 200):
        for kind in ("low", "high"):
            row = {"period_s": p, "kind": kind}
            for h in (30, 100, 250, 500, 1000, 2000, 4000):
                row[f"{h} m"] = round(float(limits(float(p), depth=float(h), kind=kind, set="depth")), 1)  # fmt: skip
            for s in ("shallow", "deep"):
                row[s] = round(float(limits(float(p), kind=kind, set=s)), 1)
            numbers["limits"].append(row)
    pd.DataFrame(numbers["limits"]).to_csv(out / "limits_table.csv", index=False)
    (out / "numbers.json").write_text(json.dumps(numbers, indent=1) + "\n")
    print(count.to_string())
    print(pd.DataFrame(numbers["limits"]).to_string())
    print(json.dumps({k: v for k, v in numbers.items() if k != "limits"}, indent=0))


if __name__ == "__main__":
    main(*sys.argv[1:3])
