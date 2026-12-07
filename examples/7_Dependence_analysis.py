# SPDX-License-Identifier: GPL-3.0-only
"""Dependence analysis of seafloor pressure noise on a generated archive with a known answer.

The script makes 300 gauges of 12 networks. Their noise follows a rule that is written below: surface gravity
waves seen through the water column (linear wave theory), one floor per sensor type, an offset per network, and
a sediment thickness that has no effect. It then runs the tools of docs/PRESSURE_DEPENDENCE.md and prints what
they recover:

    1  the dependence matrix of the classes, and which pairs are linked
    2  what each property says about the level of a network that was left out, at every period
    3  the depth limit the data choose at every period, against the theoretical line
    4  the waves-plus-floor model: surface level, floors, slope
    5  two sensor types compared inside the same network

It needs no data and runs in a few seconds:

    MPLBACKEND=Agg python examples/7_Dependence_analysis.py --output dependence-example

Tables (CSV) and four figures (PNG) are written to --output. On real data the inputs are the median spectra and
the gauge table of the pressure atlas (docs/PRESSURE_ATLAS.md).
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from compy_pressure.atlas import dependence as dep
from compy_pressure.atlas import dependence_figures as dfig
from compy_pressure.atlas import network_skill as ns
from compy_pressure.atlas import swell
from compy_pressure.atlas import thresholds as th

FLOOR_DB = {"DPG": -15.0, "APG": 0.0, "hydrophone": -5.0}  # the known floors


def surface_level_db(period_s):
    """The known level of the waves at the surface: high in the swell band, lower at long periods."""
    return 45.0 + 35.0 / (1.0 + (np.asarray(period_s) / 18.0) ** 4)


def make_archive(seed: int = 0):
    """300 gauges of 12 networks: properties, median spectra (dB) and usable bands."""
    rng = np.random.default_rng(seed)
    periods = np.geomspace(8.0, 120.0, 24)
    # each network works in one depth range with one or two sensor types, as real experiments do
    plan = [
        ("N01", 60, 300, ["APG"]),
        ("N02", 80, 600, ["APG", "DPG"]),
        ("N03", 600, 4500, ["APG", "DPG"]),
        ("N04", 300, 2500, ["DPG"]),
        ("N05", 1000, 4000, ["DPG"]),
        ("N06", 2000, 5500, ["DPG"]),
        ("N07", 2500, 5000, ["DPG", "hydrophone"]),
        ("N08", 1500, 4500, ["hydrophone"]),
        ("N09", 3000, 6000, ["hydrophone"]),
        ("N10", 150, 900, ["DPG"]),
        ("N11", 500, 3500, ["DPG", "hydrophone"]),
        ("N12", 60, 4000, ["APG", "DPG"]),
    ]
    rows = []
    for name, shallow, deep, sensors in plan:
        offset = rng.normal(0.0, 2.0)  # common to the network: its region, its years
        for i in range(25):
            depth = float(np.exp(rng.uniform(np.log(shallow), np.log(deep))))
            rows.append(
                dict(
                    network=name,
                    depth_m=depth,
                    sensor=sensors[i % len(sensors)],
                    sediment_m=float(np.exp(rng.normal(5.5, 1.0))),
                    offset_db=offset,
                )
            )
    gauges = pd.DataFrame(rows)
    loss = swell.bottom_pressure_loss_table_db(periods, gauges.depth_m.values)
    floor = gauges.sensor.map(FLOOR_DB).values[:, None]
    level = swell.wave_plus_floor_db(loss, surface_level_db(periods)[None, :], floor)
    level = level + gauges.offset_db.values[:, None] + rng.normal(0.0, 1.5, level.shape)
    usable = np.ones(level.shape, dtype=bool)
    usable[(gauges.sensor == "hydrophone").values] &= (
        periods[None, :] <= 60.0
    )  # hydrophones stop at 60 s
    return gauges, periods, level, usable, loss


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--output", default="dependence-example", type=Path)
    parser.add_argument("--seed", default=0, type=int)
    args = parser.parse_args()
    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    gauges, periods, level, usable, loss = make_archive(args.seed)
    network, depth, sensor = (
        gauges.network.values,
        gauges.depth_m.values,
        gauges.sensor.values,
    )
    print(
        f"{len(gauges)} gauges, {gauges.network.nunique()} networks, {len(periods)} periods"
    )

    # ------------------------------------------------------------------ 1  dependence matrix
    classes = {
        "Sensor type": sensor,
        "Water depth": dep.classes_from_edges(depth, [350, 2000], "m"),
        "Sediment": dep.classes_from_quantiles(gauges.sediment_m, 3, "m"),
    }
    matrix = dep.dependence_matrix(classes, groups=network)
    matrix.frame("percent").round(1).to_csv(out / "dependence_matrix_percent.csv")
    dep.association_table(classes).round(3).to_csv(out / "cramers_v.csv")
    ax = dfig.plot_dependence_matrix(matrix)
    ax.figure.savefig(out / "fig1_dependence_matrix.png", dpi=200)
    plt.close(ax.figure)
    print("\n1  Links between classifications (Cramér's V; link left inside networks)")
    names = list(classes)
    for i, a in enumerate(names):
        for b in names[i + 1 :]:
            inside = dep.within_group_link(
                classes[a], classes[b], network, n_shuffles=200
            )
            print(
                f"   {a:12s} and {b:12s} V = {dep.cramers_v(classes[a], classes[b]):.2f}   inside networks {inside['link']:.2f}"
            )

    # ------------------------------------------------------------------ 2  skill by period
    features = {
        "Wave theory (loss)": lambda j: -np.minimum(loss[:, j], 100.0),
        "Water depth": ns.hinge_columns(np.log10(depth)),
        "Sensor type": ns.dummy_columns(sensor),
        "Sediment": ns.hinge_columns(np.log10(gauges.sediment_m.values)),
    }
    alone = ns.skill_by_period(features, level, usable, network, periods)
    alone.to_csv(out / "skill_by_period.csv", index=False)
    ax = dfig.plot_skill_by_period(alone)
    dfig.add_frequency_axis(ax)
    ax.figure.savefig(out / "fig2_skill_by_period.png", dpi=200, bbox_inches="tight")
    plt.close(ax.figure)
    print("\n2  Skill on left-out networks, mean over the periods")
    print(alone.groupby("feature", sort=False).skill.mean().round(2).to_string())
    print("   (sediment has no effect in the generated data: its skill is about zero)")

    # ------------------------------------------------------------------ 3  limits
    limits = th.split_by_period(depth, level, usable, network, periods, n_boot=100)
    fits = []
    for j, period in enumerate(periods):
        ok = usable[:, j]
        fit = swell.fit_wave_plus_floor(loss[ok, j], level[ok, j], sensor[ok])
        free = swell.fit_wave_plus_floor(loss[ok, j], level[ok, j], free_slope=True)
        one = swell.fit_wave_plus_floor(loss[ok, j], level[ok, j])
        fits.append(
            dict(
                period_s=period,
                surface_db=fit["surface_db"],
                surface_true_db=float(surface_level_db(period)),
                **{f"floor_{k}_db": v for k, v in fit["floor_db"].items()},
                slope=free["slope"],
                # a floor is known only where some gauges lie deeper than the depth at which the waves reach it
                floor_seen=int((loss[ok, j] > one["threshold_loss_db"]).sum()) >= 10,
                depth_half_m=float(
                    swell.depth_of_loss_m(period, one["threshold_loss_db"] / 2)
                ),
                skill=ns.wave_plus_floor_skill(
                    loss[ok, j], level[ok, j], network[ok], sensor[ok]
                ).skill,
            )
        )
    fits = pd.DataFrame(fits)
    limits = limits.merge(
        fits[["period_s", "depth_half_m", "floor_seen"]], on="period_s"
    )
    limits = limits[limits.floor_seen]
    limits.to_csv(out / "depth_limits.csv", index=False)
    fits.to_csv(out / "wave_plus_floor.csv", index=False)
    ax = dfig.plot_depth_limit_by_period(limits)
    ax.plot(
        limits.period_s,
        limits.depth_half_m,
        color="#b02a6b",
        lw=1.6,
        label="theory: half of the loss to the floor",
    )
    ax.legend(frameon=False, fontsize=7)
    dfig.add_frequency_axis(ax)
    ax.figure.savefig(out / "fig3_depth_limits.png", dpi=200, bbox_inches="tight")
    plt.close(ax.figure)
    print("\n3  Depth limit chosen by the data, and the theoretical line")
    print(
        limits.iloc[::4][["period_s", "threshold", "low", "high", "depth_half_m"]]
        .round(0)
        .to_string(index=False)
    )

    # ------------------------------------------------------------------ 4  waves plus a floor
    j = int(np.argmin(np.abs(periods - 20.0)))
    ok = usable[:, j]
    fit = swell.fit_wave_plus_floor(loss[ok, j], level[ok, j], sensor[ok])
    ax = dfig.plot_level_against_loss(
        loss[ok, j], level[ok, j], swell.fit_wave_plus_floor(loss[ok, j], level[ok, j])
    )
    ax.set_title(f"{periods[j]:.0f} s", fontsize=8)
    ax.figure.savefig(out / "fig4_level_against_loss.png", dpi=200, bbox_inches="tight")
    plt.close(ax.figure)
    print(f"\n4  Waves plus a floor at {periods[j]:.0f} s: recovered (known)")
    print(
        f"   surface level {fit['surface_db']:6.1f} dB ({float(surface_level_db(periods[j])):.1f})"
    )
    for name, value in FLOOR_DB.items():
        print(f"   floor {name:10s} {fit['floor_db'][name]:6.1f} dB ({value:.1f})")
    print(f"   slope left free, median over the periods: {fits.slope.median():.2f} (1)")
    print(f"   skill on left-out networks, mean: {fits.skill.mean():.2f}")

    # ------------------------------------------------------------------ 5  sensors inside the same network
    # only gauges so deep that the waves are 6 dB or more under the lowest floor: there the sensor sets the level
    under = loss[:, j] > fit["surface_db"] - min(fit["floor_db"].values()) + 6.0
    r = ns.within_group_contrast(
        np.where(ok & under, level[:, j], np.nan), sensor, network, "DPG", "APG"
    )
    print(
        f"\n5  DPG minus APG inside the same network, under the floor, at {periods[j]:.0f} s: "
        f"{r['difference']:.1f} dB in {r['n_groups']} networks (known: {FLOOR_DB['DPG'] - FLOOR_DB['APG']:.0f} dB)"
    )
    print(f"\nTables and figures are in {out}/")


if __name__ == "__main__":
    main()
