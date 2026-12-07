"""Coverage of an atlas: windows rejected per network, and the water depth of the gauges against the world's seafloor.

Three questions about how well a set of gauges samples the ocean, answered from the atlas tables (arrays and
DataFrames in, tables out). Developed for the pressure-noise talk on 4-7 December 2026.

Rejected windows per network
    For each network, the 3-hour windows of its gauges rejected by the window screens, by reason (clipped,
    dead sensor, edge days, day screen), and, over all pressure channels, the windows used, rejected by the
    screens, or lost because the whole channel was removed (``rejected_windows_per_network``,
    ``windows_used_and_lost``).

Distribution of water depth
    The percentage of the gauges in each depth class, for all gauges and for each sensor type, with medians and
    the shares shallower than 350 m and deeper than 2000 m (``depth_distribution``, ``depth_summary``).

The world's seafloor
    The share of the area of the seafloor in each depth class (hypsometry), read from a global grid such as GEBCO
    (``seafloor_hypsometry``: every cell below sea level, sampled every ``step`` rows and columns and weighted by
    cos latitude), and the comparison with the gauges (``compare_with_seafloor``).
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

#: The window screens of ``cube.screen_windows`` and the columns that count their rejected windows.
REASONS = {
    "n_clipped": "clipped",
    "n_dead": "dead sensor",
    "n_edge": "edge days",
    "n_day_screen": "day screen",
}


def rejected_windows_per_network(
    screened: pd.DataFrame, gauges: pd.DataFrame, net_col: str = "net"
) -> pd.DataFrame:
    """Windows of the gauges of each network rejected by the window screens, by reason.

    ``screened``: one row per gauge (column ``seed_id``) with ``n_total``, ``n_kept`` and the reason columns of
    ``REASONS`` (the atlas table ``channel_windows_screened.csv``). ``gauges``: ``seed_id`` and the network column.
    Returns one row per network: ``gauges``, ``windows``, ``kept``, the reason columns, ``rejected`` and
    ``rejected_pct``, sorted by ``rejected_pct`` (largest first). Every rejected window must have one reason.
    """
    d = gauges[["seed_id", net_col]].merge(
        screened.reset_index() if "seed_id" not in screened else screened, on="seed_id"
    )
    reasons = [c for c in REASONS if c in d]
    left = d.n_total - d.n_kept - d[reasons].sum(axis=1)
    if (left.abs() > 0).any():
        raise ValueError(
            "rejected windows without a reason in: "
            + ", ".join(d.seed_id[left.abs() > 0].astype(str)[:5])
        )
    t = d.groupby(net_col).agg(
        gauges=("seed_id", "size"),
        windows=("n_total", "sum"),
        kept=("n_kept", "sum"),
        **{c: (c, "sum") for c in reasons},
    )
    t["rejected"] = t.windows - t.kept
    t["rejected_pct"] = 100.0 * t.rejected / t.windows.where(t.windows > 0)
    return t.sort_values("rejected_pct", ascending=False)


def windows_used_and_lost(
    channels: pd.DataFrame,
    windows: pd.DataFrame,
    screened: pd.DataFrame,
    net_col: str = "net",
    used_col: str = "in_atlas",
) -> pd.DataFrame:
    """Windows of all pressure channels of each network: used, rejected by the screens, lost with removed channels.

    ``channels``: one row per channel (``seed_id``, network, and ``used_col`` True for the gauges of the atlas).
    ``windows``: ``seed_id`` and ``n_total`` for every channel with data. ``screened``: ``seed_id`` and ``n_kept``
    for the gauges. A channel without a row in ``windows`` counts as no window (``no_file`` = 1).
    """
    w = windows.reset_index() if "seed_id" not in windows else windows
    s = screened.reset_index() if "seed_id" not in screened else screened
    x = (
        channels[["seed_id", net_col, used_col]]
        .merge(w[["seed_id", "n_total"]], on="seed_id", how="left")
        .merge(s[["seed_id", "n_kept"]], on="seed_id", how="left")
    )
    used = x[used_col].astype(bool)
    x["no_file"] = x.n_total.isna().astype(int)
    x["used"] = np.where(used, x.n_kept, 0.0)
    x["screened"] = np.where(used, x.n_total - x.n_kept, 0.0)
    x["removed"] = np.where(~used, x.n_total.fillna(0), 0.0)
    t = x.groupby(net_col).agg(
        channels=("seed_id", "size"),
        used_channels=(used_col, "sum"),
        used=("used", "sum"),
        screened=("screened", "sum"),
        removed=("removed", "sum"),
        no_file=("no_file", "sum"),
    )
    t["total"] = t.used + t.screened + t.removed
    return t.sort_values("total", ascending=False)


def depth_distribution(depth, sensor=None, edges=None) -> pd.DataFrame:
    """Percentage of the gauges in each depth class, for all gauges and, if ``sensor`` is given, for each type.

    ``edges`` default to 250 m classes from 0 to the deepest gauge. Columns: ``depth_from_m``, ``depth_to_m``,
    ``gauges``, ``all_pct`` and, per sensor type ``t``, ``t_gauges`` and ``t_pct`` (% of that type's gauges).
    """
    depth = np.asarray(depth, float)
    if edges is None:
        edges = np.arange(0, 250 * np.ceil(np.nanmax(depth) / 250) + 1, 250)
    edges = np.asarray(edges, float)
    n = np.histogram(depth, edges)[0]
    out = pd.DataFrame(
        {
            "depth_from_m": edges[:-1],
            "depth_to_m": edges[1:],
            "gauges": n,
            "all_pct": 100.0 * n / len(depth),
        }
    )
    if sensor is not None:
        sensor = np.asarray(sensor)
        for t in pd.unique(sensor):
            m = np.histogram(depth[sensor == t], edges)[0]
            out[f"{t}_gauges"] = m
            out[f"{t}_pct"] = 100.0 * m / max(int((sensor == t).sum()), 1)
    return out


def depth_summary(depth, sensor=None, limits=(350.0, 2000.0)) -> pd.DataFrame:
    """Number, median, quartiles and the shares shallower than ``limits[0]`` and deeper than ``limits[1]``.

    One row for all gauges and one per sensor type.
    """
    depth = np.asarray(depth, float)
    groups = {"all": np.ones(len(depth), bool)}
    if sensor is not None:
        sensor = np.asarray(sensor)
        groups.update({t: sensor == t for t in pd.unique(sensor)})
    rows = []
    for k, m in groups.items():
        d = depth[m]
        rows.append(
            dict(
                group=k,
                n=int(m.sum()),
                median_m=float(np.median(d)),
                q25_m=float(np.percentile(d, 25)),
                q75_m=float(np.percentile(d, 75)),
                shallower_pct=100.0 * float((d < limits[0]).sum()) / len(d),
                deeper_pct=100.0 * float((d > limits[1]).sum()) / len(d),
            )
        )
    return pd.DataFrame(rows).set_index("group")


def seafloor_hypsometry(
    grid,
    step: int = 8,
    bin_m: float = 50.0,
    max_depth_m: float = 11050.0,
    var: str = "elevation",
) -> pd.DataFrame:
    """Share of the area of the world's seafloor in classes of ``bin_m`` metres, from a global elevation grid.

    ``grid``: a path to a netCDF grid (``lat``, ``lon``, ``var``; GEBCO layout, rows of latitude) or an
    ``(elevation, lat)`` pair of a 2-D array and its row latitudes. Every ``step``-th row and column is read (8
    on the 15 arc-second GEBCO grid = 2 arc-minutes); cells below sea level count as seafloor, weighted by cos
    latitude. Returns ``depth_from_m``, ``depth_to_m``, ``percent_of_seafloor`` (sums to 100), with the share of
    the Earth covered by the sea in ``attrs['sea_share_of_earth_pct']``.
    """
    edges = np.arange(0.0, max_depth_m + bin_m / 2, bin_m)
    area = np.zeros(len(edges) - 1)
    sea = total = 0.0

    def add(z, lat):
        nonlocal sea, total
        z = np.asarray(z, float)[step // 2 :: step]
        w = np.cos(np.radians(float(lat)))
        s = z < 0
        area[:] += w * np.histogram(-z[s], edges)[0]
        sea += w * s.sum()
        total += w * z.size

    if isinstance(grid, (str, Path)):
        import netCDF4  # noqa: PLC0415 - optional, only for reading a grid file

        with netCDF4.Dataset(grid) as d:
            v, lat = d[var], d["lat"][:]
            for i in range(step // 2, v.shape[0], step):
                add(v[i, :], lat[i])
    else:
        z2, lat = grid
        for i in range(step // 2, np.shape(z2)[0], step):
            add(np.asarray(z2)[i], lat[i])
    if sea == 0:
        raise ValueError("no cell below sea level")
    if abs(area.sum() - sea) > 1e-6 * sea:
        raise ValueError(f"cells deeper than {max_depth_m} m: raise max_depth_m")
    out = pd.DataFrame(
        {
            "depth_from_m": edges[:-1],
            "depth_to_m": edges[1:],
            "percent_of_seafloor": 100.0 * area / sea,
        }
    )
    out.attrs["sea_share_of_earth_pct"] = 100.0 * sea / total
    return out


def _cumulative(hyp: pd.DataFrame):
    e = np.concatenate([hyp.depth_from_m.values, [hyp.depth_to_m.values[-1]]])
    return e, np.concatenate([[0.0], np.cumsum(hyp.percent_of_seafloor.values)])


def seafloor_share(hyp: pd.DataFrame, a: float, b: float) -> float:
    """Percentage of the seafloor between ``a`` and ``b`` metres (linear inside a class of ``hyp``)."""
    e, c = _cumulative(hyp)
    return float(np.interp(b, e, c) - np.interp(a, e, c))


def seafloor_median_m(hyp: pd.DataFrame) -> float:
    """Depth with half of the seafloor above and half below."""
    e, c = _cumulative(hyp)
    return float(np.interp(50.0, c, e))


def compare_with_seafloor(depth, hyp: pd.DataFrame, edges) -> pd.DataFrame:
    """Share of the gauges and of the seafloor in each class of ``edges`` (the last edge may be beyond the gauges).

    Columns ``depth_from_m``, ``depth_to_m``, ``world_seafloor_pct``, ``gauges``, ``gauges_pct`` and
    ``gauges_over_world`` (above 1: the class holds more gauges than its share of the seafloor).
    """
    depth = np.asarray(depth, float)
    edges = list(edges)
    rows = []
    for a, b in zip(edges[:-1], edges[1:]):
        n = int(((depth >= a) & (depth < b)).sum())
        w = seafloor_share(hyp, a, b)
        rows.append(
            dict(
                depth_from_m=a,
                depth_to_m=b,
                world_seafloor_pct=w,
                gauges=n,
                gauges_pct=100.0 * n / len(depth),
            )
        )
    out = pd.DataFrame(rows)
    out["gauges_over_world"] = out.gauges_pct / out.world_seafloor_pct.where(
        out.world_seafloor_pct > 0
    )
    return out
