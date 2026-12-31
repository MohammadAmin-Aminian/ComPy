"""Which archive stations are already on the disk at IPGP: adds the column ``in_archive`` to earthscope.csv.

usage: held_check.py <project> <archive_holdings_2026-12.csv of compy_pressure/reference_data>
``yes``: same network and station code, less than 25 km apart. ``network``: other stations of the same deployment are held
(less than 1500 km, years within one). ``no``: neither.
"""

import sys

import numpy as np
import pandas as pd

TEXT = {"dtype": {"net": str, "sta": str, "year": str}, "keep_default_na": False}


def distance_km(lat1, lon1, lat2, lon2):
    a, b, c, d = map(np.radians, (lat1, lon1, lat2, lon2))
    h = np.sin((c - a) / 2) ** 2 + np.cos(a) * np.cos(c) * np.sin((d - b) / 2) ** 2
    return 12742.0 * np.arcsin(np.sqrt(np.clip(h, 0, 1)))


def status(row, held):
    net = held[held.net == row.net]
    near = distance_km(
        row.lat, row.lon, net.lat.to_numpy(float), net.lon.to_numpy(float)
    )
    same = (net.sta == row.sta).to_numpy()
    if (same & ((near < 25) | np.isnan(near))).any():
        return "yes"
    if row.year == "perm":
        return "no"
    years = np.abs(net.year.to_numpy(float) - float(row.year)) <= 1
    return "network" if ((near < 1500) & years).any() else "no"


if __name__ == "__main__":
    project, table = sys.argv[1:3]
    path = project + "/earthscope.csv"
    stations = pd.read_csv(path, **TEXT)
    held = pd.read_csv(table, dtype={"net": str, "sta": str}, keep_default_na=False, na_values=[""])  # fmt: skip
    stations["in_archive"] = [status(r, held) for r in stations.itertuples()]
    stations.to_csv(path, index=False)
    print(pd.crosstab(stations.in_archive, stations.use, margins=True))
    part = stations[stations.in_archive != "no"]
    print(part.groupby(["in_archive", "net", "name"]).agg(stations=("sta", "size"), sound=("use", lambda x: (x == "yes").sum())))  # fmt: skip
