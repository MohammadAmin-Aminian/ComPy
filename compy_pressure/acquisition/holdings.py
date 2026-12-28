# SPDX-License-Identifier: GPL-3.0-only
"""What the archive already holds: the shipped table, a gauge table, an SDS folder or StationXML files."""

from __future__ import annotations

from importlib import resources
from pathlib import Path

import numpy as np
import pandas as pd

TABLE = "archive_holdings_2026-12.csv"
COLUMNS = ["net", "sta", "lat", "lon", "depth_m", "type", "year", "source"]
SAME_SITE_KM = 25.0  # FDSN re-uses temporary network codes: same code far away is another experiment


def shipped():
    path = resources.files("compy_pressure.reference_data") / TABLE
    return pd.read_csv(str(path), dtype={"net": str, "sta": str}, keep_default_na=False, na_values=[""])  # fmt: skip


def from_gauge_table(path):
    """Table with ``gauge`` or ``seed_id`` (NET.STA...) and optionally lat, lon, depth_m, type (atlas ``gauges.csv``)."""
    t = pd.read_csv(path)
    names = {c.lower(): c for c in t.columns}
    key = next((names[c] for c in ("seed_id", "gauge", "key") if c in names), None)
    if key is None:
        raise SystemExit(f"{path}: no column seed_id, gauge or key")
    parts = t[key].astype(str).str.split(".")
    out = pd.DataFrame({"net": parts.str[0], "sta": parts.str[1]})
    for name in ("lat", "lon", "depth_m", "type"):
        out[name] = t[names[name]].to_numpy() if name in names else np.nan
    out["year"], out["source"] = np.nan, Path(path).name
    return out.drop_duplicates(["net", "sta"])[COLUMNS]


def from_sds(root):
    """Stations with a pressure channel in an SDS folder ``<year>/<net>/<sta>/<cha>.D``."""
    rows = set()
    for channel in Path(root).glob("[12][0-9][0-9][0-9]/*/*/*.D"):
        code = channel.name[:-2]
        if len(code) == 3 and (
            code[1:] in ("DH", "XH", "DG", "DO", "DN", "DD", "HD")
            or code[1:] in ("D0", "D1", "D2", "D3")
        ):
            rows.add((channel.parts[-3], channel.parts[-2], int(channel.parts[-4])))
    t = pd.DataFrame(sorted(rows), columns=["net", "sta", "year"]).drop_duplicates(["net", "sta"])  # fmt: skip
    for name in ("lat", "lon", "depth_m", "type"):
        t[name] = np.nan
    t["source"] = "SDS"
    return t[COLUMNS]


def distance_km(lat1, lon1, lat2, lon2):
    a, b, c, d = map(np.radians, (lat1, lon1, lat2, lon2))
    h = np.sin((c - a) / 2) ** 2 + np.cos(a) * np.cos(c) * np.sin((d - b) / 2) ** 2
    return 12742.0 * np.arcsin(np.sqrt(np.clip(h, 0, 1)))


def mark(stations, held):
    """Status of each station row: ``held``, ``network held`` (other stations of the deployment are) or ``new``.

    ``held`` needs the same codes and, when both positions are known, less than ``SAME_SITE_KM``; when the held position
    is unknown but the year is, the years must agree within two.
    """
    known = {k: g for k, g in held.groupby(["net", "sta"])}
    nets = {n: g for n, g in held.groupby("net")}
    status = []
    for r in stations.itertuples():
        state = "new"
        near = known.get((r.net, r.sta))
        if near is not None:
            for h in near.itertuples():
                if pd.notna(h.lat) and pd.notna(h.lon):
                    ok = distance_km(r.lat, r.lon, h.lat, h.lon) < SAME_SITE_KM
                elif pd.notna(h.year):
                    ok = r.start.year - 1 <= h.year <= r.end.year + 1
                else:
                    ok = True
                state = "held" if ok else state
        if state == "new" and r.net in nets:
            g = nets[r.net].dropna(subset=["lat", "lon"])
            if len(g) and np.min(distance_km(r.lat, r.lon, g.lat.to_numpy(float), g.lon.to_numpy(float))) < 1500:  # fmt: skip
                years = g.year.dropna()
                if years.empty or (
                    r.start.year - 1 <= years.max() and years.min() <= r.end.year + 1
                ):
                    state = "network held"
        status.append(state)
    return pd.Series(status, index=stations.index)
