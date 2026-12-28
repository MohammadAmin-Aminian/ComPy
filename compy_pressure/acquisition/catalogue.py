# SPDX-License-Identifier: GPL-3.0-only
"""One row per gauge: the best channel of every station and sensor type, its record span and its status."""

from __future__ import annotations

import pandas as pd

from ..atlas import classify
from .holdings import SAME_SITE_KM, distance_km

MIN_RATE_HZ = 0.05
JOIN_DAYS = 3.0
MAX_RATE_HZ = 260.0  # above this (OOI 10 kHz, MicrOBS 1 kHz) the files are large and add nothing to the noise model


def _site_numbers(g):
    """0, 1, 2 ... for places more than ``SAME_SITE_KM`` apart: temporary network codes are used again in other years."""
    places, out = [], []
    for r in g.itertuples():
        for i, (lat, lon) in enumerate(places):
            if distance_km(r.lat, r.lon, lat, lon) < SAME_SITE_KM:
                out.append(i)
                break
        else:
            out.append(len(places))
            places.append((r.lat, r.lon))
    return out


def spans(channels):
    """The longest record of every channel: epochs that follow each other (gap below ``JOIN_DAYS``) are one record."""
    today = pd.Timestamp.now("UTC").tz_localize(None).floor("D")
    channels = channels.sort_values(["net", "sta", "start"], kind="stable").copy()
    channels["end"] = channels.end.clip(upper=today)
    channels["site"] = 0
    for _, g in channels.groupby(["net", "sta"], sort=False):
        channels.loc[g.index, "site"] = _site_numbers(g)
    rows = []
    for _, g in channels.groupby(["net", "sta", "loc", "cha", "type", "site"], sort=False):  # fmt: skip
        runs = []
        for r in g.itertuples():
            if runs and runs[-1]["fs"] == r.fs and (r.start - runs[-1]["end"]) < pd.Timedelta(days=JOIN_DAYS):  # fmt: skip
                runs[-1]["end"] = max(runs[-1]["end"], r.end)
                runs[-1]["epochs"] += 1
            else:
                runs.append(dict(r._asdict(), epochs=1))
        for run in runs:
            run["record_days"] = max(0.0, (run["end"] - run["start"]).total_seconds() / 86400.0)  # fmt: skip
        rows.append(max(runs, key=lambda x: x["record_days"]))
    return pd.DataFrame(rows).drop(columns="Index").reset_index(drop=True)


def choose(table, rate="native", max_rate_hz=MAX_RATE_HZ):
    """Best channel per (net, sta, site, type). ``native``: the highest rate up to ``max_rate_hz``. ``light``: the lowest
    rate that is still 1 Hz or more (1 Hz channels are used from 4 s, docs/PRESSURE_ATLAS.md)."""
    t = table[table.fs >= MIN_RATE_HZ].copy()
    t["_over"] = t.fs > max_rate_hz
    t["_slow"] = t.fs < 1.0
    t["_rate"] = t.fs if rate == "light" else -t.fs
    t["_short"] = t.record_days < 0.5 * t.groupby(["net", "sta", "site", "type"]).record_days.transform("max")  # fmt: skip
    t["_big"] = t["_over"] * t.fs
    t = t.sort_values(["net", "sta", "site", "type", "_short", "_slow", "_big", "_rate", "loc"], kind="stable")  # fmt: skip
    t = t.drop_duplicates(["net", "sta", "site", "type"])
    return t.drop(columns=["_over", "_slow", "_rate", "_short", "_big"]).reset_index(drop=True)  # fmt: skip


def seed_id(t):
    return t.net + "." + t.sta + "." + t["loc"] + "." + t.cha


def add_classes(t):
    t = t.copy()
    t["seed_id"] = seed_id(t)
    t["basin"] = [classify.basin(a, b) for a, b in zip(t.lat, t.lon)]
    return t
