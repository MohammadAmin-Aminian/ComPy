# SPDX-License-Identifier: GPL-3.0-only
"""Which days of each record to download, in which order, and how many bytes that is.

Default: 14 days per gauge as 7 pieces of 2 days spread over the whole record. On 14 one-year records of 7 networks
(docs/ACQUISITION.md) the median spectrum of such a sample is closer to that of the whole year than 60 days in one piece.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

BLOCK_DAYS = 2
EDGE_DAYS = 2.0  # days left out after deployment and before recovery, when the record is long enough
TYPICAL_BYTES_PER_SAMPLE = (
    2.1  # packed miniSEED, median of the probe; used where a gauge has no sample
)
SCENARIOS = {"7 days": 7, "14 days": 14, "30 days": 30, "90 days": 90, "whole record": None}  # fmt: skip


def usable_days(t):
    """Days that can be downloaded: the record span times the fraction of samples that held data."""
    share = np.where(t.tries > 0, t.hits / t.tries, 0.0) if "hits" in t else 1.0
    return t.record_days * share


def bytes_per_day(t):
    size = t.bytes_per_sample if "bytes_per_sample" in t else pd.Series(np.nan, index=t.index)  # fmt: skip
    return t.fs * 86400.0 * size.fillna(TYPICAL_BYTES_PER_SAMPLE)


def scenario_bytes(t, days):
    """Bytes per gauge for ``days`` (None: everything), never more than the record holds."""
    have = usable_days(t)
    take = have if days is None else np.minimum(have, float(days))
    return take * bytes_per_day(t)


def scenario_table(t, scenarios=None, rates_mb_s=(2, 10)):
    """Per scenario: gauges, gauge-days, size, and hours of pure transfer at some speeds."""
    rows = []
    for name, days in (scenarios or SCENARIOS).items():
        size = scenario_bytes(t, days)
        have = usable_days(t)
        row = dict(scenario=name, gauges=int((have > 0).sum()),
                   gauges_full_length=int((have >= (days or 0)).sum()) if days else int((have > 0).sum()),
                   gauge_days=round(float((have if days is None else np.minimum(have, days)).sum())),
                   size_gb=round(float(size.sum()) / 1e9, 1))  # fmt: skip
        for rate in rates_mb_s:
            row[f"hours_at_{rate}_MB_s"] = round(float(size.sum()) / 1e6 / rate / 3600, 1)  # fmt: skip
        rows.append(row)
    return pd.DataFrame(rows)


def priority(t):
    """1: DPG/APG of 7 days or more; 2: hydrophones of 30 days or more; 3: the other records of 7 days or more; 4: shorter."""
    days = usable_days(t)
    broad = t.type.isin(["DPG", "APG"])
    return np.select([broad & (days >= 7), days >= 30, days >= 7], [1, 2, 3], 4)


def order(t):
    """Download order: by priority, then one gauge of every network in turn, so the map fills evenly from the start."""
    t = t.copy()
    t["priority"] = priority(t)
    t["_days"] = usable_days(t)
    t = t.sort_values(["priority", "net", "_days", "sta"], ascending=[True, True, False, True])  # fmt: skip
    t["_turn"] = t.groupby(["priority", "net"]).cumcount()
    t = t.sort_values(["priority", "_turn", "net"], kind="stable").reset_index(drop=True)  # fmt: skip
    t["order"] = np.arange(1, len(t) + 1)
    return t.drop(columns=["_turn", "_days"])


def pieces(start, end, days, block_days=BLOCK_DAYS, edge_days=EDGE_DAYS):
    """(first day, number of days) of each piece, evenly spread; ``days=None`` or a short record: every whole UTC day."""
    first, last = start.ceil("D"), end.floor("D")
    span = (last - first).days
    if span < 1:
        return []
    if days is None or span <= days:
        return [(first + pd.Timedelta(days=d), min(block_days, span - d)) for d in range(0, span, block_days)]  # fmt: skip
    if span >= days + 2 * edge_days:
        first += pd.Timedelta(days=int(edge_days))
        span -= int(2 * edge_days)
    n = max(1, int(round(days / block_days)))
    seg = span / n
    offset = max(0.0, (seg - block_days) / 2.0)
    return [(first + pd.Timedelta(days=int(i * seg + offset)), block_days) for i in range(n)]  # fmt: skip


def alternatives(day, block_days, seg_days, tries=3):
    """The piece itself and nearby pieces inside the same part of the record, nearest first."""
    out = [day]
    reach = int(max(0, (seg_days - block_days) / 2))
    step = max(block_days, reach // 2 or block_days)
    for k in range(1, tries + 1):
        for sign in (1, -1):
            if k * step <= reach:
                out.append(day + pd.Timedelta(days=sign * k * step))
    return out[: tries + 1]
