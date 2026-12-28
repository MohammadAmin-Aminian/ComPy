# SPDX-License-Identifier: GPL-3.0-only
"""Is there really data? One minute of waveform at three times of each record.

EarthScope stopped its availability service in July 2026 and its station service no longer says whether data exist, so
the only proof is a sample. One request with a station wildcard samples a whole network at one instant, which keeps the
number of requests small; only gauges without an answer are then asked one by one. The samples also give the packed size (bytes per sample) and show dead channels.
"""

from __future__ import annotations

import io
import json
import threading
import urllib.error
import warnings
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from .sources import CENTRES, http

FRACTIONS = (0.15, 0.5, 0.85)
SECONDS = 60.0
PER_CENTRE = 4  # simultaneous requests to one data centre
NETWORK_WIDE = ("EARTHSCOPE",)  # centres that answer a station wildcard quickly
BATCH = 4  # gauges per request: EarthScope needs about 1 s per gauge and time


def sample_times(start, end, fractions=FRACTIONS):
    end = min(end, pd.Timestamp.now("UTC").tz_localize(None) - pd.Timedelta(days=2))
    span = end - start
    return [(start + f * span).floor("s") for f in fractions]


def request_lines(row, times, seconds=SECONDS):
    out = []
    for t in times:
        stop = t + pd.Timedelta(seconds=seconds)
        out.append(f"{row.net} {row.sta} {row.loc or '--'} {row.cha} {t.isoformat()} {stop.isoformat()}")  # fmt: skip
    return out


def read_stream(body):
    from obspy import Stream, read

    if not body:
        return Stream()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return read(io.BytesIO(body), format="MSEED")


def post(centre, lines, timeout=150.0):
    base = CENTRES[centre]
    body = "\n".join(["quality=B", *lines]) + "\n"
    return http(f"{base}/fdsnws/dataselect/1/query", data=body, timeout=timeout, retries=1)  # fmt: skip


def _summary(row, times, stream):
    """Hits, sample step and bytes per sample of one channel."""
    mine = [
        tr
        for tr in stream
        if (tr.stats.network, tr.stats.station, tr.stats.channel)
        == (row.net, row.sta, row.cha)
        and (tr.stats.location == row.loc or not tr.stats.location or not row.loc)
    ]
    hits = 0
    for t in times:
        a, b = t.timestamp(), t.timestamp() + SECONDS
        hits += any(tr.stats.starttime.timestamp < b and tr.stats.endtime.timestamp > a for tr in mine)  # fmt: skip
    size = sum(
        tr.stats.mseed.record_length * tr.stats.mseed.number_of_records for tr in mine
    )
    npts = sum(tr.stats.npts for tr in mine)
    dead = bool(mine) and all(int(np.ptp(tr.data)) == 0 for tr in mine if len(tr.data) > 1)  # fmt: skip
    return dict(hits=int(hits), tries=len(times), bytes_per_sample=round(size / npts, 3) if npts else None, dead=dead,
                fs_data=float(mine[0].stats.sampling_rate) if mine else None)  # fmt: skip


def instants(rows, wanted=3, apart=0.15):
    """Few common times that sample every record of a network ``wanted`` times, at least ``apart`` of its span apart."""
    now = pd.Timestamp.now("UTC").tz_localize(None) - pd.Timedelta(days=2)
    spans = {r.Index: (r.start, min(r.end, now)) for r in rows}
    taken = {i: [] for i in spans}
    chosen = []
    while True:
        open_rows = [i for i in spans if len(taken[i]) < wanted]
        options = {t for i in open_rows for t in sample_times(*spans[i], (0.12, 0.32, 0.5, 0.68, 0.88))}  # fmt: skip
        best, who = None, []
        for t in sorted(options):
            fits = []
            for i in open_rows:
                a, b = spans[i]
                margin = 0.05 * (b - a)
                if a + margin <= t <= b - margin and all(abs(t - u) >= apart * (b - a) for u in taken[i]):  # fmt: skip
                    fits.append(i)
            if len(fits) > len(who):
                best, who = t, fits
        if best is None:
            return chosen, taken
        chosen.append(best)
        for i in who:
            taken[i].append(best)


def network_sample(centre, net, cha, t):
    stop = t + pd.Timedelta(seconds=SECONDS)
    url = (f"{CENTRES[centre]}/fdsnws/dataselect/1/query?net={net}&sta=*&cha={cha}&start={t.isoformat()}"
           f"&end={stop.isoformat()}")  # fmt: skip
    return read_stream(http(url, timeout=150, retries=1))


def probe(channels, batch=BATCH, fractions=FRACTIONS, per_centre=PER_CENTRE, checkpoint=None, log=print):  # fmt: skip
    """Add ``access`` ("ok", "no data", "restricted", "error"), ``hits``, ``bytes_per_sample``, ``dead``, ``fs_data``.

    ``channels``: rows with net, sta, loc, cha, start, end, centre. A failed batch is repeated channel by channel.
    With ``checkpoint`` (a JSON-lines file) every answer is saved at once and a second run asks only what is missing or
    ended in an error.
    """
    channels = channels.reset_index(drop=True)
    rows = list(channels.itertuples())
    times = {r.Index: sample_times(r.start, r.end, fractions) for r in rows}
    result, lock = {}, threading.Lock()
    saved = {}
    if checkpoint and Path(checkpoint).exists():
        for line in Path(checkpoint).read_text().splitlines():
            entry = json.loads(line)
            if not entry["access"].startswith("error"):
                saved[entry["key"]] = entry

    def key(r):
        return f"{r.centre}|{r.net}.{r.sta}.{r.loc}.{r.cha}|{r.start.isoformat()}"

    def store(r, answer):
        with lock:
            result[r.Index] = answer
            if checkpoint:
                with open(checkpoint, "a") as out:
                    out.write(json.dumps(dict(answer, key=key(r))) + "\n")

    for r in rows:
        if key(r) in saved:
            result[r.Index] = {k: v for k, v in saved[key(r)].items() if k != "key"}

    def ask(centre, group):
        lines = [x for r in group for x in request_lines(r, times[r.Index])]
        try:
            stream = read_stream(post(centre, lines))
        except urllib.error.HTTPError as error:
            if len(group) > 1:
                for r in group:
                    ask(centre, [r])
                return
            state = "restricted" if error.code in (401, 403) else f"error {error.code}"
            store(group[0], dict(access=state, hits=0, tries=len(fractions)))
            return
        except Exception as error:
            if len(group) > 1:
                for r in group:
                    ask(centre, [r])
                return
            store(group[0], dict(access=f"error {type(error).__name__}", hits=0, tries=len(fractions)))  # fmt: skip
            return
        for r in group:
            s = _summary(r, times[r.Index], stream)
            s["access"] = "ok" if s["hits"] else "no data"
            store(r, s)

    def ask_network(centre, net, cha, group):
        try:
            chosen, taken = instants(group)
            stream = read_stream(b"")
            for t in chosen:
                stream += network_sample(centre, net, cha, t)
        except Exception as error:
            log(f"  {net} {cha}: {type(error).__name__}, asking its gauges one by one")
            return
        for r in group:
            s = _summary(r, taken[r.Index], stream)
            if s["hits"]:
                store(r, dict(s, access="ok"))

    left = [r for r in rows if r.centre in NETWORK_WIDE and r.Index not in result]
    groups = {}
    for r in left:
        groups.setdefault((r.centre, r.net, r.cha), []).append(r)
    with ThreadPoolExecutor(per_centre) as pool:
        jobs = [pool.submit(ask_network, *k, g) for k, g in sorted(groups.items(), key=lambda x: -len(x[1])) if len(g) > 2]  # fmt: skip
        for n, job in enumerate(jobs, 1):
            job.result()
            if n % 20 == 0:
                log(f"  {n}/{len(jobs)} networks")
    pools, waits = [], []
    for centre, group in channels.groupby("centre", sort=False):
        members = [r for r in rows if r.centre == centre and r.Index not in result]
        pool = ThreadPoolExecutor(per_centre)
        pools.append(pool)
        waits += [
            pool.submit(ask, centre, members[i : i + batch])
            for i in range(0, len(members), batch)
        ]
    for n, w in enumerate(waits, 1):
        w.result()
        if n % 100 == 0:
            log(f"  {n}/{len(waits)} requests")
    for pool in pools:
        pool.shutdown()
    answer = pd.DataFrame.from_dict(result, orient="index")
    return channels.join(answer)


def with_alternatives(asked, channels, checkpoint=None, log=print):
    """Replace gauges without data by another channel of the same sensor that has some. ``channels``: ``catalogue.spans``."""
    empty = asked[asked.access == "no data"]
    keys = ["net", "sta", "type"]
    other = channels[(channels.fs >= 1) & (channels.fs <= 260)].merge(empty[keys].drop_duplicates(), on=keys)  # fmt: skip
    used = set(empty.net + empty.sta + empty["loc"] + empty.cha)
    other = other[~(other.net + other.sta + other["loc"] + other.cha).isin(used)]
    if other.empty:
        return asked
    found = probe(other, checkpoint=checkpoint, log=log)
    found = found[found.access == "ok"].sort_values("fs", ascending=False).drop_duplicates(keys)  # fmt: skip
    asked = asked.copy()
    for r in found.itertuples():
        i = asked.index[(asked.net == r.net) & (asked.sta == r.sta) & (asked.type == r.type) & (asked.access == "no data")]  # fmt: skip
        for name in ("loc", "cha", "fs", "start", "end", "record_days", "epochs", "centre", "sensor", "access", "hits",
                     "tries", "bytes_per_sample", "dead", "fs_data"):  # fmt: skip
            if name in asked:
                asked.loc[i, name] = getattr(r, name)
        asked.loc[i, "seed_id"] = f"{r.net}.{r.sta}.{r.loc}.{r.cha}"
    return asked
