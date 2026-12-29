# SPDX-License-Identifier: GPL-3.0-only
"""Download the planned pieces, test each one, keep what passes. Safe to stop and to start again.

Files: ``<out>/SDS/<year>/<net>/<sta>/<cha>.D/...`` (the data as sent by the centre), ``<out>/StationXML/<id>.xml``,
``<out>/state/<id>.json`` (what was tried and why it was kept or refused).
"""

from __future__ import annotations

import io
import json
import shutil
import threading
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

from . import plan as planning
from . import quality
from .probe import read_stream
from .sources import CENTRES, TILDE, http

PER_CENTRE = 3
GIVE_UP_AFTER = 3  # refused pieces per accepted one (plus one): beyond, the gauge is not worth more disk or time
SEISMOMETER_BANDS = {"native": "BHCDES", "light": "LMBHCDES"}


class Budget:
    """Disk limits shared by all workers: bytes written in this run, and free space left on the disk."""

    def __init__(self, folder, max_gb=None, min_free_gb=20.0):
        self.folder, self.max_bytes = Path(folder), None if max_gb is None else max_gb * 1e9  # fmt: skip
        self.min_free = min_free_gb * 1e9
        self.used, self.lock = 0, threading.Lock()

    def add(self, n):
        with self.lock:
            self.used += n

    def stop_reason(self):
        if self.max_bytes is not None and self.used >= self.max_bytes:
            return f"--max-gb reached ({self.used / 1e9:.1f} GB)"
        if shutil.disk_usage(self.folder).free < self.min_free:
            return f"less than {self.min_free / 1e9:.0f} GB free on the disk"
        return ""


def sds_path(root, net, sta, loc, cha, day):
    return (Path(root) / "SDS" / f"{day.year}" / net / sta / f"{cha}.D"
            / f"{net}.{sta}.{loc}.{cha}.D.{day.year}.{day.dayofyear:03d}")  # fmt: skip


def _write(path, body):
    path.parent.mkdir(parents=True, exist_ok=True)
    part = path.with_name(path.name + ".part")
    part.write_bytes(body)
    part.replace(path)


def day_url(centre, net, sta, loc, cha, day, days=1):
    stop = day + pd.Timedelta(days=days)
    return (f"{CENTRES[centre]}/fdsnws/dataselect/1/query?net={net}&sta={sta}&loc={loc or '--'}&cha={cha}"
            f"&start={day.isoformat()}&end={stop.isoformat()}")  # fmt: skip


def station_xml(row, folder):
    """StationXML with the full response, downloaded once."""
    path = Path(folder) / "StationXML" / f"{row.net}.{row.sta}.{row.loc}.{row.cha}.xml"
    if not path.exists():
        url = (f"{CENTRES[row.centre]}/fdsnws/station/1/query?level=response&net={row.net}&sta={row.sta}"
               f"&loc={row.loc or '--'}&cha={row.cha}")  # fmt: skip
        body = http(url, timeout=120)
        if not body:
            raise ValueError("the centre has no response for this channel")
        _write(path, body)
    return path


def _response_at(inventory, row, day):
    from obspy import UTCDateTime

    t = UTCDateTime(day.isoformat()) + 43200
    for net in inventory.select(network=row.net, station=row.sta, channel=row.cha, time=t):  # fmt: skip
        for sta in net:
            for cha in sta:
                if cha.response is not None and cha.response.response_stages:
                    return cha.response
    raise ValueError("no response stages at this date")


def _fetch_fdsn(row, day, days):
    """Day files of one piece as bytes."""
    out = {}
    for k in range(days):
        d = day + pd.Timedelta(days=k)
        body = http(day_url(row.centre, row.net, row.sta, row.loc, row.cha, d), timeout=300)  # fmt: skip
        if body:
            out[d] = body
    return out


def _fetch_geonet(row, day, days):
    """NZ DART: kPa values every 15 s, written like the converted NOAA records (0.1 Pa counts, ``DA`` network)."""
    from .. import dart

    stop = day + pd.Timedelta(days=days - 1)
    url = (f"{TILDE}/data/dart/{row.sta}/water-pressure/{row.loc}/raw/-/{day.date()}/{stop.date()}")  # fmt: skip
    table = _tilde_csv(url)
    out = {}
    if table is None:
        return out
    for k in range(days):
        d = day + pd.Timedelta(days=k)
        x = np.full(5760, np.nan)
        s = ((table.timestamp - d).dt.total_seconds() / 15.0).to_numpy()
        i = np.round(s).astype(int)
        ok = (i >= 0) & (i < 5760) & (np.abs(s - i) < 0.1)
        x[i[ok]] = table.value.to_numpy()[ok] / 10.0  # kPa -> dbar
        if np.isfinite(x).sum() < 720:
            continue
        stream = dart.to_stream(np.datetime64(d.isoformat()), x, _dart_meta(row))
        buffer = io.BytesIO()
        stream.write(buffer, format="MSEED", encoding="STEIM2", reclen=4096)
        out[d] = buffer.getvalue()
    return out


def _tilde_csv(url):
    from urllib.request import Request, urlopen

    from .sources import USER_AGENT

    request = Request(url, headers={"Accept": "text/csv", "User-Agent": USER_AGENT})
    with urlopen(request, timeout=300) as reply:
        body = reply.read()
    if body.count(b"\n") < 2:
        return None
    table = pd.read_csv(io.BytesIO(body), usecols=["timestamp", "value"])
    table["timestamp"] = pd.to_datetime(table.timestamp).dt.tz_localize(None)
    return table


def _dart_meta(row):
    from .. import dart

    return dart.DeploymentMeta(
        wmo=row.sta, deployment_id=f"{row.sta}_{row.loc}", location=str(row.loc), latitude=row.lat, longitude=row.lon,
        depth_m=float(row.depth_m), depth_source="pressure estimate", start=row.start.isoformat(),
        end=row.end.isoformat(), interval_s=15.0, provider="GeoNet New Zealand")  # fmt: skip


def _judge(row, bodies, day, days, inventory):
    """Verdict ("" = keep) and measurements of one piece."""
    if not bodies:
        return dict(verdict="no data")
    stream = read_stream(b"".join(bodies[d] for d in sorted(bodies)))
    if row.centre == "GEONET_TILDE":
        n = sum(tr.stats.npts for tr in stream)
        return dict(verdict="" if n >= quality.MIN_GOOD_FRACTION * days * 5760 else "gap")  # fmt: skip
    f_lo = 0.02 if row.type == "Hydrophone" else 0.0
    return quality.judge_piece(stream.select(channel=row.cha), day, days, row.fs, _response_at(inventory, row, day),
                               float(row.depth_m), f_lo)  # fmt: skip


def seismometer(row, folder, days, rate):
    """Vertical and horizontal channels of the same station and days (for compliance). Returns the bytes written."""
    from .sources import parse_channels

    url = (f"{CENTRES[row.centre]}/fdsnws/station/1/query?level=channel&format=text&net={row.net}&sta={row.sta}"
           f"&channel=?HZ,?H1,?H2,?H3,?HN,?HE,?NZ,?N1,?N2,?NN,?NE")  # fmt: skip
    table = parse_channels(http(url), row.centre)
    table = table[(table.start < row.end) & (table.end > row.start)]
    families = set(table[table.cha.str[2] == "Z"].cha.str[:2])
    # seismometer (H) first, accelerometer (N) otherwise
    family = next(
        (b + k for k in "HN" for b in SEISMOMETER_BANDS[rate] if b + k in families),
        None,
    )
    if family is None:
        return 0
    size = 0
    chosen = table[table.cha.str[:2] == family].drop_duplicates("cha")
    for c in chosen.itertuples():
        station_xml(c, folder)
        for day in days:
            path = sds_path(folder, c.net, c.sta, c.loc, c.cha, day)
            if not path.exists():
                body = http(day_url(row.centre, c.net, c.sta, c.loc, c.cha, day), timeout=300)  # fmt: skip
                if body:
                    _write(path, body)
                    size += len(body)
    return size


def gauge(row, folder, days, budget, with_seismometer=False, rate="native", tries=3):
    """One gauge: pieces spread over its record; a refused piece is replaced by a nearby one."""
    folder = Path(folder)
    name = f"{row.net}.{row.sta}.{row.loc}.{row.cha}"
    state_path = folder / "state" / f"{name}.{row.start:%Y%m%d}.json"
    state = dict(seed_id=name, pieces={}, days=[], bytes=0, seismometer_bytes=0, status="started")  # fmt: skip
    if state_path.exists():
        state = json.loads(state_path.read_text())
    if (
        state["status"] in ("done", "failed", "mostly refused")
        and state.get("target_days") == days
    ):
        return state
    state["target_days"] = days

    def save():
        _write(state_path, json.dumps(state, indent=1).encode())

    inventory = None
    if row.centre != "GEONET_TILDE":
        from obspy import read_inventory

        inventory = read_inventory(str(station_xml(row, folder)))
    else:
        path = folder / "StationXML" / f"{name}.xml"
        if not path.exists():
            from .. import dart

            path.parent.mkdir(parents=True, exist_ok=True)
            dart.to_inventory(_dart_meta(row)).write(str(path), format="STATIONXML")
    fetch = _fetch_geonet if row.centre == "GEONET_TILDE" else _fetch_fdsn
    wanted = planning.pieces(row.start, row.end, days)
    seg = (row.end - row.start).days / max(1, len(wanted))
    if days is None or (row.end - row.start).days <= days:
        seg = 0  # every day is wanted already: nothing to replace a refused piece with
    for first, length in wanted:
        for day in planning.alternatives(first, length, seg, tries):
            key = day.strftime("%Y-%m-%d")
            if key in state["pieces"]:
                if state["pieces"][key]["verdict"] == "":
                    break
                continue
            stop = budget.stop_reason()
            if stop:
                state["status"] = "stopped: " + stop
                save()
                return state
            bodies = fetch(row, day, length)
            tests = _judge(row, bodies, day, length, inventory)
            verdict = tests["verdict"]
            size = sum(len(b) for b in bodies.values())
            state["pieces"][key] = dict(tests, days=length, bytes=size)
            if verdict == "":
                for d, body in bodies.items():
                    _write(sds_path(folder, row.net, row.sta, row.loc, row.cha, d), body)  # fmt: skip
                    state["days"].append(d.strftime("%Y-%m-%d"))
                state["bytes"] += size
                budget.add(size)
                if with_seismometer and row.centre != "GEONET_TILDE":
                    try:
                        extra = seismometer(row, folder, sorted(bodies), rate)
                        state["seismometer_bytes"] += extra
                        budget.add(extra)
                    except Exception as error:  # the pressure piece is good and stays
                        state["seismometer_error"] = f"{type(error).__name__}: {error}"
            save()
            if verdict == "":
                break
            refused = [p for p in state["pieces"].values() if p["verdict"] not in ("", "no data")]  # fmt: skip
            accepted = sum(p["verdict"] == "" for p in state["pieces"].values())
            if len(refused) >= GIVE_UP_AFTER * (accepted + 1):
                state["status"] = "mostly refused" if accepted else "failed"
                save()
                return state
    state["status"] = "done" if state["days"] else "failed"
    save()
    return state


def _median(state, name):
    """Median of one measurement over the pieces of a gauge."""
    values = [p[name] for p in state["pieces"].values() if p.get(name) is not None]
    return round(float(np.median(values)), 1) if values else None


def run(plan, folder, days, max_gb=None, min_free_gb=20.0, with_seismometer=False, rate="native",
        per_centre=PER_CENTRE, log=print):  # fmt: skip
    """Download a whole plan. Centres run side by side with ``per_centre`` gauges at a time each."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    budget = Budget(folder, max_gb, min_free_gb)
    pools = {c: ThreadPoolExecutor(per_centre) for c in plan.centre.unique()}
    jobs = {
        pools[r.centre].submit(gauge, r, folder, days, budget, with_seismometer, rate): r
        for r in plan.itertuples()
    }  # fmt: skip
    rows = []
    for n, job in enumerate(as_completed(jobs), 1):
        r = jobs[job]
        try:
            s = job.result()
            reasons = [p["verdict"] for p in s["pieces"].values() if p["verdict"]]
            row = dict(seed_id=s["seed_id"], status=s["status"], days_kept=len(s["days"]), mb=round(s["bytes"] / 1e6, 1),
                       refused=len(reasons), main_reason=max(set(reasons), key=reasons.count) if reasons else "",
                       bump_db=_median(s, "bump_db"), level_db=_median(s, "level_db"))  # fmt: skip
        except Exception as error:
            # one bad gauge must not stop the others; a new run tries it again
            row = dict(seed_id=r.seed_id, status=f"error: {type(error).__name__}: {error}", days_kept=0, mb=0.0,
                       refused=0, main_reason="")  # fmt: skip
        rows.append(row)
        log(f"[{n}/{len(jobs)}] {row['seed_id']:22s} {row['status'][:60]:8s} {row['days_kept']} days "
            f"{row['mb']} MB {row['main_reason']}")  # fmt: skip
    for pool in pools.values():
        pool.shutdown()
    result = pd.DataFrame(rows)
    result.to_csv(folder / "download_log.csv", index=False)
    write_native_plan(plan, folder)
    return result


def write_native_plan(plan, folder):
    """``native_plan.csv`` for ``compy-pressure-atlas native``: the gauges with kept pieces, without those mostly refused."""
    folder = Path(folder).resolve()
    rows = []
    for r in plan.itertuples():
        path = folder / "state" / f"{r.net}.{r.sta}.{r.loc}.{r.cha}.{r.start:%Y%m%d}.json"  # fmt: skip
        if not path.exists() or r.centre == "GEONET_TILDE":
            continue  # 15-s records go through compy-pressure-dart
        state = json.loads(path.read_text())
        if state["status"] == "mostly refused":
            continue  # its few good days are on the disk, but the sensor is not reliable
        days = [pd.Timestamp(d) for d in state["days"]]
        files = [str(sds_path(folder, r.net, r.sta, r.loc, r.cha, d)) for d in sorted(days)]  # fmt: skip
        files = [
            f for f in files if Path(f).exists()
        ]  # days already processed and deleted to free the disk
        if files:
            xml = folder / "StationXML" / f"{r.net}.{r.sta}.{r.loc}.{r.cha}.xml"
            rows.append(dict(seed_id=f"{r.net}.{r.sta}.{r.loc}.{r.cha}", fs=r.fs, xml=str(xml), files=";".join(files),
                             net=r.net, sta=r.sta, lat=r.lat, lon=r.lon, depth_m=r.depth_m, type=r.type))  # fmt: skip
    table = pd.DataFrame(rows)
    table.to_csv(folder / "native_plan.csv", index=False)
    return table
