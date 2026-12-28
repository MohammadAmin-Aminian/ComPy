# SPDX-License-Identifier: GPL-3.0-only
"""Data centres and the search for seafloor pressure channels (FDSN station services, GeoNet Tilde for NZ DART)."""

from __future__ import annotations

import io
import json
import re
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd

from ..atlas import classify

USER_AGENT = "python-urllib seafloor-pressure-inventory"

#: FDSN centres in order of preference: when two centres list the same channel epoch, the first one is used.
CENTRES = {
    "RESIF": "https://ws.resif.fr",
    "GFZ": "https://geofon.gfz.de",
    "UIB": "https://eida.geo.uib.no",
    "AUSPASS": "https://auspass.edu.au",
    "INGV": "https://webservices.ingv.it",
    "IPGP": "https://ws.ipgp.fr",
    "BGR": "https://eida.bgr.de",
    "ETH": "https://eida.ethz.ch",
    "ODC": "https://www.orfeus-eu.org",
    "NOA": "https://eida.gein.noa.gr",
    "KOERI": "https://eida.koeri.boun.edu.tr",
    "NIEP": "https://eida-sc3.infp.ro",
    "LMU": "https://erde.geophysik.uni-muenchen.de",
    "ICGC": "https://ws.icgc.cat",
    "BGS": "https://eida.bgs.ac.uk",
    "IGN": "https://fdsnws.sismologia.ign.es",
    "NRCAN": "https://earthquakescanada.nrcan.gc.ca",
    "GEONET": "https://service.geonet.org.nz",
    "USP": "https://seisrequest.iag.usp.br",
    "KIT": "http://ws.gpi.kit.edu",
    "OSDC": "http://osdc.obslab.cn",
    "IESDMC": "http://batsws.earth.sinica.edu.tw",
    "EARTHSCOPE": "https://service.earthscope.org",
}
TILDE = "https://tilde.geonet.org.nz/v4"

#: Pressure channel codes: instrument D or X (some OBS pools), any band code. Orientation I (inside the housing) and
#: F (infrasound) are requested too, so that the search can say why they are left out.
CHANNEL_CODES = "?DH,?XH,?DG,?DO,?DD,?DN,?DU,?DI,?DF,?D0,?D1,?D2,?D3,?HD"
COLUMNS = ["net", "sta", "loc", "cha", "lat", "lon", "elev", "burial", "azimuth", "dip", "sensor", "scale",
           "scale_freq", "units", "fs", "start", "end"]  # fmt: skip

#: Networks whose below-sea-level pressure channels are not on the seafloor.
LAND_NETWORKS = {"SB", "NP", "PB", "BK", "CI", "GE", "GR", "NL", "IU", "II", "G", "MN", "CH", "GS", "US", "AZ", "NC"}  # fmt: skip
MOORED_NETWORKS = {
    "IM": "IMS hydroacoustic: moored in the SOFAR channel",
    "AU": "IMS hydroacoustic: moored in the SOFAR channel",
    "MH": "MERMAID: drifting float",
}
PRESSURE_UNITS = {"", "PA", "PASCAL", "PASCALS", "HPA", "KPA"}
OPEN_END = pd.Timestamp("2100-01-01")


def http(url, data=None, timeout=60.0, retries=2):
    """Body of a GET (or POST when ``data`` is given). ``b""`` for 204/404; other HTTP errors are raised."""
    request = urllib.request.Request(
        url,
        data=data.encode() if isinstance(data, str) else data,
        headers={"User-Agent": USER_AGENT, "Accept": "*/*"},
    )
    attempt, waits = 0, 0
    while True:
        try:
            with urllib.request.urlopen(request, timeout=timeout) as reply:
                return reply.read()
        except urllib.error.HTTPError as error:
            if error.code in (204, 404):
                return b""
            if (
                error.code == 429 and waits < 6
            ):  # too many requests: wait as told, else 10, 20, 40 ... s
                told = error.headers.get("Retry-After", "") if error.headers else ""
                time.sleep(min(300.0, float(told) if told.isdigit() else 10.0 * 2**waits))  # fmt: skip
                waits += 1
                continue
            if error.code not in (500, 502, 503, 504) or attempt == retries:
                raise
        except (urllib.error.URLError, TimeoutError, ConnectionError):
            if attempt == retries:
                raise
        attempt += 1
        time.sleep(3.0 * attempt)


def parse_channels(text, centre):
    """FDSN ``level=channel&format=text`` table with typed columns."""
    text = text.decode("utf-8", "replace") if isinstance(text, bytes) else text
    lines = [x for x in text.splitlines() if x.strip() and not x.startswith("#")]
    rows = [x.split("|") for x in lines]
    rows = [[v.strip() for v in r] for r in rows if len(r) == len(COLUMNS)]
    table = pd.DataFrame(rows, columns=COLUMNS)
    for name in ("lat", "lon", "elev", "burial", "fs"):
        table[name] = pd.to_numeric(table[name], errors="coerce")
    for name in ("start", "end"):
        table[name] = pd.Series([_time(v) for v in table[name]], index=table.index, dtype="datetime64[us]")  # fmt: skip
    table["loc"] = table["loc"].replace("--", "")
    table["centre"] = centre
    return table


def _time(value):
    """Naive UTC time; an empty or far-future end (2500, 2599, 3000) is ``OPEN_END``."""
    if not value or int(value[:4]) >= 2100:
        return OPEN_END
    return pd.Timestamp(value.rstrip("Z")).tz_localize(None)


def query_centre(centre, base=None, channels=CHANNEL_CODES, timeout=120.0):
    base = base or CENTRES[centre]
    url = f"{base}/fdsnws/station/1/query?level=channel&format=text&channel={channels}"
    return parse_channels(http(url, timeout=timeout), centre)


def query_all(centres=None, log=print):
    """Pressure-type channels of all centres. Returns the table and a per-centre status (count or error)."""
    centres = list(centres or CENTRES)
    status, tables = {}, []

    def one(name):
        try:
            return name, query_centre(name), ""
        except Exception as error:  # a centre that is down must not stop the search
            return name, None, f"{type(error).__name__}: {error}"

    with ThreadPoolExecutor(8) as pool:
        for name, table, error in pool.map(one, centres):
            status[name] = (
                f"FAILED ({error})" if table is None else f"{len(table)} channels"
            )
            log(f"  {name:11s} {status[name]}")
            if table is not None and len(table):
                tables.append(table)
    table = (
        pd.concat(tables, ignore_index=True)
        if tables
        else parse_channels("", "").copy()
    )
    return table, status


def sensor_type(description, channel):
    """``classify.sensor_type`` plus the seabed models it does not know; ``Unverified`` when only the code says so."""
    kind = classify.sensor_type(description, channel)
    if kind != "Other":
        return kind
    s = str(description).strip().lower()
    if re.search(r"tsunameter|prest series|botpt|calibrated pressure|absolute pressure", s):  # fmt: skip
        return "APG"
    if not s and channel[1:] in ("DH", "HD"):
        return "Hydrophone"
    return "Unverified"


LAKES = {
    # south, north, west, east
    "Lake Malawi": (-14.6, -9.3, 33.8, 35.5),
    "Yellowstone Lake": (44.2, 44.7, -110.7, -110.1),
    "Skilak Lake": (60.35, 60.48, -150.6, -150.0),
}


def in_lake(lat, lon):
    return next((n for n, (s, nn, w, e) in LAKES.items() if s <= lat <= nn and w <= lon <= e), "")  # fmt: skip


def exclusion(row):
    """Why a channel is not a seafloor pressure record of the ocean (empty string: it is one)."""
    sensor = str(row.sensor).lower()
    kind = sensor_type(row.sensor, row.cha)
    if row.net in MOORED_NETWORKS:
        return MOORED_NETWORKS[row.net]
    if row.net in LAND_NETWORKS:
        return "land network (barometer or pore pressure)"
    if row.net == "XB" and str(row.sta).startswith(("ELYS", "ELYH", "ELYSE")):
        return "InSight lander, planet Mars"
    if not np.isfinite(row.elev) or row.elev > -5 or row.elev <= -9990:
        return "not below sea level (or no depth given)"
    if row.lat == 0 and row.lon == 0:
        return "no position"
    if in_lake(row.lat, row.lon):
        return "in a lake: " + in_lake(row.lat, row.lon)
    if (
        row.cha[1:] == "HD" and row.net != "5W"
    ):  # HD is pressure only where the units say so
        return "not a pressure channel"
    if row.cha[2] == "I":
        return "pressure inside the instrument housing"
    # The part after "/" is the logger: "SIO Differential Pressure Gauge/QEP - Q330" is a real gauge.
    first = sensor.split("/")[0]
    if ("q330" in first or "qep" in first) and kind == "Unverified":
        return "pressure inside the instrument housing"
    if "bubble" in first:
        return "not an ocean pressure sensor"
    if row.cha[2] == "F":
        return "infrasound"
    if row.units.upper() not in PRESSURE_UNITS and kind == "Unverified":
        return "units are not pressure"
    return ""


def clean(table):
    """Split the raw table into seafloor pressure channels (typed, without duplicates) and excluded ones (reason)."""
    t = table.copy()
    t["reason"] = [exclusion(r) for r in t.itertuples()]
    dropped = t[t.reason != ""]
    t = t[t.reason == ""].drop(columns="reason")
    t["type"] = [sensor_type(d, c) for d, c in zip(t.sensor, t.cha)]
    t["depth_m"] = -t.elev
    rank = {name: i for i, name in enumerate(CENTRES)}
    t["_rank"] = t.centre.map(rank).fillna(len(rank))
    t["_day"] = t.start.dt.strftime("%Y-%m-%d")
    t = t.sort_values(["net", "sta", "loc", "cha", "start", "_rank"])
    t = t.drop_duplicates(["net", "sta", "loc", "cha", "_day"])
    return t.drop(columns=["_rank", "_day"]).reset_index(drop=True), dropped.reset_index(drop=True)  # fmt: skip


def geonet_dart(log=print):
    """New Zealand DART network: 15-s absolute pressure of every sensor, from the summary of the Tilde service."""
    data = json.loads(http(f"{TILDE}/dataSummary/dart"))
    rows = []
    for code, station in data["domain"]["dart"]["stations"].items():
        for sensor, entry in station["sensorCodes"].items():
            aspects = (
                entry["names"]
                .get("water-pressure", {})
                .get("methods", {})
                .get("raw", {})
                .get("aspects", {})
            )
            for info in aspects.values():
                meta = entry.get("metadata", {})
                rows.append(
                    dict(net="NZ_DART", sta=code, loc=sensor, cha="UDH", fs=1 / 15.0, type="APG",
                         lat=float(meta.get("latitude", station["latitude"])),
                         lon=float(meta.get("longitude", station["longitude"])),
                         depth_m=np.nan, sensor="DART 4G absolute pressure gauge", units="KPA",
                         start=_time(info["earliestRecord"]), end=_time(info["latestRecord"]),
                         records=int(info["recordCount"]), centre="GEONET_TILDE"))  # fmt: skip
    log(f"  GeoNet DART {len(rows)} sensor deployments")
    return pd.DataFrame(rows)


def geonet_dart_catalogue(log=print):
    """GeoNet DART rows ready for the catalogue: codes as written on disk (``DA``), depth from one day of pressure."""
    from ..dart import depth_from_pressure

    t = geonet_dart(log)

    def depth_of(r):
        day = (r.start + (r.end - r.start) / 2).date()
        request = urllib.request.Request(f"{TILDE}/data/dart/{r.sta}/water-pressure/{r.loc}/raw/-/{day}/{day}",
                                         headers={"Accept": "text/csv", "User-Agent": USER_AGENT})  # fmt: skip
        try:
            with urllib.request.urlopen(request, timeout=30) as reply:
                value = pd.read_csv(io.BytesIO(reply.read())).value.median()
            return depth_from_pressure(value / 10.0)  # kPa -> dbar
        except Exception:
            return np.nan

    with ThreadPoolExecutor(4) as pool:
        depth = list(pool.map(depth_of, t.itertuples()))
    span = (t.end - t.start).dt.total_seconds() / 86400.0
    share = (t.records / (span * 5760)).clip(upper=1.0)
    ok = pd.Series(depth, index=t.index).notna()
    t = t.assign(_share=share).assign(net="DA", depth_m=depth, record_days=span, epochs=1, access=np.where(ok, "ok", "no data"),
                    hits=(share * 100).round(), tries=100, bytes_per_sample=1.6, fs_data=1 / 15.0, dead=False)  # fmt: skip
    t["_days"] = (
        t.record_days * t._share
    )  # one gauge per site: the most complete deployment
    t = t.sort_values(["sta", "_days"], ascending=[True, False]).drop_duplicates("sta")  # fmt: skip
    return t.drop(columns=["_share", "_days", "records"])
