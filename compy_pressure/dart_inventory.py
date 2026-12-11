# SPDX-License-Identifier: GPL-3.0-only
"""Inventory of DART bottom-pressure deployments and the ``compy-pressure-dart`` command.

Sources (checked on 9 Dec 2026; FORMAT_ASSUMPTIONS.md):

* NCEI deployment inventory, the JSON behind https://www.ngdc.noaa.gov/hazard/dart/ :
  ``/hazard/json/dart_inventory.json`` with ``regions -> {Atlantic, Pacific} -> wmoCodes, deployments``. Each
  deployment has ``id`` (``<WMO>_<start>to<end>``), ``start``, ``end``, ``latitude``, ``longitude`` and
  ``className``: ``report_15sec`` (recovered, 15-s data), ``report_15min`` (LO-RES: real-time data only) or
  ``no_raw``. Each WMO code has a ``provider`` (NDBC or BOM).
* NCEI files per deployment (THREDDS ``fileServer/dart_bpr``): ``rawdata/<WMO>/<id>.csv.gz`` and ``.nc``,
  ``processed/<WMO>/<id>_qc.csv.gz``, ``_qc.nc`` and ``_tcon.json`` (tide constituents).
* NDBC real-time archive, https://www.ndbc.noaa.gov/data/historical/dart/ : ``<WMO>t<YYYY>.txt.gz`` per year
  (LO-RES); the only place where the Indian Ocean stations (56001, 56003, Australian Bureau of Meteorology) were found.
* NDBC station pages ``station_page.php?station=<WMO>``: position and "Water depth" of the current deployment.

Commands::

    compy-pressure-dart inventory --out dart_inventory.csv [--ndbc-pages] [--offline-json f.json --offline-ndbc f.html]
    compy-pressure-dart download 21413_20230712to20240626 --out raw/ [--products raw_csv raw_nc] [--dry-run]
    compy-pressure-dart convert raw/21413_20230712to20240626.csv.gz --inventory dart_inventory.csv --out db/ [--dry-run]
    compy-pressure-dart validate db/ --raw raw/ --out validation.json
    compy-pressure-dart spectra db/ --out spectra/
    compy-pressure-dart alias --sds SDS/ --inventory XO.xml --apg XO.LA23.00.HDH --dart-spectra spectra/ \\
        --dart DA.46414.01.UDH --step-pa 2 --month "quiet 2018-07=2018-07-01:31" --out spectra/

The last three are in :mod:`compy_pressure.dart_noise`.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

NCEI = "https://www.ngdc.noaa.gov"
NCEI_INVENTORY_URL = f"{NCEI}/hazard/json/dart_inventory.json"
THREDDS = f"{NCEI}/thredds/fileServer/dart_bpr"
NDBC = "https://www.ndbc.noaa.gov"
NDBC_HISTORICAL_URL = f"{NDBC}/data/historical/dart/"

CLASS_PRODUCT = {
    "report_15sec": ("recovered 15 s", 15.0, False),
    "report_15min": ("LO-RES (real-time only, 15 min)", 900.0, True),
    "no_raw": ("no raw data", np.nan, True),
}


def product_urls(deployment_id: str) -> dict:
    """NCEI THREDDS URLs of the files of one deployment."""
    wmo = deployment_id.split("_")[0]
    return dict(
        raw_csv=f"{THREDDS}/rawdata/{wmo}/{deployment_id}.csv.gz",
        raw_nc=f"{THREDDS}/rawdata/{wmo}/{deployment_id}.nc",
        qc_csv=f"{THREDDS}/processed/{wmo}/{deployment_id}_qc.csv.gz",
        qc_nc=f"{THREDDS}/processed/{wmo}/{deployment_id}_qc.nc",
        tides_json=f"{THREDDS}/processed/{wmo}/{deployment_id}_tcon.json",
    )


def fetch(url: str, timeout: float = 120.0, retries: int = 3) -> bytes:
    """GET with retries (urllib honours HTTPS_PROXY and SSL_CERT_FILE)."""
    last = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(
                url, headers={"User-Agent": "python-urllib dart-inventory"}
            )
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except Exception as exc:  # network errors are retried, then raised
            last = exc
            time.sleep(2**attempt)
    raise RuntimeError(f"could not fetch {url}: {last}")


# ------------------------------------------------------------------------------------------- parsers
def parse_ncei_inventory(data: dict) -> pd.DataFrame:
    """One row per deployment from the NCEI ``dart_inventory.json``; raises on an unknown structure or class."""
    if not isinstance(data, dict) or "regions" not in data:
        raise ValueError("NCEI inventory: no 'regions' key")
    rows = []
    for region, r in data["regions"].items():
        if not {"wmoCodes", "deployments"} <= set(r):
            raise ValueError(
                f"NCEI inventory region {region}: missing wmoCodes or deployments"
            )
        providers = {w["id"]: w.get("provider", "") for w in r["wmoCodes"]}
        status = {w["id"]: w.get("deployed", "") for w in r["wmoCodes"]}
        for d in r["deployments"]:
            cls = d["className"]
            if cls not in CLASS_PRODUCT:
                raise ValueError(
                    f"NCEI inventory: unknown deployment class {cls!r} ({d['id']})"
                )
            product, interval, lo_res = CLASS_PRODUCT[cls]
            caveat = re.sub(r"<[^>]+>|&nbsp;", "", d.get("content", "")).strip()
            rows.append(dict(
                wmo=str(d["group"]), deployment_id=d["id"], region=region, provider=providers.get(d["group"], ""),
                site_status=status.get(d["group"], ""), latitude=float(d["latitude"]),
                longitude=float(d["longitude"]), start=d["start"], end=d["end"], ncei_class=cls, product=product,
                interval_s=interval, lo_res=lo_res, caveat=caveat, source="NCEI",
            ))  # fmt: skip
    t = pd.DataFrame(rows)
    t["record_days"] = (pd.to_datetime(t.end) - pd.to_datetime(t.start)).dt.days.astype(
        float
    )
    return add_locations(t)


def add_locations(table: pd.DataFrame) -> pd.DataFrame:
    """Location code = deployment number at the site, ``01`` for the earliest NCEI deployment (all classes count)."""
    t = table.sort_values(["wmo", "start", "deployment_id"]).copy()
    t["location"] = (t.groupby("wmo").cumcount() + 1).map(lambda n: f"{n:02d}")
    if (t.groupby("wmo").size() > 99).any():
        raise ValueError(
            "more than 99 deployments at one site: two-character location codes do not suffice"
        )
    return t.reset_index(drop=True)


def parse_ndbc_historical(html: str) -> pd.DataFrame:
    """Yearly NDBC real-time DART files listed in ``data/historical/dart/``: ``wmo``, ``year``, ``url``."""
    files = sorted(set(re.findall(r'href="(\d{5})t(\d{4})\.txt\.gz"', html)))
    if not files:
        raise ValueError(
            "NDBC historical DART listing: no '<WMO>t<YYYY>.txt.gz' link found"
        )
    return pd.DataFrame(
        [
            dict(wmo=w, year=int(y), url=f"{NDBC_HISTORICAL_URL}{w}t{y}.txt.gz")
            for w, y in files
        ]
    )


def parse_ndbc_station_page(html: str) -> dict:
    """Position, water depth and owner from an NDBC station page (NaN / empty when absent)."""
    text = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html))
    out = dict(latitude=np.nan, longitude=np.nan, depth_m=np.nan, owner="", name="")
    m = re.search(r"(\d+(?:\.\d+)?)\s*([NS])\s+(\d+(?:\.\d+)?)\s*([EW])\s*\(", text)
    if m:
        out["latitude"] = float(m.group(1)) * (1 if m.group(2) == "N" else -1)
        out["longitude"] = float(m.group(3)) * (1 if m.group(4) == "E" else -1)
    m = re.search(r"Water depth:\s*([\d.]+)\s*m", text)
    if m:
        out["depth_m"] = float(m.group(1))
    m = re.search(
        r"Owned and maintained by\s+(.+?)\s{2,}|Owned and maintained by\s+([^.]+?)\s+(?:STB|DART|[A-Z]{3,} -)",
        text,
    )
    if m:
        out["owner"] = (m.group(1) or m.group(2) or "").strip()
    m = re.search(r"Station (\d{5}) - ([^|]+?) (?:Owned|$)", text)
    if m:
        out["name"] = m.group(2).strip()
    return out


def ndbc_summary(files: pd.DataFrame) -> pd.DataFrame:
    """One row per WMO of the NDBC real-time archive: first and last year, number of yearly files."""
    g = files.groupby("wmo").year
    return pd.DataFrame(
        dict(ndbc_first_year=g.min(), ndbc_last_year=g.max(), ndbc_files=g.size())
    ).reset_index()


# ------------------------------------------------------------------------------------------- inventory
def dart_basin(lat: float, lon: float) -> str:
    """Ocean basin of a DART site.

    ``atlas.classify.basin`` puts everything south of 30 N between 20 and 147 E in the Indian Ocean, which is wrong
    for the Philippine Sea DARTs (21420, 52403-52405); it is left unchanged for the atlas results. Here the Indian
    Ocean is south of 30 N between 20 and 100 E, and south of 5 S between 100 and 135 E (west of Australia and of the
    Indonesian arc); everything else falls back to ``classify.basin``.
    """
    from .atlas import classify

    if lat < 30 and 20 <= lon < 100:
        return "Indian"
    if lat < -5 and 100 <= lon < 135:
        return "Indian"
    b = classify.basin(lat, lon)
    return "Pacific" if b == "Indian" else b


def build_inventory(
    ncei_json: dict, ndbc_html: str, station_pages: dict | None = None
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """(deployments, sites): NCEI deployments with NDBC coverage merged per site, and one row per WMO site.

    ``station_pages`` maps WMO -> NDBC station page HTML (optional): it gives the current water depth and, for sites
    not in the NCEI inventory (the Indian Ocean ones), the position. ``basin`` is :func:`dart_basin`.
    """
    dep = parse_ncei_inventory(ncei_json)
    ndbc = ndbc_summary(parse_ndbc_historical(ndbc_html))
    sites = (dep.groupby("wmo").agg(region=("region", "first"), provider=("provider", "first"),
                                    latitude=("latitude", "last"), longitude=("longitude", "last"),
                                    deployments=("deployment_id", "size"),
                                    recovered_15s=("lo_res", lambda x: int((~x).sum())),
                                    lo_res=("lo_res", "sum"), first=("start", "min"), last=("end", "max"))
             .reset_index())  # fmt: skip
    sites = sites.merge(ndbc, on="wmo", how="outer")
    sites["in_ncei"] = sites.deployments.notna()
    sites["water_depth_m"] = np.nan
    sites["depth_source"] = ""
    for wmo, html in (station_pages or {}).items():
        info = parse_ndbc_station_page(html)
        i = sites.index[sites.wmo == wmo]
        if not len(i):
            continue
        if np.isfinite(info["depth_m"]):
            sites.loc[i, "water_depth_m"] = info["depth_m"]
            sites.loc[i, "depth_source"] = "NDBC station page (current deployment)"
        for k in ("latitude", "longitude"):
            sites.loc[i, k] = sites.loc[i, k].fillna(info[k])
        if info["owner"]:
            sites.loc[i, "owner"] = info["owner"]
    ok = sites.latitude.notna() & sites.longitude.notna()
    sites["basin"] = ""
    sites.loc[ok, "basin"] = [
        dart_basin(a, b) for a, b in zip(sites.latitude[ok], sites.longitude[ok])
    ]
    for c in ("deployments", "recovered_15s", "lo_res", "ndbc_files"):
        sites[c] = sites[c].fillna(0).astype(int)
    dep = dep.merge(
        sites[["wmo", "water_depth_m", "depth_source", "basin"]], on="wmo", how="left"
    )
    urls = pd.DataFrame([product_urls(i) for i in dep.deployment_id])
    dep = pd.concat([dep, urls[["raw_csv", "raw_nc", "qc_csv"]]], axis=1)
    return dep, sites.sort_values("wmo").reset_index(drop=True)


# ------------------------------------------------------------------------------------------- CLI
def _cmd_inventory(a):
    if bool(a.offline_json) != bool(a.offline_ndbc):
        raise SystemExit("--offline-json and --offline-ndbc go together")
    if a.offline_json:
        ncei = json.loads(Path(a.offline_json).read_text())
        ndbc = Path(a.offline_ndbc).read_text()
    elif a.dry_run:
        print(f"would fetch {NCEI_INVENTORY_URL} and {NDBC_HISTORICAL_URL}" + (" and one NDBC station page per site"
                                                                                if a.ndbc_pages else ""))  # fmt: skip
        return 0
    else:
        ncei = json.loads(fetch(NCEI_INVENTORY_URL))
        ndbc = fetch(NDBC_HISTORICAL_URL).decode("utf-8", "replace")
    pages = {}
    if a.ndbc_pages and not a.offline_json:
        wmos = sorted(
            set(parse_ncei_inventory(ncei).wmo) | set(parse_ndbc_historical(ndbc).wmo)
        )
        for w in wmos:
            try:
                pages[w] = fetch(
                    f"{NDBC}/station_page.php?station={w}", timeout=60
                ).decode("utf-8", "replace")
            except RuntimeError as exc:
                print(f"warning: {exc}", file=sys.stderr)
    dep, sites = build_inventory(ncei, ndbc, pages)
    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    dep.to_csv(out, index=False)
    sites.to_csv(out.with_name(out.stem + "_sites.csv"), index=False)
    n15 = int((~dep.lo_res).sum())
    print(f"{len(dep)} NCEI deployments at {dep.wmo.nunique()} sites: {n15} recovered 15 s, {int(dep.lo_res.sum())} "
          f"LO-RES/no raw; {len(sites)} sites with NCEI or NDBC data; written {out}")  # fmt: skip
    indian = sites[sites.basin == "Indian"]
    if len(indian):
        print("Indian Ocean sites:", ", ".join(f"{w} (NCEI {int(d)} deployments, NDBC {int(n)} yearly files)"
                                              for w, d, n in zip(indian.wmo, indian.deployments, indian.ndbc_files)))  # fmt: skip
    return 0


def _cmd_download(a):
    out = Path(a.out)
    for dep_id in a.deployments:
        urls = product_urls(dep_id)
        for prod in a.products:
            url = urls[prod]
            target = out / Path(url).name
            if a.dry_run:
                print(f"would download {url} -> {target}")
                continue
            if target.exists() and not a.overwrite:
                print(f"exists, skipped: {target}")
                continue
            out.mkdir(parents=True, exist_ok=True)
            target.write_bytes(fetch(url, timeout=600))
            print(f"downloaded {target} ({target.stat().st_size / 1e6:.1f} MB)")
    return 0


def _cmd_convert(a):
    from . import dart

    cfg = dart.settings(a.config)
    inv = (
        pd.read_csv(a.inventory, dtype={"wmo": str, "location": str})
        if a.inventory
        else None
    )
    status = 0
    for path in a.files:
        name = Path(path).name.split(".")[0].removesuffix("_qc")
        location, lat, lon, wmo = a.location, None, None, None
        if inv is not None:
            row = inv[inv.deployment_id == name]
            if len(row) != 1:
                raise SystemExit(f"{name}: not found once in the inventory")
            if location is None:
                location = row.location.iloc[0]
            # position of the deployment: used only when the CSV header and the netCDF have none
            lat, lon = float(row.latitude.iloc[0]), float(row.longitude.iloc[0])
            wmo = row.wmo.iloc[
                0
            ]  # the station of a DART I deployment (named by its buoy, dNNN_...)
        if location is None:
            raise SystemExit(
                "give --inventory (for the deployment number) or --location"
            )
        nc = Path(path).with_name(name + ".nc")
        r = dart.convert(path, a.out, location=location, netcdf_path=nc if nc.exists() and not a.no_netcdf else None,
                         depth_m=a.depth_m, latitude=lat, longitude=lon, wmo=wmo, allow_low_rate=a.allow_low_rate,
                         dry_run=a.dry_run, settings=cfg)  # fmt: skip
        if r.refused and not a.allow_low_rate:
            print(f"REFUSED {name}: {r.refused}")
            status = 2
            continue
        b = r.band
        print(f"{r.seed_id} {r.meta['start']} - {r.meta['end']}: {r.traces} trace(s), depth {r.meta['depth_m']:.0f} m "
              f"({r.meta['depth_source']}), gaps {r.qc['gap_fraction']:.2%}, band by sampling "
              f"{b['shortest_period_s']:g}-{b['longest_period_s']:g} s, step ~{r.qc['resolution']['step_pa']:g} Pa "
              f"(white floor ~{r.qc['resolution']['white_floor_db']:.0f} dB re 1 Pa2/Hz)"
              + (" [dry run]" if a.dry_run else ""))  # fmt: skip
    return status


def _cmd_validate(a):
    from .dart_noise import validate_converted

    rows = validate_converted(a.converted, a.raw)
    Path(a.out).write_text(json.dumps(rows, indent=1, default=str))
    for r in rows:
        print(f"{r['seed_id']}: schema {'valid' if r['schema_valid'] else 'INVALID'}, {r['traces']} trace(s), "
              f"{r['npts']} samples, |remove_sensitivity - CSV| <= {r['max_diff_dbar_vs_csv']:g} dbar over {r['compared']}")  # fmt: skip
    return 0 if all(r["schema_valid"] for r in rows) else 1


def _cmd_spectra(a):
    from .dart_noise import spectra_of_converted

    summary = spectra_of_converted(a.converted, a.out)
    print(summary.to_string(index=False))
    return 0


def _cmd_alias(a):
    from obspy import UTCDateTime, read_inventory

    from . import dart_noise as dn

    net, sta, loc, cha = a.apg.split(".")
    inv = read_inventory(a.inventory).select(network=net, station=sta, channel=cha)
    months = {}
    for spec in a.month:
        label, rest = spec.split("=")
        day0, ndays = rest.split(":")
        t0 = UTCDateTime(day0)
        files = []
        for d in range(int(ndays)):
            t = t0 + d * 86400
            fn = (
                Path(a.sds)
                / f"{t.year}/{net}/{sta}/{cha}.D/{a.apg}.D.{t.year}.{t.julday:03d}"
            )
            fn = fn if fn.exists() else fn.with_name(fn.name + ".mseed")
            if fn.exists():
                files.append(fn)
        months[label] = (t0, files)
    z = np.load(Path(a.dart_spectra) / f"{a.dart}_spectra.npz")
    table, curves = dn.alias_check(
        months, inv, a.step_pa, z["window_start_s"], z["windows_psd"]
    )
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    stem = f"alias_check_{a.dart.split('.')[1]}_{sta}"
    table.to_csv(out / f"{stem}.csv", index=False)
    np.savez_compressed(out / f"{stem}_curves.npz", periods_s=dn.atlas_grid(),
                        **{f"{lab}|{k}": v for lab, d in curves.items() for k, v in d.items()})  # fmt: skip
    print(table.to_string(index=False))
    print(f"shortest period clean in every month (alias < 0.6 dB, DART within 2 dB of the APG): "
          f"{dn.shortest_clean_period(table):g} s")  # fmt: skip
    return 0


def _cmd_figures(a):
    from .atlas import figures as afig
    from . import dart_noise as dn

    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    summary = pd.read_csv(Path(a.dart_spectra) / "dart_summary.csv")
    z = np.load(a.alias_curves)
    curves = {}
    for key in z.files:
        if "|" in key:
            month, name = key.split("|")
            curves.setdefault(month, {})[name] = z[key]
    atlas_median = None
    if a.atlas_spectra and a.apg:
        sp = np.load(a.atlas_spectra)
        atlas_median = sp["level_db"][list(sp["gauge"]).index(a.apg)]
    labels = {k: v for k, v in (x.split("=", 1) for x in a.label)} if a.label else None
    fig = dn.figure_dart_vs_apg(curves, summary, a.dart_spectra, usable_s=a.usable_s, atlas_median=atlas_median,
                                labels=labels)  # fmt: skip
    afig.save(fig, out / "fig4_dart_vs_apg.png", dpi=170)
    if a.gauges and a.inventory:
        wmo = {int(d.split("_")[0]) for d in summary.deployment}
        fig = dn.figure_map(pd.read_csv(a.gauges), pd.read_csv(a.inventory), wmo)
        afig.save(fig, out / "fig5_map_gauges_dart.png", dpi=170)
    print(f"figures written to {out}")
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(
        prog="compy-pressure-dart", description=__doc__.split("\n\n")[0]
    )
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser(
        "inventory",
        help="deployments, positions, dates, sampling, LO-RES, Indian Ocean files",
    )
    p.add_argument("--out", required=True)
    p.add_argument(
        "--ndbc-pages",
        action="store_true",
        help="also read the NDBC station page of every site (depth)",
    )
    p.add_argument(
        "--offline-json", help="a saved NCEI dart_inventory.json (no network)"
    )
    p.add_argument(
        "--offline-ndbc", help="a saved NDBC data/historical/dart/ listing (no network)"
    )
    p.add_argument("--dry-run", action="store_true")
    p.set_defaults(func=_cmd_inventory)
    p = sub.add_parser("download", help="NCEI files of deployments")
    p.add_argument("deployments", nargs="+")
    p.add_argument("--out", required=True)
    p.add_argument("--products", nargs="+", default=["raw_csv", "raw_nc"],
                   choices=["raw_csv", "raw_nc", "qc_csv", "qc_nc", "tides_json"])  # fmt: skip
    p.add_argument("--overwrite", action="store_true")
    p.add_argument("--dry-run", action="store_true")
    p.set_defaults(func=_cmd_download)
    p = sub.add_parser(
        "convert", help="NCEI BPR CSV -> miniSEED + StationXML (+ JSON report)"
    )
    p.add_argument("files", nargs="+")
    p.add_argument("--out", required=True)
    p.add_argument(
        "--inventory",
        help="CSV of 'inventory' (gives the location code = deployment number)",
    )
    p.add_argument("--location", help="override the location code")
    p.add_argument("--depth-m", type=float, help="override the water depth")
    p.add_argument(
        "--no-netcdf", action="store_true", help="do not read the .nc next to the CSV"
    )
    p.add_argument("--config", help="JSON overriding compy_pressure.dart.DEFAULTS")
    p.add_argument(
        "--allow-low-rate",
        action="store_true",
        help="convert LO-RES records too (never for the database)",
    )
    p.add_argument("--dry-run", action="store_true")
    p.set_defaults(func=_cmd_convert)
    p = sub.add_parser(
        "validate",
        help="StationXML schema, response and values of converted records against the CSV",
    )
    p.add_argument("converted", help="output folder of 'convert'")
    p.add_argument(
        "--raw", required=True, help="folder of the downloaded <deployment>.csv.gz"
    )
    p.add_argument("--out", required=True, help="JSON report")
    p.set_defaults(func=_cmd_validate)
    p = sub.add_parser(
        "spectra",
        help="noise spectra, recorder floor and usable band of converted records",
    )
    p.add_argument("converted", help="output folder of 'convert'")
    p.add_argument("--out", required=True)
    p.set_defaults(func=_cmd_spectra)
    p = sub.add_parser(
        "alias",
        help="DART-like versions of a high-rate APG next to a DART record (aliasing, steps)",
    )
    p.add_argument("--sds", required=True, help="SDS archive of the APG")
    p.add_argument("--inventory", required=True, help="StationXML of the APG")
    p.add_argument("--apg", required=True, help="NET.STA.LOC.CHA of the APG")
    p.add_argument("--dart-spectra", required=True, help="output folder of 'spectra'")
    p.add_argument("--dart", required=True, help="seed id of the DART record")
    p.add_argument(
        "--step-pa",
        type=float,
        required=True,
        help="recorder step of that DART record (Pa)",
    )
    p.add_argument(
        "--month",
        action="append",
        required=True,
        help="'label=YYYY-MM-DD:ndays', repeatable",
    )
    p.add_argument("--out", required=True)
    p.set_defaults(func=_cmd_alias)
    p = sub.add_parser(
        "figures",
        help="DART against the APG, and the map of atlas gauges and DART sites (cartopy)",
    )
    p.add_argument("--dart-spectra", required=True, help="output folder of 'spectra'")
    p.add_argument(
        "--alias-curves", required=True, help="*_curves.npz written by 'alias'"
    )
    p.add_argument(
        "--usable-s",
        type=float,
        default=80.0,
        help="shortest usable DART period to shade (s)",
    )
    p.add_argument(
        "--atlas-spectra",
        help="spectra.npz of 'compy-pressure-depth-limits inputs' (APG atlas median)",
    )
    p.add_argument("--apg", help="seed id of the APG in --atlas-spectra")
    p.add_argument(
        "--label",
        action="append",
        help="'version=legend text' (truth, boxcar_q, point_q, dart, atlas)",
    )
    p.add_argument("--gauges", help="gauges.csv of the inputs, for the map")
    p.add_argument("--inventory", help="DART inventory CSV, for the map")
    p.add_argument("--out", required=True)
    p.set_defaults(func=_cmd_figures)
    a = ap.parse_args(argv)
    return a.func(a)


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
