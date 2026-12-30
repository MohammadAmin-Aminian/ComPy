# SPDX-License-Identifier: GPL-3.0-only
"""``compy-pressure-acquire``: find, check, plan and partly download seafloor pressure records.

  search    ask every data centre for seafloor pressure channels and compare with the archive -> catalogue.csv
  probe     one minute of data at three times of each new record: is it really there?         -> catalogue.csv
  plan      choose gauges, days and order; sizes for several durations                        -> plan.csv, scenarios.csv
  download  fetch the pieces, test them, keep those that pass (resumable)                      -> SDS/, native_plan.csv
  maps      map of the archive now and after the download                                      -> figures/
  others    gauges and sea-surface sensors outside the FDSN centres: list, sizes, map          -> others.csv
  fetch     partly download that list (seafloor -> SDS/, sea surface -> surface/) and spectra  -> fetch_log.csv
  examples  a few sea-surface records, their spectra and what they predict at the seafloor    -> figures/
  ppsd      PPSD of the gauges of that list, and of the buoys carried down to several depths    -> figures/, ppsd/

``--sds`` (the archive on disk) or ``--gauges`` (a gauge table) make "what we have" exact; without them the table shipped
with ComPy is used (archive of November-December 2026).
"""

from __future__ import annotations

import argparse
from importlib import resources
from pathlib import Path

import pandas as pd

SHIPPED = "acquisition_catalogue_2026-12.csv"
TEXT = {"net": str, "sta": str, "loc": str, "cha": str, "status": str, "access": str, "sensor": str, "centre": str}  # fmt: skip


def read_catalogue(path=None):
    if path is None:
        path = resources.files("compy_pressure.reference_data") / SHIPPED
    t = pd.read_csv(str(path), dtype=TEXT, keep_default_na=False, na_values={c: [""] for c in ("lat", "lon", "depth_m", "fs", "bytes_per_sample", "hits", "tries", "fs_data", "record_days", "start", "end")},
                    parse_dates=["start", "end"])  # fmt: skip
    t["dead"] = t["dead"].astype(str).eq("True") if "dead" in t else False
    return t


def write_catalogue(t, path):
    columns = ["seed_id", "net", "sta", "loc", "cha", "type", "lat", "lon", "depth_m", "basin", "fs", "start", "end",
               "record_days", "epochs", "status", "access", "hits", "tries", "bytes_per_sample", "dead", "fs_data", "centre",
               "sensor"]  # fmt: skip
    t = t.reindex(columns=columns)
    for name, digits in (("lat", 5), ("lon", 5), ("depth_m", 1), ("record_days", 1), ("fs", 6)):  # fmt: skip
        t[name] = t[name].astype(float).round(digits)
    t.to_csv(path, index=False, date_format="%Y-%m-%dT%H:%M:%S")


def held_table(args):
    from . import holdings

    parts = [holdings.shipped()]
    if args.sds:
        parts.append(holdings.from_sds(args.sds))
    if args.gauges:
        parts.append(holdings.from_gauge_table(args.gauges))
    return pd.concat(parts, ignore_index=True)


def downloadable(t):
    """New gauges whose samples held living data."""
    return t[(t.status != "held") & (t.access == "ok") & ~t.dead]


def _catalogue_path(args):
    path = Path(args.out) / "catalogue.csv"
    return args.catalogue or (path if path.exists() else None)


def cmd_search(args):
    from . import catalogue, holdings, sources

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    raw, status = sources.query_all(args.centres)
    kept, dropped = sources.clean(raw)
    channels = catalogue.spans(kept)
    channels.to_csv(out / "channels.csv", index=False, date_format="%Y-%m-%dT%H:%M:%S")
    table = catalogue.choose(channels, args.rate)
    if not args.centres:
        table = pd.concat([table, sources.geonet_dart_catalogue()], ignore_index=True)
    held = held_table(args)
    table["status"] = holdings.mark(table, held).to_numpy()
    table = catalogue.add_classes(table)
    write_catalogue(table, out / "catalogue.csv")
    pd.Series(status, name="answer").rename_axis("centre").to_csv(out / "centres.csv")
    dropped.groupby("reason").agg(channels=("sta", "size"), networks=("net", lambda x: " ".join(sorted(set(x))[:40]))).to_csv(out / "excluded.csv")  # fmt: skip
    stations = table.groupby(["net", "sta"]).ngroups
    print(f"{len(table)} gauges at {stations} stations of {table.net.nunique()} networks -> {out / 'catalogue.csv'}")  # fmt: skip
    print(table.groupby(["status", "type"]).size().unstack(fill_value=0).to_string())


def cmd_probe(args):
    from . import probe

    out = Path(args.out)
    t = read_catalogue(_catalogue_path(args))
    todo = (t.status != "held") & (t.centre != "GEONET_TILDE")
    known = ["access", "hits", "tries", "bytes_per_sample", "dead", "fs_data"]
    rest = t[~todo]
    asked = probe.probe(t[todo].drop(columns=known, errors="ignore"), checkpoint=out / "probe.jsonl")  # fmt: skip
    if (out / "channels.csv").exists():
        asked = probe.with_alternatives(asked, read_catalogue(out / "channels.csv"), out / "probe.jsonl")  # fmt: skip
    table = pd.concat([asked, rest], ignore_index=True)
    write_catalogue(table, out / "catalogue.csv")
    print(table[table.status != "held"].access.value_counts().to_string())


def select(t, args):
    from . import plan

    t = downloadable(t)
    if args.types:
        t = t[t.type.isin(args.types)]
    if args.networks:
        t = t[t.net.isin(args.networks)]
    if args.min_depth is not None:
        t = t[~(t.depth_m < args.min_depth)]
    t = t[plan.usable_days(t) >= args.min_days]
    return plan.order(t)


def cmd_plan(args):
    from . import plan

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    t = select(read_catalogue(_catalogue_path(args)), args)
    t["planned_days"] = plan.usable_days(t).clip(upper=args.days).round(1)
    t["planned_mb"] = (plan.scenario_bytes(t, args.days) / 1e6).round(1)
    t.to_csv(out / "plan.csv", index=False, date_format="%Y-%m-%dT%H:%M:%S")
    scenarios = plan.scenario_table(t)
    scenarios.to_csv(out / "scenarios.csv", index=False)
    print(f"{len(t)} gauges, {args.days} days each at most: {t.planned_mb.sum() / 1000:.0f} GB -> {out / 'plan.csv'}")  # fmt: skip
    print(t.groupby("priority").agg(gauges=("sta", "size"), gb=("planned_mb", lambda x: round(x.sum() / 1000, 1))).to_string())  # fmt: skip
    networks = t.groupby("net").agg(
        gauges=("sta", "size"),
        types=(
            "type",
            lambda x: ", ".join(f"{k} {n}" for k, n in x.value_counts().items()),
        ),
        centre=("centre", "first"),
        first=("start", "min"),
        last=("end", "max"),
        lat=("lat", "median"),
        lon=("lon", "median"),
        depth_min_m=("depth_m", "min"),
        depth_max_m=("depth_m", "max"),
        median_days=("record_days", "median"),
        planned_gb=("planned_mb", lambda x: x.sum() / 1000),
    )
    decimals = dict(
        lat=2, lon=2, depth_min_m=0, depth_max_m=0, median_days=1, planned_gb=2
    )
    networks = networks.round(decimals)
    networks.sort_values("gauges", ascending=False).to_csv(out / "networks.csv", date_format="%Y-%m-%d")  # fmt: skip
    print(scenarios.to_string(index=False))


def cmd_download(args):
    from . import download

    path = Path(args.plan or Path(args.out) / "plan.csv")
    if not path.exists():
        raise SystemExit(f"{path} not found: run 'compy-pressure-acquire plan --out {args.out}' first")  # fmt: skip
    t = read_catalogue(path)
    if args.priority:
        t = t[t.priority.astype(int) <= args.priority]
    if args.limit:
        t = t.head(args.limit)
    if args.dry_run:
        print(f"{len(t)} gauges, {t.planned_mb.astype(float).sum() / 1000:.1f} GB; nothing downloaded (--dry-run)")  # fmt: skip
        return
    result = download.run(t, args.out, args.days, args.max_gb, args.min_free_gb, args.with_seismometer, args.rate,
                          args.per_centre)  # fmt: skip
    kept = result[result.days_kept > 0]
    print(f"{len(kept)} of {len(result)} gauges kept, {result.mb.sum() / 1000:.2f} GB; see download_log.csv")  # fmt: skip


def cmd_maps(args):
    from . import figures, holdings

    folder = Path(args.out) / "figures"
    folder.mkdir(parents=True, exist_ok=True)
    held = held_table(args).dropna(subset=["lat", "lon"])
    now = held.drop_duplicates(["net", "sta", "type"])
    t = read_catalogue(args.plan or _catalogue_path(args))
    new = downloadable(t)
    if args.sds or args.gauges:
        new = new[holdings.mark(new, held_table(args)) != "held"]
    new = new.drop_duplicates(["net", "sta", "type", "start"])
    after = pd.concat([now[["net", "sta", "lat", "lon", "depth_m", "type"]], new[["net", "sta", "lat", "lon", "depth_m", "type"]]], ignore_index=True)  # fmt: skip
    figures.overview(now, f"The {len(now)} gauges of the archive now", folder / "map_now.png")  # fmt: skip
    figures.overview(after, f"The {len(after)} gauges after the download", folder / "map_after.png")  # fmt: skip
    figures.before_after(now, after, folder / "map_before_after.png")
    figures.additions(now, new, folder / "map_additions.png")
    print(f"now {len(now)}, new {len(new)}, after {len(after)} gauges -> {folder}")


def _others(args):
    from . import waves

    kinds = list(waves.LISTS) if args.kind == "both" else [args.kind]
    t = pd.concat([waves.read_list(k) for k in kinds], ignore_index=True)
    return waves.select(t, args.sources, args.stations, args.settings, ready=args.ready)


def cmd_others(args):
    from . import figures, waves

    out = Path(args.out)
    (out / "figures").mkdir(parents=True, exist_ok=True)
    t = _others(args)
    if t.empty:
        raise SystemExit("nothing in the list fits this choice")
    t.to_csv(out / "others.csv", index=False, date_format="%Y-%m-%dT%H:%M:%S")
    for kind, g in t.groupby("kind", sort=False):
        s = waves.summary(g)
        print(
            f"\n{kind}: {s.places.sum()} places, {s.sensors.sum()} sensors, {len(g)} records"
        )
        print(s.to_string(index=False))
    figures.other_sources(t, out / "figures" / "map_other_sources.png")


def cmd_fetch(args):
    from . import waves

    args.ready = True
    t = _others(args)
    if args.one_per_station:
        t = t.sort_values("start", ascending=False).drop_duplicates(["kind", "source", "station"])  # fmt: skip
    if args.limit:
        t = t.head(args.limit)
    if args.dry_run:
        print(t.groupby(["kind", "source"]).size().rename("records").to_string())
        print(f"{len(t)} records, {args.days} days each at most; nothing downloaded (--dry-run)")  # fmt: skip
        return
    log = waves.fetch(t, args.out, args.days, args.start, args.max_gb, args.min_free_gb)
    kept = log[log.verdict == "kept"]
    print(f"{len(kept)} of {len(log)} records kept, {kept.mb.sum() / 1000:.2f} GB; see fetch_log.csv")  # fmt: skip


def cmd_examples(args):
    from . import wave_figures

    folder = Path(args.out) / "figures"
    folder.mkdir(parents=True, exist_ok=True)
    wave_figures.examples(folder, args.days)
    print(f"-> {folder}")


def cmd_ppsd(args):
    from . import wave_ppsd

    wave_ppsd.run(args.out, args.days)
    print(f"-> {Path(args.out) / 'figures'}")


def main(argv=None):
    parser = argparse.ArgumentParser(prog="compy-pressure-acquire", description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)  # fmt: skip
    sub = parser.add_subparsers(dest="command", required=True)

    def add(name, function, text):
        p = sub.add_parser(name, help=text, description=text)
        p.set_defaults(function=function)
        p.add_argument("--out", required=True, help="work folder")
        p.add_argument("--catalogue", help="catalogue.csv (default: that of --out, else the one shipped with ComPy)")  # fmt: skip
        p.add_argument("--sds", help="SDS folder of the archive: its stations count as held")  # fmt: skip
        p.add_argument("--gauges", help="CSV of gauges already held (column seed_id or gauge)")  # fmt: skip
        return p

    p = add("search", cmd_search, "ask the data centres")
    p.add_argument("--centres", nargs="+", help="only these centres")
    p.add_argument("--rate", choices=("native", "light"), default="native", help="native: widest band; light: the 1-Hz channel where there is one")  # fmt: skip
    add("probe", cmd_probe, "check that the data exist (short samples)")
    p = add("plan", cmd_plan, "choose gauges and days, estimate sizes")
    p.add_argument("--days", type=float, default=14, help="days per gauge (default 14, spread over the record)")  # fmt: skip
    p.add_argument("--types", nargs="+", choices=("DPG", "APG", "Hydrophone", "Unverified"))  # fmt: skip
    p.add_argument("--networks", nargs="+")
    p.add_argument("--min-days", type=float, default=0.0, help="leave out shorter records (the atlas needs 7)")  # fmt: skip
    p.add_argument("--min-depth", type=float, help="metres")
    p = add("download", cmd_download, "fetch, test and keep the pieces that pass")
    p.add_argument("--plan", help="plan.csv (default: that of --out)")
    p.add_argument("--days", type=float, default=14)
    p.add_argument("--rate", choices=("native", "light"), default="native", help="rate of the seismometer channels")  # fmt: skip
    p.add_argument("--priority", type=int, choices=(1, 2, 3, 4), help="only priorities up to this one")  # fmt: skip
    p.add_argument("--limit", type=int, help="only the first N gauges of the plan")
    p.add_argument("--max-gb", type=float, help="stop after this many GB in this run")
    p.add_argument("--min-free-gb", type=float, default=20.0, help="stop when the disk has less free space")  # fmt: skip
    p.add_argument("--with-seismometer", action="store_true", help="also vertical and horizontals of the kept days (compliance)")  # fmt: skip
    p.add_argument("--per-centre", type=int, default=3, help="gauges at a time per centre")  # fmt: skip
    p.add_argument("--dry-run", action="store_true")
    p = add("maps", cmd_maps, "maps now and after")
    p.add_argument("--plan", help="map only the gauges of this plan.csv")
    for name, function, text in (("others", cmd_others, "list the sources outside the FDSN centres"),
                                 ("fetch", cmd_fetch, "partly download the sources outside the FDSN centres")):  # fmt: skip
        p = add(name, function, text)
        p.add_argument("--kind", choices=("seafloor", "surface", "both"), default="both" if name == "others" else "seafloor")  # fmt: skip
        p.add_argument("--sources", nargs="+", help="as in the column source, e.g. 'USGS moorings' CDIP")  # fmt: skip
        p.add_argument("--stations", nargs="+", help="column station or id")
        p.add_argument("--settings", nargs="+", choices=("deep", "slope", "shelf", "nearshore", "lagoon"))  # fmt: skip
        if name == "others":
            p.add_argument("--ready", action="store_true", help="only what 'fetch' can read")  # fmt: skip
            continue
        p.add_argument("--days", type=float, default=14)
        p.add_argument("--start", help="first day, e.g. 2023-02-01 (default: a tenth into the record)")  # fmt: skip
        p.add_argument("--one-per-station", action="store_true", help="only the latest record of each place")  # fmt: skip
        p.add_argument("--limit", type=int)
        p.add_argument("--max-gb", type=float)
        p.add_argument("--min-free-gb", type=float, default=20.0)
        p.add_argument("--dry-run", action="store_true")
    p = add("examples", cmd_examples, "plots of a few sea-surface records")
    p.add_argument("--days", type=float, default=7)
    p = add("ppsd", cmd_ppsd, "PPSD of the new coastal gauges and of the buoys at several depths")  # fmt: skip
    p.add_argument("--days", type=float, help="days per gauge (default: 7; OOI moorings 30, Ionian Sea 14, Axial 2)")  # fmt: skip
    args = parser.parse_args(argv)
    args.function(args)


if __name__ == "__main__":
    main()
