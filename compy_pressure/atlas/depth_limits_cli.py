# SPDX-License-Identifier: GPL-3.0-only
"""``compy-pressure-depth-limits``: surface wave statistics and depth-dependent pressure limits.

Subcommands
-----------
``run --config run.json [--dry-run]``
    From the atlas products of every gauge to: per-site surface estimates, surface statistics per stratum and the
    limit curves at the target depths. ``--dry-run`` reads and checks the inputs, prints what would be done and
    writes nothing.
``synthetic --out DIR [--figures-dir DIR]``
    The whole chain on synthetic gauges (inputs written to ``DIR/inputs``), and the two demonstration figures.
``formulas --config run.json --out DIR [--no-figures] [--install-defaults]`` (or ``formulas --synthetic --out DIR``)
    Peterson-style coefficient tables (``P = A + B log10 T``) of the deep, shallow and depth-dependent limits, the
    check of the explicit wavenumber, the floor regression on depth and the figures
    (:mod:`compy_pressure.atlas.depth_limits_formulas`).

Inputs (paths in the ``inputs`` section of the settings; contract to be met by an adapter from the atlas build)
-------------------------------------------------------------------------------------------------------------
``gauges_csv``   one row per gauge (or gauge-season): ``gauge``, ``depth_m``, ``lat``, ``lon``, ``type`` (APG, DPG,
                 Hydrophone), ``record_days``; optional ``brand``, ``fs``, ``f_lo_hz``, ``f_hi_hz``,
                 ``spectrum_group``, ``swell_bump``, ``season``, ``basin``.
``spectra_npz``  ``periods_s`` (n_periods,), ``level_db`` (n_gauges, n_periods; dB re 1 Pa^2/Hz, NaN outside the
                 usable band), ``gauge`` (n_gauges,); optional ``own_floor_db`` (for ``validity.floor = "own"``).
``floors_csv``   ``period_s`` and one column per sensor type (dB re 1 Pa^2/Hz), on the same periods.
``static_limits_csv`` (optional) ``period_s`` and one column per static limit, drawn on the limit figures.

Outputs in ``output_dir``: ``site_surface.npz`` (elevation PSD per gauge, masks), ``site_summary.csv``,
``surface_statistics.csv``, ``limits.csv`` (long: sensor type, surface percentile, depth, period),
``settings.json`` and ``figures/``.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from . import depth_limits as dl

REQUIRED_GAUGE_COLUMNS = ("gauge", "depth_m", "lat", "lon", "type", "record_days")
REAL_NOTE = (
    "Limit = rule(surface percentile propagated down by linear free-wave theory, floor); surface statistics "
    "per limits.statistics (depth-matched or pooled); beyond the last period with a statistic the wave term is "
    "tapered (limits.taper_decades); outside the bands the limit is the floor alone."
)


# ------------------------------------------------------------------------------------------- inputs
def read_inputs(cfg) -> dict:
    """Read and check the inputs named in ``cfg["inputs"]``; raises with a clear message on any mismatch."""
    inp = cfg.get("inputs") or {}
    for key in ("gauges_csv", "spectra_npz", "floors_csv"):
        if not inp.get(key):
            raise ValueError(f"inputs.{key} is not set in the settings")
        if not Path(inp[key]).exists():
            raise FileNotFoundError(f"inputs.{key}: {inp[key]} does not exist")
    gauges = pd.read_csv(inp["gauges_csv"], dtype={"gauge": str})
    missing = [c for c in REQUIRED_GAUGE_COLUMNS if c not in gauges]
    if missing:
        raise ValueError(f"{inp['gauges_csv']}: missing columns {missing}")
    with np.load(inp["spectra_npz"], allow_pickle=False) as z:
        spectra = {k: z[k] for k in z.files}
    for k in ("periods_s", "level_db", "gauge"):
        if k not in spectra:
            raise ValueError(f"{inp['spectra_npz']}: no array {k!r}")
    periods = spectra["periods_s"].astype(float)
    if spectra["level_db"].shape != (spectra["gauge"].size, periods.size):
        raise ValueError("level_db must be (n_gauges, n_periods)")
    order = {g: i for i, g in enumerate(spectra["gauge"].astype(str))}
    absent = sorted(set(gauges.gauge) - set(order))
    if absent:
        raise ValueError(
            f"{len(absent)} gauges of the table have no spectrum, e.g. {absent[:5]}"
        )
    floors = pd.read_csv(inp["floors_csv"])
    if "period_s" not in floors or not np.allclose(
        floors.period_s.to_numpy(), periods, rtol=1e-6
    ):
        raise ValueError(
            f"{inp['floors_csv']}: period_s must equal the periods of the spectra"
        )
    types = sorted(set(gauges.type))
    no_floor = [t for t in types if t not in floors]
    if cfg["validity"]["floor"] == "sensor_type" and no_floor:
        raise ValueError(f"{inp['floors_csv']}: no floor for sensor types {no_floor}")
    static = None
    if inp.get("static_limits_csv"):
        static = pd.read_csv(inp["static_limits_csv"])
        if not np.allclose(static.period_s.to_numpy(), periods, rtol=1e-6):
            raise ValueError(
                "static_limits_csv: period_s must equal the periods of the spectra"
            )
    idx = np.array([order[g] for g in gauges.gauge])
    return dict(gauges=gauges.reset_index(drop=True), periods=periods, level_db=spectra["level_db"][idx],
                own_floor_db=spectra["own_floor_db"][idx] if "own_floor_db" in spectra else None,
                floors={t: floors[t].to_numpy(float) for t in floors if t != "period_s"}, static=static)  # fmt: skip


# ------------------------------------------------------------------------------------------- run
def run(cfg, out_dir, dry_run: bool = False, make_figures: bool = True) -> dict:
    """The whole chain; returns the tables (and writes them unless ``dry_run``)."""
    data = read_inputs(cfg)
    g, p = data["gauges"], data["periods"]
    swell_flags = dl.swell_detected(g, cfg)
    if dry_run:
        print(f"dry run: {len(g)} gauges ({g.type.value_counts().to_dict()}), {p.size} periods "
              f"{p.min():g}-{p.max():g} s, {int(swell_flags.sum())} with swell, short records "
              f"(<{cfg['statistics']['short_record_days']:g} d): {int((g.record_days < cfg['statistics']['short_record_days']).sum())}; "
              f"floors {sorted(data['floors'])}; rule {cfg['limits']['rule']}; nothing written")  # fmt: skip
        return {}
    eta = np.full((len(g), p.size), np.nan)
    valid = np.zeros((len(g), p.size), dtype=bool)
    reasons = np.empty((len(g), p.size), dtype=object)
    rows = []
    for i, row in g.iterrows():
        band = dl.instrument_band_s(brand=row.get("brand"), sensor_type=row.type, f_lo_hz=row.get("f_lo_hz"),
                                    f_hi_hz=row.get("f_hi_hz"), fs_hz=row.get("fs"), settings=cfg)  # fmt: skip
        own = None if data["own_floor_db"] is None else data["own_floor_db"][i]
        floor = dl.floor_for_gauge(row.type, data["floors"], own, cfg)
        est = dl.site_surface_estimate(p, data["level_db"][i], floor, float(row.depth_m),
                                       swell_detected=bool(swell_flags[i]), usable_band_s=band, gauge=row.gauge,
                                       settings=cfg, meta=dict(type=row.type, record_days=float(row.record_days)))  # fmt: skip
        eta[i], valid[i], reasons[i] = (
            est.elevation_psd_m2_hz,
            est.valid,
            est.mask.reason(),
        )
        rows.append(
            dict(
                est.summary(), usable_min_period_s=band[0], usable_max_period_s=band[1]
            )
        )
    summary = pd.DataFrame(rows)
    excluded = dict(cfg["statistics"].get("exclude_gauges") or {})
    unknown = sorted(set(excluded) - set(g.gauge))
    if unknown:
        raise ValueError(
            f"statistics.exclude_gauges: not in the gauge table: {unknown}"
        )
    drop = g.gauge.isin(list(excluded)).to_numpy()
    summary["excluded_reason"] = [excluded.get(x, "") for x in g.gauge]
    table = dl.add_strata(g, cfg)
    stats = dl.surface_statistics(
        p, np.where(drop[:, None], np.nan, eta), table, settings=cfg
    )
    all_rows = stats[stats.stratum == "all"].reset_index(drop=True)
    limits = []
    for typ, floor in sorted(data["floors"].items()):
        for q in cfg["limits"]["surface_percentiles"]:
            surf, used = dl.target_surface(
                stats, cfg["limits"]["target_depths_m"], q, settings=cfg
            )
            res = dl.depth_limits(
                p,
                surf,
                dl.db_to_psd(floor),
                cfg["limits"]["target_depths_m"],
                settings=cfg,
            )
            t = dl.limits_table(res).assign(sensor_type=typ, surface_percentile=q)
            t["statistics_from"] = t.depth_m.map(dict(zip(res["depths_m"], used)))
            limits.append(t)
    limits = pd.concat(limits, ignore_index=True)
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(out / "site_surface.npz", periods_s=p, gauge=g.gauge.to_numpy(str),
                        elevation_psd_m2_hz=eta, valid=valid, reason=reasons.astype(str))  # fmt: skip
    summary.to_csv(out / "site_summary.csv", index=False)
    stats.to_csv(out / "surface_statistics.csv", index=False)
    limits.to_csv(out / "limits.csv", index=False)
    (out / "settings.json").write_text(json.dumps(cfg, indent=2, default=str))
    if make_figures:
        from . import depth_limits_figures as dfig
        from . import figures

        fdir = out / "figures"
        fdir.mkdir(exist_ok=True)
        placeholders = None
        if data["static"] is not None:
            placeholders = {
                c: data["static"][c].to_numpy(float)
                for c in data["static"]
                if c != "period_s"
            }
        for typ, floor in sorted(data["floors"].items()):
            fig = dfig.figure_depth_limits(p, all_rows, floor, cfg["limits"]["target_depths_m"], cfg,
                                           placeholders=placeholders, n_sites=int((valid.any(axis=1) & ~drop).sum()),
                                           n_total=len(g), title=f"Surface climate, floor of {typ}",
                                           stats=stats, floor_label=f"floor ({typ})", note=REAL_NOTE)  # fmt: skip
            figures.save(fig, fdir / f"depth_limits_{typ}.png")
    print(
        f"{len(g)} gauges, {int(valid.any(axis=1).sum())} with a valid surface estimate, "
        f"{int((valid.any(axis=1) & drop).sum())} of them left out of the statistics; written {out}"
    )
    return dict(summary=summary, statistics=stats, limits=limits)


# ------------------------------------------------------------------------------------------- synthetic
def synthetic_surface_psd(
    periods_s, hs_m=2.0, tp_s=12.0, ig_m2_hz=1e-3, ig_corners_hz=(0.004, 0.03)
):
    """SYNTHETIC surface elevation PSD (m^2/Hz): Pierson-Moskowitz swell (Hs, Tp) plus a band-limited IG plateau.

    Pierson-Moskowitz: ``S(f) = 5/16 Hs^2 fp^4 f^-5 exp(-5/4 (fp/f)^4)``. IG: ``ig_m2_hz`` between the two corner
    frequencies with fourth-order roll-offs. For tests and figures only; not a climatology.
    """
    f = 1.0 / np.asarray(periods_s, float)
    fp = 1.0 / tp_s
    pm = (5.0 / 16.0) * hs_m**2 * fp**4 * f**-5 * np.exp(-1.25 * (fp / f) ** 4)
    lo, hi = ig_corners_hz
    return pm + ig_m2_hz / (1 + (f / hi) ** 4) / (1 + (lo / f) ** 4)


def synthetic_floor_db(periods_s, sensor_type="DPG"):
    """SYNTHETIC instrument / microseism floor (dB re 1 Pa^2/Hz): microseism peaks at 5 and 14 s, a red long-period
    instrument term that depends on the sensor type. For tests and figures only."""
    t = np.asarray(periods_s, float)
    red = {"DPG": 0.05, "APG": 0.5, "Hydrophone": 0.2}[sensor_type]
    psd = (1e4 * np.exp(-0.5 * (np.log(t / 5.0) / 0.35) ** 2) + 30 * np.exp(-0.5 * (np.log(t / 14.0) / 0.25) ** 2)
           + red * (t / 30.0) ** 2 + 0.03)  # fmt: skip
    return dl.psd_to_db(psd)


def synthetic_inputs(
    directory, n_sites=80, seed=20261209, periods_s=None, settings=None
) -> dict:
    """Write SYNTHETIC gauges.csv, spectra.npz, floors.csv and static_limits_placeholder.csv; return their paths."""
    from . import swell

    cfg = settings or dl.DEFAULTS
    ph = cfg["physics"]
    rng = np.random.default_rng(seed)
    p = (
        np.geomspace(2.0, 1000.0, 120)
        if periods_s is None
        else np.asarray(periods_s, float)
    )
    d = Path(directory)
    d.mkdir(parents=True, exist_ok=True)
    depth = np.exp(rng.uniform(np.log(30.0), np.log(5000.0), n_sites))
    types = rng.choice(["DPG", "APG", "Hydrophone"], n_sites, p=[0.45, 0.2, 0.35])
    hs = np.exp(rng.normal(np.log(2.0), 0.4, n_sites))
    tp = rng.uniform(9.0, 15.0, n_sites)
    ig = 2.5e-4 * hs**2 * np.exp(rng.normal(0.0, 0.5, n_sites))
    lat = rng.uniform(-60, 60, n_sites)
    lon = rng.uniform(-180, 180, n_sites)
    floors = {t: synthetic_floor_db(p, t) for t in ("DPG", "APG", "Hydrophone")}
    level = np.empty((n_sites, p.size))
    for i in range(n_sites):
        wave = dl.surface_to_seafloor(p, synthetic_surface_psd(p, hs[i], tp[i], ig[i]), depth[i],
                                      density=ph["water_density_kg_m3"], gravity=ph["gravity_m_s2"])  # fmt: skip
        noise = rng.normal(0.0, 0.3, p.size)  # dB scatter of a median spectrum
        level[i] = dl.psd_to_db(wave + dl.db_to_psd(floors[types[i]])) + noise
    bump = swell.swell_bump_table(p, level, depth).bump.to_numpy()
    gauges = pd.DataFrame(dict(gauge=[f"SYN{i:03d}" for i in range(n_sites)], depth_m=depth.round(1), lat=lat,
                               lon=lon, type=types, record_days=rng.choice([2.0, 6.0, 30.0, 120.0, 365.0], n_sites),
                               swell_bump=bump, fs=np.where(types == "APG", 1.0, 100.0)))  # fmt: skip
    paths = dict(gauges_csv=str(d / "gauges.csv"), spectra_npz=str(d / "spectra.npz"),
                 floors_csv=str(d / "floors.csv"), static_limits_csv=str(d / "static_limits_placeholder.csv"))  # fmt: skip
    gauges.to_csv(paths["gauges_csv"], index=False)
    np.savez_compressed(
        paths["spectra_npz"],
        periods_s=p,
        level_db=level,
        gauge=gauges.gauge.to_numpy(str),
    )
    pd.DataFrame(dict(period_s=p, **floors)).to_csv(paths["floors_csv"], index=False)
    pd.DataFrame({"period_s": p, **placeholder_static_limits(p)}).to_csv(
        paths["static_limits_csv"], index=False
    )
    return paths


def placeholder_static_limits(periods_s) -> dict:
    """Two PLACEHOLDER curves standing for the static deep (> 1000 m) and shallow (< 500 m) limits of BRUIT-FM.

    They are made up (the synthetic DPG floor raised by 6 dB, and that curve with a swell hump) only to show where the
    real limits will be drawn; the real curves come from the local BRUIT-FM files (TOMORROW.md).
    """
    base = synthetic_floor_db(periods_s, "DPG") + 6.0
    t = np.asarray(periods_s, float)
    shallow = dl.psd_to_db(
        dl.db_to_psd(base)
        + 3e4 * np.exp(-0.5 * (np.log(t / 12.0) / 0.3) ** 2)
        + 30 * (t / 100.0)
    )
    return {
        "PLACEHOLDER static deep (>1000 m)": base,
        "PLACEHOLDER static shallow (<500 m)": shallow,
    }


def synthetic(out_dir, figures_dir=None, settings=None) -> dict:
    """Run the chain on synthetic inputs and draw the two demonstration figures."""
    from . import depth_limits_figures as dfig
    from . import figures

    cfg = dl.load_settings() if settings is None else settings
    out = Path(out_dir)
    paths = synthetic_inputs(out / "inputs", settings=cfg)
    cfg = dl._merge(cfg, {"inputs": paths})
    res = run(cfg, out / "results", make_figures=True)
    fdir = Path(figures_dir) if figures_dir else out / "figures"
    fdir.mkdir(parents=True, exist_ok=True)
    p = np.geomspace(2.0, 1000.0, 400)
    fig, errors = dfig.figure_round_trip(p, synthetic_surface_psd(p), [50, 200, 1000, 4000],
                                         synthetic_floor_db(p, "DPG"), cfg)  # fmt: skip
    figures.save(fig, fdir / "fig1_synthetic_round_trip.png")
    data = read_inputs(cfg)
    stats = res["statistics"]
    all_rows = stats[stats.stratum == "all"].reset_index(drop=True)
    placeholders = {
        c: data["static"][c].to_numpy(float) for c in data["static"] if c != "period_s"
    }
    fig = dfig.figure_depth_limits(data["periods"], all_rows, data["floors"]["DPG"], cfg["limits"]["target_depths_m"],
                                   cfg, placeholders=placeholders, n_sites=int((res["summary"].n_valid > 0).sum()),
                                   n_total=len(data["gauges"]), title="Synthetic wave climate, DPG floor")  # fmt: skip
    figures.save(fig, fdir / "fig2_synthetic_depth_limits.png")
    print(
        f"round-trip max |error| in the valid band per depth (dB): {[round(e, 3) for e in errors]}"
    )
    return dict(res, round_trip_errors_db=errors, figures=[str(fdir / "fig1_synthetic_round_trip.png"),
                                                            str(fdir / "fig2_synthetic_depth_limits.png")])  # fmt: skip


def main(argv=None):
    ap = argparse.ArgumentParser(
        prog="compy-pressure-depth-limits", description=__doc__.split("\n\n")[0]
    )
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser(
        "run", help="surface statistics and depth limits from atlas products"
    )
    r.add_argument(
        "--config",
        required=True,
        help="JSON/YAML settings with an 'inputs' section and 'output_dir'",
    )
    r.add_argument("--out", help="output directory (overrides output_dir)")
    r.add_argument("--dry-run", action="store_true")
    r.add_argument("--no-figures", action="store_true")
    s = sub.add_parser(
        "synthetic",
        help="the whole chain on synthetic gauges, and the demonstration figures",
    )
    s.add_argument("--out", required=True)
    s.add_argument("--figures-dir")
    s.add_argument("--config", help="settings overriding the defaults")
    i = sub.add_parser(
        "inputs",
        help="gauges, spectra, floors and static limits from a rule-V atlas and native files",
    )
    i.add_argument(
        "--atlas-tables",
        required=True,
        help="atlas tables folder (population.csv, settings.json, screen_days.csv)",
    )
    i.add_argument(
        "--native", required=True, help="folder of native spectra, <NET>/<seed>.npz"
    )
    i.add_argument(
        "--groups", help="CSV of spectrum groups (seed_id, group) to add to gauges.csv"
    )
    i.add_argument("--out", required=True)
    i.add_argument(
        "--min-gauges",
        type=int,
        default=8,
        help="gauges per period for a station-balanced curve",
    )
    i.add_argument(
        "--check-npz",
        help="density_rule_V.npz of the deck, to check the all-gauge model against",
    )
    c = sub.add_parser(
        "checks",
        help="roll-off, outliers, coverage, Hs and limits against the static limits of a run",
    )
    c.add_argument("run_dir", help="output folder of 'run'")
    c.add_argument("--inputs", required=True, help="folder written by 'inputs'")
    c.add_argument("--native", help="folder of native spectra (for the roll-off table)")
    c.add_argument("--figures-dir", help="write the report figures here")
    i.add_argument(
        "--shallow-max-m",
        type=float,
        help="also write the static set of gauges shallower than this",
    )
    i.add_argument(
        "--deep-min-m",
        type=float,
        help="also write the static set of gauges deeper than this",
    )
    i.add_argument("--percentiles", type=float, nargs="+", default=(5, 50, 95),
                   help="percentiles of the static sets (5, 50 and 95 are always written)")  # fmt: skip
    f = sub.add_parser(
        "formulas",
        help="Peterson-style coefficient tables of the deep, shallow and depth-dependent limits",
    )
    f.add_argument(
        "--config",
        help="settings with the 'inputs' of 'run' and an optional 'formulas' section",
    )
    f.add_argument(
        "--out",
        help="output directory (default: <output_dir of the settings>/formulas)",
    )
    f.add_argument(
        "--synthetic",
        action="store_true",
        help="synthetic inputs, written to OUT/inputs",
    )
    f.add_argument("--no-figures", action="store_true")
    f.add_argument("--install-defaults", action="store_true",
                   help="copy the coefficient CSV and JSON to compy_pressure/reference_data (read by "
                        "pressure_noise_limits)")  # fmt: skip
    a = ap.parse_args(argv)
    if a.cmd == "formulas":
        from . import depth_limits_formulas as dlf

        fcfg = dlf.load_settings(a.config) if a.config else dlf.load_settings()
        out = a.out or (
            str(Path(fcfg["output_dir"]) / "formulas")
            if fcfg.get("output_dir")
            else None
        )
        if not out:
            raise SystemExit("give --out or output_dir in the settings")
        if a.synthetic:
            dlf.run_synthetic(out, fcfg, make_figures=not a.no_figures)
        else:
            dlf.run_formulas(
                fcfg,
                out,
                make_figures=not a.no_figures,
                install_defaults=a.install_defaults,
            )
        return 0
    if a.cmd == "inputs":
        from .depth_limits_inputs import build_inputs, static_ranges

        build_inputs(a.atlas_tables, a.native, a.out, groups_csv=a.groups, min_gauges=a.min_gauges,
                     check_npz=a.check_npz, progress=True, percentiles=a.percentiles,
                     static_ranges=static_ranges(a.shallow_max_m, a.deep_min_m))  # fmt: skip
        return 0
    if a.cmd == "checks":
        from .depth_limits_checks import write_checks

        tables = write_checks(
            a.run_dir, a.inputs, native_dir=a.native, figures_dir=a.figures_dir
        )
        print(f"checks written to {a.run_dir}/checks: {', '.join(tables)}")
        return 0
    cfg = dl.load_settings(a.config) if a.config else dl.load_settings()
    if a.cmd == "run":
        out = a.out or cfg.get("output_dir")
        if not out and not a.dry_run:
            raise SystemExit("give --out or output_dir in the settings")
        run(cfg, out, dry_run=a.dry_run, make_figures=not a.no_figures)
    else:
        synthetic(a.out, a.figures_dir, cfg)
    return 0


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
