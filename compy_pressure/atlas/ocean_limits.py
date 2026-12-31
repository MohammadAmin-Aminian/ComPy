# SPDX-License-Identifier: GPL-3.0-only
"""Depth-dependent pressure-noise limits, one set per ocean.

The depth set of :mod:`depth_limits_formulas` sends one sea-surface spectrum (5 and 95 % across gauges) down to any depth.
Its swell comes from Pacific gauges only. Here the swell of each ocean comes from the wave buoys of that ocean:

* below ``SWELL_MAX_S`` (18 s): 5 and 95 % across the buoys of the median spectrum of each buoy (one value per 1-degree cell,
  so that a dense network does not decide), as is done across the gauges in the global set;
* above ``INFRAGRAVITY_MIN_S`` (25 s): the spectrum of the global set, because buoys do not see infragravity waves. With the
  per-gauge spectra of a depth-limits run (``site_surface.npz``) the gauges of the ocean are used where there are enough;
* between the two: a straight line in log period (not measured);
* the floor and its law with depth: those of the global set.

``python -m compy_pressure.atlas.ocean_limits --out DIR`` writes the tables of every ocean (see ``docs/OCEAN_LIMITS.md``).
"""

from __future__ import annotations

import argparse
import copy
import datetime as dt
from pathlib import Path

import numpy as np
import pandas as pd

from . import depth_limits_formulas as dlf

OCEANS = ("Pacific", "Atlantic", "Gulf-Caribbean", "Indian")
SPECTRA_FILE = "buoy_spectra_2026-12.csv"
SWELL_MAX_S = 18.0
INFRAGRAVITY_MIN_S = 25.0
MIN_CELLS = 10
BELOW_RESOLUTION = -99.0  # dB: the median of the buoy is a zero of the provider
RESOLUTION_DB = (
    -20.0
)  # NDBC writes 0.01 m2/Hz steps: under this level only the other providers count


def ocean_of(lat, lon) -> str:
    """Ocean of a position, or ``"none"`` where no set exists (Mediterranean, Arctic, Southern Ocean).

    A coarse rule for the open sea. The Gulf of Mexico and the Caribbean are apart from the Atlantic: little swell enters.
    """
    lon = (lon + 180.0) % 360.0 - 180.0
    if lat > 66 or lat < -50 or (30 < lat < 46 and -5.6 < lon < 42):
        return "none"
    gulf = 18 <= lat <= 31 and -98.5 < lon < -81 and not (lat > 28 and lon > -82.5)
    caribbean = (
        (9 < lat <= 15 and -83.5 < lon < -61.2)
        or (15 < lat < 18.2 and -89 < lon < -61.2)
        or (18.2 <= lat < 20 and -89 < lon < -72.5)
    )
    if gulf or caribbean:
        return "Gulf-Caribbean"
    if (lat > 18 and -98.5 < lon < 20) or (lat > 8 and -61.2 <= lon < 20) or (lat <= 8 and -70 < lon < 20):  # fmt: skip
        return "Atlantic"
    if (20 <= lon < 100 and lat < 31) or (lat < -5 and 100 <= lon < 130) or (lat < -30 and 130 <= lon < 147):  # fmt: skip
        return "Indian"
    return "Pacific"


def folder(ocean: str) -> Path:
    """Folder of the shipped tables of one ocean (``coefficients=`` of :func:`depth_limits_formulas.pressure_noise_limits`)."""
    names = {o.lower(): o for o in OCEANS}
    if str(ocean).lower() not in names:
        raise ValueError(f"no limits for the ocean {ocean!r}: use one of {OCEANS}, or no ocean for the global set")  # fmt: skip
    return dlf.DEFAULT_COEFFICIENTS_DIR / "ocean_limits" / names[str(ocean).lower()]


def read_spectra(path=None) -> tuple[pd.DataFrame, np.ndarray, np.ndarray]:
    """Buoy table, periods (s) and median surface spectra (dB re 1 m2/Hz, one row per buoy) of the buoys in use."""
    t = pd.read_csv(path or dlf.DEFAULT_COEFFICIENTS_DIR / SPECTRA_FILE)
    t = t[t.use].reset_index(drop=True)
    columns = [c for c in t if c.startswith("T")]
    return t.drop(columns=columns), np.array([float(c[1:]) for c in columns]), t[columns].to_numpy(float)  # fmt: skip


def cells(table, levels):
    """Median over the buoys of each 1-degree cell."""
    key = np.floor(table.lat).astype(int).astype(str) + "/" + np.floor(table.lon).astype(int).astype(str)  # fmt: skip
    return np.array([np.median(levels[(key == k).to_numpy()], axis=0) for k in key.unique()])  # fmt: skip


def _percentile(x, q):
    return np.percentile(x, q, axis=0, method="median_unbiased")


def swell(table, levels, q=(5, 50, 95), seed=0, repeats=400):
    """Percentiles across cells (dB re 1 m2/Hz), their bootstrap standard errors, and the number of cells.

    Buoys of a coarse provider count as "low" where their median is a zero. That is right for a percentile above the
    resolution; under it the percentile is taken from the providers with fine resolution alone.
    """
    fine = (table.source != "NDBC").to_numpy()
    everything, resolved = cells(table, levels), cells(table[fine], levels[fine])
    rng = np.random.default_rng(seed)

    def one(a, b):
        full, part = _percentile(a, q), _percentile(b, q)
        return np.where(full >= RESOLUTION_DB, full, np.minimum(part, RESOLUTION_DB))

    value = one(everything, resolved)
    draws = [one(everything[rng.integers(len(everything), size=len(everything))], resolved[rng.integers(len(resolved), size=len(resolved))])
             for _ in range(repeats)]  # fmt: skip
    return value, np.std(draws, axis=0), (len(everything), len(resolved))


def join(period, periods_swell, swell_db, infragravity_db):
    """Swell under ``SWELL_MAX_S``, ``infragravity_db`` (on ``period``) from ``INFRAGRAVITY_MIN_S``, a line between."""
    x = np.log(period)
    order = np.argsort(periods_swell)
    out = np.interp(x, np.log(periods_swell[order]), swell_db[order], left=np.nan)
    good = np.isfinite(infragravity_db) & (period >= INFRAGRAVITY_MIN_S)
    x0, x1 = np.log(SWELL_MAX_S), np.log(period[good][0])
    y0 = np.interp(x0, np.log(periods_swell[order]), swell_db[order])
    middle = (x > x0) & (x < x1)
    out[middle] = y0 + (infragravity_db[good][0] - y0) * (x[middle] - x0) / (x1 - x0)
    return np.where(x >= x1, infragravity_db, out)


def gauges_infragravity(site_surface, gauges, ocean, min_sites=MIN_CELLS, excluded=()):
    """Periods and 5 / 95 % of the surface spectra of the gauges of one ocean; NaN with fewer than ``min_sites``.

    ``excluded``: gauges left out, as in the global set.
    """
    with np.load(site_surface, allow_pickle=False) as z:
        p, eta, name = z["periods_s"], z["elevation_psd_m2_hz"], z["gauge"].astype(str)
    g = pd.read_csv(gauges).drop_duplicates("gauge").set_index("gauge").loc[name]
    inside = np.array([ocean_of(a, b) == ocean for a, b in zip(g.lat, g.lon, strict=True)])  # fmt: skip
    inside &= ~np.isin(name, list(excluded))
    out = {k: np.full(len(p), np.nan) for k in dlf.KINDS}
    count = np.isfinite(eta[inside]).sum(axis=0)
    for j in np.flatnonzero(count >= min_sites):
        x = eta[inside, j]
        x = 10 * np.log10(x[np.isfinite(x) & (x > 0)])
        out["low"][j], out["high"][j] = np.percentile(x, (5, 95))
    return p, out, count


def build(ocean, spectra=None, base=None, site_surface=None, gauges=None):
    """Limits of one ocean: ``(LimitFormulas, table of the surface spectra on the periods of the fit)``."""
    base = base if isinstance(base, dlf.LimitFormulas) else dlf.load_formulas(base)
    table, periods, levels = spectra or read_spectra()
    inside = (table.ocean == ocean).to_numpy()
    value, error, n = swell(table[inside].reset_index(drop=True), levels[inside])
    if min(n) < MIN_CELLS:
        raise ValueError(f"{ocean}: {n} cells with buoys, {MIN_CELLS} are needed")
    rows = base.rows("depth", "low", "surface")
    period = np.geomspace(periods.min(), float(rows.T_end_s.max()), 300)
    fit = base.parameters["fit"]
    keep = base.coefficients
    keep = keep[~((keep.set == "depth") & (keep.term == "surface"))]
    new, curves, source = [], {"period_s": period}, {}
    left_out = [g for k in ("excluded_gauges", "surface_excluded_gauges") for g in base.parameters.get(k) or {}]  # fmt: skip
    for kind, i in (("low", 0), ("high", 2)):
        long = base.surface_db(period, kind)
        source[kind] = "global set"
        if site_surface is not None:
            p, own, count = gauges_infragravity(
                site_surface, gauges, ocean, excluded=left_out
            )
            own = np.interp(np.log(period), np.log(p), own[kind], left=np.nan, right=np.nan)  # fmt: skip
            use = np.isfinite(own) & (period >= INFRAGRAVITY_MIN_S)
            long = np.where(use, own, long)
            source[kind] = (
                f"gauges of the ocean at {int(use.sum())} of {len(period)} periods"
            )
        y = join(period, periods, value[i], long)
        f = dlf.fit_peterson(period, y, fit["tolerance_db"], max_segments=fit["max_segments"], min_points=fit["min_points"],
                             period_digits=fit["period_digits"], a_decimals=fit["a_decimals"], b_decimals=fit["b_decimals"])  # fmt: skip
        new += [dict(set="depth", kind=kind, term="surface", depth_min_m=0.0, depth_max_m=np.inf, T_start_s=r.T_start_s,
                     T_end_s=r.T_end_s, A=r.A, B=r.B, unit=dlf.ELEVATION_UNIT) for r in f.rows.itertuples()]  # fmt: skip
        curves[f"{kind}_db"] = y
        curves[f"{kind}_se_db"] = np.where(period <= SWELL_MAX_S, np.interp(np.log(period), np.log(periods[::-1]), error[i][::-1]), np.nan)  # fmt: skip
    params = copy.deepcopy(base.parameters)
    params["created"] = dt.date.today().isoformat()
    params["ocean"] = dict(name=ocean, buoys=int(inside.sum()), cells=n[0], cells_fine_resolution=n[1], swell_max_s=SWELL_MAX_S,
                           infragravity_min_s=INFRAGRAVITY_MIN_S, infragravity_from=source,
                           floor_from="global set", bridge="straight line in log period, not measured")  # fmt: skip
    coefficients = pd.concat([keep, pd.DataFrame(new)], ignore_index=True)
    return dlf.LimitFormulas(coefficients, params), pd.DataFrame(curves)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", required=True, help="folder; one sub-folder per ocean")
    ap.add_argument("--spectra", help="table of the buoys (default: the shipped one)")
    ap.add_argument("--base", help="folder of the global set (default: the shipped one)")  # fmt: skip
    ap.add_argument("--site-surface", help="run/site_surface.npz of 'compy-pressure-depth-limits formulas'")  # fmt: skip
    ap.add_argument("--gauges", help="its gauges.csv (columns gauge, lat, lon)")
    ap.add_argument("--install", action="store_true", help="write in the package, where pressure_noise_limits reads them")  # fmt: skip
    a = ap.parse_args(argv)
    if (a.site_surface is None) != (a.gauges is None):
        ap.error("--site-surface and --gauges go together")
    spectra = read_spectra(a.spectra)
    for ocean in OCEANS:
        formulas, curves = build(ocean, spectra, a.base, a.site_surface, a.gauges)
        formulas.to_files(Path(a.out) / ocean)
        curves.round(3).to_csv(Path(a.out) / ocean / "surface_spectra.csv", index=False)
        if a.install:
            target = folder(ocean)
            target.mkdir(parents=True, exist_ok=True)
            for name in (dlf.COEFFICIENTS_FILE, dlf.PARAMETERS_FILE):
                (target / name).write_bytes((Path(a.out) / ocean / name).read_bytes())
        o = formulas.parameters["ocean"]
        print(f"{ocean}: {o['buoys']} buoys in {o['cells']} cells; infragravity: {o['infragravity_from']}")  # fmt: skip
    if a.install:
        dlf._load_cached.cache_clear()


if __name__ == "__main__":
    main()
