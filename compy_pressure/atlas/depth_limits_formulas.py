# SPDX-License-Identifier: GPL-3.0-only
"""User-ready formulas of seafloor pressure-noise limits, in the form of Peterson (1993) Tables 3 and 4.

Peterson (1993) gives the NLNM and NHNM as ``P [dB] = A + B log10(T)`` with one ``(A, B)`` pair per period band. This
module gives the same kind of table for seafloor pressure gauges, for three sets of limits:

``deep``
    gauges deeper than ``depth_thresholds_m.deep_min`` (default 1000 m): static low and high limits, the
    station-balanced low and high percentiles (default 5 % and 95 %) of the window levels of those gauges.
``shallow``
    gauges shallower than ``depth_thresholds_m.shallow_max`` (default 500 m): the same.
``depth``
    a limit for any water depth ``h``, written as two terms:

    * wave term: a sea-surface elevation spectrum ``S_eta(f)`` (low and high percentiles across gauges of their
      spectra propagated up to the sea surface by :mod:`depth_limits`) sent down to ``h`` by linear wave theory,

          S_p(f, h) [Pa^2/Hz] = (rho g)^2 S_eta(f) [m^2/Hz] / cosh^2(k h),

      with an explicit approximation of the wavenumber ``k`` (Guo 2002 by default), so that a user needs no
      root finder;
    * floor term: the levels of the deep gauges where no surface wave reaches them (microseisms, instrument noise,
      the bottom of the noise notch), the deep low or high curve held at its running minimum from the secondary
      microseism peak to longer periods (:func:`depth_limits_inputs.notch_held`). It does not depend on depth unless
      the microseism-band level of the gauges does: that is tested by a regression on depth
      (:func:`floor_depth_law`) and, when significant, a linear depth law is added inside the microseism band;

    and the limit is ``max(wave, floor)`` (default) or their power sum.

Every curve (static limits, ``S_eta`` low/high, floor low/high) is fitted by straight lines in ``log10(T)``, continuous
at the breakpoints, with the fewest segments for which every point of the curve is within ``fit.tolerance_db``
(:func:`fit_peterson`). Periods where a curve is not constrained (outside the validated bands, below the floors, fewer
than ``min_sites`` gauges) are NaN and are not bridged: the table has no row there and the formula returns NaN.

Units: pressure levels in dB re 1 Pa^2/Hz, elevation levels in dB re 1 m^2/Hz, periods in s, depths in m.

The public function is :func:`pressure_noise_limits`; the files are written by :func:`run_formulas` (command
``compy-pressure-depth-limits formulas``).

References
----------
Peterson, J. (1993). Observations and modeling of seismic background noise. USGS Open-File Report 93-322.
Guo, J. (2002). Simple and explicit solution of wave dispersion equation. Coastal Engineering 45, 71-74.
Eckart, C. (1952). The propagation of gravity waves from deep to shallow water. Natl. Bur. Stand. Circ. 521, 165-173.
"""

from __future__ import annotations

import copy
import datetime as _dt
import fnmatch
import hashlib
import json
import shutil
import warnings
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd

from . import depth_limits as dl
from . import swell
from .config import _merge
from .depth_limits_inputs import notch_held

LN10 = np.log(10.0)
SETS = ("deep", "shallow", "depth")
KINDS = ("low", "high")
WAVENUMBER_METHODS = ("guo2002", "eckart1952", "exact")
FORMAT = "compy-pressure-noise-limits/1"
COEFFICIENTS_FILE = "pressure_noise_limit_coefficients.csv"
PARAMETERS_FILE = "pressure_noise_limit_parameters.json"
#: packaged coefficients, used by :func:`pressure_noise_limits` when no other table is given
DEFAULT_COEFFICIENTS_DIR = Path(__file__).resolve().parent.parent / "reference_data"
PRESSURE_UNIT = "dB re 1 Pa^2/Hz"
ELEVATION_UNIT = "dB re 1 m^2/Hz"

FORMULA_DEFAULTS: dict = {
    # Depth thresholds of the two static sets (m). The coverage and dependence analyses of the atlas use 350 and
    # 2000 m; the static limits asked for by W. Crawford use 500 and 1000 m.
    "depth_thresholds_m": {"shallow_max": 500.0, "deep_min": 1000.0},
    # Percentiles of the low and high limits: of the window levels for the static sets and the floor, of the gauges'
    # surface spectra for S_eta.
    "percentiles": {"low": 5, "high": 95},
    # "pooled": one S_eta pair for every depth; "depth_matched": one pair from the shallow gauges (sent to depths below
    # the mid-point of the two thresholds) and one from the deep gauges (sent to the other depths).
    "surface_statistics": "pooled",
    # fewer gauges with a valid surface value at a period: S_eta is NaN there (a 5 % percentile of 3 values is a min)
    "min_sites": 10,
    "wavenumber": "guo2002",  # "guo2002", "eckart1952" (explicit) or "exact" (Newton, swell.wavenumber)
    "rule": "max",  # "max" or "sum" of the wave and floor terms
    # Depth set where S_eta is NaN (not constrained) although surface waves of that period reach the depth with less
    # loss than the cosh cap (validity.max_cosh, 40 dB): "nan" (default; the waves may dominate there, the limit is
    # unknown) or "floor" (the floor alone). Where the waves cannot reach the depth the floor alone is used anyway.
    "unconstrained_waves": "nan",
    # Gauges (ids or shell patterns such as "YR.*", each with a reason) left out of the S_eta statistics only, on top
    # of statistics.exclude_gauges (which applies everywhere). Empty by default.
    "surface_exclude_gauges": {},
    "fit": {
        "tolerance_db": 1.5,  # largest misfit allowed at any point of a curve
        "max_segments": 40,  # per finite run of a curve
        "min_points": 3,  # finite runs shorter than this are dropped (reported)
        "period_digits": 3,  # significant digits of the band edges T_start, T_end
        "a_decimals": 2,
        "b_decimals": 3,
    },
    "floor": {
        # secondary microseism peak, start of the running minimum
        "notch_peak_band_s": [2.0, 10.0],
        # band of the depth regression and of the depth law
        "microseism_band_s": [2.0, 10.0],
        "min_band_fraction": 0.8,  # a gauge enters the regression with finite levels in this share of the band
        "min_valid_db": -200.0,  # levels below this are not physical (dead channel stored as -3000 dB): ignored
        "covariate": "type",  # regression adjusted for sensor type ("type") or not (None)
        "alpha": 0.05,  # two-sided test of the slope
        "min_effect_db": None,  # change over the 10-90 % depth span counted as relevant; None = fit.tolerance_db
        "depth_law": "auto",  # "auto": applied when significant and relevant; "on": always; "off": never
        "taper_decades": 0.15,  # the depth law goes to zero over this many decades outside the band
        # the depth law is used inside these percentiles of the regression depths
        "clip_percentiles": [5, 95],
    },
    # grid of the check of the explicit wavenumber against the Newton solution
    "wavenumber_check": {
        "periods_s": [0.5, 2000.0],
        "depths_m": [1.0, 11000.0],
        "n": 400,
    },
    "figure_depths_m": [100, 250, 500, 1000, 2000, 4000],
    # depth classes of the comparison of the depth set with the gauges (m)
    "figure_depth_classes_m": [0, 250, 500, 1000, 2000, 3000, 4000, 12000],
}


def load_settings(path=None, **overrides) -> dict:
    """Settings of a run: :data:`depth_limits.DEFAULTS` with a ``formulas`` section (:data:`FORMULA_DEFAULTS`).

    The JSON/YAML file may hold any section of :func:`depth_limits.load_settings` plus ``formulas``; keyword
    overrides are nested dicts, as there.
    """
    formulas = (overrides or {}).pop("formulas", None)
    cfg = dl.load_settings(path, **overrides)
    cfg["formulas"] = _merge(FORMULA_DEFAULTS, cfg.get("formulas") or {})
    if formulas:
        cfg["formulas"] = _merge(cfg["formulas"], formulas)
    check_settings(cfg["formulas"])
    return cfg


def check_settings(fs: dict) -> None:
    """Raise ``ValueError`` on an impossible ``formulas`` section."""
    th = fs["depth_thresholds_m"]
    if not 0 < float(th["shallow_max"]) <= float(th["deep_min"]):
        raise ValueError(
            "formulas.depth_thresholds_m: need 0 < shallow_max <= deep_min"
        )
    lo, hi = fs["percentiles"]["low"], fs["percentiles"]["high"]
    if not 0 < lo < hi < 100:
        raise ValueError("formulas.percentiles: need 0 < low < high < 100")
    if fs["wavenumber"] not in WAVENUMBER_METHODS:
        raise ValueError(f"formulas.wavenumber must be one of {WAVENUMBER_METHODS}")
    if fs["rule"] not in dl.RULES:
        raise ValueError(f"formulas.rule must be one of {dl.RULES}")
    if fs["surface_statistics"] not in ("pooled", "depth_matched"):
        raise ValueError(
            "formulas.surface_statistics must be 'pooled' or 'depth_matched'"
        )
    if fs["unconstrained_waves"] not in ("nan", "floor"):
        raise ValueError("formulas.unconstrained_waves must be 'nan' or 'floor'")
    if not isinstance(fs.get("surface_exclude_gauges") or {}, (dict, list, tuple)):
        raise ValueError(
            "formulas.surface_exclude_gauges must map gauge ids or patterns to reasons"
        )
    if fs["floor"]["depth_law"] not in ("auto", "on", "off"):
        raise ValueError("formulas.floor.depth_law must be 'auto', 'on' or 'off'")
    if float(fs["fit"]["tolerance_db"]) <= 0:
        raise ValueError("formulas.fit.tolerance_db must be positive")


# ------------------------------------------------------------------------------------------- wavenumber
def wavenumber_explicit(
    period_s, depth_m, gravity: float = swell.GRAVITY_M_S2, method: str = "guo2002"
):
    """Explicit approximation of the wavenumber ``k`` (rad/m) of ``omega^2 = g k tanh(k h)``.

    With ``omega = 2 pi / T`` and ``x = omega sqrt(h / g)`` (so that ``x^2 = k0 h``, ``k0 = omega^2 / g``):

    * ``"guo2002"`` (Guo, 2002): ``k h = x^2 (1 - exp(-x^(5/2)))^(-2/5)``; largest relative error about 0.75 %;
    * ``"eckart1952"`` (Eckart, 1952): ``k h = x^2 / sqrt(tanh(x^2))``; largest relative error about 5 %.

    Both tend to the exact deep-water (``k h = x^2``) and shallow-water (``k h = x``) limits. ``period_s`` and
    ``depth_m`` broadcast against each other.
    """
    period = np.asarray(period_s, dtype=float)
    depth = np.asarray(depth_m, dtype=float)
    if not np.all(np.isfinite(period) & (period > 0)):
        raise ValueError("period_s must be positive and finite")
    if not np.all(np.isfinite(depth) & (depth > 0)):
        raise ValueError("depth_m must be positive and finite")
    x = 2.0 * np.pi / period * np.sqrt(depth / gravity)
    k0h = x * x
    if method == "guo2002":
        kh = k0h * (-np.expm1(-(x**2.5))) ** -0.4
    elif method == "eckart1952":
        kh = k0h / np.sqrt(np.tanh(k0h))
    else:
        raise ValueError(f"method must be 'guo2002' or 'eckart1952', not {method!r}")
    k = kh / depth
    return float(k) if np.ndim(k) == 0 else k


def wavenumber(
    period_s, depth_m, gravity: float = swell.GRAVITY_M_S2, method: str = "guo2002"
):
    """Wavenumber (rad/m) by the explicit ``method`` or, with ``"exact"``, by :func:`swell.wavenumber` (Newton)."""
    if method == "exact":
        return swell.wavenumber(period_s, depth_m, gravity)
    return wavenumber_explicit(period_s, depth_m, gravity, method)


def log10_cosh(x) -> np.ndarray:
    """``log10(cosh(x))`` without overflow."""
    x = np.asarray(x, dtype=float)
    return (np.logaddexp(x, -x) - np.log(2.0)) / LN10


def rho_g_db(density: float, gravity: float) -> float:
    """``20 log10(rho g)``: the elevation-to-pressure gain at the surface, dB re 1 Pa^2/m^2 (80.05 dB by default)."""
    return float(20.0 * np.log10(density * gravity))


def transfer_db(
    period_s, depth_m, *, density: float, gravity: float, method: str = "guo2002"
) -> np.ndarray:
    """``10 log10((rho g)^2 / cosh^2(k h))``, dB re 1 Pa^2/m^2: add it to ``S_eta`` (dB re 1 m^2/Hz) to get ``S_p``."""
    p = np.asarray(period_s, dtype=float)
    h = np.asarray(depth_m, dtype=float)
    kh = wavenumber(p, h, gravity, method) * h
    return rho_g_db(density, gravity) - 20.0 * log10_cosh(kh)


def wavenumber_check(
    periods_s, depths_m, *, gravity: float = swell.GRAVITY_M_S2, max_cosh: float = 100.0
):
    """Error of the explicit wavenumbers against the Newton solution on a ``periods x depths`` grid.

    Returns ``(summary, grids)``. ``summary[method]`` gives the largest relative error of ``k`` (%), the largest
    error of the transfer ``20 log10 cosh(k h)`` (dB) on the whole grid and where ``cosh(k h) <= max_cosh`` (the
    range in which waves are propagated, 40 dB by default), and the ``k h`` and grid point where each largest error
    is met. ``grids`` holds ``periods_s``, ``depths_m``, ``kh_exact`` and, per method, ``rel_error`` and ``db_error``
    (shape ``(n_depths, n_periods)``).
    """
    p = np.asarray(periods_s, dtype=float)
    d = np.asarray(depths_m, dtype=float)
    pp, dd = np.meshgrid(p, d)
    k_exact = swell.wavenumber(pp, dd, gravity)
    kh_exact = k_exact * dd
    cap = log10_cosh(kh_exact) <= np.log10(max_cosh)
    grids = dict(periods_s=p, depths_m=d, kh_exact=kh_exact)
    summary = {}
    for method in ("guo2002", "eckart1952"):
        k = wavenumber_explicit(pp, dd, gravity, method)
        rel = (k - k_exact) / k_exact
        err_db = 20.0 * (log10_cosh(k * dd) - log10_cosh(kh_exact))
        grids[method] = dict(rel_error=rel, db_error=err_db)
        i = np.unravel_index(np.argmax(np.abs(rel)), rel.shape)
        j = np.unravel_index(np.argmax(np.abs(err_db)), err_db.shape)
        capped = np.where(cap, np.abs(err_db), -np.inf)
        c = np.unravel_index(np.argmax(capped), capped.shape)
        summary[method] = dict(
            max_rel_error_percent=float(100 * np.abs(rel[i])),
            at_kh=float(kh_exact[i]),
            at_period_s=float(pp[i]),
            at_depth_m=float(dd[i]),
            max_transfer_error_db=float(np.abs(err_db[j])),
            transfer_error_at_kh=float(kh_exact[j]),
            max_transfer_error_db_within_cap=float(capped[c]),
            transfer_error_within_cap_at_kh=float(kh_exact[c]),
            transfer_error_within_cap_at_period_s=float(pp[c]),
            transfer_error_within_cap_at_depth_m=float(dd[c]),
        )
    summary["grid"] = dict(periods_s=[float(p.min()), float(p.max()), int(p.size)],
                           depths_m=[float(d.min()), float(d.max()), int(d.size)], max_cosh=float(max_cosh))  # fmt: skip
    return summary, grids


# ------------------------------------------------------------------------------------------- Peterson fit
@dataclass
class PetersonFit:
    """Straight lines in ``log10(T)`` fitted to one curve.

    ``rows`` has one row per band: ``T_start_s``, ``T_end_s``, ``A`` and ``B`` (``P = A + B log10(T)``, P in the
    unit of the curve), ``run`` (index of the finite run of the curve). ``max_misfit_db`` and ``rms_db`` are those
    of the rounded table against the curve at its finite points; ``dropped_periods_s`` lists the finite points of
    runs too short to fit.
    """

    rows: pd.DataFrame
    max_misfit_db: float
    rms_db: float
    n_points: int
    dropped_periods_s: list = field(default_factory=list)

    @property
    def segments(self) -> int:
        return len(self.rows)


def finite_runs(values, min_points: int = 1) -> list[np.ndarray]:
    """Index arrays of the runs of consecutive finite values; runs shorter than ``min_points`` are left out."""
    ok = np.isfinite(np.asarray(values, dtype=float))
    runs, start = [], None
    for i, good in enumerate(np.append(ok, False)):
        if good and start is None:
            start = i
        elif not good and start is not None:
            if i - start >= min_points:
                runs.append(np.arange(start, i))
            start = None
    return runs


def _round_sig(x: float, digits: int, how: str = "nearest") -> float:
    """``x`` (> 0) to ``digits`` significant digits, rounded to nearest, down (``"floor"``) or up (``"ceil"``)."""
    if not (np.isfinite(x) and x > 0):
        raise ValueError("band edges must be positive and finite")
    e = int(np.floor(np.log10(x))) - digits + 1
    scaled = np.round(x / 10.0**e, 9)
    f = {"nearest": np.round, "floor": np.floor, "ceil": np.ceil}[how]
    return float(f"{float(f(scaled)) * 10.0**e:.{digits}g}")


def _continuous_fit_at(x, v, knots_x):
    """Least-squares levels at given knot positions of a continuous piecewise-linear curve (as models._continuous_fit)."""
    kx = np.asarray(knots_x, dtype=float)
    basis = np.empty((len(x), len(kx)))
    for c in range(len(kx)):
        e = np.zeros(len(kx))
        e[c] = 1.0
        basis[:, c] = np.interp(x, kx, e)
    levels, *_ = np.linalg.lstsq(basis, v, rcond=None)
    return levels


def _segment_costs(x, v) -> np.ndarray:
    """``cost[i, j]``: residual sum of squares of the least-squares line through points ``i..j`` (inf if j <= i)."""
    n = len(x)
    c = [
        np.concatenate([[0.0], np.cumsum(a)])
        for a in (np.ones(n), x, v, x * x, x * v, v * v)
    ]
    i, j = np.meshgrid(np.arange(n), np.arange(n), indexing="ij")
    m, sx, sy, sxx, sxy, syy = (s[j + 1] - s[i] for s in c)
    with np.errstate(invalid="ignore", divide="ignore"):
        den = m * sxx - sx**2
        b = np.where(den > 0, (m * sxy - sx * sy) / np.where(den > 0, den, 1.0), 0.0)
        a = (sy - b * sx) / np.where(m > 0, m, 1.0)
        cost = np.maximum(syy - a * sy - b * sxy, 0.0)
    return np.where(j > i, cost, np.inf)


def _dp_tables(cost: np.ndarray, kmax: int):
    """Dynamic programme of disjoint segments of at least two points: least cost and argument per (k, last point)."""
    n = cost.shape[0]
    best = np.full((kmax + 1, n), np.inf)
    arg = np.zeros((kmax + 1, n), dtype=int)
    best[1] = cost[0]
    for q in range(2, kmax + 1):
        for j in range(1, n):
            trial = best[q - 1][:j] + cost[1 : j + 1, j]
            s = int(np.argmin(trial))
            best[q, j], arg[q, j] = trial[s], s + 1
    return best, arg


def _backtrack(best, arg, k: int) -> list[int] | None:
    """Start indices of the ``k`` segments of least total cost, or None if ``k`` segments cannot be made."""
    n = best.shape[1]
    if not np.isfinite(best[k, n - 1]):
        return None
    starts, j = [], n - 1
    for q in range(k, 1, -1):
        j = arg[q, j]
        starts.append(int(j))
        j -= 1
    return sorted(starts)


def _table_from_knots(kx, levels, a_decimals, b_decimals):
    b = np.diff(levels) / np.diff(kx)
    a = levels[:-1] - b * kx[:-1]
    return np.round(a, a_decimals), np.round(b, b_decimals)


def _evaluate_rows(t_start, t_end, a, b, periods_s) -> np.ndarray:
    p = np.asarray(periods_s, dtype=float)
    out = np.full(p.shape, np.nan)
    with np.errstate(invalid="ignore", divide="ignore"):
        x = np.log10(np.where(p > 0, p, np.nan))
    for ts, te, aa, bb in zip(t_start, t_end, a, b):
        inside = (p >= ts) & (p <= te) & np.isnan(out)
        out = np.where(inside, aa + bb * x, out)
    return out


def _max_err(x, v, knots) -> float:
    kx = x[knots]
    return float(np.max(np.abs(np.interp(x, kx, _continuous_fit_at(x, v, kx)) - v)))


def _intersection_knots(x, v, starts):
    """Knots at the crossings of the least-squares lines of neighbouring disjoint segments (kinks between samples).

    A crossing farther than one sample outside the gap between the two segments falls back to the gap's middle.
    """
    bounds = [0] + list(starts) + [len(x)]
    lines = []
    for a, b in zip(bounds[:-1], bounds[1:]):
        slope, icpt = np.polyfit(x[a:b], v[a:b], 1)
        lines.append((icpt, slope))
    knots = [x[0]]
    for j, s in enumerate(starts):
        (a1, b1), (a2, b2) = lines[j], lines[j + 1]
        lo, hi = x[max(s - 2, 0)], x[min(s + 1, len(x) - 1)]
        xc = (a2 - a1) / (b1 - b2) if abs(b1 - b2) > 1e-12 else np.nan
        knots.append(
            xc if np.isfinite(xc) and lo <= xc <= hi else 0.5 * (x[s - 1] + x[s])
        )
    knots.append(x[-1])
    return np.asarray(knots)


def _rounded_table(periods, v, inner_s, first, last, digits, a_dec, b_dec):
    """Table with band edges rounded to ``digits`` (inner nearest, outer outwards); returns (edges, a, b, error)."""
    inner = [_round_sig(t, digits) for t in inner_s]
    edges = np.unique(np.clip([first] + inner + [last], first, last))
    levels = _continuous_fit_at(np.log10(periods), v, np.log10(edges))
    a, b = _table_from_knots(np.log10(edges), levels, a_dec, b_dec)
    err = float(
        np.max(np.abs(_evaluate_rows(edges[:-1], edges[1:], a, b, periods) - v))
    )
    return edges, a, b, (err if np.isfinite(err) else np.inf)


def _refine(periods, v, inner_s, tol, max_segments, args):
    """Insert knots at the worst point until the rounded table is within ``tol``, then drop knots it does not need.

    Each insertion tries the worst sample and its two neighbours (a step between two samples needs a knot on each
    side); each pruning pass drops the knot whose removal leaves the smallest misfit, while it stays within ``tol``.
    Returns the rounded table ``(edges, a, b, error)``.
    """
    n = len(periods)
    inner = sorted(set(float(t) for t in inner_s))
    fit = _rounded_table(periods, v, inner, *args)
    while fit[3] > tol and len(fit[0]) - 1 < max_segments:
        err = np.abs(
            _evaluate_rows(fit[0][:-1], fit[0][1:], fit[1], fit[2], periods) - v
        )
        i = int(np.nanargmax(np.where(np.isfinite(err), err, np.inf)))
        trials = []
        for j in (i - 1, i, i + 1):
            if 0 < j < n - 1:
                t = sorted(set(inner) | {float(periods[j])})
                f = _rounded_table(periods, v, t, *args)
                if len(f[0]) > len(
                    fit[0]
                ):  # the new knot did not round onto an existing edge
                    trials.append((f[3], t, f))
        if not trials:
            break
        _, inner, fit = min(trials, key=lambda c: c[0])
    while fit[3] <= tol and inner:
        drops = []
        for q in range(len(inner)):
            t = inner[:q] + inner[q + 1 :]
            f = _rounded_table(periods, v, t, *args)
            if f[3] <= tol:
                drops.append((f[3], t, f))
        if not drops:
            break
        _, inner, fit = min(drops, key=lambda c: c[0])
    return fit


def _fit_run(periods, v, tol, max_segments, digits, a_dec, b_dec):
    """Fewest continuous segments within ``tol`` at every point, after rounding; returns (edges_s, a, b, error).

    Breakpoints of least squared misfit (dynamic programme) for ``k = 1, 2, ...``; where those miss ``tol`` (a step
    between two samples carries little squared misfit), the tables are refined at their worst points
    (:func:`_refine`). The table within ``tol`` with the fewest segments is kept, else the one of least misfit.
    """
    periods = np.asarray(periods, dtype=float)
    x = np.log10(periods)
    n = len(x)
    kmax = max(1, min(max_segments, n - 1))
    best_dp, arg = _dp_tables(_segment_costs(x, v), kmax)
    args = (
        _round_sig(periods[0], digits, "floor"),
        _round_sig(periods[-1], digits, "ceil"),
        digits,
        a_dec,
        b_dec,
    )

    def better(f, g):  # is table f better than table g?
        if g is None:
            return True
        fok, gok = f[3] <= tol, g[3] <= tol
        if fok != gok:
            return fok
        if fok:
            return (len(f[0]), f[3]) < (len(g[0]), g[3])
        return f[3] < g[3]

    best, starts_by_k = None, {}
    for k in range(1, kmax + 1):
        starts = _backtrack(best_dp, arg, k)
        if starts is None:
            break
        candidates = []
        # (1) knots on samples: the first sample of each segment, moved by one sample where that helps
        knots = sorted({0, n - 1} | {s for s in starts if 0 < s < n - 1})
        err = _max_err(x, v, knots)
        for q in range(1, len(knots) - 1):
            for step in (-1, 1):
                trial = knots[:q] + [knots[q] + step] + knots[q + 1 :]
                if not all(b > a for a, b in zip(trial[:-1], trial[1:])):
                    continue
                e = _max_err(x, v, trial)
                if e < err:
                    knots, err = trial, e
        candidates.append(periods[knots[1:-1]])
        # (2) knots where the lines of neighbouring segments cross (a kink between two samples)
        if starts:
            candidates.append(10 ** _intersection_knots(x, v, starts)[1:-1])
        starts_by_k[k] = candidates
        for inner in candidates:
            fit = _rounded_table(periods, v, inner, *args)
            if better(fit, best):
                best = fit
        if best[3] <= tol:
            break
    # refinement from a few of the least-squares tables (and pruning of the best one): fewer segments, or within tol
    found = len(best[0]) - 1
    seeds = [
        k for k in (1, 2, 3, 4, 6, 8, 11, 16, 22, 30) if k in starts_by_k and k <= found
    ]
    for k in seeds + [max(starts_by_k)]:
        for inner in starts_by_k[k]:
            fit = _refine(periods, v, inner, tol, max_segments, args)
            if better(fit, best):
                best = fit
    return best


def fit_peterson(periods_s, level_db, tolerance_db: float = 1.5, *, max_segments: int = 40, min_points: int = 3,
                 period_digits: int = 3, a_decimals: int = 2, b_decimals: int = 3) -> PetersonFit:  # fmt: skip
    """Peterson table of one curve: continuous straight lines in ``log10(T)`` within ``tolerance_db`` everywhere.

    Each run of consecutive finite values is fitted on its own (NaN gaps are never bridged). For ``k = 1, 2, ...``
    segments, the breakpoints of least squared misfit are found by dynamic programming over the sample periods (as
    :func:`models.fit_piecewise`), the levels at the breakpoints by least squares under continuity; the first ``k``
    whose **rounded** table (band edges to ``period_digits`` significant digits, the outer ones rounded outwards, A and
    B to ``a_decimals`` and ``b_decimals``) is within ``tolerance_db`` of every point is kept. If ``max_segments`` is
    reached the best table found is kept and its misfit reported.

    Parameters
    ----------
    periods_s : array (n,), increasing
    level_db : array (n,)
        The curve (dB re 1 Pa^2/Hz or dB re 1 m^2/Hz), NaN where unknown.
    """
    p = np.asarray(periods_s, dtype=float)
    y = np.asarray(level_db, dtype=float)
    if p.shape != y.shape or p.ndim != 1:
        raise ValueError("periods_s and level_db must be 1-D arrays of the same length")
    if np.any(np.diff(p) <= 0) or np.any(p <= 0):
        raise ValueError("periods_s must be positive and increase")
    rows, dropped = [], []
    for r, idx in enumerate(finite_runs(y, 1)):
        if idx.size < max(min_points, 2):
            dropped.extend(float(t) for t in p[idx])
            continue
        edges, a, b, _ = _fit_run(p[idx], y[idx], tolerance_db, max_segments, period_digits, a_decimals,
                                  b_decimals)  # fmt: skip
        for i in range(len(a)):
            rows.append(dict(T_start_s=float(edges[i]), T_end_s=float(edges[i + 1]), A=float(a[i]), B=float(b[i]),
                             run=r))  # fmt: skip
    table = pd.DataFrame(rows, columns=["T_start_s", "T_end_s", "A", "B", "run"])
    fitted = evaluate_peterson(table, p)
    use = np.isfinite(y) & ~np.isin(p, dropped)
    resid = (fitted - y)[use]
    if np.any(~np.isfinite(resid)):
        raise RuntimeError(
            "the fitted table does not cover every finite point of the curve"
        )
    return PetersonFit(table, float(np.max(np.abs(resid))) if resid.size else np.nan,
                       float(np.sqrt(np.mean(resid**2))) if resid.size else np.nan, int(use.sum()), dropped)  # fmt: skip


def evaluate_peterson(rows: pd.DataFrame, periods_s) -> np.ndarray:
    """``A + B log10(T)`` of the band holding each period (the first band at a shared edge); NaN outside every band."""
    if rows is None or len(rows) == 0:
        return np.full(np.shape(periods_s), np.nan)
    return _evaluate_rows(rows.T_start_s.to_numpy(float), rows.T_end_s.to_numpy(float), rows.A.to_numpy(float),
                          rows.B.to_numpy(float), periods_s)  # fmt: skip


# ------------------------------------------------------------------------------------------- the data behind the curves
def static_label(which: str, thresholds: dict) -> str:
    """Column label of a static set in ``static_limits_all_columns.csv`` (as :data:`depth_limits_inputs.DEFAULT_STATIC_RANGES`)."""
    if which == "shallow":
        return f"shallow <{float(thresholds['shallow_max']):g} m"
    if which == "deep":
        return f"deep >{float(thresholds['deep_min']):g} m"
    raise ValueError("which must be 'shallow' or 'deep'")


def static_curve(static_all: pd.DataFrame, label: str, percentile) -> np.ndarray:
    """One percentile curve (dB re 1 Pa^2/Hz) of a static set; a clear error if the inputs lack it."""
    col = f"{label} p{percentile:g}"
    if col not in static_all:
        have = sorted({c.rsplit(" p", 1)[0] for c in static_all if " p" in c})
        raise KeyError(
            f"no column {col!r} in the static limits (sets {have}); rebuild the inputs with "
            "'compy-pressure-depth-limits inputs ... --shallow-max-m S --deep-min-m D --percentiles LOW HIGH'"
        )
    return static_all[col].to_numpy(float)


def floor_curves(periods_s, static_all: pd.DataFrame, settings) -> dict:
    """Floor terms (dB re 1 Pa^2/Hz) at the reference depth: the deep set's low and high curves, notch-held.

    The running minimum from the secondary-microseism peak removes the infragravity rise (waves reach every depth at
    100-300 s, so the deep curves are made of waves there). Periods where the deep curve is NaN stay NaN: the floor is
    not extrapolated.
    """
    fs = settings["formulas"]
    label = static_label("deep", fs["depth_thresholds_m"])
    out = {}
    for kind in KINDS:
        src = static_curve(static_all, label, fs["percentiles"][kind])
        held, info = notch_held(periods_s, src, tuple(fs["floor"]["notch_peak_band_s"]))
        out[kind] = np.where(np.isfinite(src), held, np.nan)
        out[f"{kind}_info"] = info
        out[f"{kind}_source"] = src
    return out


def surface_classes(depth_m, settings) -> np.ndarray:
    """Class of each gauge for the surface statistics: ``"all"`` (pooled), or ``"shallow"`` / ``"deep"`` / ``""``."""
    fs = settings["formulas"]
    depth = np.asarray(depth_m, dtype=float)
    if fs["surface_statistics"] == "pooled":
        return np.full(depth.shape, "all", dtype=object)
    th = fs["depth_thresholds_m"]
    out = np.full(depth.shape, "", dtype=object)
    out[depth < float(th["shallow_max"])] = "shallow"
    out[depth > float(th["deep_min"])] = "deep"
    return out


def class_depth_ranges(settings) -> dict:
    """Target-depth range ``[min, max)`` (m) served by each surface class."""
    fs = settings["formulas"]
    if fs["surface_statistics"] == "pooled":
        return {"all": (0.0, np.inf)}
    th = fs["depth_thresholds_m"]
    mid = 0.5 * (float(th["shallow_max"]) + float(th["deep_min"]))
    return {"shallow": (0.0, mid), "deep": (mid, np.inf)}


def match_gauges(gauge_ids, patterns) -> dict:
    """``{gauge: reason}`` of the gauges matching ``patterns`` (ids or shell patterns such as ``"YR.*"``).

    ``patterns`` is a mapping pattern -> reason, a list of patterns (no reason) or None.
    """
    if not patterns:
        return {}
    if not isinstance(patterns, dict):
        patterns = {str(q): "" for q in patterns}
    out = {}
    for g in map(str, gauge_ids):
        for pat, reason in patterns.items():
            if fnmatch.fnmatchcase(g, str(pat)):
                out[g] = reason or f"matches {pat}"
                break
    return out


def surface_percentiles(
    periods_s, elevation_psd_m2_hz, gauges: pd.DataFrame, settings, excluded=()
) -> dict:
    """Low and high sea-surface spectra (m^2/Hz) per surface class, NaN where fewer than ``min_sites`` gauges count.

    ``elevation_psd_m2_hz`` is ``(n_gauges, n_periods)``, NaN outside each gauge's validated band (the masks of
    :func:`depth_limits.site_surface_estimate`: band, instrument, SNR above the floor, cosh cap). Returns
    ``{class: {"low": ..., "high": ..., "n_sites": ...}}``.
    """
    fs = settings["formulas"]
    q = fs["percentiles"]
    eta = np.array(elevation_psd_m2_hz, dtype=float, copy=True)
    drop = gauges.gauge.isin(list(excluded)).to_numpy()
    eta[drop] = np.nan
    table = gauges.assign(formula_class=surface_classes(gauges.depth_m, settings))
    if "record_days" not in table:
        table["record_days"] = np.nan
    cfg = copy.deepcopy(settings)
    cfg["statistics"]["percentiles"] = sorted({q["low"], 50, q["high"]})
    cfg["statistics"]["min_sites"] = int(fs["min_sites"])
    keep = table.formula_class.to_numpy() != ""
    stats = dl.surface_statistics(
        periods_s, eta[keep], table[keep].reset_index(drop=True), ["formula_class"], cfg
    )
    out = {}
    for cls in class_depth_ranges(settings):
        rows = stats[stats.value == cls].sort_values("period_s")
        if len(rows) != len(periods_s):
            raise ValueError(f"no gauge in the surface class {cls!r}")
        out[cls] = dict(low=rows[f"p{q['low']:g}_m2_hz"].to_numpy(float),
                        high=rows[f"p{q['high']:g}_m2_hz"].to_numpy(float),
                        median=rows["p50_m2_hz"].to_numpy(float), n_sites=rows.n_sites.to_numpy(int))  # fmt: skip
    return out


# ------------------------------------------------------------------------------------------- floor against depth
def band_levels(
    periods_s,
    levels_db,
    band_s,
    *,
    min_fraction: float = 0.8,
    min_valid_db: float = -200.0,
):
    """Mean level (dB) of each gauge over a period band; NaN with fewer finite, physical values than ``min_fraction``."""
    p = np.asarray(periods_s, dtype=float)
    lv = np.array(np.atleast_2d(levels_db), dtype=float, copy=True)
    lv[lv < min_valid_db] = np.nan
    m = (p >= band_s[0]) & (p <= band_s[1])
    if not m.any():
        raise ValueError(f"no period inside the band {band_s}")
    sub = lv[:, m]
    frac = np.isfinite(sub).mean(axis=1)
    with np.errstate(all="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        mean = np.nanmean(sub, axis=1)
    return np.where(frac >= min_fraction, mean, np.nan)


def regress_on_depth(
    depth_m,
    level_db,
    sensor_type=None,
    *,
    alpha: float = 0.05,
    min_effect_db: float = 1.5,
) -> dict:
    """Linear regression ``level = a (+ one intercept per sensor type) + b depth``; is the depth dependence real?

    ``b`` is in dB per km. Two-sided t test of ``b`` (ordinary least squares); ``effect_db`` = ``|b|`` times the
    10-90 % span of the depths. ``significant`` asks both ``p < alpha`` and ``effect_db >= min_effect_db``: with
    hundreds of gauges a slope can be "significant" and still too small to matter in a limit. A Theil-Sen slope of
    the type-centred levels (median of pairwise slopes, robust to outliers) is given as a check.
    """
    from scipy import stats

    d = np.asarray(depth_m, dtype=float) / 1000.0
    y = np.asarray(level_db, dtype=float)
    ok = np.isfinite(d) & np.isfinite(y)
    types = None if sensor_type is None else np.asarray(sensor_type, dtype=object)[ok]
    d, y = d[ok], y[ok]
    n = int(d.size)
    if n < 5:
        return dict(
            n=n, slope_db_per_km=np.nan, significant=False, reason="fewer than 5 gauges"
        )
    names = ["depth"]
    if types is not None and len(set(types)) > 1:
        levels = sorted(set(types))
        cols = [(types == t).astype(float) for t in levels]
        names += [f"intercept {t}" for t in levels]
    else:
        levels, cols = [], [np.ones(n)]
        names += ["intercept"]
    X = np.column_stack([d] + cols)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    dof = n - X.shape[1]
    s2 = float(resid @ resid / dof) if dof > 0 else np.nan
    cov = s2 * np.linalg.pinv(X.T @ X)
    se = float(np.sqrt(cov[0, 0]))
    t = float(beta[0] / se) if se > 0 else np.inf
    p = float(2.0 * stats.t.sf(abs(t), dof)) if dof > 0 else np.nan
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    centred = y.copy()
    if types is not None and len(set(types)) > 1:
        for tname in levels:
            centred[types == tname] -= np.median(y[types == tname])
    ts = stats.theilslopes(centred, d)
    span = np.percentile(d, [10, 90])
    effect = abs(beta[0]) * float(span[1] - span[0])
    return dict(
        n=n,
        slope_db_per_km=float(beta[0]),
        slope_se_db_per_km=se,
        t=t,
        p_value=p,
        r2=float(1.0 - resid @ resid / ss_tot) if ss_tot > 0 else np.nan,
        residual_sd_db=float(np.sqrt(s2)),
        intercepts_db={nm: float(b) for nm, b in zip(names[1:], beta[1:])},
        theil_sen_db_per_km=float(ts.slope),
        theil_sen_95_db_per_km=[float(ts.low_slope), float(ts.high_slope)],
        depth_span_10_90_m=[float(1000 * span[0]), float(1000 * span[1])],
        effect_db=float(effect),
        alpha=float(alpha),
        min_effect_db=float(min_effect_db),
        significant=bool(p < alpha and effect >= min_effect_db),
        covariate="type" if len(levels) > 1 else None,
    )


def _regression_population(periods_s, gauges, band_s, settings, excluded=()):
    """Gauges that the surface waves of the band do not reach (cosh(k h) above the cap at the band's long end)."""
    cap = np.log10(settings["validity"]["max_cosh"])
    reach = dl.log10_cosh_kh(
        float(band_s[1]),
        gauges.depth_m.to_numpy(float),
        settings["physics"]["gravity_m_s2"],
    )
    return (reach > cap) & ~gauges.gauge.isin(list(excluded)).to_numpy()


def floor_depth_law(
    periods_s, gauge_levels_db, gauges: pd.DataFrame, settings, *, excluded=()
) -> dict:
    """Regression of the microseism-band level of the gauges on depth, and the depth law of the floor term.

    ``gauge_levels_db`` is ``(n_gauges, n_periods)``: per gauge its own low (5 %) curve for the low floor or its high
    (95 %) curve for the high floor (dB re 1 Pa^2/Hz). Only gauges deeper than the depth at which surface waves of the
    band's longest period are attenuated by more than the cosh cap enter (so swell and wind sea do not), and levels
    below ``floor.min_valid_db`` are ignored.

    The law, applied when ``floor.depth_law`` is ``"on"``, or ``"auto"`` and the slope is significant and relevant::

        dF(T, h) = B_h (clip(h, h_min, h_max) - h_ref) / 1000 * w(T)       [dB]

    with ``B_h`` the slope (dB/km), ``h_ref`` the median depth of the deep gauges (those that make the floor curve),
    ``[h_min, h_max]`` the ``clip_percentiles`` of the regression depths and ``w(T)`` = 1 in the microseism band,
    going linearly in ``log10(T)`` to 0 over ``taper_decades`` outside it.
    """
    fs = settings["formulas"]
    fl = fs["floor"]
    band = tuple(float(b) for b in fl["microseism_band_s"])
    levels = band_levels(periods_s, gauge_levels_db, band, min_fraction=fl["min_band_fraction"],
                         min_valid_db=fl["min_valid_db"])  # fmt: skip
    use = _regression_population(
        periods_s, gauges, band, settings, excluded
    ) & np.isfinite(levels)
    depth = gauges.depth_m.to_numpy(float)
    types = (
        gauges["type"].to_numpy(object)
        if (fl["covariate"] == "type" and "type" in gauges)
        else None
    )
    min_effect = (
        fl["min_effect_db"]
        if fl["min_effect_db"] is not None
        else fs["fit"]["tolerance_db"]
    )
    reg = regress_on_depth(depth[use], levels[use], None if types is None else types[use], alpha=fl["alpha"],
                           min_effect_db=min_effect)  # fmt: skip
    deep = (depth > float(fs["depth_thresholds_m"]["deep_min"])) & np.isfinite(levels)
    deep &= ~gauges.gauge.isin(list(excluded)).to_numpy()
    h_ref = float(np.median(depth[deep])) if deep.any() else np.nan
    clip = (
        np.percentile(depth[use], fl["clip_percentiles"])
        if use.any()
        else [np.nan, np.nan]
    )
    applied = fl["depth_law"] == "on" or (
        fl["depth_law"] == "auto" and reg.get("significant", False)
    )
    return dict(
        applied=bool(
            applied
            and np.isfinite(reg.get("slope_db_per_km", np.nan))
            and np.isfinite(h_ref)
        ),
        slope_db_per_km=float(reg["slope_db_per_km"]) if applied else 0.0,
        h_ref_m=h_ref,
        h_min_m=float(clip[0]),
        h_max_m=float(clip[1]),
        band_s=list(band),
        taper_decades=float(fl["taper_decades"]),
        n_deep_gauges=int(deep.sum()),
        regression=reg,
        min_regression_depth_m=float(depth[use].min()) if use.any() else np.nan,
    )


def depth_law_weight(periods_s, band_s, taper_decades: float) -> np.ndarray:
    """``w(T)`` of the depth law: 1 inside the band, linear in ``log10(T)`` to 0 over ``taper_decades`` outside."""
    p = np.asarray(periods_s, dtype=float)
    lo, hi = float(band_s[0]), float(band_s[1])
    w = np.ones(p.shape)
    if taper_decades and taper_decades > 0:
        w = np.where(
            p < lo, np.clip(1.0 - np.log10(lo / p) / taper_decades, 0.0, 1.0), w
        )
        w = np.where(
            p > hi, np.clip(1.0 - np.log10(p / hi) / taper_decades, 0.0, 1.0), w
        )
    else:
        w = np.where((p >= lo) & (p <= hi), 1.0, 0.0)
    return w


def depth_law_offset_db(periods_s, depth_m, law: dict) -> np.ndarray:
    """``dF(T, h)`` (dB) of :func:`floor_depth_law`; zero when the law is not applied. Broadcasts T against h."""
    p = np.asarray(periods_s, dtype=float)
    h = np.asarray(depth_m, dtype=float)
    if not law or not law.get("applied") or not law.get("slope_db_per_km"):
        return np.zeros(np.broadcast(p, h).shape)
    hc = np.clip(h, law["h_min_m"], law["h_max_m"])
    return law["slope_db_per_km"] * (hc - law["h_ref_m"]) / 1000.0 * depth_law_weight(p, law["band_s"],
                                                                                       law["taper_decades"])  # fmt: skip


def per_period_depth_slopes(
    periods_s,
    gauge_levels_db,
    gauges,
    settings,
    *,
    period_range_s=(0.5, 30.0),
    excluded=(),
):
    """Diagnostic: the regression of :func:`regress_on_depth` at each period of ``period_range_s`` (own cosh test)."""
    fs = settings["formulas"]
    fl = fs["floor"]
    p = np.asarray(periods_s, dtype=float)
    lv = np.array(gauge_levels_db, dtype=float, copy=True)
    lv[lv < fl["min_valid_db"]] = np.nan
    types = (
        gauges["type"].to_numpy(object)
        if (fl["covariate"] == "type" and "type" in gauges)
        else None
    )
    rows = []
    for j in np.where((p >= period_range_s[0]) & (p <= period_range_s[1]))[0]:
        use = _regression_population(
            p, gauges, (p[j], p[j]), settings, excluded
        ) & np.isfinite(lv[:, j])
        reg = regress_on_depth(gauges.depth_m.to_numpy(float)[use], lv[use, j],
                               None if types is None else types[use], alpha=fl["alpha"],
                               min_effect_db=fl["min_effect_db"] or fs["fit"]["tolerance_db"])  # fmt: skip
        rows.append(dict(period_s=float(p[j]), n=reg["n"], slope_db_per_km=reg.get("slope_db_per_km", np.nan),
                         slope_se_db_per_km=reg.get("slope_se_db_per_km", np.nan), p_value=reg.get("p_value", np.nan),
                         theil_sen_db_per_km=reg.get("theil_sen_db_per_km", np.nan)))  # fmt: skip
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------- combination
def combine_db(wave_db, floor_db, rule: str = "max") -> np.ndarray:
    """``max`` or power ``sum`` of two levels (dB); where one term is NaN the other is returned, NaN if both are."""
    if rule not in dl.RULES:
        raise ValueError(f"rule must be one of {dl.RULES}")
    w, f = np.broadcast_arrays(
        np.asarray(wave_db, dtype=float), np.asarray(floor_db, dtype=float)
    )
    if rule == "max":
        return np.fmax(w, f)
    with np.errstate(invalid="ignore"):
        both = 10.0 * np.log10(10.0 ** (w / 10.0) + 10.0 ** (f / 10.0))
    return np.where(np.isnan(w), f, np.where(np.isnan(f), w, both))


def sum_minus_max_db(wave_db, floor_db) -> np.ndarray:
    """How much the power sum exceeds the max: ``10 log10(1 + 10^(-|w - f| / 10))``, at most 3.01 dB (NaN if a term is)."""
    gap = np.abs(np.asarray(wave_db, dtype=float) - np.asarray(floor_db, dtype=float))
    return 10.0 * np.log10(1.0 + 10.0 ** (-gap / 10.0))


# ------------------------------------------------------------------------------------------- the formulas
@dataclass
class LimitFormulas:
    """Coefficient tables and parameters of the three limit sets; :meth:`evaluate` computes a limit.

    ``coefficients`` columns: ``set`` (deep, shallow, depth), ``kind`` (low, high), ``term`` (``limit`` for the static
    sets; ``surface`` and ``floor`` for the depth set), ``depth_min_m``, ``depth_max_m`` (depths the row serves),
    ``T_start_s``, ``T_end_s``, ``A``, ``B`` and ``unit`` (``P = A + B log10(T)``). ``parameters`` holds the physics,
    the wavenumber approximation, the rule, the percentiles, the thresholds and the floor depth laws.
    """

    coefficients: pd.DataFrame
    parameters: dict

    def rows(self, set_name: str, kind: str, term: str, depth=None) -> pd.DataFrame:
        c = self.coefficients
        sel = c[(c.set == set_name) & (c.kind == kind) & (c.term == term)]
        if depth is not None:
            sel = sel[(sel.depth_min_m <= depth) & (depth < sel.depth_max_m)]
        return sel.sort_values("T_start_s")

    def static(self, periods_s, set_name: str, kind: str) -> np.ndarray:
        """Static limit (dB re 1 Pa^2/Hz) of the deep or shallow set."""
        return evaluate_peterson(self.rows(set_name, kind, "limit"), periods_s)

    def surface_db(self, periods_s, kind: str, depth_m=None) -> np.ndarray:
        """``S_eta`` low or high (dB re 1 m^2/Hz) of the surface class serving ``depth_m`` (pooled: any depth)."""
        p = np.asarray(periods_s, dtype=float)
        h = np.zeros(p.shape) if depth_m is None else np.asarray(depth_m, dtype=float)
        p, h = np.broadcast_arrays(p, h)
        out = np.full(p.shape, np.nan)
        for _, r in self.rows("depth", kind, "surface").iterrows():
            inside = (
                (h >= r.depth_min_m)
                & (h < r.depth_max_m)
                & (p >= r.T_start_s)
                & (p <= r.T_end_s)
            )
            out = np.where(inside & np.isnan(out), r.A + r.B * np.log10(p), out)
        return out

    def floor_db(self, periods_s, kind: str, depth_m=None) -> np.ndarray:
        """Floor term (dB re 1 Pa^2/Hz) at ``depth_m``: the table at ``h_ref`` plus the depth law, if applied."""
        base = evaluate_peterson(self.rows("depth", kind, "floor"), periods_s)
        if depth_m is None:
            return base
        return base + depth_law_offset_db(
            periods_s, depth_m, self.parameters["depth_law"][kind]
        )

    def wave_db(
        self, periods_s, depth_m, kind: str, method: str | None = None
    ) -> np.ndarray:
        """Wave term (dB re 1 Pa^2/Hz): ``S_eta`` sent down to ``depth_m`` with the explicit wavenumber."""
        ph = self.parameters["physics"]
        method = method or self.parameters["wavenumber"]
        p, h = np.broadcast_arrays(
            np.asarray(periods_s, dtype=float), np.asarray(depth_m, dtype=float)
        )
        gain = transfer_db(
            p,
            h,
            density=ph["water_density_kg_m3"],
            gravity=ph["gravity_m_s2"],
            method=method,
        )
        return self.surface_db(p, kind, h) + gain

    def evaluate(self, period_s, depth_m=None, kind: str = "low", set_name: str = "deep", *, rule: str | None = None,
                 return_terms: bool = False):  # fmt: skip
        """Limit (dB re 1 Pa^2/Hz) of one set at the given periods (and depths for ``set_name="depth"``)."""
        if kind not in KINDS:
            raise ValueError(f"kind must be one of {KINDS}, not {kind!r}")
        if set_name not in SETS:
            raise ValueError(f"set must be one of {SETS}, not {set_name!r}")
        p = np.asarray(period_s, dtype=float)
        if set_name != "depth":
            if depth_m is not None:
                th = self.parameters["depth_thresholds_m"]
                h = np.asarray(depth_m, dtype=float)
                wrong = (
                    h <= th["deep_min"]
                    if set_name == "deep"
                    else h >= th["shallow_max"]
                )
                if np.any(wrong):
                    warnings.warn(f"depth outside the {set_name} set ({th}); the static limit is returned anyway",
                                  stacklevel=3)  # fmt: skip
            out = self.static(p, set_name, kind)
            return dict(limit_db=out) if return_terms else out
        if depth_m is None:
            raise ValueError("set='depth' needs the water depth (m)")
        h = np.asarray(depth_m, dtype=float)
        if np.any(~np.isfinite(h) | (h <= 0)):
            raise ValueError("depth must be positive and finite (m)")
        p, h = np.broadcast_arrays(p, h)
        wave = self.wave_db(p, h, kind)
        floor = self.floor_db(p, kind, h)
        limit = combine_db(wave, floor, rule or self.parameters["rule"])
        reach = self.waves_reach(p, h)
        unconstrained = np.isnan(wave) & reach
        if self.parameters.get("unconstrained_waves", "nan") == "nan":
            limit = np.where(unconstrained, np.nan, limit)
        if not return_terms:
            return limit
        source = np.full(limit.shape, "none", dtype=object)
        source[np.isfinite(floor)] = "floor"
        with np.errstate(invalid="ignore"):
            source[np.isfinite(wave) & ~(wave <= floor)] = "wave"
        source[unconstrained] = "unconstrained"
        return dict(
            limit_db=limit,
            wave_db=wave,
            floor_db=floor,
            source=source,
            waves_reach=reach,
        )

    def waves_reach(self, periods_s, depth_m) -> np.ndarray:
        """True where surface waves reach ``depth_m`` with less loss than the cosh cap (``cosh(k h) <= max_cosh``)."""
        ph = self.parameters["physics"]
        p, h = np.broadcast_arrays(
            np.asarray(periods_s, dtype=float), np.asarray(depth_m, dtype=float)
        )
        kh = wavenumber(p, h, ph["gravity_m_s2"], self.parameters["wavenumber"]) * h
        return log10_cosh(kh) <= np.log10(float(self.parameters.get("max_cosh", 100.0)))

    # ---------------------------------------------------------------- files
    def to_files(self, directory) -> dict:
        """Write the coefficient CSV, the parameters JSON, the LaTeX and Markdown tables; returns their paths."""
        d = Path(directory)
        d.mkdir(parents=True, exist_ok=True)
        paths = dict(coefficients=d / COEFFICIENTS_FILE, parameters=d / PARAMETERS_FILE,
                     latex=d / "pressure_noise_limit_tables.tex", markdown=d / "pressure_noise_limit_tables.md")  # fmt: skip
        self.coefficients.to_csv(
            paths["coefficients"], index=False, float_format="%.6g"
        )
        paths["parameters"].write_text(json.dumps(_jsonable(self.parameters), indent=1))
        paths["latex"].write_text(self.latex())
        paths["markdown"].write_text(self.markdown())
        return {k: str(v) for k, v in paths.items()}

    @classmethod
    def from_files(cls, directory) -> LimitFormulas:
        d = Path(directory)
        coef = pd.read_csv(d / COEFFICIENTS_FILE)
        params = json.loads((d / PARAMETERS_FILE).read_text())
        if params.get("format") != FORMAT:
            raise ValueError(f"{d / PARAMETERS_FILE}: not a {FORMAT} file")
        coef["depth_min_m"] = coef.depth_min_m.astype(float)
        coef["depth_max_m"] = coef.depth_max_m.astype(float)
        return cls(coef, params)

    def _blocks(self):
        """(title, unit, rows of low, rows of high, depth range) of every table, in print order."""
        th = self.parameters["depth_thresholds_m"]
        q = self.parameters["percentiles"]
        out = [(f"Deep set (water depth > {th['deep_min']:g} m): static limits", PRESSURE_UNIT, "deep", "limit", None),
               (f"Shallow set (water depth < {th['shallow_max']:g} m): static limits", PRESSURE_UNIT, "shallow",
                "limit", None)]  # fmt: skip
        for cls, (lo, hi) in self.parameters["surface_classes_m"].items():
            hi = np.inf if hi is None else hi
            where = "" if cls == "all" else (f", target depths >= {lo:g} m" if not np.isfinite(hi)
                                             else f", target depths < {hi:g} m")  # fmt: skip
            out.append((f"Depth set: sea-surface elevation S_eta ({q['low']:g} % / {q['high']:g} % across gauges"
                        f"{where})", ELEVATION_UNIT, "depth", "surface", float(lo)))  # fmt: skip
        out.append(("Depth set: floor at h_ref (deep low/high curves, notch-held)", PRESSURE_UNIT, "depth", "floor",
                    None))  # fmt: skip
        return out

    def markdown(self) -> str:
        """The tables in Markdown (for a report or a pull request)."""
        lines = [_formula_text(self.parameters, markdown=True), ""]
        for title, unit, s, term, depth in self._blocks():
            lines += [f"**{title}**, P = A + B log10(T), P in {unit}", "",
                      "| kind | T_start (s) | T_end (s) | A | B |", "|---|---:|---:|---:|---:|"]  # fmt: skip
            for kind in KINDS:
                for _, r in self.rows(s, kind, term, depth).iterrows():
                    lines.append(
                        f"| {kind} | {r.T_start_s:g} | {r.T_end_s:g} | {r.A:.2f} | {r.B:.3f} |"
                    )
            lines.append("")
        return "\n".join(lines)

    def latex(self) -> str:
        """The tables in LaTeX (one ``table`` per block, low and high side by side, ``\\hline`` rules only)."""
        out = [f"% {FORMAT}: written by compy_pressure.atlas.depth_limits_formulas; "
               f"{self.parameters.get('created', '')}", "% " + _formula_text(self.parameters).replace("\n", "\n% "), ""]  # fmt: skip
        for title, unit, s, term, depth in self._blocks():
            lo = self.rows(s, "low", term, depth).reset_index(drop=True)
            hi = self.rows(s, "high", term, depth).reset_index(drop=True)
            n = max(len(lo), len(hi))
            out += ["\\begin{table}[htbp]", "\\centering", "\\small",
                    f"\\caption{{{_tex(title)}. $P = A + B\\log_{{10}}T$, $P$ in {_tex(unit)}.}}",
                    "\\begin{tabular}{rrrr@{\\hspace{2em}}rrrr}", "\\hline",
                    "\\multicolumn{4}{c}{low} & \\multicolumn{4}{c}{high} \\\\",
                    "$T_\\mathrm{start}$ (s) & $T_\\mathrm{end}$ (s) & $A$ & $B$ & "
                    "$T_\\mathrm{start}$ (s) & $T_\\mathrm{end}$ (s) & $A$ & $B$ \\\\", "\\hline"]  # fmt: skip
            for i in range(n):
                cells = []
                for t in (lo, hi):
                    if i < len(t):
                        r = t.iloc[i]
                        cells += [
                            f"{r.T_start_s:g}",
                            f"{r.T_end_s:g}",
                            f"{r.A:.2f}",
                            f"{r.B:.3f}",
                        ]
                    else:
                        cells += ["", "", "", ""]
                out.append(" & ".join(cells) + " \\\\")
            out += ["\\hline", "\\end{tabular}", "\\end{table}", ""]
        return "\n".join(out)


def _tex(s: str) -> str:
    return (s.replace("%", "\\%").replace("^2", "$^2$").replace("S_eta", "$S_\\eta$").replace("h_ref", "$h_\\mathrm{ref}$")
            .replace(">", "$>$").replace("<", "$<$"))  # fmt: skip


def _formula_text(params: dict, markdown: bool = False) -> str:
    ph = params["physics"]
    law = params["depth_law"]
    lines = [
        "Static sets: P(T) = A + B log10(T).",
        "Depth set: P(T, h) = " + params["rule"] + "(W(T, h), F(T, h)), with",
        f"  W(T, h) = L_eta(T) + {ph['rho_g_db']:.2f} - 20 log10(cosh(k h))   "
        f"[L_eta = A + B log10(T), dB re 1 m^2/Hz; 20 log10(rho g), rho = {ph['water_density_kg_m3']:g} kg/m^3, "
        f"g = {ph['gravity_m_s2']:g} m/s^2]",
        "  k h = x^2 (1 - exp(-x^2.5))^-0.4, x = (2 pi / T) sqrt(h / g)   [Guo 2002]"
        if params["wavenumber"] == "guo2002"
        else (
            "  k h = x^2 / sqrt(tanh(x^2)), x = (2 pi / T) sqrt(h / g)   [Eckart 1952]"
            if params["wavenumber"] == "eckart1952"
            else "  k from omega^2 = g k tanh(k h) (exact)"
        ),  # fmt: skip
        "  F(T, h) = A + B log10(T) + dF(T, h)",
    ]
    for kind in KINDS:
        lw = law[kind]
        if lw.get("applied"):
            lines.append(
                f"  dF_{kind} = {lw['slope_db_per_km']:.2f} dB/km x (clip(h, {lw['h_min_m']:.0f}, {lw['h_max_m']:.0f})"
                f" - {lw['h_ref_m']:.0f} m) for {lw['band_s'][0]:g}-{lw['band_s'][1]:g} s, going to 0 over "
                f"{lw['taper_decades']:g} decade outside"
            )
        else:
            lines.append(
                f"  dF_{kind} = 0 (no relevant depth dependence of the microseism band)"
            )
    if params.get("unconstrained_waves", "nan") == "nan":
        lines.append(f"  P(T, h) = NaN where L_eta is not tabulated and cosh(k h) <= {params.get('max_cosh', 100):g} "
                     "(waves may reach the gauge but are not constrained).")  # fmt: skip
    lines.append("NaN outside the bands of the tables.")
    if markdown:
        return "```\n" + "\n".join(lines) + "\n```"
    return "\n".join(lines)


def _jsonable(obj):
    if isinstance(obj, dict):
        return {str(k): _jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_jsonable(v) for v in obj]
    if isinstance(obj, (np.floating, float)):
        return None if not np.isfinite(obj) else float(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, np.bool_):
        return bool(obj)
    if isinstance(obj, np.ndarray):
        return _jsonable(obj.tolist())
    return obj


def build_formulas(periods_s, elevation_psd_m2_hz, gauges: pd.DataFrame, gauge_low_db, gauge_high_db,
                   static_all: pd.DataFrame, settings, *, provenance=None) -> tuple[LimitFormulas, dict]:  # fmt: skip
    """All tables from the data behind them; returns ``(formulas, curves)``.

    Parameters
    ----------
    periods_s : array (n_periods,)
    elevation_psd_m2_hz : array (n_gauges, n_periods)
        Surface elevation PSD of each gauge (m^2/Hz), NaN outside its validated band (``site_surface.npz``).
    gauges : DataFrame
        One row per gauge in the same order: ``gauge``, ``depth_m``, ``type`` (and ``record_days``).
    gauge_low_db, gauge_high_db : arrays (n_gauges, n_periods)
        Per gauge its own low (5 %) and high (95 %) window levels (dB re 1 Pa^2/Hz), for the floor regression.
    static_all : DataFrame
        ``period_s`` and the station-balanced percentile curves of the static sets (``static_limits_all_columns.csv``).

    ``curves`` holds every curve that was fitted (on the period grid) with its fit, the surface statistics, the
    floor curves, the regressions and the per-period slopes.
    """
    cfg = settings
    fs = cfg["formulas"]
    fit = fs["fit"]
    p = np.asarray(periods_s, dtype=float)
    if not np.allclose(static_all.period_s.to_numpy(float), p, rtol=1e-6):
        raise ValueError("the static limits must be on the periods of the spectra")
    excluded = dict(cfg["statistics"].get("exclude_gauges") or {})
    surface_only = match_gauges(gauges.gauge, fs.get("surface_exclude_gauges"))
    surface_only = {g: r for g, r in surface_only.items() if g not in excluded}
    th = fs["depth_thresholds_m"]
    q = fs["percentiles"]
    ph = cfg["physics"]

    def _fit(y):
        return fit_peterson(p, y, fit["tolerance_db"], max_segments=fit["max_segments"], min_points=fit["min_points"],
                            period_digits=fit["period_digits"], a_decimals=fit["a_decimals"],
                            b_decimals=fit["b_decimals"])  # fmt: skip

    rows, curves = [], dict(periods_s=p, fits={})

    def _add(set_name, kind, term, y, unit, dmin, dmax, key):
        f = _fit(y)
        curves["fits"][key] = dict(
            curve=y, fit=f, set=set_name, kind=kind, term=term, unit=unit
        )
        for _, r in f.rows.iterrows():
            rows.append(dict(set=set_name, kind=kind, term=term, depth_min_m=dmin, depth_max_m=dmax,
                             T_start_s=r.T_start_s, T_end_s=r.T_end_s, A=r.A, B=r.B, unit=unit))  # fmt: skip

    for set_name in ("deep", "shallow"):
        label = static_label(set_name, th)
        dmin, dmax = (
            (float(th["deep_min"]), np.inf)
            if set_name == "deep"
            else (0.0, float(th["shallow_max"]))
        )
        for kind in KINDS:
            _add(set_name, kind, "limit", static_curve(static_all, label, q[kind]), PRESSURE_UNIT, dmin, dmax,
                 f"{set_name} {kind}")  # fmt: skip
        curves[f"{set_name}_measured"] = {f"p{c:g}": static_curve(static_all, label, c) for c in (q["low"], 50, q["high"])
                                          if f"{label} p{c:g}" in static_all}  # fmt: skip
    surf = surface_percentiles(
        p, elevation_psd_m2_hz, gauges, cfg, list(excluded) + list(surface_only)
    )
    curves["surface"] = surf
    ranges = class_depth_ranges(cfg)
    for cls, (dmin, dmax) in ranges.items():
        for kind in KINDS:
            _add("depth", kind, "surface", dl.psd_to_db(surf[cls][kind]), ELEVATION_UNIT, dmin, dmax,
                 f"surface {cls} {kind}")  # fmt: skip
    floors = floor_curves(p, static_all, cfg)
    curves["floor"] = floors
    laws, slopes = {}, {}
    for kind, levels in (("low", gauge_low_db), ("high", gauge_high_db)):
        _add(
            "depth",
            kind,
            "floor",
            floors[kind],
            PRESSURE_UNIT,
            0.0,
            np.inf,
            f"floor {kind}",
        )
        laws[kind] = floor_depth_law(p, levels, gauges, cfg, excluded=excluded)
        slopes[kind] = per_period_depth_slopes(
            p, levels, gauges, cfg, excluded=excluded
        )
    curves["depth_law"], curves["per_period_slopes"] = laws, slopes
    coef = pd.DataFrame(rows, columns=["set", "kind", "term", "depth_min_m", "depth_max_m", "T_start_s", "T_end_s",
                                       "A", "B", "unit"])  # fmt: skip
    params = dict(
        format=FORMAT,
        created=_dt.date.today().isoformat(),
        physics=dict(
            water_density_kg_m3=float(ph["water_density_kg_m3"]),
            gravity_m_s2=float(ph["gravity_m_s2"]),
            rho_g_db=rho_g_db(ph["water_density_kg_m3"], ph["gravity_m_s2"]),
        ),  # fmt: skip
        wavenumber=fs["wavenumber"],
        rule=fs["rule"],
        unconstrained_waves=fs["unconstrained_waves"],
        max_cosh=float(cfg["validity"]["max_cosh"]),
        percentiles=dict(q),
        depth_thresholds_m=dict(th),
        surface_statistics=fs["surface_statistics"],
        surface_classes_m={k: [v[0], v[1]] for k, v in ranges.items()},
        min_sites=int(fs["min_sites"]),
        depth_law=laws,
        fit=dict(
            fit,
            max_misfit_db={
                k: v["fit"].max_misfit_db for k, v in curves["fits"].items()
            },
            segments={k: v["fit"].segments for k, v in curves["fits"].items()},
        ),  # fmt: skip
        excluded_gauges=excluded,
        surface_excluded_gauges=surface_only,
        provenance=provenance or {},
    )
    params["formula"] = _formula_text(params)
    return LimitFormulas(coef, _jsonable(params)), curves


# ------------------------------------------------------------------------------------------- public function
@lru_cache(maxsize=8)
def _load_cached(directory: str) -> LimitFormulas:
    return LimitFormulas.from_files(directory)


def load_formulas(source=None) -> LimitFormulas:
    """The packaged coefficient tables (``source=None``), those of a directory, or ``source`` itself."""
    if isinstance(source, LimitFormulas):
        return source
    directory = Path(source) if source is not None else DEFAULT_COEFFICIENTS_DIR
    if directory.is_file():
        directory = directory.parent
    if not (directory / COEFFICIENTS_FILE).exists():
        raise FileNotFoundError(f"no {COEFFICIENTS_FILE} in {directory}")
    return _load_cached(str(directory.resolve()))


def pressure_noise_limits(period, depth=None, kind: str = "low", set: str = "deep", *, rule: str | None = None,  # noqa: A002
                          coefficients=None, return_terms: bool = False, ocean: str | None = None):  # fmt: skip
    """Seafloor pressure-noise limit (dB re 1 Pa^2/Hz) from the Peterson-style coefficient tables.

    Parameters
    ----------
    period : float or array
        Period(s) in s.
    depth : float or array, optional
        Water depth in m; needed for ``set="depth"`` (broadcast against ``period``). For the static sets it is only
        checked against the set's depth range (a warning if outside).
    kind : "low" or "high"
    set : "deep", "shallow" or "depth"
        ``"deep"`` / ``"shallow"``: static limits of the gauges deeper / shallower than the thresholds (default
        1000 m / 500 m). ``"depth"``: ``rule(wave term, floor term)`` at ``depth``, the wave term being the
        sea-surface spectrum sent down with the explicit wavenumber of Guo (2002).
    rule : "max" or "sum", optional
        Combination of the wave and floor terms of the depth set (default: that of the tables, ``"max"``).
    coefficients : str, Path or LimitFormulas, optional
        A folder written by ``compy-pressure-depth-limits formulas`` (default: the tables shipped in
        ``compy_pressure/reference_data``, see their ``provenance``).
    return_terms : bool
        Also return the wave and floor terms (depth set) as a dict.
    ocean : str, optional
        ``"Pacific"``, ``"Atlantic"``, ``"Gulf-Caribbean"`` or ``"Indian"``: the depth set with the swell of that ocean
        (:mod:`ocean_limits`; ``ocean_limits.ocean_of(lat, lon)`` gives the name). Default: the global set.

    Returns
    -------
    array (or float): the limit in dB re 1 Pa^2/Hz; NaN where the tables do not cover the period.

    Examples
    --------
    >>> pressure_noise_limits([10.0, 100.0], depth=3000.0, kind="high", set="depth")  # doctest: +SKIP
    """
    if ocean is not None:
        from .ocean_limits import folder

        if set != "depth" or coefficients is not None:
            raise ValueError("ocean= needs set='depth' and no coefficients=")
        coefficients = folder(ocean)
    formulas = load_formulas(coefficients)
    out = formulas.evaluate(
        period, depth, kind, set, rule=rule, return_terms=return_terms
    )
    if return_terms:
        return out
    return float(out) if np.ndim(out) == 0 else out


# ------------------------------------------------------------------------------------------- runs
def read_gauge_curves(
    spectra_npz, gauges: pd.DataFrame
) -> tuple[np.ndarray, np.ndarray]:
    """Per gauge its own low (``own_floor_db``, else ``level_db``) and high (``p95_db``, else ``level_db``) curves."""
    with np.load(spectra_npz, allow_pickle=False) as z:
        order = {g: i for i, g in enumerate(z["gauge"].astype(str))}
        idx = np.array([order[g] for g in gauges.gauge])
        med = z["level_db"][idx]
        low = z["own_floor_db"][idx] if "own_floor_db" in z.files else med
        high = z["p95_db"][idx] if "p95_db" in z.files else med
    return np.asarray(low, float), np.asarray(high, float)


def static_all_columns_path(cfg) -> Path:
    """``inputs.static_all_columns_csv``, else ``static_limits_all_columns.csv`` next to the spectra."""
    inp = cfg.get("inputs") or {}
    if inp.get("static_all_columns_csv"):
        return Path(inp["static_all_columns_csv"])
    for key in ("static_limits_csv", "spectra_npz"):
        if inp.get(key):
            cand = Path(inp[key]).parent / "static_limits_all_columns.csv"
            if cand.exists():
                return cand
    raise FileNotFoundError(
        "set inputs.static_all_columns_csv (static_limits_all_columns.csv of the inputs)"
    )


def depth_set_vs_gauges(formulas: LimitFormulas, periods_s, gauges, gauge_low_db, gauge_high_db, medians_db,
                        classes_m, excluded=()) -> list[dict]:  # fmt: skip
    """Per depth class: the gauges' levels (5 % of their own low curves, median of medians, 95 % of their own high
    curves) and the depth-set limits at the class's median depth, for the comparison figure."""
    out = []
    depth = gauges.depth_m.to_numpy(float)
    keep = ~gauges.gauge.isin(list(excluded)).to_numpy()
    for lo, hi in zip(classes_m[:-1], classes_m[1:]):
        m = keep & (depth >= lo) & (depth < hi)
        if m.sum() < 3:
            continue
        with np.errstate(all="ignore"), warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            low = np.nanpercentile(
                np.where(gauge_low_db[m] < -200, np.nan, gauge_low_db[m]), 5, axis=0
            )
            high = np.nanpercentile(
                np.where(gauge_high_db[m] < -200, np.nan, gauge_high_db[m]), 95, axis=0
            )
            med = np.nanmedian(
                np.where(medians_db[m] < -200, np.nan, medians_db[m]), axis=0
            )
        h = float(np.median(depth[m]))
        out.append(dict(lo_m=float(lo), hi_m=float(hi), n=int(m.sum()), median_depth_m=h, measured_low=low,
                        measured_high=high, measured_median=med,
                        formula_low=formulas.evaluate(periods_s, h, "low", "depth"),
                        formula_high=formulas.evaluate(periods_s, h, "high", "depth")))  # fmt: skip
    return out


def max_vs_sum_table(formulas: LimitFormulas, periods_s, depths_m) -> pd.DataFrame:
    """At each depth and kind: largest, median and 95 % of ``sum - max`` (dB) where both terms exist, and the share
    of those periods where it exceeds 1 dB."""
    rows = []
    for kind in KINDS:
        for h in depths_m:
            t = formulas.evaluate(periods_s, float(h), kind, "depth", return_terms=True)
            diff = sum_minus_max_db(t["wave_db"], t["floor_db"])
            ok = np.isfinite(diff)
            rows.append(dict(kind=kind, depth_m=float(h), n_periods_both_terms=int(ok.sum()),
                             max_db=float(np.max(diff[ok])) if ok.any() else np.nan,
                             p95_db=float(np.percentile(diff[ok], 95)) if ok.any() else np.nan,
                             median_db=float(np.median(diff[ok])) if ok.any() else np.nan,
                             share_above_1db=float(np.mean(diff[ok] > 1.0)) if ok.any() else np.nan,
                             period_of_max_s=float(np.asarray(periods_s)[ok][np.argmax(diff[ok])]) if ok.any()
                             else np.nan))  # fmt: skip
    return pd.DataFrame(rows)


def _file_id(path) -> dict:
    """File name, size and SHA-256 of an input (provenance without the local folder)."""
    path = Path(path)
    if not path.is_file():
        return dict(name=path.name)
    return dict(name=path.name, bytes=path.stat().st_size,
                sha256=hashlib.sha256(path.read_bytes()).hexdigest())  # fmt: skip


def run_formulas(
    cfg,
    out_dir,
    *,
    make_figures: bool = True,
    install_defaults: bool = False,
    provenance=None,
) -> dict:
    """The whole chain from the inputs of a depth-limits run to the coefficient tables, checks and figures.

    Writes in ``out_dir``: ``run/`` (the site surface estimates of :func:`depth_limits_cli.run`), the coefficient
    CSV and parameters JSON, the LaTeX and Markdown tables, ``fit_report.csv``, ``wavenumber_check.json``,
    ``floor_depth_regression.json``, ``floor_depth_slopes.csv``, ``max_vs_sum.csv``, ``depth_set_vs_gauges.csv``,
    ``summary.json`` and ``figures/``. With ``install_defaults`` the coefficient CSV and parameters JSON are also
    copied to the package (``compy_pressure/reference_data``), where :func:`pressure_noise_limits` reads them.
    """
    from . import depth_limits_cli as cli

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    fs = cfg["formulas"]
    data = cli.read_inputs(cfg)
    gauges, p = data["gauges"], data["periods"]
    run_cfg = copy.deepcopy(cfg)
    res = cli.run(run_cfg, out / "run", make_figures=False)
    with np.load(out / "run" / "site_surface.npz", allow_pickle=False) as z:
        eta = z["elevation_psd_m2_hz"]
        if list(z["gauge"].astype(str)) != list(gauges.gauge):
            raise RuntimeError(
                "site_surface.npz is not in the order of the gauge table"
            )
    low, high = read_gauge_curves(cfg["inputs"]["spectra_npz"], gauges)
    static_all = pd.read_csv(static_all_columns_path(cfg))
    inputs = dict(
        (cfg.get("inputs") or {}), static_all_columns_csv=static_all_columns_path(cfg)
    )
    prov = dict(provenance or {}, inputs={k: _file_id(v) for k, v in inputs.items() if v},
                n_gauges=int(len(gauges)), n_valid_surface=int(res["summary"].n_valid.gt(0).sum()),
                by_type=gauges.type.value_counts().to_dict())  # fmt: skip
    formulas, curves = build_formulas(
        p, eta, gauges, low, high, static_all, cfg, provenance=prov
    )
    paths = formulas.to_files(out)
    fits = pd.DataFrame([dict(curve=k, set=v["set"], kind=v["kind"], term=v["term"], unit=v["unit"],
                              segments=v["fit"].segments, max_misfit_db=v["fit"].max_misfit_db,
                              rms_db=v["fit"].rms_db, n_points=v["fit"].n_points,
                              T_min_s=float(v["fit"].rows.T_start_s.min()) if v["fit"].segments else np.nan,
                              T_max_s=float(v["fit"].rows.T_end_s.max()) if v["fit"].segments else np.nan,
                              dropped_periods_s=";".join(f"{t:.4g}" for t in v["fit"].dropped_periods_s))
                         for k, v in curves["fits"].items()])  # fmt: skip
    fits.to_csv(out / "fit_report.csv", index=False)
    wc = fs["wavenumber_check"]
    check, grids = wavenumber_check(np.geomspace(*wc["periods_s"], wc["n"]), np.linspace(wc["depths_m"][0],
                                    wc["depths_m"][1], wc["n"]), gravity=cfg["physics"]["gravity_m_s2"],
                                    max_cosh=cfg["validity"]["max_cosh"])  # fmt: skip
    (out / "wavenumber_check.json").write_text(json.dumps(_jsonable(check), indent=1))
    (out / "floor_depth_regression.json").write_text(
        json.dumps(_jsonable(curves["depth_law"]), indent=1)
    )
    slopes = pd.concat(
        [v.assign(kind=k) for k, v in curves["per_period_slopes"].items()],
        ignore_index=True,
    )
    slopes.to_csv(out / "floor_depth_slopes.csv", index=False)
    mvs = max_vs_sum_table(formulas, p, fs["figure_depths_m"])
    mvs.to_csv(out / "max_vs_sum.csv", index=False)
    comp = depth_set_vs_gauges(formulas, p, gauges, low, high, data["level_db"], fs["figure_depth_classes_m"],
                               cfg["statistics"].get("exclude_gauges") or {})  # fmt: skip
    pd.DataFrame([dict(depth_class=f"{c['lo_m']:g}-{c['hi_m']:g} m", n_gauges=c["n"],
                       median_depth_m=c["median_depth_m"],
                       low_measured_minus_formula_median_db=float(np.nanmedian(c["measured_low"] - c["formula_low"])),
                       high_measured_minus_formula_median_db=float(np.nanmedian(c["measured_high"] - c["formula_high"])))
                  for c in comp]).to_csv(out / "depth_set_vs_gauges.csv", index=False)  # fmt: skip
    summary = dict(
        tables={k: Path(v).name for k, v in paths.items()},  # names in the output folder
        segments={k: v["fit"].segments for k, v in curves["fits"].items()},
        max_misfit_db={k: round(v["fit"].max_misfit_db, 3) for k, v in curves["fits"].items()},
        wavenumber_check={m: {k: v for k, v in check[m].items() if k.startswith("max")} for m in ("guo2002",
                                                                                                    "eckart1952")},
        depth_law={k: dict(applied=v["applied"], slope_db_per_km=v["slope_db_per_km"],
                           regression_slope_db_per_km=v["regression"].get("slope_db_per_km"),
                           p_value=v["regression"].get("p_value"), effect_db=v["regression"].get("effect_db"),
                           n=v["regression"].get("n"), h_ref_m=v["h_ref_m"]) for k, v in curves["depth_law"].items()},
        max_vs_sum_db=dict(max=float(mvs.max_db.max()), median_of_medians=float(mvs.median_db.median())),
    )  # fmt: skip
    (out / "summary.json").write_text(json.dumps(_jsonable(summary), indent=1))
    if make_figures:
        from . import depth_limits_formulas_figures as ffig

        summary["figures"] = ffig.write_figures(formulas, curves, grids, comp, out / "figures", cfg, gauges=gauges,
                                                gauge_levels=dict(low=low, high=high))  # fmt: skip
    if install_defaults:
        for name in (COEFFICIENTS_FILE, PARAMETERS_FILE):
            shutil.copy(out / name, DEFAULT_COEFFICIENTS_DIR / name)
        _load_cached.cache_clear()
        summary["installed"] = str(DEFAULT_COEFFICIENTS_DIR)
    _print_summary(summary, out)
    return dict(formulas=formulas, curves=curves, summary=summary, fits=fits, max_vs_sum=mvs, check=check,
                grids=grids, comparison=comp)  # fmt: skip


def _num(x, fmt=".2f") -> str:
    return "n/a" if x is None or not np.isfinite(x) else format(x, fmt)


def _print_summary(summary: dict, out_dir) -> None:
    print("coefficient tables:", Path(out_dir) / summary["tables"]["coefficients"])
    for k, n in summary["segments"].items():
        print(
            f"  {k:<22s} {n:2d} bands, max misfit {summary['max_misfit_db'][k]:.2f} dB"
        )
    for m, v in summary["wavenumber_check"].items():
        print(f"  {m}: max |dk/k| = {v['max_rel_error_percent']:.3f} %, transfer error <= "
              f"{v['max_transfer_error_db']:.3f} dB (within the cosh cap {v['max_transfer_error_db_within_cap']:.3f} dB)")  # fmt: skip
    for k, v in summary["depth_law"].items():
        print(f"  floor {k}: regression {_num(v['regression_slope_db_per_km'])} dB/km (p = {_num(v['p_value'], '.2g')}, "
              f"effect {_num(v['effect_db'], '.1f')} dB, n = {v['n']}): "
              f"depth law {'applied' if v['applied'] else 'not applied'}")  # fmt: skip
    print(f"  sum - max: at most {summary['max_vs_sum_db']['max']:.2f} dB")


# ------------------------------------------------------------------------------------------- synthetic
def synthetic_formula_inputs(directory, *, n_gauges: int = 120, n_windows: int = 60, seed: int = 20261215,
                             periods_s=None, microseism_slope_db_per_km: float = 2.5,
                             thresholds=(500.0, 1000.0), percentiles=(5, 50, 95), settings=None) -> dict:  # fmt: skip
    """SYNTHETIC inputs with the file contract of ``compy-pressure-depth-limits inputs``; returns their paths.

    Every gauge has a surface spectrum (Pierson-Moskowitz swell + IG plateau, 6 dB stronger IG on the shelf), a
    floor (microseism peaks whose level grows by ``microseism_slope_db_per_km`` with depth, plus an instrument term
    per sensor type) and ``n_windows`` windows with random wave and floor levels. From the windows: per gauge the
    median, 5 % and 95 % curves (``spectra.npz``); per static set (``thresholds`` = shallow max, deep min) the
    station-balanced percentiles (every gauge has as many windows) in ``static_limits_all_columns.csv``; per sensor
    type the notch-held 5 % of the deep gauges in ``floors_notch.csv``. For tests and demonstrations only.
    """
    from . import depth_limits_cli as cli

    cfg = settings or load_settings()
    ph = cfg["physics"]
    rng = np.random.default_rng(seed)
    p = (
        np.geomspace(0.2, 1000.0, 110)
        if periods_s is None
        else np.asarray(periods_s, float)
    )
    d = Path(directory)
    d.mkdir(parents=True, exist_ok=True)
    n_sh = n_gauges // 4
    n_mid = n_gauges // 8
    depth = np.concatenate([np.exp(rng.uniform(np.log(60.0), np.log(thresholds[0] * 0.98), n_sh)),
                            rng.uniform(thresholds[0], thresholds[1], n_mid),
                            rng.uniform(thresholds[1] * 1.02, 5500.0, n_gauges - n_sh - n_mid)])  # fmt: skip
    types = rng.choice(["DPG", "APG", "Hydrophone"], n_gauges, p=[0.45, 0.2, 0.35])
    hs = np.exp(rng.normal(np.log(2.0), 0.35, n_gauges))
    tp = rng.uniform(9.0, 15.0, n_gauges)
    ig = (
        2.5e-4
        * hs**2
        * np.exp(rng.normal(0.0, 0.4, n_gauges))
        * np.where(depth < thresholds[0], 4.0, 1.0)
    )
    t = p
    red = {"DPG": 0.05, "APG": 0.5, "Hydrophone": 0.2}
    level, own5, own95 = (np.empty((n_gauges, p.size)) for _ in range(3))
    windows = np.empty((n_gauges, n_windows, p.size))
    for i in range(n_gauges):
        gain = 10 ** (microseism_slope_db_per_km * (depth[i] - 3000.0) / 1000.0 / 10.0)
        floor = (gain * (1e4 * np.exp(-0.5 * (np.log(t / 5.0) / 0.35) ** 2)
                         + 30 * np.exp(-0.5 * (np.log(t / 14.0) / 0.25) ** 2))
                 + red[types[i]] * (t / 30.0) ** 2 + 0.03)  # fmt: skip
        wave = dl.surface_to_seafloor(p, cli.synthetic_surface_psd(p, hs[i], tp[i], ig[i]), depth[i],
                                      density=ph["water_density_kg_m3"], gravity=ph["gravity_m_s2"])  # fmt: skip
        a = np.exp(
            rng.normal(0.0, 0.6, (n_windows, 1))
        )  # storms: wave power per window
        b = np.exp(
            rng.normal(0.0, 0.4, (n_windows, 1))
        )  # microseism weather per window
        w = dl.psd_to_db(wave[None] * a + floor[None] * b) + rng.normal(
            0.0, 0.3, (n_windows, p.size)
        )
        windows[i] = w
        own5[i], level[i], own95[i] = np.percentile(w, [5, 50, 95], axis=0)
    bump = swell.swell_bump_table(p, level, depth).bump.to_numpy()
    gauges = pd.DataFrame(dict(gauge=[f"SYN{i:03d}" for i in range(n_gauges)], depth_m=depth.round(1),
                               lat=rng.uniform(-60, 60, n_gauges), lon=rng.uniform(-180, 180, n_gauges), type=types,
                               record_days=100.0, swell_bump=bump, fs=np.where(types == "APG", 1.0, 100.0)))  # fmt: skip
    st = pd.DataFrame({"period_s": p})
    sets = {
        f"shallow <{thresholds[0]:g} m": depth < thresholds[0],
        f"deep >{thresholds[1]:g} m": depth > thresholds[1],
    }
    for label, m in sets.items():
        pooled = windows[m].reshape(-1, p.size)
        for q in sorted(set(percentiles) | {5, 50, 95}):
            st[f"{label} p{q:g}"] = np.percentile(pooled, q, axis=0)
        st[f"{label} gauges"] = float(m.sum())
    floors = pd.DataFrame({"period_s": p})
    for typ in ("APG", "DPG", "Hydrophone"):
        m = (types == typ) & (depth > thresholds[1])
        src = (
            np.percentile(windows[m].reshape(-1, p.size), 5, axis=0)
            if m.any()
            else st[f"deep >{thresholds[1]:g} m p5"]
        )
        floors[typ] = notch_held(p, np.asarray(src, float), (2.0, 10.0))[0]
    paths = dict(gauges_csv=str(d / "gauges.csv"), spectra_npz=str(d / "spectra.npz"),
                 floors_csv=str(d / "floors_notch.csv"), static_limits_csv=str(d / "static_limits.csv"),
                 static_all_columns_csv=str(d / "static_limits_all_columns.csv"))  # fmt: skip
    gauges.to_csv(paths["gauges_csv"], index=False)
    np.savez_compressed(paths["spectra_npz"], periods_s=p, gauge=gauges.gauge.to_numpy(str), level_db=level,
                        own_floor_db=own5, p95_db=own95)  # fmt: skip
    floors.to_csv(paths["floors_csv"], index=False)
    st.to_csv(paths["static_all_columns_csv"], index=False)
    st[["period_s"] + [c for c in st if c.endswith((" p5", " p95"))]].to_csv(
        paths["static_limits_csv"], index=False
    )
    return paths


def run_synthetic(out_dir, settings=None, make_figures: bool = True) -> dict:
    """:func:`run_formulas` on :func:`synthetic_formula_inputs` (written to ``out_dir/inputs``)."""
    cfg = settings or load_settings()
    th = cfg["formulas"]["depth_thresholds_m"]
    q = cfg["formulas"]["percentiles"]
    paths = synthetic_formula_inputs(Path(out_dir) / "inputs", thresholds=(th["shallow_max"], th["deep_min"]),
                                     percentiles=(q["low"], 50, q["high"]), settings=cfg)  # fmt: skip
    cfg = _merge(cfg, {"inputs": paths})
    return run_formulas(
        cfg, out_dir, make_figures=make_figures, provenance=dict(data="SYNTHETIC")
    )
