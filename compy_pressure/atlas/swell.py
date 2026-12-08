# SPDX-License-Identifier: GPL-3.0-only
"""Swell bump of a seafloor pressure spectrum, and the fall of ocean-wave pressure with water depth.

A swell bump is a local maximum of the median pressure spectrum between 8 and 30 s (the swell and primary-microseism
band) that stands out from the spectrum on both sides. On the shelf the pressure of surface gravity waves reaches the
seafloor and the bump is large; in deeper water it disappears. This module detects the bump gauge by gauge and gives
the linear-wave-theory reference for how fast the pressure of a surface wave decays with depth.

Definitions
-----------
Peak
    The most prominent local maximum of the level curve whose period lies in ``window_s``. The search uses the curve
    from ``window_s[0] - context_s[0]`` to ``window_s[1] + context_s[1]`` so that the peak has neighbours on both
    sides. Only finite levels are used.
Prominence
    ``scipy.signal.find_peaks`` prominence: the height of the peak above the higher of the two lowest levels found
    between the peak and the next higher point (or the end of the searched curve) on each side, in dB.
Bump
    A peak with a prominence of at least ``min_prominence_db`` and a level of at least ``min_level_db``. The level
    condition removes ripples inside the deep noise notch.

Bottom pressure of a surface wave
---------------------------------
For a linear surface gravity wave of angular frequency ``omega = 2 pi / T`` in water of depth ``h`` the pressure at the
seafloor is the surface pressure divided by ``cosh(k h)``, with the wavenumber ``k`` from the dispersion relation
``omega**2 = g k tanh(k h)``. In power (dB) the loss is ``20 log10(cosh(k h))``
(linear wave theory, for example Dean and Dalrymple, 1991, *Water Wave Mechanics for Engineers and Scientists*;
applied to seafloor pressure spectra by Webb and Crawford, 2010, Bull. Seismol. Soc. Am.).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.signal import find_peaks

GRAVITY_M_S2 = 9.81
"""Acceleration of gravity used by :func:`bottom_pressure_loss_db` (m/s^2)."""

DEFAULT_WINDOW_S = (8.0, 30.0)
"""Periods (s) between which the swell peak is searched."""

DEFAULT_CONTEXT_S = (1.0, 10.0)
"""Seconds added below and above the window so that a peak at its edge still has neighbours."""


@dataclass(frozen=True)
class SwellPeak:
    """The most prominent local maximum of a level curve inside the swell window.

    ``period_s`` and ``level_db`` are NaN and ``prominence_db`` is 0 when the curve has no local maximum
    with a prominence of at least 1 dB (or the requested minimum) inside the window.
    """

    period_s: float
    level_db: float
    prominence_db: float

    @property
    def found(self) -> bool:
        """True when a local maximum was found."""
        return bool(np.isfinite(self.period_s))

    def is_bump(
        self, min_prominence_db: float = 3.0, min_level_db: float = 20.0
    ) -> bool:
        """True when the peak is a swell bump: prominence and level at or above the two limits."""
        return bool(
            self.found
            and self.prominence_db >= min_prominence_db
            and self.level_db >= min_level_db
        )


def find_swell_peak(
    periods_s,
    level_db,
    window_s: tuple[float, float] = DEFAULT_WINDOW_S,
    context_s: tuple[float, float] = DEFAULT_CONTEXT_S,
    min_points: int = 8,
    min_prominence_db: float = 1.0,
    reach_s: float | None = None,
) -> SwellPeak | None:
    """Most prominent local maximum of a level curve between ``window_s[0]`` and ``window_s[1]`` seconds.

    Parameters
    ----------
    periods_s, level_db : array_like, shape (n,)
        Periods (s, strictly increasing) and levels (dB). Levels outside the usable band of a gauge are NaN.
    window_s : (float, float)
        Periods between which the peak must lie.
    context_s : (float, float)
        Seconds searched below the window and above it, so that a peak near the window edge has neighbours.
    min_points : int
        Minimum number of finite points in the searched range; with fewer the function returns ``None``.
    min_prominence_db : float
        Local maxima below this prominence are ignored (1 dB removes noise ripples).
    reach_s : float, optional
        The curve must have a finite level at this period or longer, otherwise there is no judgement. By default
        only ``min_points`` is required, so a curve whose usable band ends inside the window is judged on what it
        has: it reports no peak although one may lie beyond its end. Set ``reach_s`` (for example 20) when the
        absence of a bump matters.

    Returns
    -------
    SwellPeak or None
        ``None`` when the searched range has fewer than ``min_points`` finite points or the curve does not reach
        ``reach_s`` (no judgement possible); otherwise the peak, with NaN period and level and prominence 0 when
        there is none.
    """
    p = np.asarray(periods_s, dtype=float)
    y = np.asarray(level_db, dtype=float)
    if p.ndim != 1 or y.shape != p.shape:
        raise ValueError(
            "periods_s and level_db must be one-dimensional arrays of the same length"
        )
    if p.size and not np.all(np.diff(p) > 0):
        raise ValueError("periods_s must be strictly increasing")
    lo, hi = window_s
    if not 0 < lo < hi:
        raise ValueError("window_s must satisfy 0 < lower < upper")
    if min_points < 3:
        raise ValueError("min_points must be at least 3")
    sel = (p >= lo - context_s[0]) & (p <= hi + context_s[1]) & np.isfinite(y)
    if int(sel.sum()) < min_points:
        return None
    ps, ys = p[sel], y[sel]
    if reach_s is not None and not np.any(p[np.isfinite(y)] >= reach_s):
        return None
    peaks, props = find_peaks(ys, prominence=min_prominence_db)
    inside = [
        (k, props["prominences"][n]) for n, k in enumerate(peaks) if lo <= ps[k] <= hi
    ]
    if not inside:
        return SwellPeak(float("nan"), float("nan"), 0.0)
    k, prominence = max(inside, key=lambda item: item[1])
    return SwellPeak(float(ps[k]), float(ys[k]), float(prominence))


def swell_bump_table(
    periods_s,
    spectra_db,
    depth_m=None,
    *,
    min_prominence_db: float = 3.0,
    min_level_db: float = 20.0,
    **peak_options,
) -> pd.DataFrame:
    """Swell peak of every gauge: one row per spectrum.

    Parameters
    ----------
    periods_s : array_like, shape (n_periods,)
    spectra_db : array_like, shape (n_gauges, n_periods)
        Median spectrum of each gauge (NaN outside its usable band).
    depth_m : array_like, shape (n_gauges,), optional
        Water depth of each gauge, copied to the table.
    min_prominence_db, min_level_db :
        Limits of :meth:`SwellPeak.is_bump`.
    **peak_options :
        Passed to :func:`find_swell_peak`.

    Returns
    -------
    pandas.DataFrame
        Columns ``period_s``, ``level_db``, ``prominence_db`` (NaN when the gauge has too little data), ``has_data``
        and ``bump``; ``depth_m`` when given.
    """
    spectra = np.atleast_2d(np.asarray(spectra_db, dtype=float))
    rows = []
    for y in spectra:
        peak = find_swell_peak(periods_s, y, **peak_options)
        if peak is None:
            rows.append((np.nan, np.nan, np.nan, False, False))
        else:
            rows.append(
                (
                    peak.period_s,
                    peak.level_db,
                    peak.prominence_db,
                    True,
                    peak.is_bump(min_prominence_db, min_level_db),
                )
            )
    table = pd.DataFrame(
        rows, columns=["period_s", "level_db", "prominence_db", "has_data", "bump"]
    )
    if depth_m is not None:
        depth = np.asarray(depth_m, dtype=float)
        if depth.shape != (len(table),):
            raise ValueError("depth_m must have one value per spectrum")
        table.insert(0, "depth_m", depth)
    return table


def bump_counts_by_depth(table: pd.DataFrame, edges_m) -> pd.DataFrame:
    """Gauges with data and gauges with a bump in depth ranges ``[edges_m[i], edges_m[i + 1])``.

    ``table`` is the output of :func:`swell_bump_table` with ``depth_m``. The median period and level are medians
    over the gauges with a bump in the range (NaN when there is none).
    """
    if "depth_m" not in table:
        raise ValueError("the table needs a depth_m column")
    edges = np.asarray(edges_m, dtype=float)
    if edges.ndim != 1 or edges.size < 2 or not np.all(np.diff(edges) > 0):
        raise ValueError("edges_m must be strictly increasing with at least two values")
    rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        inside = table[table.has_data & (table.depth_m >= lo) & (table.depth_m < hi)]
        bump = inside[inside.bump]
        rows.append(
            dict(
                depth_from_m=lo,
                depth_to_m=hi,
                gauges=len(inside),
                bumps=len(bump),
                median_period_s=bump.period_s.median() if len(bump) else np.nan,
                median_level_db=bump.level_db.median() if len(bump) else np.nan,
            )
        )
    return pd.DataFrame(rows)


def _loss_one(omega: float, depth_m: float, gravity: float) -> float:
    k_deep = omega**2 / gravity
    k_shallow = omega / np.sqrt(gravity * depth_m)
    k_high = 2.0 * max(k_deep, k_shallow)
    k = brentq(
        lambda x: omega**2 - gravity * x * np.tanh(x * depth_m),
        1e-12,
        k_high,
        xtol=1e-14,
        rtol=1e-13,
    )
    x = k * depth_m
    log_cosh = np.logaddexp(x, -x) - np.log(2.0)  # ln cosh(x) without overflow
    return float(20.0 / np.log(10.0) * log_cosh)


def bottom_pressure_loss_db(period_s: float, depth_m, gravity: float = GRAVITY_M_S2):
    """Fall of the pressure of a linear surface gravity wave between the surface and the seafloor, in dB.

    ``20 log10(cosh(k h))`` with the wavenumber ``k`` from ``omega**2 = g k tanh(k h)``, ``omega = 2 pi / period_s``.
    It is 0 dB in the limit of zero depth and grows by ``20 log10(e) k`` = 8.69 ``k`` dB per metre of depth in
    deep water, where ``k = omega**2 / g``.

    Parameters
    ----------
    period_s : float
        Wave period (s), positive.
    depth_m : float or array_like
        Water depth (m), positive and finite.

    Returns
    -------
    float or ndarray
        Loss in dB, a float for a scalar depth, an array for an array.
    """
    if not (np.isfinite(period_s) and period_s > 0):
        raise ValueError("period_s must be positive and finite")
    depth = np.asarray(depth_m, dtype=float)
    if not np.all(np.isfinite(depth) & (depth > 0)):
        raise ValueError("depth_m must be positive and finite")
    omega = 2.0 * np.pi / float(period_s)
    loss = np.array(
        [_loss_one(omega, float(h), gravity) for h in depth.ravel()]
    ).reshape(depth.shape)
    return float(loss) if depth.ndim == 0 else loss


# ------------------------------------------------------------------------------- linear wave theory on arrays
def wavenumber(period_s, depth_m, gravity: float = GRAVITY_M_S2):
    """Wavenumber ``k`` (rad/m) of a linear surface gravity wave, from ``omega**2 = g k tanh(k h)``.

    ``period_s`` and ``depth_m`` are broadcast against each other (for a table of gauges against periods pass
    ``depth_m[:, None]`` and ``period_s[None, :]``). The equation is solved for ``x = k h`` by Newton's method
    from the deep- or shallow-water value; forty steps reach machine precision for every ``x``.
    """
    period = np.asarray(period_s, dtype=float)
    depth = np.asarray(depth_m, dtype=float)
    if not np.all(np.isfinite(period) & (period > 0)):
        raise ValueError("period_s must be positive and finite")
    if not np.all(np.isfinite(depth) & (depth > 0)):
        raise ValueError("depth_m must be positive and finite")
    deep = (
        (2.0 * np.pi / period) ** 2 * depth / gravity
    )  # k h of the same wave in deep water
    x = np.where(deep > 1.0, deep, np.sqrt(deep))
    for _ in range(40):
        t = np.tanh(x)
        x = x - (x * t - deep) / (t + x * (1.0 - t * t))
    k = x / depth
    return float(k) if k.ndim == 0 else k


def relative_depth(period_s, depth_m, gravity: float = GRAVITY_M_S2):
    """``k h``, the water depth in units of the wavelength over ``2 pi`` (broadcast like :func:`wavenumber`)."""
    return wavenumber(period_s, depth_m, gravity) * np.asarray(depth_m, dtype=float)


def bottom_pressure_loss_table_db(
    periods_s, depths_m, gravity: float = GRAVITY_M_S2
) -> np.ndarray:
    """:func:`bottom_pressure_loss_db` for every depth (rows) and every period (columns), in dB.

    The same quantity, ``20 log10(cosh(k h))``, computed on arrays; use it for a table of gauges against the
    periods of their spectra.
    """
    periods = np.atleast_1d(np.asarray(periods_s, dtype=float))
    depths = np.atleast_1d(np.asarray(depths_m, dtype=float))
    if periods.ndim != 1 or depths.ndim != 1:
        raise ValueError("periods_s and depths_m must be one-dimensional")
    x = np.asarray(relative_depth(periods[None, :], depths[:, None], gravity))
    return 20.0 / np.log(10.0) * (np.logaddexp(x, -x) - np.log(2.0))


def depth_of_loss_m(period_s, loss_db, gravity: float = GRAVITY_M_S2):
    """Water depth (m) at which a wave of period ``period_s`` has lost ``loss_db`` between surface and seafloor.

    The inverse of :func:`bottom_pressure_loss_db`, in closed form: ``x = arccosh(10**(loss_db / 20))`` is the
    value of ``k h``, and the dispersion relation gives ``h = g x tanh(x) / omega**2``. A line of constant loss in
    the plane of period and depth is a line of constant ``k h``; the depth grows as the period squared in deep
    water.
    """
    period = np.asarray(period_s, dtype=float)
    loss = np.asarray(loss_db, dtype=float)
    if not np.all(np.isfinite(period) & (period > 0)):
        raise ValueError("period_s must be positive and finite")
    if np.any(loss < 0) or np.any(np.isinf(loss)):
        raise ValueError("loss_db must be zero or positive (NaN gives NaN)")
    x = np.arccosh(10.0 ** (loss / 20.0))
    depth = gravity * x * np.tanh(x) / (2.0 * np.pi / period) ** 2
    return float(depth) if depth.ndim == 0 else depth


def surface_equivalent_db(
    periods_s, level_db, depths_m, max_loss_db: float | None = None
) -> np.ndarray:
    """Seafloor levels with the theoretical loss added back: the level the same waves would have at the surface.

    ``level_db`` has one row per gauge and one column per period. Where the pressure at the seafloor is that of
    surface gravity waves, gauges at different depths under the same sea give the same surface-equivalent level;
    where it is not (microseisms, instrument noise) the correction only adds the loss and the levels spread out.
    Samples whose loss exceeds ``max_loss_db`` are returned as NaN.
    """
    level = np.asarray(level_db, dtype=float)
    loss = bottom_pressure_loss_table_db(periods_s, depths_m)
    if level.shape != loss.shape:
        raise ValueError(
            "level_db must have one row per depth and one column per period"
        )
    out = level + loss
    if max_loss_db is not None:
        out = np.where(loss <= max_loss_db, out, np.nan)
    return out


# ------------------------------------------------------------------------- waves plus a floor: a two-curve model
def wave_plus_floor_db(loss_db, surface_db: float, floor_db, slope: float = 1.0):
    """Level (dB) of surface-wave pressure seen through the water column, added in power to a floor.

    ``10 log10(10**((surface_db - slope * loss_db) / 10) + 10**(floor_db / 10))``: the first term is the pressure
    of the waves at the surface reduced by the loss of :func:`bottom_pressure_loss_db` (``slope = 1`` is linear
    wave theory), the second everything that does not fall with depth in that way (microseisms, instrument noise).
    """
    wave = (surface_db - slope * np.asarray(loss_db, dtype=float)) / 10.0
    return (
        10.0
        * np.logaddexp(
            wave * np.log(10.0), np.asarray(floor_db, dtype=float) / 10.0 * np.log(10.0)
        )
        / np.log(10.0)
    )


def fit_wave_plus_floor(
    loss_db, level_db, floor_class=None, free_slope: bool = False
) -> dict:
    """Least-squares fit of :func:`wave_plus_floor_db` to the levels of several gauges at one period.

    Parameters
    ----------
    loss_db : array (gauges,)
        Theoretical loss of each gauge at this period (:func:`bottom_pressure_loss_db` of its depth).
    level_db : array (gauges,)
        Observed level of each gauge at this period. Pairs with a value that is not finite are left out.
    floor_class : array (gauges,), optional
        A label per gauge (for example the sensor type): one floor per label instead of one floor for all. Gauges
        without a label are left out.
    free_slope : bool
        Also fit the slope of the wave term. Linear wave theory says 1; a fitted value is a test of it.

    Returns
    -------
    dict with ``surface_db`` (the level the waves would have at the surface), ``floor_db`` (a dict label to level;
    the single floor has the label ``"all"``), ``floor_gauges`` (a dict label to the number of gauges of that label
    that lie where the waves are under its floor), ``slope``, ``threshold_loss_db`` (``surface_db`` minus the mean
    floor, divided by the slope: the loss at which the waves sink to the level of the floor; with the fixed slope
    it is ``surface_db`` minus the mean floor), ``rms_db`` and ``n``. A label without such a gauge does not
    constrain its floor: it is NaN in ``floor_db`` and does not enter the mean (``threshold_loss_db`` is NaN when no
    floor is constrained, or when a free slope is not positive). ``floor_fit_db`` keeps the value the least squares
    ended with for every label; :func:`predict_wave_plus_floor` uses it for the gauges of that label, and it is not
    a measured floor.
    """
    from scipy.optimize import least_squares

    loss = np.asarray(loss_db, dtype=float)
    level = np.asarray(level_db, dtype=float)
    labels = (
        np.full(len(loss), "all", dtype=object)
        if floor_class is None
        else np.asarray(floor_class, dtype=object)
    )
    ok = np.isfinite(loss) & np.isfinite(level) & pd.notna(labels)
    loss, level, labels = loss[ok], level[ok], labels[ok]
    names = list(pd.unique(labels))
    if len(level) < len(names) + 2 + int(free_slope):
        raise ValueError("not enough gauges for the fit")
    index = np.array([names.index(x) for x in labels])

    def model(p):
        slope = p[-1] if free_slope else 1.0
        return wave_plus_floor_db(loss, p[0], p[1 : 1 + len(names)][index], slope)

    floor0 = [np.percentile(level[index == k], 20) for k in range(len(names))]
    best = None
    for surface0 in (
        np.max(level + np.minimum(loss, 20.0)),
        np.median(level) + 10.0,
        np.max(level),
    ):
        start = [surface0, *floor0] + ([1.0] if free_slope else [])
        fit = least_squares(lambda p: model(p) - level, start)
        if best is None or fit.cost < best.cost:
            best = fit
    p = best.x
    slope = float(p[-1]) if free_slope else 1.0
    under = slope * loss > p[0] - p[1 : 1 + len(names)][index]
    seen = {name: int(under[index == k].sum()) for k, name in enumerate(names)}
    floors = {
        name: float(p[1 + k]) if seen[name] else float("nan")
        for k, name in enumerate(names)
    }
    return dict(
        surface_db=float(p[0]),
        floor_db=floors,
        floor_fit_db={name: float(p[1 + k]) for k, name in enumerate(names)},
        floor_gauges=seen,
        slope=slope,
        # the wave term S - slope * loss meets the floor F at loss (S - F) / slope
        threshold_loss_db=float((p[0] - mean_floor_db(floors)) / slope)
        if any(seen.values()) and slope > 0
        else float("nan"),
        rms_db=float(np.sqrt(np.mean((model(p) - level) ** 2))),
        n=int(len(level)),
    )


def mean_floor_db(floors: dict) -> float:
    """Mean of the constrained floors of a fit (dB); minus infinity (no floor) when there is none."""
    known = [v for v in floors.values() if np.isfinite(v)]
    return float(np.mean(known)) if known else float("-inf")


def predict_wave_plus_floor(fit: dict, loss_db, floor_class=None) -> np.ndarray:
    """Levels predicted by a fit of :func:`fit_wave_plus_floor`.

    A label of the fit gets its fitted value. A label the fit has not seen gets the mean of the constrained floors;
    with no constrained floor its prediction is the wave term alone.
    """
    loss = np.asarray(loss_db, dtype=float)
    mean_floor = mean_floor_db(fit["floor_db"])

    def floor_of(label):
        # a fit saved by an earlier release has no "floor_fit_db"
        return fit.get("floor_fit_db", fit["floor_db"]).get(label, mean_floor)

    if floor_class is None:
        floor = np.full(loss.shape, floor_of("all"))
    else:
        floor = np.array([floor_of(x) for x in np.asarray(floor_class, dtype=object)])
    return wave_plus_floor_db(loss, fit["surface_db"], floor, fit["slope"])
