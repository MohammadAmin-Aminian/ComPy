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

    Returns
    -------
    SwellPeak or None
        ``None`` when the searched range has fewer than ``min_points`` finite points (no judgement possible);
        otherwise the peak, with NaN period and level and prominence 0 when there is none.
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
