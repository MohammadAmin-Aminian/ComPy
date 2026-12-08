# SPDX-License-Identifier: GPL-3.0-only
"""Wave climate of a seafloor gauge from a global wave hindcast: one mean wave period per gauge, and wave-period classes.

The pressure atlas classifies gauges by the waves above them. The wave field comes from a hindcast on a regular
latitude-longitude grid with one value every few hours. This module turns such arrays into one number per gauge; it does
not download or read hindcast files (the reader depends on the product), so the arrays are supplied by the caller.

The hindcast used for the published atlas results is the WAVEWATCH III global hindcast of Ifremer / LOPS (project
IOWAGA; Rascle and Ardhuin, 2013, Ocean Modelling 70, 174-188), 0.5 degree grid, one value every 3 hours, forced by
CFSR winds up to May 2020 and by ERA5 winds afterwards. The quantity is ``Tm02`` (variable ``t02``), the mean wave
period computed from the second moment of the wave spectrum, ``Tm02 = sqrt(m0 / m2)`` with ``m_n = integral f**n E(f) df``.
A larger ``Tm02`` means longer waves. The result of this module does not depend on the product, only on the arrays.

How a gauge gets one value
    1. the nearest grid cell that is sea (:func:`nearest_sea_cell`), at a great-circle distance that is returned;
    2. the mean of all values of that cell from the first to the last time of the record of the gauge
       (:func:`record_mean`), the time window being the record of the gauge itself; a record that spans fewer than
       ``min_steps`` hindcast steps gives NaN (80 steps of 3 hours are 10 days);
    3. classes by terciles of these means over the gauges that have one (:func:`wave_period_classes`).

The mean over a record hides storms and seasons; the classes are not adjusted for water depth or sensor type.
"""

from __future__ import annotations

import numpy as np
from scipy.spatial import cKDTree

EARTH_RADIUS_KM = 6371.0088
"""Mean Earth radius (km) used for distances on the sphere."""


def _unit_vectors(lat_deg, lon_deg) -> np.ndarray:
    la, lo = (
        np.radians(np.asarray(lat_deg, dtype=float)),
        np.radians(np.asarray(lon_deg, dtype=float)),
    )
    return np.column_stack(
        [np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)]
    )


def nearest_sea_cell(lat_deg, lon_deg, grid_lat_deg, grid_lon_deg, sea_mask):
    """Nearest sea cell of a regular grid for each position.

    Parameters
    ----------
    lat_deg, lon_deg : array_like, shape (n,)
        Positions of the gauges (degrees).
    grid_lat_deg, grid_lon_deg : array_like, shape (n_lat,) and (n_lon,)
        Latitudes and longitudes of the grid.
    sea_mask : array_like of bool, shape (n_lat, n_lon)
        True for the cells that carry waves (land and permanently ice-covered cells are False).

    Returns
    -------
    (i_lat, i_lon, distance_km) : three ndarrays of shape (n,)
        Grid indices of the nearest sea cell and the great-circle distance to it in km.
    """
    glat = np.asarray(grid_lat_deg, dtype=float)
    glon = np.asarray(grid_lon_deg, dtype=float)
    sea = np.asarray(sea_mask, dtype=bool)
    if sea.shape != (glat.size, glon.size):
        raise ValueError(
            "sea_mask must have the shape (len(grid_lat_deg), len(grid_lon_deg))"
        )
    if not sea.any():
        raise ValueError("the grid has no sea cell")
    ii, jj = np.nonzero(sea)
    tree = cKDTree(_unit_vectors(glat[ii], glon[jj]))
    chord, k = tree.query(_unit_vectors(lat_deg, lon_deg))
    distance_km = 2.0 * np.arcsin(np.clip(chord / 2.0, 0.0, 1.0)) * EARTH_RADIUS_KM
    return ii[k], jj[k], distance_km


def record_mean(times, values, start, end, min_steps: int = 80) -> float:
    """Mean of a hindcast series over the record of a gauge.

    Parameters
    ----------
    times : array_like of datetime64, shape (n,)
        Times of the hindcast steps.
    values : array_like, shape (n,)
        Series of one cell (for example ``Tm02``); NaN values are ignored in the mean.
    start, end : datetime64-like
        First and last time of the record of the gauge (both included).
    min_steps : int
        Minimum number of hindcast steps between ``start`` and ``end`` (80 steps of 3 hours are 10 days); with fewer the
        result is NaN, because a short record gives no climate.

    Returns
    -------
    float
        NaN when there are fewer than ``min_steps`` steps or no finite value.
    """
    t = np.asarray(times).astype("datetime64[s]")
    y = np.asarray(values, dtype=float)
    if t.ndim != 1 or y.shape != t.shape:
        raise ValueError(
            "times and values must be one-dimensional arrays of the same length"
        )
    t0, t1 = np.datetime64(start, "s"), np.datetime64(end, "s")
    if t1 < t0:
        raise ValueError("end is before start")
    inside = (t >= t0) & (t <= t1)
    if int(inside.sum()) < min_steps or not np.isfinite(y[inside]).any():
        return float("nan")
    return float(np.nanmean(y[inside]))


def wave_period_classes(
    values, quantiles=(1 / 3, 2 / 3), labels=("short", "medium", "long")
):
    """Classes by terciles of the mean wave period over the gauges that have one.

    Parameters
    ----------
    values : array_like, shape (n,)
        Mean wave period of each gauge; NaN for a gauge without value.
    quantiles : sequence of float
        Cut probabilities (terciles by default); the classes are ``labels``, one more than ``quantiles``.
    labels : sequence of str

    Returns
    -------
    (classes, limits) : (ndarray of object, ndarray)
        The class of each gauge (``None`` for a NaN) and the class limits in the unit of ``values``. A value equal to a
        limit belongs to the class above it.
    """
    v = np.asarray(values, dtype=float)
    if len(labels) != len(quantiles) + 1:
        raise ValueError("labels must have one more entry than quantiles")
    finite = np.isfinite(v)
    if finite.sum() < len(labels):
        raise ValueError("too few gauges with a value")
    limits = np.quantile(v[finite], quantiles)
    index = np.searchsorted(limits, v, side="right")
    classes = np.array(
        [labels[i] if ok else None for i, ok in zip(index, finite)], dtype=object
    )
    return classes, limits
