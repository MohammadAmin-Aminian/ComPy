# SPDX-License-Identifier: GPL-3.0-only
"""Depth-dependent seafloor pressure-noise limits from surface waves and a measured floor.

Idea (W. Crawford, BRUIT-FM, December 2026): the noise of a seafloor pressure gauge is, at each period, either the
pressure of free surface gravity waves seen through the water column (infragravity waves at every depth, swell on
the shelf) or a floor that does not fall with depth in that way (microseisms, instrument noise). The waves measured
at each site are propagated *up* to the sea surface inside a validated band, their statistics across sites are a
description of the sea surface, and these statistics propagated *down* to any water depth and combined with the
measured floor give a pressure limit for that depth.

Linear wave theory (Dean and Dalrymple, 1991)
--------------------------------------------
For a free linear surface gravity wave of angular frequency ``omega = 2 pi f`` over a flat bottom at depth ``h``

    omega**2 = g k tanh(k h)                                    (dispersion relation, solved by swell.wavenumber)
    p_b = rho g eta / cosh(k h)                                 (dynamic pressure at the seafloor)

so that power spectral densities convert with the squared transfer function

    S_p(f) [Pa^2/Hz] = (rho g)**2 / cosh(k h)**2 * S_eta(f) [m^2/Hz]
    S_eta(f) [m^2/Hz] = cosh(k h)**2 / (rho g)**2 * S_p(f) [Pa^2/Hz]

``rho`` (kg/m^3) and ``g`` (m/s^2) come from the settings (``physics``). Upward propagation multiplies by
``cosh(k h)**2``, which grows without bound at short periods and large depths; it amplifies the floor as much as the
waves, so it is done only where the measured level stands ``snr_db`` above the floor and ``cosh(k h) <= max_cosh``.
Everywhere else the surface estimate is NaN: masked, never extrapolated.

Caveats (repeated in METHODS.md)
--------------------------------
* Free waves only. Near coasts a large part of the infragravity energy is bound to swell groups (it travels with the
  group velocity of the swell, not with its own free-wave wavenumber) or is trapped as edge waves; neither obeys the
  free dispersion relation, so the transfer ``1 / cosh(k h)`` is wrong for them. Surface levels derived from shelf
  gauges (Cascadia 7D/YR, Alaska XO, North Carolina YO) are those of an equivalent free-wave field.
* Swell is propagated only for gauges where a swell peak is detected (spectrum group "swell peak"); in deep water the
  swell is buried under the microseism floor and the ``cosh`` cap removes it anyway.
* Seafloor compliance: the pressure of long waves deforms the seafloor; the gauge measures the pressure, so the
  transfer above is not changed at first order, but a seismometer next to it sees a compliance signal. The
  pressure-vertical coupling is not used here.
* Flat bottom, no current, no dissipation between surface and seafloor; uniform density.
* The floor (instrument + microseism) is an input: one curve per sensor type (default) or the gauge's own low
  percentile; the result depends on that choice.
* The surface statistics are censored: a bin enters only where the waves stand ``snr_db`` above the floor and
  ``cosh(k h) <= max_cosh``, so quiet sites and deep sites at short periods drop out. The low percentiles are biased
  high, and the population of sites changes with period (at 30 s only gauges shallower than about 1200 m pass the cap).
* One surface climate for every depth is an assumption: infragravity waves are stronger over the shelf than over the
  deep ocean (generation at the coast, trapping, shoaling), so the high percentiles come mostly from shallow gauges and
  the low ones from deep gauges. The ``depth_class`` stratum is there to measure this before the pooled statistics are
  propagated to all depths.
"""

from __future__ import annotations

import copy
import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

from . import classify, swell
from .config import _merge

LN10 = np.log(10.0)

DEFAULTS: dict = {
    "physics": {
        # Density of the water column used in p = rho g eta / cosh(k h); near-surface sea water. Assumption to check.
        "water_density_kg_m3": 1025.0,
        "gravity_m_s2": swell.GRAVITY_M_S2,  # 9.81, the value of the atlas
    },
    # Period bands (s) in which waves are propagated. IG for every usable gauge, swell only where detected.
    "bands_s": {"ig": [30.0, 300.0], "swell": [8.0, 30.0]},
    "validity": {
        "snr_db": 10.0,  # measured level at least this far above the floor
        "max_cosh": 100.0,  # cosh(k h) cap (40 dB of loss in power)
        "floor": "sensor_type",  # "sensor_type": one floor curve per type; "own": the gauge's own low percentile
        "own_floor_percentile": 5,  # percentile of the gauge's own window levels used with floor = "own"
        "subtract_floor": False,  # True: remove the floor power before propagating (unbiased; less robust)
        "nyquist_fraction": 0.4,  # as population.nyquist_fraction of the atlas
    },
    # Usable period range [shortest, longest] (s) of each sensor model, used when the channel table has no
    # f_lo_hz / f_hi_hz of its own. null means no limit on that side. Keys are classify.brand() names, then the
    # sensor types of classify.sensor_type() as a fallback. Defaults chosen on 9 Dec 2026, TO BE CHECKED (TOMORROW.md).
    "instrument_band_s": {
        "Paroscientific APG": [None, None],
        "Unknown APG": [None, None],
        "INSU DPG5004": [None, 200.0],
        "LDEO DPG": [None, 200.0],
        "SIO Cox-Webb DPG": [None, 200.0],
        "Generic DPG": [None, 200.0],
        "HTI hydrophone": [None, 50.0],
        "DEPAS hydrophone": [None, 50.0],
        "OAS hydrophone": [None, 30.0],
        "ITC hydrophone": [None, 30.0],
        "EDO hydrophone": [None, 30.0],
        "HTI-94-SSQ hydrophone (2-30 kHz)": [None, 1.0],
        "Generic hydrophone": [None, 30.0],
        "APG": [None, None],
        "DPG": [None, 200.0],
        "Hydrophone": [None, 30.0],
    },
    "swell": {
        # a gauge has a swell peak when its spectrum group is one of these labels, or its swell_bump column is true
        "group_labels": ["swell peak", "1", 1],
    },
    "statistics": {
        "percentiles": [5, 25, 50, 75, 95],
        "min_sites": 3,  # fewer sites at a period: NaN
        "short_record_days": 7.0,  # records shorter than this are counted as short (YR ~2 d, YO 4-8 d)
        "abs_latitude_bins": [
            0.0,
            23.5,
            40.0,
            55.0,
            91.0,
        ],  # the latitude classes of atlas.pipeline
        "abs_latitude_labels": [
            "0-23.5 (tropics)",
            "23.5-40",
            "40-55",
            ">55 (subpolar)",
        ],
        # depth classes of the gauges (m): the static limits are for < 500 m and > 1000 m
        "depth_bins_m": [0.0, 500.0, 1000.0, 12000.0],
        "depth_labels": ["<500 m (shallow)", "500-1000 m", ">1000 m (deep)"],
        "strata": [
            "all",
            "basin",
            "abs_latitude",
            "hemisphere_season",
            "sensor_type",
            "depth_class",
        ],
        # gauges left out of the surface statistics (their site estimate is still written), gauge id -> reason.
        # Filled per run (10 Dec 2026: five gauges whose surface IG level is 20-40 dB off every neighbour).
        "exclude_gauges": {},
    },
    "limits": {
        "rule": "max",  # "max" or "sum": OPEN QUESTION for W. Crawford
        "target_depths_m": [50, 100, 200, 500, 1000, 2000, 4000],
        "surface_percentiles": [5, 50, 95],
        # Which surface statistics are sent down to a target depth (decided 10 Dec 2026 by M.-A. Aminian: the shelf IG
        # level is 9-12 dB above the deep one at 100-200 s, more than the spread, so one pooled climate is wrong):
        # "depth_matched": the depth_class stratum given by depth_matched_classes for that target depth (the pooled
        # "all" stratum if that class has no row); "pooled": the "all" stratum for every depth (the 9 Dec behaviour).
        "statistics": "depth_matched",
        # [shallowest target (m), deepest target (m, exclusive), depth_class label]
        "depth_matched_classes": [
            [0.0, 750.0, "<500 m (shallow)"],
            [750.0, 1.0e9, ">1000 m (deep)"],
        ],
        # Long-period end of the wave term: instead of dropping to the floor at the last period with a surface
        # statistic (about 35 dB at 300 s), the wave level is ramped (raised cosine in dB against log period) from its
        # last value to taper_below_floor_db under the floor over taper_decades. 0 or None: hard edge (9 Dec behaviour).
        "taper_decades": 0.25,
        "taper_below_floor_db": 20.0,
    },
    # Paths of a run (compy-pressure-depth-limits run); see depth_limits_cli for the file contract.
    "inputs": {
        "gauges_csv": None,
        "spectra_npz": None,
        "floors_csv": None,
        "static_limits_csv": None,
    },
    "output_dir": None,
}

RULES = ("max", "sum")


def load_settings(path=None, **overrides) -> dict:
    """Settings: :data:`DEFAULTS`, then a JSON/YAML file, then keyword overrides (nested dicts), as ``config.load``."""
    cfg = copy.deepcopy(DEFAULTS)
    if path:
        text = Path(path).read_text()
        if str(path).endswith((".yaml", ".yml")):
            import yaml

            data = yaml.safe_load(text)
        else:
            data = json.loads(text)
        cfg = _merge(cfg, data)
    cfg = _merge(cfg, overrides)
    if cfg["limits"]["rule"] not in RULES:
        raise ValueError(
            f"limits.rule must be one of {RULES}, not {cfg['limits']['rule']!r}"
        )
    if cfg["validity"]["floor"] not in ("sensor_type", "own"):
        raise ValueError("validity.floor must be 'sensor_type' or 'own'")
    return cfg


# ------------------------------------------------------------------------------------------- unit helpers
def psd_to_db(psd) -> np.ndarray:
    """``10 log10(psd)``; 0 gives -inf, NaN stays NaN. dB re 1 Pa^2/Hz for pressure, re 1 m^2/Hz for elevation."""
    with np.errstate(divide="ignore", invalid="ignore"):
        return 10.0 * np.log10(np.asarray(psd, dtype=float))


def db_to_psd(level_db) -> np.ndarray:
    """Inverse of :func:`psd_to_db`."""
    return 10.0 ** (np.asarray(level_db, dtype=float) / 10.0)


def _depth_against_periods(depth_m, ndim: int) -> np.ndarray:
    """Depth array shaped to broadcast against arrays whose last axis is the period axis."""
    depth = np.asarray(depth_m, dtype=float)
    if ndim > 1 and depth.ndim == ndim - 1:
        depth = depth[..., None]
    return depth


def log10_cosh_kh(
    periods_s, depth_m, gravity: float = swell.GRAVITY_M_S2
) -> np.ndarray:
    """``log10(cosh(k h))`` without overflow, broadcast like :func:`compy_pressure.atlas.swell.wavenumber`."""
    x = np.asarray(swell.relative_depth(periods_s, depth_m, gravity), dtype=float)
    return (np.logaddexp(x, -x) - np.log(2.0)) / LN10


def elevation_to_pressure_db(
    periods_s, depth_m, density: float, gravity: float
) -> np.ndarray:
    """Squared transfer from surface elevation to seafloor pressure, in dB re 1 Pa^2/m^2.

    ``10 log10((rho g)**2 / cosh(k h)**2)``: add it to an elevation level (dB re 1 m^2/Hz) to get the seafloor
    pressure level (dB re 1 Pa^2/Hz); subtract it to go up.
    """
    return 20.0 * np.log10(density * gravity) - 20.0 * log10_cosh_kh(
        periods_s, depth_m, gravity
    )


def surface_to_seafloor(
    periods_s, elevation_psd_m2_hz, depth_m, *, density: float, gravity: float
) -> np.ndarray:
    """Seafloor pressure PSD (Pa^2/Hz) of free linear waves with surface elevation PSD ``elevation_psd_m2_hz`` (m^2/Hz).

    The period axis is the last axis of ``elevation_psd_m2_hz``; ``depth_m`` is a scalar, or one depth per row.
    Downward propagation only divides by ``cosh(k h)**2``, so it is always defined (it may underflow to 0).
    """
    s = np.asarray(elevation_psd_m2_hz, dtype=float)
    depth = _depth_against_periods(depth_m, s.ndim)
    gain_db = elevation_to_pressure_db(periods_s, depth, density, gravity)
    with np.errstate(divide="ignore", invalid="ignore"):
        return db_to_psd(psd_to_db(s) + gain_db)


def seafloor_to_surface(
    periods_s,
    pressure_psd_pa2_hz,
    depth_m,
    *,
    density: float,
    gravity: float,
    max_cosh: float | None = None,
) -> np.ndarray:
    """Surface elevation PSD (m^2/Hz) of free linear waves that give the seafloor pressure PSD (Pa^2/Hz).

    Bins where ``cosh(k h) > max_cosh`` are NaN (never extrapolated); with ``max_cosh=None`` nothing is masked and
    the result may be ``inf`` where ``cosh(k h)**2`` overflows.
    """
    p = np.asarray(pressure_psd_pa2_hz, dtype=float)
    depth = _depth_against_periods(depth_m, p.ndim)
    gain_db = elevation_to_pressure_db(periods_s, depth, density, gravity)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        out = db_to_psd(psd_to_db(p) - gain_db)
    if max_cosh is not None:
        ok = log10_cosh_kh(periods_s, depth, gravity) <= np.log10(max_cosh)
        out = np.where(np.broadcast_to(ok, out.shape), out, np.nan)
    return out


# ------------------------------------------------------------------------------------------- validity
def instrument_band_s(
    brand=None, sensor_type=None, f_lo_hz=None, f_hi_hz=None, fs_hz=None, settings=None
):
    """Usable period range ``(shortest, longest)`` (s) of one channel.

    Order of precedence: the channel's own ``f_lo_hz`` / ``f_hi_hz`` (the atlas channel table: response limit or
    validated cut-off), then ``instrument_band_s[brand]``, then ``instrument_band_s[sensor_type]``. The Nyquist rule
    ``nyquist_fraction * fs_hz`` always caps the short-period side. A channel with neither its own limits nor a known
    brand or type raises: no default is invented for an unknown instrument.
    """
    cfg = settings or DEFAULTS
    table = cfg["instrument_band_s"]

    def _finite(v):
        return v is not None and np.isfinite(float(v)) and float(v) > 0

    short, long_ = 0.0, np.inf
    if brand in table:
        lo, hi = table[brand]
    elif sensor_type in table:
        lo, hi = table[sensor_type]
    elif not (_finite(f_lo_hz) or _finite(f_hi_hz)):
        raise KeyError(
            f"no usable band for brand {brand!r} / sensor type {sensor_type!r}: add it to instrument_band_s "
            "or give the channel's f_lo_hz and f_hi_hz"
        )
    else:
        lo, hi = None, None
    if lo is not None:
        short = float(lo)
    if hi is not None:
        long_ = float(hi)
    # the channel's own limits win over the model defaults
    if _finite(f_lo_hz):
        long_ = 1.0 / float(f_lo_hz)
    if _finite(f_hi_hz):
        short = 1.0 / float(f_hi_hz)
    if _finite(fs_hz):
        short = max(short, 1.0 / (cfg["validity"]["nyquist_fraction"] * float(fs_hz)))
    return short, long_


@dataclass
class ValidityMask:
    """Masks of one gauge on the period grid; ``valid`` is their conjunction. All arrays are boolean."""

    periods_s: np.ndarray
    in_band: np.ndarray  # inside a propagated band (IG, plus swell when detected)
    instrument: np.ndarray  # inside the usable response band of the sensor
    snr: np.ndarray  # measured level >= floor + snr_db
    cosh: np.ndarray  # cosh(k h) <= max_cosh
    finite: np.ndarray  # level and floor finite

    @property
    def valid(self) -> np.ndarray:
        return self.in_band & self.instrument & self.snr & self.cosh & self.finite

    def reason(self) -> np.ndarray:
        """First failed test per period: ``valid``, ``out_of_band``, ``instrument``, ``no_data``, ``cosh``, ``snr``."""
        out = np.full(self.periods_s.shape, "valid", dtype=object)
        for name, ok in (("snr", self.snr), ("cosh", self.cosh), ("no_data", self.finite),
                         ("instrument", self.instrument), ("out_of_band", self.in_band)):  # fmt: skip
            out[~ok] = name
        return out


def band_mask(periods_s, swell_detected: bool, settings=None) -> np.ndarray:
    """Periods inside the IG band, and inside the swell band when the gauge has a swell peak."""
    cfg = settings or DEFAULTS
    p = np.asarray(periods_s, dtype=float)
    lo, hi = cfg["bands_s"]["ig"]
    mask = (p >= lo) & (p <= hi)
    if swell_detected:
        lo, hi = cfg["bands_s"]["swell"]
        mask |= (p >= lo) & (p <= hi)
    return mask


def validity_mask(
    periods_s,
    level_db,
    floor_db,
    depth_m: float,
    *,
    swell_detected: bool,
    usable_band_s: tuple[float, float] = (0.0, np.inf),
    settings=None,
) -> ValidityMask:
    """Where the waves seen by one gauge can be propagated to the surface.

    Parameters
    ----------
    periods_s : array (n,)
    level_db : array (n,)
        Measured seafloor pressure level of the gauge (dB re 1 Pa^2/Hz), e.g. its median spectrum.
    floor_db : array (n,)
        Instrument / microseism floor for this gauge (dB re 1 Pa^2/Hz).
    depth_m : float
    swell_detected : bool
        Propagate the swell band too (spectrum group "swell peak").
    usable_band_s : (float, float)
        Usable period range of the sensor (:func:`instrument_band_s`).
    """
    cfg = settings or DEFAULTS
    v = cfg["validity"]
    p = np.asarray(periods_s, dtype=float)
    level = np.asarray(level_db, dtype=float)
    floor = np.broadcast_to(np.asarray(floor_db, dtype=float), p.shape)
    if level.shape != p.shape:
        raise ValueError("level_db must have one value per period")
    finite = np.isfinite(level) & np.isfinite(floor)
    with np.errstate(invalid="ignore"):
        snr = np.where(finite, level - floor >= v["snr_db"], False)
    cosh = log10_cosh_kh(p, depth_m, cfg["physics"]["gravity_m_s2"]) <= np.log10(
        v["max_cosh"]
    )
    instrument = (p >= usable_band_s[0]) & (p <= usable_band_s[1])
    return ValidityMask(
        p, band_mask(p, swell_detected, cfg), instrument, snr, cosh, finite
    )


# ------------------------------------------------------------------------------------------- one site
@dataclass
class SiteSurfaceEstimate:
    """Surface elevation PSD of one gauge, NaN outside its validated band."""

    gauge: str
    depth_m: float
    periods_s: np.ndarray
    elevation_psd_m2_hz: np.ndarray
    mask: ValidityMask
    swell_detected: bool
    meta: dict = field(default_factory=dict)

    @property
    def valid(self) -> np.ndarray:
        return self.mask.valid

    def summary(self) -> dict:
        """One row for the per-site table: counts of valid periods per band and the validated period range."""
        p, ok = self.periods_s, self.valid
        cfg_ig = self.meta.get("ig_band_s", DEFAULTS["bands_s"]["ig"])
        ig = (p >= cfg_ig[0]) & (p <= cfg_ig[1])
        return dict(
            gauge=self.gauge,
            depth_m=self.depth_m,
            swell_detected=self.swell_detected,
            n_valid=int(ok.sum()),
            n_valid_ig=int((ok & ig).sum()),
            n_valid_swell=int((ok & ~ig).sum()),
            valid_min_period_s=float(p[ok].min()) if ok.any() else np.nan,
            valid_max_period_s=float(p[ok].max()) if ok.any() else np.nan,
            **{
                f"n_{r}": int((self.mask.reason() == r).sum())
                for r in ("snr", "cosh", "instrument", "no_data")
            },
            **{k: v for k, v in self.meta.items() if np.isscalar(v)},
        )


def site_surface_estimate(
    periods_s,
    level_db,
    floor_db,
    depth_m: float,
    *,
    swell_detected: bool,
    usable_band_s: tuple[float, float] = (0.0, np.inf),
    gauge: str = "",
    settings=None,
    meta: dict | None = None,
) -> SiteSurfaceEstimate:
    """Propagate the measured waves of one gauge to the sea surface inside its validated band.

    The measured pressure level (or the level minus the floor power, with ``validity.subtract_floor``) is converted
    to surface elevation with :func:`seafloor_to_surface`; bins outside :func:`validity_mask` are NaN.
    The mask asks that the measured level (waves + floor) stands ``snr_db`` above the floor, so without floor
    subtraction the surface level is biased high by at most ``-10 log10(1 - 10**(-snr_db / 10))``: 0.46 dB at 10 dB.
    """
    cfg = settings or DEFAULTS
    ph = cfg["physics"]
    p = np.asarray(periods_s, dtype=float)
    mask = validity_mask(p, level_db, floor_db, depth_m, swell_detected=swell_detected,
                         usable_band_s=usable_band_s, settings=cfg)  # fmt: skip
    pressure = db_to_psd(level_db)
    if cfg["validity"]["subtract_floor"]:
        pressure = pressure - db_to_psd(np.broadcast_to(floor_db, p.shape))
    with np.errstate(invalid="ignore", over="ignore"):
        eta = seafloor_to_surface(p, np.where(mask.valid, pressure, np.nan), depth_m,
                                  density=ph["water_density_kg_m3"], gravity=ph["gravity_m_s2"])  # fmt: skip
    eta = np.where(mask.valid, eta, np.nan)
    info = dict(meta or {}, ig_band_s=list(cfg["bands_s"]["ig"]))
    return SiteSurfaceEstimate(
        gauge, float(depth_m), p, eta, mask, bool(swell_detected), info
    )


def swell_detected(table: pd.DataFrame, settings=None) -> np.ndarray:
    """Swell flag per gauge: ``spectrum_group`` in ``swell.group_labels`` or a true ``swell_bump`` column."""
    cfg = settings or DEFAULTS
    out = np.zeros(len(table), dtype=bool)
    if "spectrum_group" in table:
        labels = {str(x).strip().lower() for x in cfg["swell"]["group_labels"]}
        out |= (
            table["spectrum_group"]
            .astype(str)
            .str.strip()
            .str.lower()
            .isin(labels)
            .to_numpy()
        )
    if "swell_bump" in table:
        out |= (
            table["swell_bump"]
            .map(lambda x: str(x).strip().lower() in ("true", "1", "yes"))
            .to_numpy()
        )
    return out


def floor_for_gauge(
    sensor_type: str, floors_db: dict, own_floor_db=None, settings=None
) -> np.ndarray:
    """The floor curve of one gauge: its sensor type's curve (default) or its own low percentile (``floor = own``)."""
    cfg = settings or DEFAULTS
    if cfg["validity"]["floor"] == "own":
        if own_floor_db is None:
            raise ValueError(
                "validity.floor = 'own' needs the gauge's own low-percentile curve"
            )
        return np.asarray(own_floor_db, dtype=float)
    if sensor_type not in floors_db:
        raise KeyError(
            f"no floor curve for sensor type {sensor_type!r}; have {sorted(floors_db)}"
        )
    return np.asarray(floors_db[sensor_type], dtype=float)


# ------------------------------------------------------------------------------------------- statistics
def add_strata(table: pd.DataFrame, settings=None) -> pd.DataFrame:
    """Copy of a gauge table with the stratification columns ``all``, ``basin``, ``abs_latitude``, ``hemisphere``,
    ``hemisphere_season`` (when a ``season`` column is given; else ``all seasons``), ``sensor_type`` and
    ``depth_class`` (when a ``depth_m`` column is given).

    Needs ``lat`` and ``lon`` (degrees); ``basin`` is :func:`classify.basin` unless given; ``sensor_type`` is copied
    from ``type`` when missing. A row may be one gauge (whole record) or one gauge-season.
    """
    cfg = settings or DEFAULTS
    st = cfg["statistics"]
    t = table.copy()
    t["all"] = "all"
    if "basin" not in t:
        t["basin"] = [classify.basin(a, b) for a, b in zip(t.lat, t.lon)]
    t["abs_latitude"] = classify.binned(
        np.abs(t.lat), st["abs_latitude_bins"], st["abs_latitude_labels"]
    )
    t["hemisphere"] = np.where(t.lat >= 0, "north", "south")
    season = (
        t["season"].astype(str)
        if "season" in t
        else pd.Series("all seasons", index=t.index)
    )
    t["hemisphere_season"] = t["hemisphere"] + " " + season
    if "sensor_type" not in t and "type" in t:
        t["sensor_type"] = t["type"]
    if "depth_m" in t:
        t["depth_class"] = classify.binned(
            t["depth_m"], st["depth_bins_m"], st["depth_labels"]
        )
    return t


def surface_statistics(
    periods_s, elevation_psd_m2_hz, table: pd.DataFrame, strata=None, settings=None
) -> pd.DataFrame:
    """Percentiles of the surface elevation PSD across sites, per stratum and period.

    Parameters
    ----------
    periods_s : array (n_periods,)
    elevation_psd_m2_hz : array (n_rows, n_periods)
        Surface elevation PSD of each row of ``table`` (NaN outside its validated band).
    table : DataFrame
        One row per site (or site-season) with the stratum columns of :func:`add_strata` and ``record_days``.
    strata : list of str, optional
        Column names to stratify by (default ``statistics.strata``).

    Returns
    -------
    DataFrame, long format: ``stratum``, ``value``, ``period_s``, ``n_sites`` (finite values at that period),
    ``record_days`` (their total record length), ``n_short`` (sites shorter than ``short_record_days``),
    ``short_only`` (every site short), and ``p<q>_m2_hz`` and ``p<q>_db`` (dB re 1 m^2/Hz) for each percentile; the
    percentiles are NaN where fewer than ``min_sites`` sites have a value. Percentiles are taken on dB values
    (they are order statistics, so only the interpolation between two sites depends on this choice).
    """
    cfg = settings or DEFAULTS
    st = cfg["statistics"]
    p = np.asarray(periods_s, dtype=float)
    s = np.atleast_2d(np.asarray(elevation_psd_m2_hz, dtype=float))
    if s.shape != (len(table), p.size):
        raise ValueError(
            "elevation_psd_m2_hz must have one row per table row and one column per period"
        )
    if "record_days" not in table:
        raise ValueError("table needs a record_days column")
    days = table["record_days"].to_numpy(dtype=float)
    short = days < st["short_record_days"]
    levels = psd_to_db(s)
    levels = np.where(
        np.isfinite(levels), levels, np.nan
    )  # a zero PSD (-inf dB) is not a value
    qs = list(st["percentiles"])
    rows = []
    for stratum in strata or st["strata"]:
        if stratum not in table:
            raise KeyError(f"no column {stratum!r} in the table (see add_strata)")
        for value, idx in table.groupby(
            stratum, observed=True, sort=True
        ).indices.items():
            block, d, sh = levels[idx], days[idx], short[idx]
            fin = np.isfinite(block)
            n = fin.sum(axis=0)
            with np.errstate(all="ignore"), _quiet():
                pct = (
                    np.nanpercentile(block, qs, axis=0)
                    if len(idx)
                    else np.full((len(qs), p.size), np.nan)
                )
            pct = np.where(n >= st["min_sites"], pct, np.nan)
            for j in range(p.size):
                row = dict(stratum=stratum, value=value, period_s=p[j], n_sites=int(n[j]),
                           record_days=float(d[fin[:, j]].sum()), n_short=int(sh[fin[:, j]].sum()),
                           short_only=bool(n[j] > 0 and sh[fin[:, j]].all()))  # fmt: skip
                for k, q in enumerate(qs):
                    row[f"p{q:g}_db"] = pct[k, j]
                    row[f"p{q:g}_m2_hz"] = db_to_psd(pct[k, j])
                rows.append(row)
    return pd.DataFrame(rows)


class _quiet:
    """Silence 'All-NaN slice' warnings of nanpercentile (empty periods are expected)."""

    def __enter__(self):
        import warnings

        self._w = warnings.catch_warnings()
        self._w.__enter__()
        warnings.simplefilter("ignore", RuntimeWarning)

    def __exit__(self, *exc):
        return self._w.__exit__(*exc)


# ------------------------------------------------------------------------------------------- limits
def combine(
    wave_pa2_hz, floor_pa2_hz, rule: str = "max"
) -> tuple[np.ndarray, np.ndarray]:
    """Combine a wave-driven pressure PSD and a floor PSD (both Pa^2/Hz).

    ``rule="max"`` (default): the larger of the two. ``rule="sum"``: their power sum (independent processes).
    Where the wave curve is NaN (no validated surface statistic at that period) the floor alone is returned.

    Returns
    -------
    (limit, source) : limit in Pa^2/Hz, and per bin ``"wave"``, ``"floor"`` or ``"none"`` (both NaN): which term
    dominates (for ``"sum"``: the larger contribution).
    """
    if rule not in RULES:
        raise ValueError(f"rule must be one of {RULES}")
    w, f = np.broadcast_arrays(
        np.asarray(wave_pa2_hz, dtype=float), np.asarray(floor_pa2_hz, dtype=float)
    )
    if rule == "max":
        limit = np.fmax(w, f)
    else:
        limit = np.where(np.isnan(w), f, np.where(np.isnan(f), w, w + f))
    source = np.full(w.shape, "none", dtype=object)
    source[np.isfinite(f)] = "floor"
    with np.errstate(invalid="ignore"):
        source[np.isfinite(w) & ~(w <= f)] = "wave"
    return limit, source


def depth_limits(
    periods_s,
    surface_elevation_psd_m2_hz,
    floor_pa2_hz,
    depths_m,
    *,
    rule: str | None = None,
    settings=None,
) -> dict:
    """Depth-dependent limit: a surface statistic propagated down to each depth, combined with the floor.

    Parameters
    ----------
    periods_s : array (n_periods,)
    surface_elevation_psd_m2_hz : array (n_periods,)
        One surface statistic (for example the 95th percentile of :func:`surface_statistics`), NaN where unknown.
    floor_pa2_hz : array (n_periods,) or (n_depths, n_periods)
        Measured instrument / microseism floor (Pa^2/Hz).
    depths_m : array (n_depths,)
    rule : "max" or "sum" (default ``limits.rule``)

    Returns
    -------
    dict with ``depths_m``, ``periods_s``, ``wave_pa2_hz``, ``floor_pa2_hz``, ``limit_pa2_hz`` (all
    ``(n_depths, n_periods)``), ``limit_db`` (dB re 1 Pa^2/Hz), ``source`` and ``rule``.
    """
    cfg = settings or DEFAULTS
    ph = cfg["physics"]
    rule = rule or cfg["limits"]["rule"]
    p = np.asarray(periods_s, dtype=float)
    depths = np.atleast_1d(np.asarray(depths_m, dtype=float))
    eta = np.broadcast_to(
        np.asarray(surface_elevation_psd_m2_hz, dtype=float), (depths.size, p.size)
    )
    wave = surface_to_seafloor(
        p, eta, depths, density=ph["water_density_kg_m3"], gravity=ph["gravity_m_s2"]
    )
    floor = np.broadcast_to(np.asarray(floor_pa2_hz, dtype=float), wave.shape)
    tapered = np.zeros(wave.shape, dtype=bool)
    decades = cfg["limits"].get("taper_decades")
    if decades:
        wave, tapered = taper_long_edge(
            p, wave, floor, decades, cfg["limits"].get("taper_below_floor_db", 20.0)
        )
    limit, source = combine(wave, floor, rule)
    return dict(depths_m=depths, periods_s=p, wave_pa2_hz=wave, floor_pa2_hz=np.array(floor),
                limit_pa2_hz=limit, limit_db=psd_to_db(limit), source=source, rule=rule, tapered=tapered)  # fmt: skip


def taper_long_edge(
    periods_s, wave_pa2_hz, floor_pa2_hz, decades: float, below_floor_db: float = 20.0
):
    """Smooth end of the wave term beyond its longest finite period (per row).

    For a row whose wave term is finite up to period ``T_e`` and NaN beyond, the bins with
    ``x = log10(T / T_e) / decades`` in (0, 1] get ``L(T) = L_e + s(x) (F(T) - below_floor_db - L_e)`` in dB, with
    ``s(x) = (1 - cos(pi x)) / 2``, ``L_e`` the wave level at ``T_e`` and ``F`` the floor: the wave level leaves its
    last value with zero slope and ends ``below_floor_db`` under the floor, where it no longer counts in either rule.
    Bins beyond ``x = 1`` stay NaN. This is a presentation choice for the band edge, not physics: no surface statistic
    exists there. Returns ``(wave, tapered)``; ``tapered`` marks the filled bins.
    """
    p = np.asarray(periods_s, dtype=float)
    w = np.array(wave_pa2_hz, dtype=float, copy=True)
    f = np.broadcast_to(np.asarray(floor_pa2_hz, dtype=float), w.shape)
    tapered = np.zeros(w.shape, dtype=bool)
    if not decades or decades <= 0:
        return w, tapered
    lw, lf = psd_to_db(w), psd_to_db(f)
    for r in range(w.shape[0]):
        fin = np.where(np.isfinite(lw[r]))[0]
        if fin.size == 0:
            continue
        e = fin[-1]
        x = np.log10(p / p[e]) / decades
        k = np.where((x > 0) & (x <= 1) & np.isfinite(lf[r]))[0]
        if k.size == 0:
            continue
        s = 0.5 * (1.0 - np.cos(np.pi * x[k]))
        w[r, k] = db_to_psd(lw[r, e] + s * (lf[r, k] - below_floor_db - lw[r, e]))
        tapered[r, k] = True
    return w, tapered


def target_surface(stats: pd.DataFrame, depths_m, percentile, settings=None):
    """Surface statistic sent down to each target depth (``limits.statistics``).

    ``stats`` is the table of :func:`surface_statistics` (with the ``all`` and, for ``"depth_matched"``, the
    ``depth_class`` strata). Returns ``(surface, used)``: an array ``(n_depths, n_periods)`` in m^2/Hz and, per depth,
    the stratum value used (``"all"`` when pooled, or when the matched class has no row).
    """
    cfg = settings or DEFAULTS
    lim = cfg["limits"]
    col = f"p{percentile:g}_m2_hz"
    pooled = stats[stats.stratum == "all"].sort_values("period_s")[col].to_numpy(float)
    out, used = [], []
    for d in np.atleast_1d(np.asarray(depths_m, dtype=float)):
        label = "all"
        if lim.get("statistics", "pooled") == "depth_matched":
            for lo, hi, lab in lim["depth_matched_classes"]:
                if lo <= d < hi:
                    label = lab
            rows = stats[
                (stats.stratum == "depth_class") & (stats.value == label)
            ].sort_values("period_s")
            if len(rows) == pooled.size:
                out.append(rows[col].to_numpy(float))
                used.append(label)
                continue
            label = "all"
        elif lim.get("statistics", "pooled") != "pooled":
            raise ValueError("limits.statistics must be 'depth_matched' or 'pooled'")
        out.append(pooled)
        used.append(label)
    return np.vstack(out), used


def limits_table(result: dict) -> pd.DataFrame:
    """Long table of :func:`depth_limits`: one row per depth and period."""
    d, p = result["depths_m"], result["periods_s"]
    dd, pp = np.meshgrid(d, p, indexing="ij")
    return pd.DataFrame(dict(
        depth_m=dd.ravel(), period_s=pp.ravel(), frequency_hz=1.0 / pp.ravel(),
        wave_db=psd_to_db(result["wave_pa2_hz"]).ravel(), floor_db=psd_to_db(result["floor_pa2_hz"]).ravel(),
        limit_db=result["limit_db"].ravel(), source=result["source"].ravel(), rule=result["rule"],
        tapered=np.asarray(result.get("tapered", np.zeros(dd.shape, bool))).ravel(),
    ))  # fmt: skip
