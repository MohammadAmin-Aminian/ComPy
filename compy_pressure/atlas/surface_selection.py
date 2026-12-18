"""Which gauges make the sea-surface statistics ``S_eta`` that are sent down to a target depth.

The depth set of :mod:`depth_limits_formulas` sends sea-surface spectra (percentiles across gauges of each gauge's IG
and swell propagated up to the surface) down to any water depth ``h``. Which gauges enter those percentiles matters:
at each period only the gauges that see that period can contribute (swell only from shelf gauges, short IG only from
gauges shallow enough), and the shelf IG is 9-12 dB louder than the open-ocean IG (10 Dec 2026 run). A single pooled
``S_eta`` therefore mixes coastal and open-ocean wave climates differently at each period.

This module gives the selection rules compared on 18 Dec 2026 (answer to W. Crawford, 17 Dec 2026):

``"pooled"``
    every gauge with a valid value (the 17 Dec coefficient tables);
``"depth_matched"``
    gauges shallower than ``shallow_max_m`` serve targets shallower than ``switch_m``, gauges deeper than
    ``deep_min_m`` serve the others (the 10 Dec rule: 500 / 1000 m, switch at 750 m);
``"keep_deepest"``
    only the deepest ``fraction`` of the gauges (same as removing the shallowest ``1 - fraction``);
``"remove_deepest"``
    every gauge except the deepest ``fraction``;
``"eligible"``
    per period ``T`` and target depth ``h``: a gauge at depth ``h_i`` counts when
    ``min(h, H(T / period_factor)) <= h_i <= upper_factor * h``, with ``H(T)`` the depth at which
    ``cosh(k h) = max_cosh`` (:func:`visibility_depth_m`). A gauge at least as deep as the target counts (up to
    ``upper_factor`` times deeper); a shallower gauge counts only if ``T`` is within ``period_factor`` of its own
    shortest visible period, so shelf gauges cannot set the IG of deep targets and abyssal gauges cannot set the IG
    of shelf targets. Defaults 2 and 2 (rule "B" chosen by M.-A. Aminian on 18 Dec 2026).

In every rule a gauge also needs a valid surface value at that period (``valid``), and a percentile is NaN where
fewer than ``min_sites`` gauges count (:func:`surface_percentiles_db`).
"""

from __future__ import annotations

import numpy as np

from . import swell

RULES = ("pooled", "depth_matched", "keep_deepest", "remove_deepest", "eligible")

DEPTH_MATCHED_DEFAULTS = {
    "shallow_max_m": 500.0,
    "deep_min_m": 1000.0,
    "switch_m": 750.0,
}
ELIGIBLE_DEFAULTS = {"period_factor": 2.0, "upper_factor": 2.0, "max_cosh": 100.0}


def visibility_depth_m(
    period_s, max_cosh: float = 100.0, gravity: float = swell.GRAVITY_M_S2
) -> np.ndarray:
    """Depth ``H`` (m) at which waves of ``period_s`` lose ``cosh(k H) = max_cosh`` between surface and seafloor.

    Exact closed form: with ``a = acosh(max_cosh)``, ``k H = a`` and ``omega^2 = g k tanh(a)`` give
    ``H = a g tanh(a) / omega^2``. Gauges deeper than ``H(T)`` cannot see period ``T``.
    """
    p = np.asarray(period_s, dtype=float)
    if max_cosh <= 1:
        raise ValueError("max_cosh must be > 1")
    a = float(np.arccosh(max_cosh))
    omega = 2.0 * np.pi / p
    return a * gravity * np.tanh(a) / omega**2


def deepest_fraction(
    depth_m, fraction: float, keep: bool = True
) -> tuple[np.ndarray, float, int]:
    """Gauges kept when only the deepest ``fraction`` (``keep=True``) or all but the deepest ``fraction`` are kept.

    Gauges are ranked by depth (stable sort, so ties keep their order); ``round(fraction * n)`` gauges are the
    "deepest fraction". Returns ``(mask, cut_m, n_kept)``: ``cut_m`` is the shallowest kept depth when keeping the
    deepest, the deepest kept depth when removing them (NaN if nothing is kept).
    """
    d = np.asarray(depth_m, dtype=float)
    if not 0.0 <= fraction <= 1.0:
        raise ValueError("fraction must be between 0 and 1")
    if np.any(~np.isfinite(d)):
        raise ValueError("depths must be finite")
    n = d.size
    n_deep = int(round(fraction * n))
    order = np.argsort(-d, kind="stable")  # deepest first
    mask = np.zeros(n, dtype=bool)
    if keep:
        mask[order[:n_deep]] = True
    else:
        mask[order[n_deep:]] = True
    if not mask.any():
        return mask, float("nan"), 0
    cut = float(d[mask].min()) if keep else float(d[mask].max())
    return mask, cut, int(mask.sum())


def selection_mask(rule: str, depth_m, valid, periods_s, target_depth_m: float, *, fraction: float | None = None,
                   depth_matched: dict | None = None, eligible: dict | None = None,
                   gravity: float = swell.GRAVITY_M_S2) -> np.ndarray:  # fmt: skip
    """Boolean ``(n_gauges, n_periods)``: which gauges enter ``S_eta`` at each period for one target depth.

    ``valid`` is ``(n_gauges, n_periods)``, True where the gauge has a validated surface value. ``fraction`` is
    needed by ``"keep_deepest"`` and ``"remove_deepest"``; ``depth_matched`` and ``eligible`` override
    :data:`DEPTH_MATCHED_DEFAULTS` and :data:`ELIGIBLE_DEFAULTS`.
    """
    if rule not in RULES:
        raise ValueError(f"rule must be one of {RULES}, not {rule!r}")
    d = np.asarray(depth_m, dtype=float)
    v = np.asarray(valid, dtype=bool)
    p = np.asarray(periods_s, dtype=float)
    if v.shape != (d.size, p.size):
        raise ValueError("valid must be (n_gauges, n_periods)")
    h = float(target_depth_m)
    if not np.isfinite(h) or h <= 0:
        raise ValueError("target depth must be positive (m)")
    if rule == "pooled":
        return v.copy()
    if rule in ("keep_deepest", "remove_deepest"):
        if fraction is None:
            raise ValueError(f"rule {rule!r} needs a fraction")
        rows, _, _ = deepest_fraction(d, fraction, keep=(rule == "keep_deepest"))
        return v & rows[:, None]
    if rule == "depth_matched":
        dm = {**DEPTH_MATCHED_DEFAULTS, **(depth_matched or {})}
        if not dm["shallow_max_m"] <= dm["switch_m"] <= dm["deep_min_m"]:
            raise ValueError("need shallow_max_m <= switch_m <= deep_min_m")
        rows = d < dm["shallow_max_m"] if h < dm["switch_m"] else d > dm["deep_min_m"]
        return v & rows[:, None]
    el = {**ELIGIBLE_DEFAULTS, **(eligible or {})}
    if el["period_factor"] <= 0 or el["upper_factor"] < 1:
        raise ValueError("need period_factor > 0 and upper_factor >= 1")
    lower = np.minimum(
        h, visibility_depth_m(p / el["period_factor"], el["max_cosh"], gravity)
    )  # (n_periods,)
    rows = (d[:, None] >= lower[None, :]) & (d[:, None] <= el["upper_factor"] * h)
    return v & rows


def surface_percentiles_db(
    levels_db, mask, percentiles=(5, 50, 95), min_sites: int = 3
) -> dict:
    """Percentiles (dB) across the selected gauges at each period, as :func:`depth_limits.surface_statistics`.

    ``levels_db`` is ``(n_gauges, n_periods)`` (dB re 1 m^2/Hz, NaN where unknown); ``mask`` the selection. Percentiles
    are taken on dB values with linear interpolation (``numpy.nanpercentile``) and set to NaN where fewer than
    ``min_sites`` gauges count. Returns ``{q: array, ..., "n_sites": int array}``.
    """
    x = np.asarray(levels_db, dtype=float)
    m = np.asarray(mask, dtype=bool) & np.isfinite(x)
    if m.shape != x.shape:
        raise ValueError("mask must have the shape of levels_db")
    y = np.where(m, x, np.nan)
    n = m.sum(axis=0)
    out = {"n_sites": n.astype(int)}
    qs = list(percentiles)
    with np.errstate(all="ignore"):
        import warnings

        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            pct = (
                np.nanpercentile(y, qs, axis=0)
                if x.shape[0]
                else np.full((len(qs), x.shape[1]), np.nan)
            )
    for k, q in enumerate(qs):
        out[q] = np.where(n >= min_sites, pct[k], np.nan)
    return out
