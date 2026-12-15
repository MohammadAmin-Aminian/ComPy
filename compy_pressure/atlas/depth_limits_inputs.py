# SPDX-License-Identifier: GPL-3.0-only
"""Inputs of ``compy-pressure-depth-limits`` built from an atlas build (``compy-pressure-depth-limits inputs``).

From the tables of an atlas build (``population.csv``, ``settings.json``, ``screen_days.csv``) and the native-rate window
spectra (``<native>/<NET>/<seed_id>.npz``), with the window screens and the band rule of the atlas (rule ``"V"`` by
default), one pass over the gauges gives:

* ``gauges.csv``: one row per gauge of the atlas (``in_atlas``) with the columns of the input contract
  (:data:`depth_limits_cli.REQUIRED_GAUGE_COLUMNS`), ``brand``, ``fs``, ``net``, ``basin``, ``f_lo_hz`` / ``f_hi_hz``
  (the narrowest band of the channel's response epochs) and, if a group table is given, ``spectrum_group``;
* ``spectra.npz``: per gauge and period, the median, 5 % and 95 % of the kept window levels inside the band
  (``level_db``, ``own_floor_db``, ``p95_db``; NaN where fewer than ``windows.min_windows_per_period`` windows) and the
  number of windows;
* ``static_limits.csv`` (5 % and 95 %) and ``static_limits_all_columns.csv`` (5/50/95 % and gauge counts): the
  station-balanced noise model of each depth range (one histogram of window levels per gauge and period, each gauge
  counted once, a curve only where at least ``min_gauges`` gauges contribute), the method of the atlas models;
* ``floors_deep5.csv``, ``floors_deep50.csv``: per sensor type, the 5 % and 50 % model of the gauges deeper than
  ``floor_depth_m``; ``floors_notch.csv``: the 5 % curve held at its running minimum from the secondary-microseism peak
  to longer periods (:func:`notch_held`), the floor used by the run of 10 Dec 2026;
* ``inputs_report.json``: counts, the notch of each type, and the check that the all-gauge model equals ``check_npz``
  when given (the deck's ``density_rule_V.npz``).

Why a notch-held floor: at 100-300 s infragravity waves reach every depth, so the 5 % curve of the deep gauges is itself
made of waves there. Used as the floor of the SNR test it rejects real waves (on 10 Dec 2026: 198 instead of 259 gauges
with a valid surface estimate, most gauges deeper than 3000 m lost). The lowest level a sensor type reaches without
waves is the bottom of its noise notch, between the microseism and the infragravity band.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import pandas as pd

from . import band_rule, cube, models, native

#: dB edges of the level histograms (those of the deck's rule-V models)
EDGES_DB = np.arange(-150.0, 130.0 + 0.5, 1.0)
SENSOR_TYPES = ("APG", "DPG", "Hydrophone")
#: depth ranges of the static limits: label -> (shallowest, deepest, shallowest included); depths in m, None = open.
#: W. Crawford's two static limits (< 500 m, > 1000 m) and the deck's 350 m split (< 350, >= 350 m).
DEFAULT_STATIC_RANGES = {
    "shallow <500 m": (None, 500.0, True),
    "deep >1000 m": (1000.0, None, False),
    "shallow <350 m": (None, 350.0, True),
    "deep >=350 m": (350.0, None, True),
}
#: labels of the spectrum groups of the deck (tables/cluster3_labels.csv, column ``group``)
GROUP_NAMES = {1: "swell peak", 2: "weak notch", 3: "deep notch"}
WINDOW_DAYS = 1.5 / 24.0  # 3-h windows at 50 % overlap: one new window every 1.5 h


# ------------------------------------------------------------------------------------------- pure helpers
def static_ranges(shallow_max_m=None, deep_min_m=None) -> dict:
    """:data:`DEFAULT_STATIC_RANGES` plus a shallow set ``< shallow_max_m`` and a deep set ``> deep_min_m`` if given.

    The labels (``"shallow <X m"``, ``"deep >Y m"``) are those read by :mod:`depth_limits_formulas`.
    """
    ranges = dict(DEFAULT_STATIC_RANGES)
    if shallow_max_m is not None:
        ranges[f"shallow <{float(shallow_max_m):g} m"] = (
            None,
            float(shallow_max_m),
            True,
        )
    if deep_min_m is not None:
        ranges[f"deep >{float(deep_min_m):g} m"] = (float(deep_min_m), None, False)
    return ranges


def in_range(depth_m: float, rng) -> bool:
    """``rng = (lo, hi, lo_included)``: ``lo <= depth`` (or ``lo < depth``) and ``depth < hi``; None = open side."""
    lo, hi, closed = rng
    ok_lo = lo is None or (depth_m >= lo if closed else depth_m > lo)
    return ok_lo and (hi is None or depth_m < hi)


def summarise_levels(levels_db, min_windows: int, percentiles=(5, 50, 95)):
    """Percentiles of the window levels ``(n_windows, n_periods)`` per period; NaN with fewer than ``min_windows``.

    Returns ``(dict q -> array, n_windows per period)``.
    """
    lv = np.asarray(levels_db, float)
    n = np.isfinite(lv).sum(axis=0)
    with np.errstate(all="ignore"):
        import warnings

        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            q = (
                np.nanpercentile(lv, list(percentiles), axis=0)
                if lv.shape[0]
                else np.full((len(percentiles), lv.shape[1]), np.nan)
            )
    ok = n >= min_windows
    return {p: np.where(ok, q[k], np.nan) for k, p in enumerate(percentiles)}, n


class BalancedModel:
    """Station-balanced level model: one normalised histogram per gauge and period, summed over gauges."""

    def __init__(self, n_periods: int, edges=EDGES_DB):
        self.edges = np.asarray(edges, float)
        self.H = np.zeros((n_periods, self.edges.size - 1))
        self.cover = np.zeros(n_periods)
        self.gauges = 0

    def add(self, levels_db):
        lv = np.asarray(levels_db, float)
        h = cube.histogram(lv, np.zeros(len(lv), int), self.edges)[0].astype(float)
        tot = h.sum(axis=1, keepdims=True)
        self.H += np.divide(h, tot, out=np.zeros_like(h), where=tot > 0)
        self.cover += tot[:, 0] > 0
        self.gauges += 1

    def curves(self, percentiles=(5, 50, 95), min_gauges: int = 8):
        """Percentile curves (dB), NaN where fewer than ``min_gauges`` gauges have a level."""
        pct, _ = models.percentiles(self.H, self.cover, self.edges, list(percentiles))
        return {
            p: np.where(self.cover >= min_gauges, pct[p], np.nan) for p in percentiles
        }


def notch_held(periods_s, curve_db, peak_band_s=(2.0, 10.0)):
    """The curve held at its running minimum from its peak in ``peak_band_s`` (the secondary microseism) onwards.

    Before the peak the curve is unchanged; after it, each value is the lowest value met since the peak, so the
    infragravity rise of the curve at long periods is replaced by the level of the bottom of the noise notch. Beyond the
    last finite value the last held value is kept. Returns ``(held, info)`` with the periods of the peak and the notch.
    """
    p = np.asarray(periods_s, float)
    y = np.asarray(curve_db, float)
    out = y.copy()
    cand = np.where((p >= peak_band_s[0]) & (p <= peak_band_s[1]) & np.isfinite(y))[0]
    if cand.size == 0:
        raise ValueError(
            f"no finite value between {peak_band_s[0]:g} and {peak_band_s[1]:g} s"
        )
    i0 = int(cand[np.argmax(y[cand])])
    for j in range(i0 + 1, p.size):
        prev = out[j - 1]
        out[j] = min(y[j], prev) if np.isfinite(y[j]) and np.isfinite(prev) else prev
    after = np.where(np.arange(p.size) > i0, y, np.nan)
    jmin = int(np.nanargmin(after))
    return out, dict(
        peak_s=float(p[i0]), notch_s=float(p[jmin]), notch_db=float(y[jmin])
    )


# ------------------------------------------------------------------------------------------- one gauge
def gauge_window_levels(row, native_dir, cfg, screen_days, rule="V"):
    """Kept window levels of one gauge inside its band (NaN outside), and its narrowest band.

    ``row`` is a row of ``population.csv``; ``cfg`` the atlas ``settings.json``; ``screen_days`` its
    ``screen_days.csv``. Same screens, gain and per-window band limits as the atlas models of rule ``rule``.
    Returns ``(levels_db, f_lo_hz, f_hi_hz)``.
    """
    z = np.load(
        Path(native_dir) / row.seed_id.split(".")[0] / f"{row.seed_id}.npz",
        allow_pickle=True,
    )
    drop = screen_days[screen_days.key == row.seed_id].day.values
    keep, _ = cube.screen_windows(z, cfg, drop_days=drop if len(drop) else None)
    lv = z["levels_db"][keep].astype(float) + float(row.gain_db)
    ep = np.asarray(z["epoch_index"], int)[keep]
    lctx = np.asarray(z["long_context_ok"], bool)[keep]
    pz = (
        float(row.f_lo_hz_before)
        if str(row.f_lo_source).startswith("validated")
        else np.nan
    )
    lim = band_rule.channel_limits(row.type, float(row.fs), np.atleast_2d(np.asarray(z["response_db"], float)),
                                   np.asarray(z["periods"], float), pz, {"rule": rule}, depth_m=float(row.depth_m),
                                   dpg_validated=bool(row.dpg_validated), f_hi_data_hz=float(row.f_hi_data_hz))  # fmt: skip
    f_lo_w, f_hi_w = band_rule.window_limits(lim, ep, lctx)
    m = band_rule.band_mask(
        f_lo_w, f_hi_w, np.asarray(native.GRID, float)
    ) & np.isfinite(lv)
    return (
        np.where(m, lv, np.nan),
        float(np.max(lim.f_lo_hz)),
        float(np.min(lim.f_hi_hz)),
    )


# ------------------------------------------------------------------------------------------- whole build
def build_inputs(atlas_tables, native_dir, out_dir, *, groups_csv=None, rule="V", static_ranges=None,
                 min_gauges: int = 8, floor_depth_m: float = 1000.0, floor_min_gauges: int = 3,
                 peak_band_s=(2.0, 10.0), check_npz=None, progress=True, percentiles=(5, 50, 95)) -> dict:  # fmt: skip
    """Write the inputs of a depth-limits run (see the module docstring); returns the report dictionary.

    ``percentiles`` adds percentile curves of the static sets to ``static_limits_all_columns.csv`` (5, 50 and 95 are
    always written; ``static_limits.csv`` keeps only 5 and 95).
    """
    tables, out = Path(atlas_tables), Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    cfg = json.loads((tables / "settings.json").read_text())
    sd = pd.read_csv(tables / "screen_days.csv")
    pop = pd.read_csv(tables / "population.csv", low_memory=False)
    g = pop[pop.in_atlas.astype(bool)].reset_index(drop=True)
    grid = np.asarray(native.GRID, float)
    min_windows = int(cfg["windows"]["min_windows_per_period"])
    ranges = dict(static_ranges or DEFAULT_STATIC_RANGES)
    acc = {"all": BalancedModel(grid.size)}
    acc.update({k: BalancedModel(grid.size) for k in ranges})
    acc.update({f"floor {t}": BalancedModel(grid.size) for t in SENSOR_TYPES})
    n = len(g)
    med, p5, p95, nwin = (np.full((n, grid.size), np.nan) for _ in range(4))
    kept, f_lo, f_hi = np.zeros(n, int), np.zeros(n), np.zeros(n)
    t0 = time.time()
    for i, r in enumerate(g.itertuples()):
        lv, f_lo[i], f_hi[i] = gauge_window_levels(r, native_dir, cfg, sd, rule=rule)
        kept[i] = len(lv)
        q, nwin[i] = summarise_levels(lv, min_windows)
        p5[i], med[i], p95[i] = q[5], q[50], q[95]
        acc["all"].add(lv)
        for k, rng in ranges.items():
            if in_range(float(r.depth_m), rng):
                acc[k].add(lv)
        if float(r.depth_m) > floor_depth_m and r.type in SENSOR_TYPES:
            acc[f"floor {r.type}"].add(lv)
        if progress and i % 50 == 0:
            print(f"{i}/{n} gauges, {time.time() - t0:.0f} s", flush=True)
    report = dict(gauges=n, by_type=g.type.value_counts().to_dict(), rule=rule,
                  model_gauges={k: v.gauges for k, v in acc.items()})  # fmt: skip
    if check_npz:
        saved = np.load(check_npz, allow_pickle=True)
        full = acc["all"].curves(min_gauges=min_gauges)
        report["check_all_gauge_model_max_db"] = {
            p: float(np.nanmax(np.abs(full[p] - saved[f"rule_{rule}_p{p}"])))
            for p in (5, 50, 95)
        }
        report["check_gauge_medians_max_db"] = float(
            np.nanmax(np.abs(med - saved[f"rule_{rule}_gaugemedian"]))
        )
    # static limits
    pct = sorted(
        {5, 50, 95} | {float(q) if float(q) % 1 else int(q) for q in percentiles}
    )
    st = pd.DataFrame({"period_s": grid})
    for k in ranges:
        c = acc[k].curves(percentiles=pct, min_gauges=min_gauges)
        for p in pct:
            st[f"{k} p{p:g}"] = c[p]
        st[f"{k} gauges"] = acc[k].cover
    st.to_csv(out / "static_limits_all_columns.csv", index=False)
    st[["period_s"] + [c for c in st if c.endswith((" p5", " p95"))]].to_csv(
        out / "static_limits.csv", index=False
    )
    # floors
    f5, f50, fn = (pd.DataFrame({"period_s": grid}) for _ in range(3))
    report["floor_notch"] = {}
    for t in SENSOR_TYPES:
        c = acc[f"floor {t}"].curves(min_gauges=floor_min_gauges)
        f5[t], f50[t] = c[5], c[50]
        fn[t], info = notch_held(grid, c[5], peak_band_s)
        report["floor_notch"][t] = dict(info, gauges=acc[f"floor {t}"].gauges)
    f5.to_csv(out / "floors_deep5.csv", index=False)
    f50.to_csv(out / "floors_deep50.csv", index=False)
    fn.to_csv(out / "floors_notch.csv", index=False)
    # gauge table
    gt = pd.DataFrame({
        "gauge": g.seed_id.astype(str).to_numpy(), "depth_m": g.depth_m.to_numpy(float), "lat": g.lat.to_numpy(float),
        "lon": g.lon.to_numpy(float), "type": g.type.astype(str).to_numpy(), "brand": g.brand.astype(str).to_numpy(),
        "fs": g.fs.to_numpy(float), "net": g.net.astype(str).to_numpy(), "basin": g.basin.astype(str).to_numpy(),
        "record_days": kept * WINDOW_DAYS, "f_lo_hz": f_lo, "f_hi_hz": f_hi,
    })  # fmt: skip
    if groups_csv:
        cl = pd.read_csv(groups_csv).set_index("seed_id")["group"]
        gt["spectrum_group"] = [GROUP_NAMES.get(int(cl[s]), "not classified") if s in cl.index else "not classified"
                                for s in gt.gauge]  # fmt: skip
        report["spectrum_groups"] = gt.spectrum_group.value_counts().to_dict()
    gt.to_csv(out / "gauges.csv", index=False)
    np.savez_compressed(out / "spectra.npz", periods_s=grid, gauge=np.array(gt.gauge.tolist(), dtype=str),
                        level_db=med, own_floor_db=p5, p95_db=p95, n_windows=nwin)  # fmt: skip
    report["seconds"] = round(time.time() - t0, 1)
    (out / "inputs_report.json").write_text(json.dumps(report, indent=1, default=float))
    return report
