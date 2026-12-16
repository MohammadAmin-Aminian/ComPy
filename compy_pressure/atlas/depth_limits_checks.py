# SPDX-License-Identifier: GPL-3.0-only
"""Checks of a depth-limits run on real gauges (``compy-pressure-depth-limits checks``).

Every function reads the outputs of :func:`depth_limits_cli.run` (``site_surface.npz``, ``site_summary.csv``,
``surface_statistics.csv``) and the inputs of :mod:`depth_limits_inputs`; nothing is changed in them.

* :func:`rolloff_table`: for every bin used as wave signal, the response correction applied there (how far the
  instrument response is below its own passband). A bin with a large correction is a roll-off amplified into "waves"
  unless the sensor type was verified there (rule V: the 7D SIO DPGs against depth-matched APGs).
* :func:`same_network_agreement`: surface level of two sensor types of one network at the same periods (7D DPG vs APG).
* :func:`outlier_screen`: per gauge, the median over its used IG bins of its surface level minus the pooled median;
  gauges beyond ``threshold_db`` are listed for a decision (the run of 10 Dec 2026 left out five of them).
* :func:`coverage_by_bin`: gauges per sensor type with a valid estimate in each statistics bin, IG and swell apart.
* :func:`significant_heights`: Hs = 4 sqrt(band integral) of the percentile curves, against known climate.
* :func:`limits_against_static`: limits of all sensor types (floors = notch-held deep 5 % / 95 % static curves) at the
  target depths, and a table of numbers next to the static limits.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from . import depth_limits as dl
from .depth_limits_inputs import notch_held


def load_run(run_dir, inputs_dir):
    """Everything the checks need: settings, gauges, spectra, site estimates, summary, statistics."""
    run_dir, inputs_dir = Path(run_dir), Path(inputs_dir)
    cfg = json.loads((run_dir / "settings.json").read_text())
    g = pd.read_csv(inputs_dir / "gauges.csv")
    sp = np.load(inputs_dir / "spectra.npz")
    ss = np.load(run_dir / "site_surface.npz")
    if not (ss["gauge"] == g.gauge.to_numpy(str)).all():
        raise ValueError("site_surface.npz and gauges.csv list different gauges")
    summ = pd.read_csv(run_dir / "site_summary.csv", keep_default_na=False)
    excluded = (
        (summ.excluded_reason != "").to_numpy()
        if "excluded_reason" in summ
        else np.zeros(len(g), bool)
    )
    return dict(cfg=cfg, gauges=g, periods=ss["periods_s"], level_db=sp["level_db"], p5_db=sp["own_floor_db"],
                p95_db=sp["p95_db"], eta=ss["elevation_psd_m2_hz"], valid=ss["valid"], summary=summ, excluded=excluded,
                stats=pd.read_csv(run_dir / "surface_statistics.csv"))  # fmt: skip


def band(periods, lo, hi, closed_hi=True):
    p = np.asarray(periods, float)
    return (p >= lo) & ((p <= hi) if closed_hi else (p < hi))


# ------------------------------------------------------------------------------------------- roll-off
def response_correction_db(response_db, periods, passband_s=(0.1, 10.0)):
    """Response correction (dB) per period: passband level minus response, the worst response epoch.

    ``response_db`` is ``(n_epochs, n_periods)`` (the ``response_db`` of a native file). The passband level is the
    highest response between ``passband_s``; for a DC-coupled APG the correction is about 0 everywhere.
    """
    r = np.atleast_2d(np.asarray(response_db, float))
    p = np.asarray(periods, float)
    pb = np.nanmax(np.where(band(p, *passband_s), r, np.nan), axis=1, keepdims=True)
    return np.nanmax(pb - r, axis=0)


def rolloff_table(data, native_dir) -> pd.DataFrame:
    """One row per gauge with used bins: largest and median response correction in them, longest period used."""
    g, P, valid = data["gauges"], data["periods"], data["valid"]
    rows = []
    for i, r in g.iterrows():
        v = valid[i]
        if not v.any():
            continue
        z = np.load(
            Path(native_dir) / r.gauge.split(".")[0] / f"{r.gauge}.npz",
            allow_pickle=True,
        )
        corr = response_correction_db(z["response_db"], z["periods"])
        rows.append(dict(gauge=r.gauge, net=r.net, type=r.type, brand=r.brand, depth_m=r.depth_m, n_used=int(v.sum()),
                         longest_used_s=float(P[v].max()), band_edge_s=float(1 / r.f_lo_hz),
                         max_correction_db=float(np.nanmax(corr[v])), median_correction_db=float(np.nanmedian(corr[v]))))  # fmt: skip
    return pd.DataFrame(rows)


def same_network_agreement(
    data,
    net="7D",
    types=("APG", "DPG"),
    min_depth_m=1000.0,
    periods=(60, 100, 150, 200, 289),
):
    """Median surface level (dB re 1 m^2/Hz) of two sensor types of one network, deeper than ``min_depth_m``."""
    g, P, eta, valid = data["gauges"], data["periods"], data["eta"], data["valid"]
    m = ((g.net == net) & (g.depth_m > min_depth_m)).to_numpy()
    rows = []
    for T in periods:
        j = int(np.argmin(np.abs(P - T)))
        row = dict(period_s=round(float(P[j]), 1))
        for t in types:
            k = m & (g.type == t).to_numpy() & valid[:, j]
            row[f"{t}_n"] = int(k.sum())
            row[f"{t}_median_db"] = (
                float(np.nanmedian(dl.psd_to_db(eta[k, j]))) if k.any() else np.nan
            )
        row["difference_db"] = (
            row[f"{types[1]}_median_db"] - row[f"{types[0]}_median_db"]
        )
        rows.append(row)
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------- outliers
def outlier_screen(data, ig_band_s=(30.0, 300.0), threshold_db=12.0) -> pd.DataFrame:
    """Per gauge with used IG bins: median over them of (surface level - pooled median), and a flag."""
    g, P, eta, valid = data["gauges"], data["periods"], data["eta"], data["valid"]
    pooled = (
        data["stats"]
        .query("stratum == 'all'")
        .sort_values("period_s")
        .p50_db.to_numpy()
    )
    with np.errstate(divide="ignore", invalid="ignore"):
        dev = dl.psd_to_db(eta) - pooled[None, :]
    ig = band(P, *ig_band_s)
    out = g[["gauge", "net", "type", "basin", "depth_m", "record_days"]].copy()
    out["n_ig_bins"] = (valid & ig).sum(axis=1)
    out["deviation_db"] = [
        np.nanmedian(dev[i][valid[i] & ig]) if out.n_ig_bins[i] else np.nan
        for i in range(len(g))
    ]
    out["flag"] = np.abs(out.deviation_db) > threshold_db
    out["excluded"] = data["excluded"]
    return out[out.n_ig_bins > 0].reset_index(drop=True)


# ------------------------------------------------------------------------------------------- coverage, Hs
def coverage_by_bin(
    data, check_periods_ig=(30, 60, 100, 200, 300), check_periods_swell=(10, 15, 20)
) -> pd.DataFrame:
    """Gauges per sensor type with a valid estimate (left-out gauges not counted) in each statistics bin."""
    cfg, g, P = data["cfg"], data["gauges"], data["periods"]
    use = data["valid"] & ~data["excluded"][:, None]
    table = dl.add_strata(g, cfg)
    bands = {"IG": (band(P, *cfg["bands_s"]["ig"]), check_periods_ig),
             "swell": (band(P, *cfg["bands_s"]["swell"], closed_hi=False), check_periods_swell)}  # fmt: skip
    rows = []
    for stratum in cfg["statistics"]["strata"]:
        for value, idx in table.groupby(stratum, observed=True).indices.items():
            for name, (bm, checks) in bands.items():
                ok = use[idx][:, bm].any(axis=1)
                r = dict(stratum=stratum, value=value, band=name, gauges=int(ok.sum()))
                for t in ("APG", "DPG", "Hydrophone"):
                    r[t] = int((ok & (table.type.to_numpy()[idx] == t)).sum())
                for T in checks:
                    r[f"valid_at_{T}s"] = int(
                        use[idx][:, int(np.argmin(np.abs(P - T)))].sum()
                    )
                r["hydrophone_share"] = (
                    r["Hydrophone"] / r["gauges"] if r["gauges"] else np.nan
                )
                flags = []
                if r["gauges"] and r["hydrophone_share"] > 0.5:
                    flags.append("hydrophones > 50 %")
                if (
                    name == "IG"
                    and r.get("valid_at_100s", 0) < cfg["statistics"]["min_sites"]
                ):
                    flags.append(f"< {cfg['statistics']['min_sites']} valid at 100 s")
                r["flag"] = "; ".join(flags)
                rows.append(r)
    return pd.DataFrame(rows)


def significant_height(periods, level_db, band_mask) -> tuple[float, int]:
    """Hs = 4 sqrt(integral of the PSD over frequency) of a curve in dB re 1 m^2/Hz, over the finite bins of the band."""
    S = dl.db_to_psd(np.asarray(level_db, float))
    m = np.asarray(band_mask) & np.isfinite(S)
    if m.sum() < 2:
        return np.nan, int(m.sum())
    f = 1.0 / np.asarray(periods, float)[m]
    o = np.argsort(f)
    return float(4.0 * np.sqrt(np.trapezoid(S[m][o], f[o]))), int(m.sum())


def significant_heights(
    data,
    strata=(
        ("all", "all"),
        ("depth_class", "<500 m (shallow)"),
        ("depth_class", ">1000 m (deep)"),
    ),
):
    """Hs of the 5/50/95 % curves of each stratum in the IG and swell bands (and IG over 60-300 s, the part every
    depth class covers)."""
    cfg, P, st = data["cfg"], data["periods"], data["stats"]
    bands = {f"IG {cfg['bands_s']['ig'][0]:g}-{cfg['bands_s']['ig'][1]:g} s": band(P, *cfg["bands_s"]["ig"]),
             "IG 60-300 s": band(P, 60.0, cfg["bands_s"]["ig"][1]),
             f"swell {cfg['bands_s']['swell'][0]:g}-{cfg['bands_s']['swell'][1]:g} s": band(P, *cfg["bands_s"]["swell"], closed_hi=False)}  # fmt: skip
    rows = []
    for stratum, value in strata:
        s = st[(st.stratum == stratum) & (st.value == value)].sort_values("period_s")
        if s.empty:
            continue
        for q in (5, 50, 95):
            for name, bm in bands.items():
                h, nb = significant_height(P, s[f"p{q}_db"].to_numpy(), bm)
                rows.append(
                    dict(
                        stats=value,
                        percentile=q,
                        band=name,
                        Hs_m=h,
                        bins_with_value=nb,
                        bins_in_band=int(bm.sum()),
                    )
                )
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------- limits vs static
def all_sensor_floors(
    static_all_columns: pd.DataFrame,
    periods,
    label="deep >1000 m",
    peak_band_s=(2.0, 10.0),
):
    """Low and high floors for limits of all sensor types: the static deep 5 % and 95 % curves, notch-held."""
    return {
        q: notch_held(
            periods, static_all_columns[f"{label} p{q}"].to_numpy(float), peak_band_s
        )[0]
        for q in (5, 95)
    }


def limits_against_static(
    data, static_all_columns: pd.DataFrame, depths=None, taper_variants=True
):
    """Limits at the target depths for the 5 % (low) and 95 % (high) surface climate; returns ``(results, table)``.

    ``results[(q, taper)]`` is the :func:`depth_limits.depth_limits` result; ``results[("pooled", q)]`` the same with
    pooled statistics, for comparison. ``table`` holds the limits next to the static limits at 20, 50, 100, 200 s.
    """
    cfg, P, st = data["cfg"], data["periods"], data["stats"]
    depths = depths or cfg["limits"]["target_depths_m"]
    floors = all_sensor_floors(static_all_columns, P)
    tapers = [cfg["limits"].get("taper_decades") or 0]
    if taper_variants and tapers[0]:
        tapers.append(0)
    res = {}
    for q in (5, 95):
        for taper in tapers:
            c2 = json.loads(json.dumps(cfg))
            c2["limits"]["taper_decades"] = taper
            surf, used = dl.target_surface(st, depths, q, settings=c2)
            res[(q, taper)] = dict(
                dl.depth_limits(P, surf, dl.db_to_psd(floors[q]), depths, settings=c2),
                statistics_from=used,
            )
        c3 = json.loads(json.dumps(cfg))
        c3["limits"]["statistics"] = "pooled"
        surf, used = dl.target_surface(st, depths, q, settings=c3)
        res[("pooled", q)] = dict(
            dl.depth_limits(P, surf, dl.db_to_psd(floors[q]), depths, settings=c3),
            statistics_from=used,
        )
    rows = []
    for q in (5, 95):
        r = res[(q, tapers[0])]
        for T in (20, 50, 100, 200):
            j = int(np.argmin(np.abs(P - T)))
            row = dict(percentile=q, period_s=round(float(P[j]), 1))
            for d, y in zip(r["depths_m"], r["limit_db"]):
                row[f"{d:g} m"] = round(float(y[j]), 1)
            for lab in ("shallow <500 m", "deep >1000 m"):
                if f"{lab} p{q}" in static_all_columns:
                    row[f"static {lab}"] = round(
                        float(static_all_columns[f"{lab} p{q}"].iloc[j]), 1
                    )
            rows.append(row)
    return res, pd.DataFrame(rows), floors


def write_checks(
    run_dir, inputs_dir, native_dir=None, figures_dir=None, examples=None
) -> dict:
    """All checks of a run into ``<run_dir>/checks`` (CSV) and, if ``figures_dir`` is given, the report figures."""
    run_dir, inputs_dir = Path(run_dir), Path(inputs_dir)
    out = run_dir / "checks"
    out.mkdir(exist_ok=True)
    data = load_run(run_dir, inputs_dir)
    static = pd.read_csv(inputs_dir / "static_limits_all_columns.csv")
    tables = {}
    if native_dir:
        tables["rolloff"] = rolloff_table(data, native_dir)
    tables["same_network_7D"] = same_network_agreement(data)
    tables["outliers"] = outlier_screen(data)
    tables["coverage_by_bin"] = coverage_by_bin(data)
    tables["significant_heights"] = significant_heights(data)
    res, numbers, floors = limits_against_static(data, static)
    tables["limits_vs_static"] = numbers
    for k, t in tables.items():
        t.to_csv(out / f"{k}.csv", index=False)
    if figures_dir:
        from . import depth_limits_figures as dfig
        from . import figures

        fd = Path(figures_dir)
        fd.mkdir(parents=True, exist_ok=True)
        figs = {
            "fig1_round_trip_real": dfig.figure_round_trip_real(
                data, inputs_dir, examples=examples
            ),
            "fig2_surface_statistics": dfig.figure_surface_statistics(
                data, tables["significant_heights"]
            ),
            "fig3_depth_limits": dfig.figure_limits_vs_static(data, res, static),
            "figS1_floors": dfig.figure_floors(data, inputs_dir),
            "figS2_outliers": dfig.figure_outliers(tables["outliers"]),
        }
        for name, fig in figs.items():
            figures.save(fig, fd / f"{name}.png", dpi=170)
    return tables
