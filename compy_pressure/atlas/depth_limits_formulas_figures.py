# SPDX-License-Identifier: GPL-3.0-only
"""Figures of the Peterson-style limit formulas (:mod:`depth_limits_formulas`).

* :func:`figure_tables_vs_measured`: the curves of the tables over the measured percentiles, for each set;
* :func:`figure_depth_set_vs_gauges`: the depth-set limits at the median depth of each depth class over the levels of
  the gauges of that class;
* :func:`figure_depth_limits`: the depth-set limits at 100, 250, 500, 1000, 2000 and 4000 m;
* :func:`figure_wavenumber_error`: the error of the explicit wavenumbers against the Newton solution;
* :func:`figure_floor_regression`: the microseism-band level of the gauges against depth, and the slope per period.

Colours: low limit blue, high limit orange (fixed); measured curves grey; depths a one-hue ramp, deeper = darker.
Depth axes are linear.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from . import depth_limits_formulas as dlf  # noqa: E402
from . import figures  # noqa: E402

LOW = "#257de0"  # categorical slot 1 (low limit)
HIGH = "#f47230"  # categorical slot 2 (high limit)
KIND_COLOURS = {"low": LOW, "high": HIGH}
MEASURED = "#666666"
MEASURED_FILL = "#bdbdbd"
INK = "#191919"
PRESSURE_LABEL = "Pressure PSD (dB re 1 Pa$^2$/Hz)"
ELEVATION_LABEL = "Surface elevation PSD (dB re 1 m$^2$/Hz)"


def depth_ramp(depths_m):
    """One blue hue from light (shallow) to dark (deep), one colour per depth."""
    cmap = plt.get_cmap("Blues")
    d = np.asarray(depths_m, float)
    if d.size == 1:
        return [cmap(0.8)]
    t = (np.log10(d) - np.log10(d.min())) / (np.log10(d.max()) - np.log10(d.min()))
    return [cmap(0.35 + 0.6 * v) for v in t]


def _finite_range(*curves, pad=6.0):
    vals = np.concatenate(
        [np.asarray(c, float).ravel() for c in curves if c is not None]
    )
    vals = vals[np.isfinite(vals)]
    return (vals.min() - pad, vals.max() + pad) if vals.size else (-1, 1)


def _period_limits(periods, *curves):
    ok = np.zeros(len(periods), bool)
    for c in curves:
        ok |= np.isfinite(np.asarray(c, float))
    p = np.asarray(periods, float)[ok]
    return (p.min() / 1.3, p.max() * 1.3) if p.size else (0.02, 1300.0)


def _table_curve(ax, periods, rows, kind, label):
    y = dlf.evaluate_peterson(rows, periods)
    ax.plot(periods, y, color=KIND_COLOURS[kind], lw=2.0, ls="--", label=label)
    return y


def figure_tables_vs_measured(formulas: dlf.LimitFormulas, curves: dict, settings):
    """2 x 2: (a) deep and (b) shallow static limits; (c) S_eta; (d) floor. Tables (dashed) over measured (grey)."""
    p = curves["periods_s"]
    q = formulas.parameters["percentiles"]
    th = formulas.parameters["depth_thresholds_m"]
    fits = curves["fits"]
    fig, axes = plt.subplots(
        2, 2, figsize=(13.5, 10.0), gridspec_kw=dict(hspace=0.32, wspace=0.22)
    )
    ql, qh = f"{q['low']:g}", f"{q['high']:g}"
    for ax, set_name, title in ((axes[0, 0], "deep", f"(a) Deep set, gauges deeper than {th['deep_min']:g} m"),
                                (axes[0, 1], "shallow", f"(b) Shallow set, gauges shallower than "
                                                        f"{th['shallow_max']:g} m")):  # fmt: skip
        m = curves[f"{set_name}_measured"]
        ax.fill_between(p, m[f"p{ql}"], m[f"p{qh}"], color=MEASURED_FILL, alpha=0.55, lw=0,
                        label=f"measured {ql}-{qh} % (station-balanced)")  # fmt: skip
        if "p50" in m:
            ax.plot(p, m["p50"], color=MEASURED, lw=1.4, label="measured median")
        ys = [m[f"p{ql}"], m[f"p{qh}"]]
        for kind in dlf.KINDS:
            f = fits[f"{set_name} {kind}"]["fit"]
            ys.append(_table_curve(ax, p, f.rows, kind, f"table {kind} ({f.segments} bands, "
                                                         f"max misfit {f.max_misfit_db:.2f} dB)"))  # fmt: skip
        figures.period_axis(ax, *_period_limits(p, *ys))
        ax.set_ylim(*_finite_range(*ys))
        ax.set_ylabel(PRESSURE_LABEL)
        ax.set_title(title, loc="left", fontsize=10.5, color=INK)
        ax.legend(loc="upper left", fontsize=8)
    ax = axes[1, 0]
    ys = []
    for cls, s in curves["surface"].items():
        lo, hi, med = (dlf.dl.psd_to_db(s[k]) for k in ("low", "high", "median"))
        tag = "" if cls == "all" else f" {cls}"
        ax.fill_between(p, lo, hi, color=MEASURED_FILL, alpha=0.55 if cls != "deep" else 0.3, lw=0,
                        label=f"measured{tag} {ql}-{qh} % across gauges")  # fmt: skip
        ax.plot(
            p,
            med,
            color=MEASURED,
            lw=1.4,
            ls="-" if cls != "deep" else ":",
            label=f"measured{tag} median",
        )
        ys += [lo, hi]
        for kind in dlf.KINDS:
            f = fits[f"surface {cls} {kind}"]["fit"]
            ys.append(_table_curve(ax, p, f.rows, kind, f"table{tag} {kind} ({f.segments} bands, "
                                                         f"{f.max_misfit_db:.2f} dB)"))  # fmt: skip
        n = s["n_sites"]
        ok = n >= formulas.parameters["min_sites"]
    figures.period_axis(ax, *_period_limits(p, *ys))
    ax.set_ylim(*_finite_range(*ys))
    ax.set_ylabel(ELEVATION_LABEL)
    nmin = formulas.parameters["min_sites"]
    span = f"{p[ok].min():.3g}-{p[ok].max():.3g} s" if ok.any() else "none"
    ax.set_title(f"(c) Depth set: sea surface $S_\\eta$, gauges propagated up\n(NaN where fewer than {nmin} gauges "
                 f"are valid; constrained {span})", loc="left", fontsize=10.5, color=INK)  # fmt: skip
    ax.legend(loc="lower left", fontsize=8)
    ax = axes[1, 1]
    fl = curves["floor"]
    ys = []
    for kind in dlf.KINDS:
        qq = q[kind]
        ax.plot(p, fl[f"{kind}_source"], color=MEASURED, lw=1.0, ls=":" if kind == "low" else "-.",
                label=f"measured deep {qq:g} %")  # fmt: skip
        ax.plot(
            p,
            fl[kind],
            color=MEASURED,
            lw=2.0,
            alpha=0.6,
            label=f"deep {qq:g} %, notch-held",
        )
        f = fits[f"floor {kind}"]["fit"]
        ys += [fl[f"{kind}_source"], fl[kind],
               _table_curve(ax, p, f.rows, kind, f"table floor {kind} ({f.segments} bands, {f.max_misfit_db:.2f} dB)")]  # fmt: skip
    figures.period_axis(ax, *_period_limits(p, *ys))
    ax.set_ylim(*_finite_range(*ys))
    ax.set_ylabel(PRESSURE_LABEL)
    laws = formulas.parameters["depth_law"]
    law = "; ".join(f"{k}: {v['slope_db_per_km']:+.2f} dB/km" if v.get("applied") else f"{k}: none"
                    for k, v in laws.items())  # fmt: skip
    href = laws["low"].get("h_ref_m")
    ax.set_title(f"(d) Depth set: floor term at $h_\\mathrm{{ref}}$ = {href:.0f} m\n(depth law in the microseism band: "
                 f"{law})", loc="left", fontsize=10.5, color=INK)  # fmt: skip
    ax.legend(loc="upper left", fontsize=8)
    return fig


def figure_depth_set_vs_gauges(
    formulas: dlf.LimitFormulas, comparison: list, periods_s
):
    """Small multiples, one per depth class: the gauges' levels (grey) and the depth-set limits at the class median."""
    n = len(comparison)
    ncol = 4
    nrow = int(np.ceil(n / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.2 * ncol, 3.7 * nrow), sharex=True, sharey=True,
                             gridspec_kw=dict(hspace=0.3, wspace=0.08), squeeze=False)  # fmt: skip
    p = np.asarray(periods_s, float)
    ys = []
    for ax, c in zip(axes.ravel(), comparison):
        ax.fill_between(p, c["measured_low"], c["measured_high"], color=MEASURED_FILL, alpha=0.6, lw=0,
                        label="gauges: 5 % of own low to 95 % of own high")  # fmt: skip
        ax.plot(
            p,
            c["measured_median"],
            color=MEASURED,
            lw=1.3,
            label="gauges: median of medians",
        )
        ax.plot(p, c["formula_low"], color=LOW, lw=2.0, label="depth set, low")
        ax.plot(p, c["formula_high"], color=HIGH, lw=2.0, label="depth set, high")
        ys += [
            c["measured_low"],
            c["measured_high"],
            c["formula_low"],
            c["formula_high"],
        ]
        hi = (
            "" if not np.isfinite(c["hi_m"]) or c["hi_m"] >= 12000 else f"{c['hi_m']:g}"
        )
        ax.set_title(f"{c['lo_m']:g}-{hi} m: {c['n']} gauges, limits at {c['median_depth_m']:.0f} m", loc="left",
                     fontsize=9.5, color=INK)  # fmt: skip
        figures.period_axis(
            ax, *_period_limits(p, c["formula_low"], c["measured_low"]), label=False
        )
    for ax in axes.ravel()[n:]:
        ax.axis("off")
    if n < axes.size:
        h, lab = axes.ravel()[0].get_legend_handles_labels()
        axes.ravel()[n].legend(h, lab, loc="center", fontsize=9, frameon=False)
    else:
        axes.ravel()[0].legend(loc="upper left", fontsize=7.5)
    axes.ravel()[0].set_ylim(*_finite_range(*ys))
    for ax in axes[:, 0]:
        ax.set_ylabel(PRESSURE_LABEL, fontsize=9)
    for ax in axes[-1]:
        ax.set_xlabel("Period (s)")
    for ax in axes.ravel()[max(0, n - ncol) : n]:
        ax.tick_params(labelbottom=True)
        ax.set_xlabel("Period (s)")
    fig.suptitle(
        "Depth set against the gauges of each depth class",
        x=0.01,
        ha="left",
        fontsize=11.5,
        color=INK,
    )
    return fig


def figure_depth_limits(
    formulas: dlf.LimitFormulas, periods_s, depths_m, *, static_reference=True
):
    """Low and high depth-set limits at the given depths (one panel each), with the static tables for reference."""
    p = np.geomspace(np.nanmin(periods_s), np.nanmax(periods_s), 600)
    colours = depth_ramp(depths_m)
    fig, axes = plt.subplots(
        1, 2, figsize=(14.0, 5.6), sharey=True, gridspec_kw=dict(wspace=0.06)
    )
    th = formulas.parameters["depth_thresholds_m"]
    ys = []
    for ax, kind in zip(axes, dlf.KINDS):
        for d, c in zip(depths_m, colours):
            y = formulas.evaluate(p, float(d), kind, "depth")
            ax.plot(p, y, color=c, lw=2.0, label=f"{d:g} m")
            ys.append(y)
        if static_reference:
            for set_name, ls, lab in (("shallow", ":", f"static shallow (< {th['shallow_max']:g} m)"),
                                      ("deep", "-.", f"static deep (> {th['deep_min']:g} m)")):  # fmt: skip
                y = formulas.static(p, set_name, kind)
                ax.plot(p, y, color=MEASURED, lw=1.3, ls=ls, label=lab)
                ys.append(y)
        figures.period_axis(ax, *_period_limits(p, *ys))
        rule = formulas.parameters["rule"]
        q = formulas.parameters["percentiles"][kind]
        ax.set_title(f"({'a' if kind == 'low' else 'b'}) {kind} limit: {rule}(wave term from the {q:g} % sea surface, "
                     f"floor {q:g} %)", loc="left", fontsize=10.5, color=INK)  # fmt: skip
    axes[0].set_ylabel(PRESSURE_LABEL)
    axes[0].set_ylim(*_finite_range(*ys))
    axes[1].legend(
        loc="upper left",
        bbox_to_anchor=(1.01, 1.0),
        fontsize=9,
        title="water depth",
        frameon=False,
    )
    return fig


def figure_wavenumber_error(grids: dict, check: dict):
    """(a) relative error of k and (b) error of the transfer against k h; (c) map of the Guo transfer error."""
    fig = plt.figure(figsize=(15.0, 4.8))
    gs = fig.add_gridspec(1, 3, wspace=0.32)
    kh = grids["kh_exact"].ravel()
    order = np.argsort(kh)
    colours = {"guo2002": LOW, "eckart1952": HIGH}
    names = {"guo2002": "Guo (2002)", "eckart1952": "Eckart (1952)"}
    ax = fig.add_subplot(gs[0])
    ax2 = fig.add_subplot(gs[1])
    for m in ("guo2002", "eckart1952"):
        rel = 100 * grids[m]["rel_error"].ravel()[order]
        err = grids[m]["db_error"].ravel()[order]
        ax.plot(kh[order], rel, color=colours[m], lw=2.0,
                label=f"{names[m]}: max |dk/k| = {check[m]['max_rel_error_percent']:.2f} %")  # fmt: skip
        ax2.plot(kh[order], err, color=colours[m], lw=2.0,
                 label=f"{names[m]}: max |error| = {check[m]['max_transfer_error_db']:.3f} dB")  # fmt: skip
    for a, lab, title in ((ax, "Relative error of k (%)", "(a) wavenumber"),
                          (ax2, "Error of 20 log$_{10}$ cosh(kh) (dB)", "(b) depth transfer")):  # fmt: skip
        a.set_xscale("log")
        a.set_xlim(1e-2, 1e2)
        a.axhline(0, color=MEASURED, lw=0.8)
        a.set_xlabel("k h (exact)")
        a.set_ylabel(lab)
        a.grid(True, alpha=0.3)
        a.legend(loc="best", fontsize=8.5)
        a.set_title(
            f"{title}:\nexplicit approximation minus Newton solution",
            loc="left",
            fontsize=10,
            color=INK,
        )
    ax = fig.add_subplot(gs[2])
    err = grids["guo2002"]["db_error"]
    lim = float(np.nanmax(np.abs(err)))
    mesh = ax.pcolormesh(grids["periods_s"], grids["depths_m"], err, cmap="RdBu_r", vmin=-lim, vmax=lim,
                         shading="auto", rasterized=True)  # fmt: skip
    ax.set_xscale("log")
    ax.set_xlabel("Period (s)")
    ax.set_ylabel("Water depth (m)")
    ax.invert_yaxis()
    cb = fig.colorbar(mesh, ax=ax, pad=0.02)
    cb.set_label("Guo (2002) transfer error (dB)")
    ax.set_title("(c) Guo (2002), error of the transfer:\nperiod against water depth", loc="left", fontsize=10,
                 color=INK)  # fmt: skip
    return fig


def figure_floor_regression(
    curves: dict, gauges, gauge_levels: dict, periods_s, settings
):
    """(a) microseism-band level of each gauge against depth, low and high, with the regression; (b) slope per period."""
    fs = settings["formulas"]
    band = fs["floor"]["microseism_band_s"]
    fig, axes = plt.subplots(1, 2, figsize=(14.0, 5.2), gridspec_kw=dict(wspace=0.25))
    ax = axes[0]
    depth = gauges.depth_m.to_numpy(float)
    excluded = settings["statistics"].get("exclude_gauges") or {}
    for kind in dlf.KINDS:
        law = curves["depth_law"][kind]
        reg = law["regression"]
        lv = dlf.band_levels(periods_s, gauge_levels[kind], band, min_fraction=fs["floor"]["min_band_fraction"],
                             min_valid_db=fs["floor"]["min_valid_db"])  # fmt: skip
        use = dlf._regression_population(
            periods_s, gauges, band, settings, excluded
        ) & np.isfinite(lv)
        ax.scatter(depth[use], lv[use], s=14, color=KIND_COLOURS[kind], alpha=0.45, lw=0,
                   label=f"gauges' own {fs['percentiles'][kind]:g} % ({kind}), n = {reg.get('n', 0)}")  # fmt: skip
        if np.isfinite(reg.get("slope_db_per_km", np.nan)):
            dd = np.linspace(depth[use].min(), depth[use].max(), 2)
            centre = (
                np.mean(lv[use]) - reg["slope_db_per_km"] * np.mean(depth[use]) / 1000
            )
            ax.plot(dd, centre + reg["slope_db_per_km"] * dd / 1000, color=KIND_COLOURS[kind], lw=2.2,
                    label=f"{reg['slope_db_per_km']:+.2f} ± {reg['slope_se_db_per_km']:.2f} dB/km "
                          f"(p = {reg['p_value']:.1g}; {'law applied' if law['applied'] else 'not applied'})")  # fmt: skip
    ax.set_xlabel("Water depth (m)")
    ax.set_ylabel(f"Mean level {band[0]:g}-{band[1]:g} s (dB re 1 Pa$^2$/Hz)")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="lower right", fontsize=8.5)
    ax.set_title("(a) Microseism band against depth (gauges below the reach of surface waves)", loc="left",
                 fontsize=10, color=INK)  # fmt: skip
    ax = axes[1]
    for kind, t in curves["per_period_slopes"].items():
        ax.plot(
            t.period_s,
            t.slope_db_per_km,
            color=KIND_COLOURS[kind],
            lw=2.0,
            label=f"{kind}",
        )
        ax.fill_between(t.period_s, t.slope_db_per_km - 2 * t.slope_se_db_per_km,
                        t.slope_db_per_km + 2 * t.slope_se_db_per_km, color=KIND_COLOURS[kind], alpha=0.18, lw=0)  # fmt: skip
    ax.axvspan(
        band[0], band[1], color="k", alpha=0.06, lw=0, label="band of the depth law"
    )
    ax.axhline(0, color=MEASURED, lw=0.8)
    figures.period_axis(ax, 0.4, 40)
    ax.set_ylabel("Slope against depth (dB/km), ± 2 s.e.")
    ax.legend(loc="upper left", fontsize=8.5)
    ax.set_title(
        "(b) Depth slope at each period (sensor type as covariate)",
        loc="left",
        fontsize=10,
        color=INK,
    )
    return fig


def write_figures(
    formulas,
    curves,
    grids,
    comparison,
    out_dir,
    settings,
    *,
    gauges=None,
    gauge_levels=None,
) -> list:
    """All figures of a run into ``out_dir``; returns their paths."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    p = curves["periods_s"]
    fs = settings["formulas"]
    made = []
    for name, fig in (("fig1_tables_vs_measured.png", figure_tables_vs_measured(formulas, curves, settings)),
                      ("fig2_depth_set_vs_gauges.png", figure_depth_set_vs_gauges(formulas, comparison, p)),
                      ("fig3_depth_limits.png", figure_depth_limits(formulas, p, fs["figure_depths_m"])),
                      ("fig4_wavenumber_error.png", figure_wavenumber_error(grids, _check_of(grids)))):  # fmt: skip
        figures.save(fig, out / name)
        made.append(str(out / name))
    if gauges is not None and gauge_levels is not None:
        fig = figure_floor_regression(curves, gauges, gauge_levels, p, settings)
        figures.save(fig, out / "fig5_floor_regression.png")
        made.append(str(out / "fig5_floor_regression.png"))
    return made


def _check_of(grids):
    out = {}
    for m in ("guo2002", "eckart1952"):
        out[m] = dict(max_rel_error_percent=float(100 * np.nanmax(np.abs(grids[m]["rel_error"]))),
                      max_transfer_error_db=float(np.nanmax(np.abs(grids[m]["db_error"]))))  # fmt: skip
    return out
