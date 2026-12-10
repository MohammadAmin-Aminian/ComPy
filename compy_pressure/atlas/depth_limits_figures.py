# SPDX-License-Identifier: GPL-3.0-only
"""Figures of the depth-dependent limits (style of ``atlas.figures``: log period axis, dB levels, fixed colours)."""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib import colors as mcolors  # noqa: E402

from . import depth_limits as dl  # noqa: E402
from . import figures  # noqa: E402

DEPTH_CMAP = figures.DEPTH_CMAP
PRESSURE_LABEL = "Pressure PSD (dB re 1 Pa$^2$/Hz)"
ELEVATION_LABEL = "Surface elevation PSD (dB re 1 m$^2$/Hz)"
PLACEHOLDER_STYLE = {"color": "0.35", "lw": 2.2}


def depth_colours(depths_m):
    """One colour per depth on the atlas depth colour map (log depth)."""
    d = np.asarray(depths_m, float)
    norm = mcolors.LogNorm(max(d.min(), 1.0), d.max())
    cmap = plt.get_cmap(DEPTH_CMAP)
    return [cmap(0.1 + 0.85 * norm(x)) for x in d]


def _band_shading(ax, settings, swell=True):
    lo, hi = settings["bands_s"]["ig"]
    ax.axvspan(lo, hi, color="#1f5fa8", alpha=0.05, lw=0)
    if swell:
        lo, hi = settings["bands_s"]["swell"]
        ax.axvspan(lo, hi, color="#2e8b57", alpha=0.05, lw=0)


def _masked_spans(ax, periods, masked, **kw):
    """Shade contiguous runs of True in ``masked``."""
    p = np.asarray(periods)
    edges = np.sqrt(p[1:] * p[:-1])
    lo_edges = np.concatenate([[p[0]], edges])
    hi_edges = np.concatenate([edges, [p[-1]]])
    run = None
    for i, m in enumerate(masked):
        if m and run is None:
            run = i
        if (not m or i == len(masked) - 1) and run is not None:
            j = i if m else i - 1
            ax.axvspan(lo_edges[run], hi_edges[j], **kw)
            run = None


def figure_round_trip(periods_s, surface_psd_m2_hz, depths_m, floor_db, settings, *, swell_depth_max_m=300.0,
                      title="Synthetic round trip"):  # fmt: skip
    """Figure 1: a surface spectrum sent to the seafloor at several depths and brought back inside the valid band.

    Top: pressure at the seafloor (the surface term is ``(rho g)^2 S_eta``, depth 0) and the floor. Bottom: for each
    depth, the true surface spectrum and the one recovered from the seafloor level (wave + floor), with the masked
    bins of the propagated bands shaded (grey: SNR or no data; hatched: cosh(kh) cap; blue: sensor band).
    """
    ph = settings["physics"]
    p = np.asarray(periods_s, float)
    eta = np.asarray(surface_psd_m2_hz, float)
    floor = np.asarray(floor_db, float)
    depths = list(depths_m)
    colours = depth_colours(depths)
    fig = plt.figure(figsize=(13, 10.5))
    gs = fig.add_gridspec(3, 2, height_ratios=[1.25, 1, 1], hspace=0.38, wspace=0.18)
    ax = fig.add_subplot(gs[0, :])
    rg2 = (ph["water_density_kg_m3"] * ph["gravity_m_s2"]) ** 2
    ax.plot(
        p,
        dl.psd_to_db(rg2 * eta),
        color="k",
        lw=2.2,
        label=r"surface, $(\rho g)^2 S_\eta$",
    )
    for d, c in zip(depths, colours):
        wave = dl.surface_to_seafloor(
            p, eta, d, density=ph["water_density_kg_m3"], gravity=ph["gravity_m_s2"]
        )
        ax.plot(
            p,
            dl.psd_to_db(wave + dl.db_to_psd(floor)),
            color=c,
            lw=1.8,
            label=f"seafloor, {d:g} m (waves + floor)",
        )
    ax.plot(
        p,
        floor,
        color="0.3",
        lw=1.4,
        ls="--",
        label="instrument / microseism floor (synthetic)",
    )
    _band_shading(ax, settings)
    figures.period_axis(ax, p.min(), p.max())
    ax.set_ylim(np.nanmax(floor) - 120, dl.psd_to_db(rg2 * eta).max() + 10)
    ax.set_ylabel(PRESSURE_LABEL)
    ax.set_title(
        f"(a) {title}: surface spectrum and the same waves at the seafloor",
        loc="left",
        fontsize=11,
    )
    ax.legend(loc="lower left", fontsize=8, ncol=2)
    errors = []
    for k, (d, c) in enumerate(zip(depths, colours)):
        ax = fig.add_subplot(gs[1 + k // 2, k % 2])
        wave = dl.surface_to_seafloor(
            p, eta, d, density=ph["water_density_kg_m3"], gravity=ph["gravity_m_s2"]
        )
        level = dl.psd_to_db(wave + dl.db_to_psd(floor))
        swell_on = d <= swell_depth_max_m
        est = dl.site_surface_estimate(
            p, level, floor, d, swell_detected=swell_on, settings=settings
        )
        m = est.mask
        ax.plot(p, dl.psd_to_db(eta), color="k", lw=1.6, label="true surface")
        ax.plot(
            p,
            dl.psd_to_db(est.elevation_psd_m2_hz),
            color=c,
            lw=3.0,
            alpha=0.85,
            label="recovered (valid band)",
        )
        _masked_spans(
            ax,
            p,
            m.in_band & ~m.cosh,
            facecolor="none",
            hatch="///",
            edgecolor="0.55",
            lw=0,
        )
        _masked_spans(
            ax,
            p,
            m.in_band & m.cosh & ~(m.snr & m.finite),
            color="0.6",
            alpha=0.35,
            lw=0,
        )
        _masked_spans(
            ax, p, m.in_band & ~m.instrument, color="#1f5fa8", alpha=0.25, lw=0
        )
        ok = est.valid
        err = (
            np.nanmax(
                np.abs(
                    dl.psd_to_db(est.elevation_psd_m2_hz[ok]) - dl.psd_to_db(eta[ok])
                )
            )
            if ok.any()
            else np.nan
        )
        errors.append(err)
        figures.period_axis(ax, p.min(), p.max(), label=k >= 2)
        ax.set_ylim(dl.psd_to_db(eta).max() - 70, dl.psd_to_db(eta).max() + 8)
        ax.set_title(f"({'bcde'[k]}) {d:g} m: {ok.sum()} valid bins, max |error| {err:.2f} dB"
                     + ("" if swell_on else ", swell not propagated"), loc="left", fontsize=10)  # fmt: skip
        if k % 2 == 0:
            ax.set_ylabel("S$_\\eta$ (dB re 1 m$^2$/Hz)")
        if k == 0:
            from matplotlib.patches import Patch

            handles, labels = ax.get_legend_handles_labels()
            handles += [
                Patch(facecolor="none", hatch="///", edgecolor="0.55"),
                Patch(color="0.6", alpha=0.35),
            ]
            labels += ["masked: cosh(kh) > cap", "masked: SNR < threshold"]
            ax.legend(handles, labels, loc="lower left", fontsize=7.5)
    v = settings["validity"]
    fig.text(0.01, 0.005, f"SYNTHETIC DATA. Linear free-wave theory, rho = {ph['water_density_kg_m3']:g} kg/m3, "
             f"g = {ph['gravity_m_s2']:g} m/s2; SNR >= {v['snr_db']:g} dB, cosh(kh) <= {v['max_cosh']:g}; "
             f"floor subtracted: {v['subtract_floor']}. Light shading: IG band (blue), swell band (green).",
             fontsize=8, color="0.3")  # fmt: skip
    return fig, errors


def figure_depth_limits(periods_s, stats_all, floor_db, depths_m, settings, *, placeholders=None, rule=None,
                        n_sites=None, n_total=None, title="Synthetic wave climate", stats=None,
                        floor_label="floor (synthetic)", note=None):  # fmt: skip
    """Figure 2: surface percentiles and depth-dependent limits (low = 5 %, high = 95 %) over static limits.

    ``stats_all`` is the ``all`` stratum of :func:`depth_limits.surface_statistics` (one row per period);
    ``placeholders`` maps a label to a curve (dB re 1 Pa^2/Hz) drawn grey and labelled as given. ``n_sites`` is the
    number of gauges with a valid surface estimate and ``n_total`` the number of gauges read (both in the title).
    """
    p = np.asarray(periods_s, float)
    rule = rule or settings["limits"]["rule"]
    colours = depth_colours(depths_m)
    fig, axes = plt.subplots(1, 3, figsize=(20, 6.4), gridspec_kw=dict(wspace=0.34))
    ax = axes[0]
    q = {k: stats_all[f"p{k}_db"].to_numpy() for k in (5, 25, 50, 75, 95)}
    ax.fill_between(p, q[5], q[95], color="#1f5fa8", alpha=0.18, lw=0, label="5-95 %")
    ax.fill_between(p, q[25], q[75], color="#1f5fa8", alpha=0.35, lw=0, label="25-75 %")
    ax.plot(p, q[50], color="#1f5fa8", lw=2.2, label="median")
    _band_shading(ax, settings)
    figures.period_axis(ax, p.min(), p.max())
    ax.set_ylabel(ELEVATION_LABEL)
    n = ""
    if n_sites is not None and n_total is not None:
        n = f" ({n_sites} of {n_total} gauges valid)"
    elif n_sites is not None:
        n = f" ({n_sites} gauges valid)"
    ax.set_title(
        f"(a) {title}{n}:\nsurface elevation, valid bins only", loc="left", fontsize=10
    )
    ax.legend(loc="upper left", fontsize=8)
    ax2 = ax.twinx()
    ax2.plot(p, stats_all["n_sites"], color="0.4", lw=0.9, ls=":")
    ax2.set_ylabel("sites with a valid value", color="0.4", fontsize=8)
    ax2.tick_params(labelsize=7, colors="0.4")
    for ax, which, label in ((axes[1], 5, "(b) low limit: 5 % surface climate"),
                             (axes[2], 95, "(c) high limit: 95 % surface climate")):  # fmt: skip
        if stats is None:  # pooled "all" stratum (synthetic figure)
            surf = dl.db_to_psd(stats_all[f"p{which}_db"].to_numpy())
        else:  # the statistics of each target depth, as in limits.csv (limits.statistics)
            surf = dl.target_surface(stats, depths_m, which, settings=settings)[0]
        res = dl.depth_limits(p, np.where(np.isfinite(surf), surf, np.nan), dl.db_to_psd(floor_db), depths_m,
                              rule=rule, settings=settings)  # fmt: skip
        for d, c, y in zip(res["depths_m"], colours, res["limit_db"]):
            ax.plot(p, y, color=c, lw=1.9, label=f"{d:g} m")
        ax.plot(p, floor_db, color="k", lw=1.2, ls="--", label=floor_label)
        for (lab, y), ls in zip((placeholders or {}).items(), ("-.", ":")):
            ax.plot(p, y, ls=ls, label=lab, **PLACEHOLDER_STYLE)
        _band_shading(ax, settings)
        figures.period_axis(ax, p.min(), p.max())
        ax.set_ylabel(PRESSURE_LABEL)
        ax.set_title(f"{label}\n+ floor, rule '{rule}'", loc="left", fontsize=10)
        ax.set_ylim(
            np.nanmin(floor_db) - 15,
            np.nanmax(res["limit_db"][np.isfinite(res["limit_db"])]) + 8,
        )
    axes[2].legend(
        loc="upper left",
        bbox_to_anchor=(1.02, 1.0),
        fontsize=8,
        ncol=1,
        borderaxespad=0.0,
    )
    if note is None:
        note = ("SYNTHETIC DATA AND PLACEHOLDER STATIC LIMITS: not the BRUIT-FM results. Limit = "
                f"{rule}(surface percentile propagated down by linear free-wave theory, floor); where no site gives a "
                "valid surface value (outside the IG and swell bands, or masked) the limit is the floor alone.")  # fmt: skip
    fig.text(0.01, -0.02, note, fontsize=8.5, color="0.25")
    return fig
