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


# ------------------------------------------------------------------------------------------- real-data report figures
SENSOR_COLOURS = {"APG": "#e31a1c", "DPG": "#1f78b4", "Hydrophone": "#33a02c"}
DEPTH_CLASS_COLOURS = {"<500 m (shallow)": "#c2571a", ">1000 m (deep)": "#1f5fa8"}


def pick_examples(data):
    """Six representative gauges (title, gauge id) for the round-trip figure; rules of the run of 10 Dec 2026, with a
    fallback (deepest valid gauge of each type) where a network is absent."""
    g, valid = data["gauges"], data["valid"]
    has = valid.any(axis=1)
    g = g.assign(n_valid=valid.sum(axis=1))

    def best(mask, key, fallback_type):
        c = g[mask & has]
        if c.empty:
            c = g[(g.type == fallback_type) & has]
        return None if c.empty else c.sort_values(key, ascending=False).iloc[0].gauge

    rules = [
        ("Cascadia shelf, APG", (g.net == "7D") & (g.type == "APG") & (g.depth_m < 200), "record_days", "APG"),
        ("Alaska shelf, APG", (g.net == "XO") & (g.type == "APG") & (g.depth_m < 500), "n_valid", "APG"),
        ("Cascadia slope, DPG", (g.net == "7D") & (g.type == "DPG") & g.depth_m.between(1500, 3000), "record_days", "DPG"),
        ("Deep Pacific, DPG", (g.net == "7B") & (g.type == "DPG"), "record_days", "DPG"),
        ("Atlantic, hydrophone", (g.net == "8J") & (g.type == "Hydrophone") & ~g.gauge.isin(data["gauges"].gauge[data["excluded"]]),
         "n_valid", "Hydrophone"),
        ("Mediterranean, hydrophone", (g.net == "Z3") & (g.type == "Hydrophone"), "record_days", "Hydrophone"),
    ]  # fmt: skip
    return [(t, best(m, k, f)) for t, m, k, f in rules if best(m, k, f) is not None]


def figure_round_trip_real(data, inputs_dir, examples=None):
    """Figure 1 of the report: measured spectrum, 5-95 % of windows, floor, bins used (up and back down), band edge."""
    import pandas as pd

    cfg, g, P = data["cfg"], data["gauges"], data["periods"]
    rho, grav = cfg["physics"]["water_density_kg_m3"], cfg["physics"]["gravity_m_s2"]
    from pathlib import Path

    f = Path(inputs_dir) / "floors_notch.csv"
    f = f if f.exists() else Path(cfg.get("inputs", {}).get("floors_csv", f))
    floors = pd.read_csv(f) if f.exists() else None
    clim = (
        data["stats"]
        .query("stratum == 'all'")
        .sort_values("period_s")
        .p50_m2_hz.to_numpy()
    )
    examples = examples or pick_examples(data)
    fig, axes = plt.subplots(2, 3, figsize=(12.5, 7.2), sharex=True, sharey=True)
    for ax, (title, gid) in zip(axes.flat, examples):
        i = int(np.where(g.gauge == gid)[0][0])
        r = g.iloc[i]
        ax.fill_between(
            P,
            data["p5_db"][i],
            data["p95_db"][i],
            color="0.85",
            lw=0,
            label="gauge 5-95 % windows",
        )
        ax.plot(P, data["level_db"][i], color="k", lw=1.4, label="measured median")
        if floors is not None:
            ax.plot(
                P,
                floors[r.type],
                color="#b5651d",
                ls="--",
                lw=1.1,
                label="floor of the sensor type",
            )
        v = data["valid"][i]
        down = dl.surface_to_seafloor(
            P, data["eta"][i], r.depth_m, density=rho, gravity=grav
        )
        ax.plot(P[v], dl.psd_to_db(down[v]), "o", mfc="none", mec="#d62728", ms=4.5, mew=1.0,
                label="bins used: up to the surface and back down")  # fmt: skip
        cl = dl.psd_to_db(
            dl.surface_to_seafloor(P, clim, r.depth_m, density=rho, gravity=grav)
        )
        ax.plot(
            P,
            cl,
            color="#1f5fa8",
            lw=0.9,
            alpha=0.8,
            label="median surface climate sent down",
        )
        ax.axvline(
            1 / r.f_lo_hz, color="#7b3294", ls=":", lw=1.2, label="validated band edge"
        )
        _band_shading(ax, cfg)
        ax.set_title(
            f"{title}\n{gid}, {r.depth_m:.0f} m, {r.record_days:.0f} d", fontsize=9.5
        )
        figures.period_axis(ax, lo=2, hi=1300, label=ax in axes[1])
        ax.set_ylim(-70, 75)
    for ax in axes[:, 0]:
        ax.set_ylabel(PRESSURE_LABEL)
    h, lab = axes[0, 0].get_legend_handles_labels()
    fig.legend(h, lab, loc="lower center", ncol=3, fontsize=8.5, frameon=False)
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    return fig


def figure_surface_statistics(data, hs_table=None):
    """Figure 2: surface elevation PSD (median, 5-95 %) of the shallow and deep gauges, and the pooled median."""
    cfg, P, st = data["cfg"], data["periods"], data["stats"]
    use = data["valid"] & ~data["excluded"][:, None]
    table = dl.add_strata(data["gauges"], cfg)
    fig, ax = plt.subplots(figsize=(8.6, 5.2))
    _band_shading(ax, cfg)
    for value, c in DEPTH_CLASS_COLOURS.items():
        s = st[(st.stratum == "depth_class") & (st.value == value)].sort_values(
            "period_s"
        )
        n = int(use[(table.depth_class == value).to_numpy()].any(axis=1).sum())
        ax.fill_between(P, s.p5_db, s.p95_db, color=c, alpha=0.18, lw=0)
        lab = f"{value}, {n} gauges: median, 5-95 %"
        if hs_table is not None:
            h = (
                hs_table[(hs_table.stats == value) & (hs_table.percentile == 50)]
                .set_index("band")
                .Hs_m
            )
            ig = h.get("IG 60-300 s", np.nan)
            lab += (
                f"\n   median Hs, IG 60-300 s: {100 * ig:.1f} cm"
                if np.isfinite(ig) and ig > 0
                else ""
            )
            sw = [
                v
                for k, v in h.items()
                if k.startswith("swell") and np.isfinite(v) and v > 0
            ]
            lab += f"; swell: {sw[0]:.1f} m" if sw else ""
        ax.plot(P, s.p50_db, color=c, lw=2.2, label=lab)
    a = st[st.stratum == "all"].sort_values("period_s")
    ax.plot(
        P, a.p50_db, color="0.3", lw=0.9, ls="--", label="all gauges pooled, median"
    )
    figures.period_axis(ax, lo=5, hi=600)
    ax.set_ylabel(ELEVATION_LABEL)
    ax.set_ylim(-75, 15)
    ax.text(9.5, 11, "swell", color="#2e8b57", fontsize=9)
    ax.text(60, 11, "infragravity", color="#1f5fa8", fontsize=9)
    ax.legend(loc="lower left", fontsize=8.3, frameon=False)
    fig.tight_layout()
    return fig


def figure_limits_vs_static(data, results, static_all_columns):
    """Figure 3: depth-dependent low and high limits (depth-matched, tapered) over the static limits; thin dotted
    lines: the same limits from pooled statistics at the shallowest and deepest target; thin dashed: no taper."""
    cfg, P = data["cfg"], data["periods"]
    taper = cfg["limits"].get("taper_decades") or 0
    r0 = results[(5, taper)]
    depths = r0["depths_m"]
    colours = depth_colours(depths)
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.6), sharey=True)
    static_style = {"shallow <500 m": ("#7a3b0c", "-", 2.6), "deep >1000 m": ("#0b2e59", "-", 2.6),
                    "shallow <350 m": ("#7a3b0c", ":", 1.6), "deep >=350 m": ("#0b2e59", ":", 1.6)}  # fmt: skip
    for ax, q, title in ((axes[0], 5, "(a) Low limit: 5 % surface climate + low floor"),
                         (axes[1], 95, "(b) High limit: 95 % surface climate + high floor")):  # fmt: skip
        _band_shading(ax, cfg)
        r = results[(q, taper)]
        for d, c, y in zip(r["depths_m"], colours, r["limit_db"]):
            ax.plot(P, y, color=c, lw=1.9, label=f"{d:g} m")
        pooled = results.get(("pooled", q))
        if pooled is not None:
            for k in (0, len(depths) - 1):
                ax.plot(P, pooled["limit_db"][k], color=colours[k], lw=0.9, ls=(0, (1, 1.5)),
                        label=f"{depths[k]:g} m, pooled statistics")  # fmt: skip
        for lab, (c, ls, lw) in static_style.items():
            if f"{lab} p{q}" in static_all_columns:
                ax.plot(
                    P,
                    static_all_columns[f"{lab} p{q}"],
                    color=c,
                    ls=ls,
                    lw=lw,
                    alpha=0.75,
                    label=f"static {lab}, {q} %",
                )
        if (q, 0) in results and taper:
            ax.plot(
                P,
                results[(q, 0)]["limit_db"][0],
                color=colours[0],
                lw=0.8,
                ls="--",
                label=f"{depths[0]:g} m, no taper",
            )
        figures.period_axis(ax, lo=1, hi=1300)
        ax.set_title(title, loc="left", fontsize=10)
    axes[0].set_ylabel(PRESSURE_LABEL)
    axes[0].set_ylim(-45, 85)
    h, lab = axes[1].get_legend_handles_labels()
    axes[1].legend(
        h,
        lab,
        loc="upper left",
        bbox_to_anchor=(1.01, 1.0),
        fontsize=7.8,
        frameon=False,
    )
    fig.tight_layout()
    return fig


def figure_floors(data, inputs_dir):
    """Supplementary figure: per sensor type, the 5 % and 50 % models of the deep gauges and the notch-held floor."""
    import pandas as pd

    P = data["periods"]
    d5 = pd.read_csv(f"{inputs_dir}/floors_deep5.csv")
    d50 = pd.read_csv(f"{inputs_dir}/floors_deep50.csv")
    nh = pd.read_csv(f"{inputs_dir}/floors_notch.csv")
    fig, ax = plt.subplots(figsize=(8.6, 5.0))
    shade_ig = data["cfg"]["bands_s"]["ig"]
    ax.axvspan(*shade_ig, color="#1f5fa8", alpha=0.05, lw=0)
    for t, c in SENSOR_COLOURS.items():
        ax.plot(P, d50[t], color=c, lw=0.8, alpha=0.6)
        ax.plot(P, d5[t], color=c, lw=1.2, ls="--")
        ax.plot(P, nh[t], color=c, lw=2.2, label=f"{t}")
    ax.plot([], [], color="0.3", lw=2.2, label="notch-held floor (used)")
    ax.plot([], [], color="0.3", lw=1.2, ls="--", label="5 % of deep gauges (> 1000 m)")
    ax.plot([], [], color="0.3", lw=0.8, alpha=0.6, label="50 % of deep gauges")
    figures.period_axis(ax, lo=0.05, hi=1300)
    ax.set_ylabel(PRESSURE_LABEL)
    ax.set_ylim(-60, 50)
    ax.text(40, 44, "infragravity band", color="#1f5fa8", fontsize=9)
    ax.legend(loc="upper left", fontsize=8.3, frameon=False, ncol=2)
    fig.tight_layout()
    return fig


def figure_outliers(outliers):
    """Supplementary figure: deviation of each gauge's surface IG level from the pooled median, against depth."""
    fig, ax = plt.subplots(figsize=(8.6, 4.8))
    ax.axhspan(-12, 12, color="0.92", lw=0)
    for t, c in SENSOR_COLOURS.items():
        m = outliers.type == t
        ax.scatter(
            outliers.depth_m[m],
            outliers.deviation_db[m],
            s=14,
            color=c,
            label=f"{t} ({m.sum()})",
            lw=0,
        )
    ex = outliers[outliers.excluded]
    ax.scatter(
        ex.depth_m,
        ex.deviation_db,
        s=90,
        facecolor="none",
        edgecolor="k",
        lw=1.2,
        label="left out of the statistics",
    )
    for r in ex.itertuples():
        ax.annotate(
            r.gauge.rsplit(".", 2)[0],
            (r.depth_m, r.deviation_db),
            xytext=(6, -3),
            textcoords="offset points",
            fontsize=7.5,
        )
    for net, (dx, dy) in {"YR": (0, -27), "5F": (3150, -21)}.items():
        m = outliers.net == net
        if m.any():
            ax.annotate(f"{net} ({m.sum()} hydrophones, kept)", (outliers.depth_m[m].median(), outliers.deviation_db[m].median()),
                        xytext=(dx if net == "5F" else outliers.depth_m[m].median(), dy), fontsize=7.5, color="0.25",
                        arrowprops=dict(arrowstyle="-", color="0.5", lw=0.6))  # fmt: skip
    ax.set_xlabel("Water depth (m)")
    ax.set_ylabel("Surface IG level minus pooled median (dB)")
    ax.set_xlim(0, 5600)
    ax.grid(alpha=0.3)
    ax.legend(loc="lower right", fontsize=8, frameon=False)
    fig.tight_layout()
    return fig
