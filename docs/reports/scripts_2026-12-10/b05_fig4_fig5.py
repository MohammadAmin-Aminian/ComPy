"""Figure 4 (DART 46414 vs APG XO.LA23, quiet and stormy month, usable band shaded; five DART medians) and
Figure 5 (map: atlas gauges by sensor type, DART recovered 15-s sites, the five converted deployments).
Run: conda activate compy-analysis; python b05_fig4_fig5.py"""

import sys
from pathlib import Path

import cartopy.crs as ccrs
import cartopy.feature as cfeature
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path.home() / "Desktop/ComPy/code/ComPy-depth-limits"))
from compy_pressure.atlas import figures  # noqa: E402

RUN = Path(__file__).resolve().parent.parent
SP = RUN / "dart/spectra"
DOCS = Path.home() / "Desktop/ComPy/code/ComPy-depth-limits/docs/figures/real"
USABLE = 80.0  # s, from the alias check (alias < 0.6 dB and DART within 2 dB of the APG from 79 s)
LAB = "Pressure PSD (dB re 1 Pa$^2$/Hz)"

z = np.load(SP / "alias_curves.npz")
P = z["periods_s"]
spec = np.load(RUN / "inputs/spectra.npz")
ig = list(spec["gauge"]).index("XO.LA23.00.HDH")
atlas_med = spec["level_db"][ig]

fig, axes = plt.subplots(
    1, 3, figsize=(15.5, 5.0), gridspec_kw=dict(width_ratios=[1, 1, 1.05])
)
style = {
    "truth": ("APG XO.LA23 (3977 m), 1 Hz, anti-aliased", "k", "-", 2.0),
    "boxcar_q": (
        "APG averaged over 15 s + 2 Pa steps (DART model)",
        "#d95f02",
        "--",
        1.6,
    ),
    "point_q": ("APG point samples every 15 s + 2 Pa steps", "#7570b3", ":", 1.6),
    "dart": ("DART 46414 (4667 m, 222 km), real", "#1b9e77", "-", 2.2),
}
for ax, month in zip(axes[:2], ("quiet 2018-07", "stormy 2019-01")):
    ax.axvspan(USABLE, 1300, color="#1b9e77", alpha=0.08, lw=0)
    for k, (lab, c, ls, lw) in style.items():
        q5, q50, q95 = z[f"{month}|{k}"]
        if k in ("truth", "dart"):
            ax.fill_between(P, q5, q95, color=c, alpha=0.10, lw=0)
        ax.plot(P, q50, color=c, ls=ls, lw=lw, label=lab)
    ax.plot(
        P,
        atlas_med,
        color="0.55",
        lw=1.0,
        ls="-.",
        label="APG XO.LA23, atlas median (whole record)",
    )
    figures.period_axis(ax, lo=2, hi=1300)
    ax.set_ylim(-20, 70)
    ax.set_title(
        f"({'a' if 'quiet' in month else 'b'}) {month}: medians, 5-95 % shaded",
        loc="left",
        fontsize=10,
    )
    ax.text(
        USABLE * 1.08,
        64,
        f"usable DART band (> {USABLE:.0f} s)",
        color="#1b9e77",
        fontsize=8.5,
    )
axes[0].set_ylabel(LAB)
axes[0].legend(loc="lower left", fontsize=7.6, frameon=False)
ax = axes[2]
summ = pd.read_csv(SP / "dart_summary.csv").sort_values("depth_m")
cm = plt.get_cmap("viridis")
for i, r in enumerate(summ.itertuples()):
    s = np.load(SP / f"{r.seed_id}_spectra.npz")
    c = cm(0.05 + 0.85 * i / (len(summ) - 1))
    ax.plot(
        s["periods_s"],
        s["p50_db"],
        color=c,
        lw=1.8,
        label=f"{r.deployment.split('_')[0]}, {r.depth_m:.0f} m, step {r.step_pa:.0f} Pa, usable > {r.shortest_usable_s:.0f} s",
    )
    ax.axhline(r.step_white_floor_db, color=c, lw=0.8, ls=":", xmax=0.12)
ax.axvspan(USABLE, 1300, color="#1b9e77", alpha=0.08, lw=0)
figures.period_axis(ax, lo=30, hi=1300)
ax.set_ylim(10, 45)
ax.set_title(
    "(c) five DART records: median; dotted = white floor of the step",
    loc="left",
    fontsize=10,
)
ax.legend(loc="lower right", fontsize=7.4, frameon=False)
fig.tight_layout()
for d in (RUN / "figures", DOCS):
    figures.save(fig, d / "fig4_dart_vs_apg.png", dpi=170)
plt.close(fig)

# ---------------- Figure 5: map
g = pd.read_csv(RUN / "inputs/gauges.csv")
inv = pd.read_csv(
    Path.home()
    / "Desktop/ComPy/code/ComPy-depth-limits/docs/dart/dart_inventory_2026-12-09.csv"
)
sites = (
    inv[(~inv.lo_res) & (inv.ncei_class == "report_15sec")]
    .groupby("wmo")
    .agg(
        lat=("latitude", "median"),
        lon=("longitude", "median"),
        n=("deployment_id", "size"),
    )
    .dropna()
)
done = {int(s.split("_")[0]) for s in pd.read_csv(SP / "dart_summary.csv").deployment}
fig = plt.figure(figsize=(12, 6.2))
ax = plt.axes(projection=ccrs.Robinson(central_longitude=-155))
ax.set_global()
ax.add_feature(cfeature.LAND.with_scale("110m"), color="0.88")
ax.coastlines("110m", lw=0.4, color="0.5")
col = {"DPG": "#1f78b4", "APG": "#e31a1c", "Hydrophone": "#33a02c"}
for t, c in col.items():
    m = g.type == t
    ax.scatter(
        g.lon[m],
        g.lat[m],
        s=10,
        c=c,
        transform=ccrs.PlateCarree(),
        label=f"atlas {t} ({m.sum()})",
        zorder=3,
        lw=0,
    )
ax.scatter(
    sites.lon,
    sites.lat,
    s=26,
    marker="^",
    facecolor="none",
    edgecolor="k",
    lw=0.8,
    transform=ccrs.PlateCarree(),
    label=f"DART sites with recovered 15-s data ({len(sites)} sites, {int(sites.n.sum())} deployments)",
    zorder=4,
)
dd = sites[sites.index.isin(done)]
ax.scatter(
    dd.lon,
    dd.lat,
    s=70,
    marker="^",
    color="#ff7f00",
    edgecolor="k",
    lw=0.8,
    transform=ccrs.PlateCarree(),
    label="DART converted and checked on 10 Dec 2026 (5)",
    zorder=5,
)
ax.legend(loc="lower left", fontsize=8, frameon=True, framealpha=0.9)
ax.set_title(
    "Pressure gauges of the atlas (418) and DART bottom-pressure sites (Natural Earth 110 m, Robinson)",
    fontsize=10.5,
)
fig.tight_layout()
for d in (RUN / "figures", DOCS):
    figures.save(fig, d / "fig5_map_gauges_dart.png", dpi=170)
print(summ.to_string(index=False))
