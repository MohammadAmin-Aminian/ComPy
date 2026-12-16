"""Steps A.3-A.5 on the final run: coverage table, surface statistics + Hs check, depth-dependent limits vs static limits.

Outputs (outputs/run_final/checks/): coverage_by_bin.csv, coverage_flags.csv, hs_check.csv, limits_all_sensors.csv
Figures (figures/ and the worktree's docs/figures/real/): fig2_surface_statistics.png, fig3_depth_limits.png

Limits for the comparison with the static limits (which mix every sensor type): low = 5 % surface climate sent down,
combined ("max") with the notch-held 5 % curve of the deep (> 1000 m) gauges of all types; high = 95 % climate with the
notch-held 95 % deep curve. Surface statistics depth-matched (targets 50-500 m: < 500 m gauges; 1000-4000 m: > 1000 m).
"""

import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from compy_pressure.atlas import depth_limits as dl
from compy_pressure.atlas import depth_limits_figures as dfig
from compy_pressure.atlas import figures

RUN = Path(__file__).resolve().parent.parent
NAME = sys.argv[1] if len(sys.argv) > 1 else "run_final"
OUT = RUN / "outputs" / NAME
CHK = OUT / "checks"
CHK.mkdir(exist_ok=True)
DOCS = Path.home() / "Desktop/ComPy/code/ComPy-depth-limits/docs/figures/real"
cfg = json.loads((OUT / "settings.json").read_text())
g = pd.read_csv(RUN / "inputs/gauges.csv")
ss = np.load(OUT / "site_surface.npz")
P, valid, eta = ss["periods_s"], ss["valid"], ss["elevation_psd_m2_hz"]
summ = pd.read_csv(OUT / "site_summary.csv", keep_default_na=False)
excl = (summ.excluded_reason != "").to_numpy()
use = valid & ~excl[:, None]
stats = pd.read_csv(OUT / "surface_statistics.csv")
table = dl.add_strata(g, cfg)
ig = (P >= cfg["bands_s"]["ig"][0]) & (P <= cfg["bands_s"]["ig"][1])
sw = (P >= cfg["bands_s"]["swell"][0]) & (P < cfg["bands_s"]["swell"][1])

# ---------------- A.3 coverage: gauges per sensor type per statistics bin, IG and swell separately
rows = []
check_T = [30, 60, 100, 200, 300]
for stratum in cfg["statistics"]["strata"]:
    for value, idx in table.groupby(stratum, observed=True).indices.items():
        for band, bm in (("IG", ig), ("swell", sw)):
            ok = use[idx][:, bm].any(axis=1)
            r = dict(stratum=stratum, value=value, band=band, gauges=int(ok.sum()))
            for t in ("APG", "DPG", "Hydrophone"):
                r[t] = int((ok & (table.type.to_numpy()[idx] == t)).sum())
            for T in check_T if band == "IG" else [10, 15, 20]:
                j = int(np.argmin(np.abs(P - T)))
                r[f"valid_at_{T}s"] = int(use[idx][:, j].sum())
            r["hydrophone_share"] = (
                r["Hydrophone"] / r["gauges"] if r["gauges"] else np.nan
            )
            rows.append(r)
cov = pd.DataFrame(rows)
cov["flag"] = np.where(cov.hydrophone_share > 0.5, "hydrophones > 50 %", "")
low100 = (cov.band == "IG") & (
    cov.get("valid_at_100s", 0) < cfg["statistics"]["min_sites"]
)
cov.loc[low100, "flag"] = (cov.loc[low100, "flag"] + "; < 3 valid at 100 s").str.strip(
    "; "
)
cov.to_csv(CHK / "coverage_by_bin.csv", index=False)
print(
    cov[cov.stratum.isin(["all", "sensor_type", "depth_class", "basin"])]
    .fillna("")
    .to_string(index=False)
)


# ---------------- A.4 Hs check
def hs(level_db, band):
    S = dl.db_to_psd(level_db)
    m = band & np.isfinite(S)
    f = 1 / P[m]
    o = np.argsort(f)
    return 4 * np.sqrt(np.trapezoid(S[m][o], f[o])), int(m.sum()), int(band.sum())


hrows = []
for stratum, value in (
    ("all", "all"),
    ("depth_class", "<500 m (shallow)"),
    ("depth_class", ">1000 m (deep)"),
):
    s = stats[(stats.stratum == stratum) & (stats.value == value)].sort_values(
        "period_s"
    )
    for q in (5, 50, 95):
        for band, bm in (("IG 30-300 s", ig), ("swell 8-30 s", sw)):
            h, nb, nt = hs(s[f"p{q}_db"].to_numpy(), bm)
            hrows.append(
                dict(
                    stats=value,
                    percentile=q,
                    band=band,
                    Hs_m=h,
                    bins_with_value=nb,
                    bins_in_band=nt,
                )
            )
hsd = pd.DataFrame(hrows)
hsd.to_csv(CHK / "hs_check.csv", index=False)
print(
    hsd.pivot_table(index=["stats", "band"], columns="percentile", values="Hs_m")
    .round(3)
    .to_string()
)

# ---------------- Figure 2: surface statistics, shallow and deep, IG and swell
col = {"<500 m (shallow)": "#c2571a", ">1000 m (deep)": "#1f5fa8"}
fig, ax = plt.subplots(figsize=(8.6, 5.2))
dfig._band_shading(ax, cfg)
for value, c in col.items():
    s = stats[(stats.stratum == "depth_class") & (stats.value == value)].sort_values(
        "period_s"
    )
    n = int((use[(table.depth_class == value).to_numpy()]).any(axis=1).sum())
    h50 = hsd[(hsd.stats == value) & (hsd.percentile == 50)].set_index("band").Hs_m
    ax.fill_between(P, s.p5_db, s.p95_db, color=c, alpha=0.18, lw=0)
    lab = f"{value}, {n} gauges: median, 5-95 %"
    hs_ig = h50.get("IG 30-300 s")
    lab += (
        f"\n   median Hs: IG {100 * hs_ig:.1f} cm"
        if np.isfinite(hs_ig) and hs_ig > 0
        else ""
    )
    if value.startswith("<") and np.isfinite(h50.get("swell 8-30 s", np.nan)):
        lab += f", swell {h50['swell 8-30 s']:.1f} m"
    ax.plot(P, s.p50_db, color=c, lw=2.2, label=lab)
a = stats[stats.stratum == "all"].sort_values("period_s")
ax.plot(P, a.p50_db, color="0.3", lw=0.9, ls="--", label="all gauges pooled, median")
figures.period_axis(ax, lo=5, hi=600)
ax.set_ylabel(dfig.ELEVATION_LABEL)
ax.set_ylim(-75, 15)
ax.text(9.5, 11, "swell", color="#2e8b57", fontsize=9)
ax.text(60, 11, "infragravity", color="#1f5fa8", fontsize=9)
ax.legend(loc="lower left", fontsize=8.3, frameon=False)
ax.set_title(
    "Sea-surface elevation from seafloor gauges (valid bins only)",
    fontsize=10.5,
    loc="left",
)
fig.tight_layout()
for d in (RUN / "figures", DOCS):
    figures.save(fig, d / "fig2_surface_statistics.png", dpi=170)
plt.close(fig)

# ---------------- A.5 limits at the target depths with the real static limits
st_all = pd.read_csv(RUN / "inputs/static_limits_all_columns.csv")
fl = {}
for q in (5, 95):
    y = st_all[f"deep >1000 m p{q}"].to_numpy().copy()
    pk = np.where((P >= 2) & (P <= 10) & np.isfinite(y))[0]
    i0 = pk[np.nanargmax(y[pk])]
    for j in range(i0 + 1, len(P)):
        y[j] = min(y[j], y[j - 1]) if np.isfinite(y[j]) else y[j - 1]
    fl[q] = y
depths = cfg["limits"]["target_depths_m"]
colours = dfig.depth_colours(depths)
res, lrows = {}, []
for q in (5, 95):
    for taper in (cfg["limits"]["taper_decades"], 0):
        c2 = json.loads(json.dumps(cfg))
        c2["limits"]["taper_decades"] = taper
        surf, used = dl.target_surface(stats, depths, q, settings=c2)
        r = dl.depth_limits(P, surf, dl.db_to_psd(fl[q]), depths, settings=c2)
        res[(q, taper)] = r
        t = dl.limits_table(r).assign(surface_percentile=q, taper_decades=taper)
        t["statistics_from"] = t.depth_m.map(dict(zip(r["depths_m"], used)))
        lrows.append(t)
pd.concat(lrows).to_csv(CHK / "limits_all_sensors.csv", index=False)
pooled = {
    q: dl.depth_limits(
        P,
        dl.target_surface(
            stats,
            depths,
            q,
            settings={**cfg, "limits": {**cfg["limits"], "statistics": "pooled"}},
        )[0],
        dl.db_to_psd(fl[q]),
        depths,
        settings=cfg,
    )
    for q in (5, 95)
}

fig, axes = plt.subplots(1, 2, figsize=(13, 5.6), sharey=True)
static_style = {
    "shallow <500 m": ("#7a3b0c", "-"),
    "deep >1000 m": ("#0b2e59", "-"),
    "shallow <350 m (deck)": ("#7a3b0c", ":"),
    "deep >=350 m (deck)": ("#0b2e59", ":"),
}
for ax, q, title in (
    (axes[0], 5, "(a) Low limit: 5 % surface climate + low floor"),
    (axes[1], 95, "(b) High limit: 95 % surface climate + high floor"),
):
    dfig._band_shading(ax, cfg)
    r = res[(q, cfg["limits"]["taper_decades"])]
    for d, c, y, yp in zip(
        r["depths_m"], colours, r["limit_db"], pooled[q]["limit_db"]
    ):
        ax.plot(P, y, color=c, lw=1.9, label=f"{d:g} m")
    for lab, (c, ls) in static_style.items():
        ax.plot(
            P,
            st_all[f"{lab} p{q}"],
            color=c,
            ls=ls,
            lw=2.6 if ls == "-" else 1.6,
            alpha=0.75,
            label=f"static {lab} {q} %",
        )
    ru = res[(q, 0)]
    ax.plot(
        P, ru["limit_db"][0], color=colours[0], lw=0.8, ls="--", label="50 m, no taper"
    )
    figures.period_axis(ax, lo=1, hi=1300)
    ax.set_title(title, loc="left", fontsize=10)
axes[0].set_ylabel(dfig.PRESSURE_LABEL)
axes[0].set_ylim(-45, 85)
h, lab = axes[1].get_legend_handles_labels()
axes[1].legend(
    h, lab, loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=8, frameon=False
)
fig.suptitle(
    "Depth-dependent limits (rule 'max', depth-matched surface statistics, quarter-decade taper) vs the static limits",
    fontsize=10.5,
)
fig.tight_layout()
for d in (RUN / "figures", DOCS):
    figures.save(fig, d / "fig3_depth_limits.png", dpi=170)

# numbers for the report: limits vs static at 100 s and 200 s
num = []
for q in (5, 95):
    r = res[(q, cfg["limits"]["taper_decades"])]
    for T in (20, 50, 100, 200):
        j = int(np.argmin(np.abs(P - T)))
        row = dict(percentile=q, period_s=round(float(P[j]), 1))
        for d, y in zip(r["depths_m"], r["limit_db"]):
            row[f"{d:g} m"] = round(float(y[j]), 1)
        for lab in ("shallow <500 m", "deep >1000 m"):
            row[f"static {lab}"] = round(float(st_all[f"{lab} p{q}"][j]), 1)
        num.append(row)
num = pd.DataFrame(num)
num.to_csv(CHK / "limits_vs_static_numbers.csv", index=False)
print(num.to_string(index=False))
