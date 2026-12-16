"""Step A.2: round-trip validation on real gauges + roll-off check over every gauge.

Figure (figures/fig1_round_trip_real.png and docs copy): six gauges (Cascadia shelf APG, Alaska shelf APG, Cascadia slope
DPG, deep Pacific DPG, Atlantic hydrophone, Mediterranean hydrophone). Per gauge: measured seafloor median and the gauge's
own 5-95 % windows (grey), the floor of its sensor type, the bins used (propagated up to the surface and back down: open
circles, must sit on the measured line), the rule-V validated band edge, and the pooled median surface climate sent down
to the gauge's depth (thin blue line).

Roll-off check (tables/rolloff_check.csv): for every bin used as wave signal, the response correction applied there,
i.e. how far the instrument response is below its own passband level (from the native files' response_db). A bin with a
large correction would be a roll-off amplified into "waves".
Run: conda activate compy; PYTHONPATH=<worktree> python s03_roundtrip.py <run_name>
"""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from compy_pressure.atlas import depth_limits as dl
from compy_pressure.atlas import depth_limits_figures as dfig
from compy_pressure.atlas import figures

import matplotlib.pyplot as plt  # noqa: E402

RUN = Path(__file__).resolve().parent.parent
NAME = sys.argv[1] if len(sys.argv) > 1 else "run_notch"
OUT = RUN / "outputs" / NAME
NATIVE = Path.home() / "Desktop/ComPy/runs/pressure_2026-11-18/native"
DOCS = Path.home() / "Desktop/ComPy/code/ComPy-depth-limits/docs/figures/real"
TAB = RUN / "outputs" / NAME / "checks"
TAB.mkdir(parents=True, exist_ok=True)
cfg = json.loads((OUT / "settings.json").read_text())
rho, grav = cfg["physics"]["water_density_kg_m3"], cfg["physics"]["gravity_m_s2"]

g = pd.read_csv(RUN / "inputs/gauges.csv")
z = np.load(RUN / "inputs/spectra.npz")
P = z["periods_s"]
med, p5, p95 = z["level_db"], z["own_floor_db"], z["p95_db"]
floors = pd.read_csv(Path(cfg["inputs"]["floors_csv"]))
ss = np.load(OUT / "site_surface.npz")
assert (ss["gauge"] == g.gauge.to_numpy(str)).all()
eta, valid, reason = ss["elevation_psd_m2_hz"], ss["valid"], ss["reason"]
summ = pd.read_csv(OUT / "site_summary.csv")
stats = pd.read_csv(OUT / "surface_statistics.csv")
clim = stats[stats.stratum == "all"].p50_m2_hz.to_numpy()

# --- roll-off check on every gauge -----------------------------------------------------------------------------------
rows = []
for i, r in g.iterrows():
    if not valid[i].any():
        continue
    zz = np.load(NATIVE / r.gauge.split(".")[0] / f"{r.gauge}.npz", allow_pickle=True)
    resp = np.atleast_2d(np.asarray(zz["response_db"], float))
    rp = np.asarray(zz["periods"], float)
    assert np.allclose(rp, P)
    # passband level: the highest response level of the channel between 0.1 and 10 s (DPG, hydrophone) or overall
    # (APG, flat to DC); correction = passband - response, worst epoch
    pb = np.nanmax(
        np.where((P >= 0.1) & (P <= 10), resp, np.nan), axis=1, keepdims=True
    )
    corr = np.nanmax(pb - resp, axis=0)
    v = valid[i]
    rows.append(
        dict(
            gauge=r.gauge,
            type=r.type,
            brand=r.brand,
            depth_m=r.depth_m,
            n_used=int(v.sum()),
            longest_used_s=float(P[v].max()),
            band_edge_s=float(1 / r.f_lo_hz),
            max_correction_db=float(np.nanmax(corr[v])),
            median_correction_db=float(np.nanmedian(corr[v])),
        )
    )
roll = pd.DataFrame(rows)
roll.to_csv(TAB / "rolloff_check.csv", index=False)
summary = (
    roll.groupby("type")
    .agg(
        gauges=("gauge", "size"),
        max_corr_db=("max_correction_db", "max"),
        p90_corr_db=("max_correction_db", lambda s: s.quantile(0.9)),
        median_corr_db=("median_correction_db", "median"),
    )
    .round(1)
)
print(summary.to_string())
summary.to_csv(TAB / "rolloff_summary.csv")
print("gauges whose largest correction in used bins exceeds 10 dB:")
print(
    roll[roll.max_correction_db > 10]
    .sort_values("max_correction_db", ascending=False)
    .head(20)
    .round(1)
    .to_string(index=False)
)


# --- round-trip figure ------------------------------------------------------------------------------------------------
def pick(mask, key):
    c = g[mask & np.asarray(valid.any(axis=1))]
    return c.sort_values(key, ascending=False).iloc[0].gauge


nv = valid.sum(axis=1)
g["n_valid"] = nv
sel = [
    (
        "Cascadia shelf, APG",
        pick((g.net == "7D") & (g.type == "APG") & (g.depth_m < 200), "record_days"),
    ),
    (
        "Alaska shelf, APG",
        pick((g.net == "XO") & (g.type == "APG") & (g.depth_m < 500), "n_valid"),
    ),
    (
        "Cascadia slope, DPG",
        pick(
            (g.net == "7D")
            & (g.type == "DPG")
            & (g.depth_m > 1500)
            & (g.depth_m < 3000),
            "record_days",
        ),
    ),
    ("Deep Pacific, DPG", pick((g.net == "7B") & (g.type == "DPG"), "record_days")),
    (
        "Atlantic, hydrophone",
        pick((g.net == "8J") & (g.type == "Hydrophone"), "n_valid"),
    ),
    (
        "Mediterranean, hydrophone",
        pick((g.net == "Z3") & (g.type == "Hydrophone"), "record_days"),
    ),
]
fig, axes = plt.subplots(2, 3, figsize=(12.5, 7.2), sharex=True, sharey=True)
check = []
for ax, (title, gid) in zip(axes.flat, sel):
    i = int(np.where(g.gauge == gid)[0][0])
    r = g.iloc[i]
    fl = floors[r.type].to_numpy()
    ax.fill_between(P, p5[i], p95[i], color="0.85", lw=0, label="gauge 5-95 % windows")
    ax.plot(P, med[i], color="k", lw=1.4, label="measured median")
    ax.plot(P, fl, color="#b5651d", ls="--", lw=1.1, label=f"floor ({r.type})")
    down = dl.surface_to_seafloor(P, eta[i], r.depth_m, density=rho, gravity=grav)
    v = valid[i]
    ax.plot(
        P[v],
        dl.psd_to_db(down[v]),
        "o",
        mfc="none",
        mec="#d62728",
        ms=4.5,
        mew=1.0,
        label="up to surface and back down",
    )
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
    edge = 1 / r.f_lo_hz
    ax.axvline(
        edge, color="#7b3294", ls=":", lw=1.2, label="validated band edge (rule V)"
    )
    dfig._band_shading(ax, cfg, swell=True)
    err = (
        float(np.nanmax(np.abs(dl.psd_to_db(down[v]) - med[i][v])))
        if v.any()
        else np.nan
    )
    check.append(
        dict(
            panel=title,
            gauge=gid,
            depth_m=r.depth_m,
            record_days=round(r.record_days, 1),
            bins_used=int(v.sum()),
            used_from_s=float(P[v].min()) if v.any() else np.nan,
            used_to_s=float(P[v].max()) if v.any() else np.nan,
            band_edge_s=round(edge, 1),
            round_trip_max_err_db=err,
        )
    )
    ax.set_title(
        f"{title}\n{gid}, {r.depth_m:.0f} m, {r.record_days:.0f} d", fontsize=9.5
    )
    figures.period_axis(ax, lo=2, hi=1300, label=ax in axes[1])
    ax.set_ylim(-70, 75)
for ax in axes[:, 0]:
    ax.set_ylabel(dfig.PRESSURE_LABEL)
h, lab = axes[0, 0].get_legend_handles_labels()
fig.legend(h, lab, loc="lower center", ncol=6, fontsize=8.3, frameon=False)
fig.suptitle(
    "Round trip on real gauges: measured seafloor spectrum, bins used as waves (circles), validated band",
    fontsize=11,
)
fig.tight_layout(rect=(0, 0.05, 1, 0.97))
DOCS.mkdir(parents=True, exist_ok=True)
for d in (RUN / "figures", DOCS):
    figures.save(fig, d / "fig1_round_trip_real.png", dpi=170)
ck = pd.DataFrame(check)
ck.to_csv(TAB / "round_trip_gauges.csv", index=False)
print(ck.round(3).to_string(index=False))
