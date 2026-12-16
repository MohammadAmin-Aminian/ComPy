"""Check of the bins used as waves: is the rise with period the response correction (self-noise amplified) or IG?
For each gauge with used IG bins (30-300 s): slope (dB per decade of period) of the measured level and of the response
correction over the used bins, and the IG level at 100 s against depth-matched APG/DPG (pooled surface climate sent down).
Also 7D DPG vs 7D APG surface estimates (same network, depth > 1000 m) at 100-289 s."""

import json, sys
from pathlib import Path
import numpy as np, pandas as pd
from compy_pressure.atlas import depth_limits as dl

RUN = Path(__file__).resolve().parent.parent
NAME = sys.argv[1] if len(sys.argv) > 1 else "run_notch"
OUT = RUN / "outputs" / NAME
NATIVE = Path.home() / "Desktop/ComPy/runs/pressure_2026-11-18/native"
g = pd.read_csv(RUN / "inputs/gauges.csv")
z = np.load(RUN / "inputs/spectra.npz")
P = z["periods_s"]
med = z["level_db"]
ss = np.load(OUT / "site_surface.npz")
valid = ss["valid"]
eta = ss["elevation_psd_m2_hz"]
ig = (P >= 30) & (P <= 300)
rows = []
for i, r in g.iterrows():
    v = valid[i] & ig
    if v.sum() < 3:
        continue
    zz = np.load(NATIVE / r.gauge.split(".")[0] / f"{r.gauge}.npz", allow_pickle=True)
    resp = np.atleast_2d(np.asarray(zz["response_db"], float))
    pb = np.nanmax(
        np.where((P >= 0.1) & (P <= 10), resp, np.nan), axis=1, keepdims=True
    )
    corr = np.nanmax(pb - resp, axis=0)
    x = np.log10(P[v])
    s_lev = np.polyfit(x, med[i][v], 1)[0]
    s_cor = np.polyfit(x, corr[v], 1)[0]
    raw = med[i][v] - corr[v]
    s_raw = np.polyfit(x, raw, 1)[0]
    i100 = np.argmin(abs(P - 100))
    rows.append(
        dict(
            gauge=r.gauge,
            net=r.net,
            type=r.type,
            depth_m=r.depth_m,
            n_ig=int(v.sum()),
            T_used=f"{P[v].min():.0f}-{P[v].max():.0f}",
            slope_level_db_dec=s_lev,
            slope_correction_db_dec=s_cor,
            slope_uncorrected_db_dec=s_raw,
            corr_at_longest_db=corr[v][-1],
            surface_100s_db=dl.psd_to_db(eta[i][i100]) if valid[i][i100] else np.nan,
        )
    )
t = pd.DataFrame(rows)
t.to_csv(OUT / "checks/ig_shape_check.csv", index=False)
pd.set_option("display.width", 220)
print(
    t.groupby(["net", "type"])
    .agg(
        n=("gauge", "size"),
        depth=("depth_m", "median"),
        slope_level=("slope_level_db_dec", "median"),
        slope_corr=("slope_correction_db_dec", "median"),
        slope_uncorr=("slope_uncorrected_db_dec", "median"),
        corr_edge=("corr_at_longest_db", "median"),
        surf100=("surface_100s_db", "median"),
    )
    .round(1)
    .to_string()
)
# 7D DPG vs APG surface level, depth > 1000 m
m = (g.net == "7D") & (g.depth_m > 1000)
for T in (60, 100, 150, 200, 289):
    j = np.argmin(abs(P - T))
    out = []
    for typ in ("APG", "DPG"):
        k = (m & (g.type == typ)).to_numpy() & valid[:, j]
        out.append(f"{typ} n={k.sum()} med={np.nanmedian(dl.psd_to_db(eta[k, j])):.1f}")
    print(f"7D >1000 m, {P[j]:.0f} s surface dB re m2/Hz: ", " | ".join(out))
