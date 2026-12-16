"""Adapter: rule-V atlas products of the 418 gauges -> input contract of compy-pressure-depth-limits (read_inputs).

Reads only (nothing in the atlas or deck runs is changed):
  ~/Desktop/ComPy/runs/pressure_V_2026-11-24/atlas/tables/{population,settings,screen_days}.csv  (via the deck module v4_rule_V)
  ~/Desktop/ComPy/runs/pressure_2026-11-18/native/<NET>/<seed_id>.npz                            (3-h window spectra)
  ~/Desktop/ComPy/runs/pressure_meeting_deck_V_2026-12/tables/rule_V_limits_per_gauge.csv        (validated band per gauge)
  ~/Desktop/ComPy/runs/pressure_meeting_deck_V_2026-12/tables/cluster3_labels.csv                (spectrum groups)
  ~/Desktop/ComPy/runs/pressure_meeting_deck_V_2026-12/tables/noise_model_shallow_deep_V.csv     (350 m split, check + overlay)

Same per-window masks as the deck (v4_rule_V.py, w17_deep_shallow.py): screened windows, gain, rule-V band limits per window.
Static limits: one histogram of window levels per gauge and period, each gauge counted once, curves where >= 8 gauges
contribute (models.percentiles), exactly as w17; computed for < 500 m and > 1000 m (W. Crawford's two static limits) and
for the deck's 350 m split, which must reproduce noise_model_shallow_deep_V.csv.

Writes inputs/: gauges.csv, spectra.npz, static_limits.csv, floors_deep5.csv, floors_notch.csv, floors_deep50.csv, s01_checks.json
Run: conda activate compy; python s01_inputs.py   (about 2-4 min, one process, < 2 GB)
"""

import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

RUN = Path(__file__).resolve().parent.parent
DECK = Path.home() / "Desktop/ComPy/runs/pressure_meeting_deck_V_2026-12"
sys.path.insert(0, str(DECK / "scripts"))
sys.dont_write_bytecode = True
import v4_rule_V as V  # noqa: E402
from compy_pressure.atlas import cube, models  # noqa: E402

INP = RUN / "inputs"
INP.mkdir(exist_ok=True)
MINW = V.MIN_PER_PERIOD  # 28 windows
NB = len(V.edges) - 1
zero = lambda: [
    np.zeros((len(V.GRID), NB)),
    np.zeros(len(V.GRID)),
    np.zeros(len(V.GRID)),
]  # noqa: E731
GROUPS = ["shallow_lt500", "deep_gt1000", "shallow_lt350", "deep_ge350", "all"] + [
    f"deep_gt1000_{t}" for t in ("APG", "DPG", "Hydrophone")
]
acc = {k: zero() for k in GROUPS}
count = dict.fromkeys(GROUPS, 0)

g = V.g
n = len(g)
P = len(V.GRID)
MED, P5, P95, NW = (np.full((n, P), np.nan) for _ in range(4))
kept = np.zeros(n, int)
t0 = time.time()
for i, r in enumerate(g.itertuples()):
    z = np.load(
        V.NATIVE / r.seed_id.split(".")[0] / f"{r.seed_id}.npz", allow_pickle=True
    )
    drop = V.sd[V.sd.key == r.seed_id].day.values
    keep, _ = cube.screen_windows(z, V.cfg, drop_days=drop if len(drop) else None)
    lv = z["levels_db"][keep].astype(float) + float(r.gain_db)
    ep, lctx = (
        np.asarray(z["epoch_index"], int)[keep],
        np.asarray(z["long_context_ok"], bool)[keep],
    )
    pz = (
        float(r.f_lo_hz_before)
        if str(r.f_lo_source).startswith("validated")
        else np.nan
    )
    lim = V.band_rule.channel_limits(
        r.type,
        float(r.fs),
        np.atleast_2d(np.asarray(z["response_db"], float)),
        np.asarray(z["periods"], float),
        pz,
        {"rule": "V"},
        depth_m=float(r.depth_m),
        dpg_validated=bool(r.dpg_validated),
        f_hi_data_hz=float(r.f_hi_data_hz),
    )
    f_lo_w, f_hi_w = V.band_rule.window_limits(lim, ep, lctx)
    m = V.band_rule.band_mask(f_lo_w, f_hi_w, V.GRID) & np.isfinite(lv)
    lvm = np.where(m, lv, np.nan)
    kept[i] = len(lv)
    nw = np.isfinite(lvm).sum(axis=0)
    with np.errstate(all="ignore"), __import__("warnings").catch_warnings():
        __import__("warnings").simplefilter("ignore")
        q = np.nanpercentile(lvm, [5, 50, 95], axis=0)
    ok = nw >= MINW
    P5[i], MED[i], P95[i] = (np.where(ok, q[j], np.nan) for j in range(3))
    NW[i] = nw
    h = cube.histogram(lvm, np.zeros(len(lvm), int), V.edges)[0].astype(float)
    tot = h.sum(axis=1, keepdims=True)
    h = np.divide(h, tot, out=np.zeros_like(h), where=tot > 0)
    d = float(r.depth_m)
    member = ["all"]
    member += ["shallow_lt500"] if d < 500 else []
    member += ["deep_gt1000", f"deep_gt1000_{r.type}"] if d > 1000 else []
    member += ["shallow_lt350"] if d < 350 else ["deep_ge350"]
    for k in member:
        acc[k][0] += h
        acc[k][1] += tot[:, 0] > 0
        acc[k][2] += tot[:, 0] > 0
        count[k] += 1
    if i % 50 == 0:
        print(i, f"{time.time() - t0:.0f}s", flush=True)


def curves(a, min_gauges=8):
    pct, _ = models.percentiles(a[0], a[1], V.edges, [5, 50, 95])
    return {p: np.where(a[2] >= min_gauges, pct[p], np.nan) for p in (5, 50, 95)}


checks = {"gauges": n, "counts": count}
# 1. the all-gauge model must equal the deck's saved model
saved = np.load(DECK / "tables/density_rule_V.npz", allow_pickle=True)
full = curves(acc["all"])
checks["all_vs_saved_max_db"] = {
    p: float(np.nanmax(np.abs(full[p] - saved[f"rule_V_p{p}"]))) for p in (5, 50, 95)
}
# 2. the 350 m split must equal noise_model_shallow_deep_V.csv
old = pd.read_csv(DECK / "tables/noise_model_shallow_deep_V.csv")
c350 = {"shallow": curves(acc["shallow_lt350"]), "deep": curves(acc["deep_ge350"])}
checks["split350_vs_deck_max_db"] = {
    f"{s}_p{p}": float(np.nanmax(np.abs(c350[s][p] - old[f"{s}_p{p}"].to_numpy())))
    for s in c350
    for p in (5, 50, 95)
}
# 3. gauge medians vs the deck's gauge medians
gm = saved["rule_V_gaugemedian"]
checks["gauge_median_vs_deck_max_db"] = float(np.nanmax(np.abs(MED - gm)))
checks["gauge_median_finite_equal"] = bool((np.isfinite(MED) == np.isfinite(gm)).all())

# static limits file
st = pd.DataFrame({"period_s": V.GRID})
for key, lab in (("shallow_lt500", "shallow <500 m"), ("deep_gt1000", "deep >1000 m")):
    c = curves(acc[key])
    for p in (5, 50, 95):
        st[f"{lab} p{p}"] = c[p]
    st[f"{lab} gauges"] = acc[key][2]
for s, lab in (("shallow", "shallow <350 m (deck)"), ("deep", "deep >=350 m (deck)")):
    for p in (5, 50, 95):
        st[f"{lab} p{p}"] = old[f"{s}_p{p}"].to_numpy()
st.to_csv(INP / "static_limits_all_columns.csv", index=False)
# the runner draws every column: keep 5 % and 95 % only (the limits are 5/95 % curves)
keep_cols = ["period_s"] + [c for c in st if c.endswith(" p5") or c.endswith(" p95")]
st[keep_cols].to_csv(INP / "static_limits.csv", index=False)

# floors per sensor type: deep (> 1000 m) gauges of that type
fl5, fl50, fln = (pd.DataFrame({"period_s": V.GRID}) for _ in range(3))
notch_period = {}
for t in ("APG", "DPG", "Hydrophone"):
    c = curves(acc[f"deep_gt1000_{t}"], min_gauges=3)
    fl5[t], fl50[t] = c[5], c[50]
    # notch-held floor: the deep 5 % curve, held at its running minimum from the secondary microseism peak to longer
    # periods. At 100-300 s the deep 5 % curve itself is infragravity waves (they reach every depth there), so it is
    # not a non-wave floor; the notch minimum is the lowest level the gauges of that type reach without waves.
    y = c[5].copy()
    pk = np.where((V.GRID >= 2) & (V.GRID <= 10) & np.isfinite(y))[0]
    i0 = pk[np.nanargmax(y[pk])]
    run = y.copy()
    for j in range(i0 + 1, P):
        if np.isfinite(y[j]) and np.isfinite(run[j - 1]):
            run[j] = min(y[j], run[j - 1])
        elif np.isfinite(run[j - 1]):
            run[j] = run[j - 1]  # beyond the last period of the type: hold
    fln[t] = run
    jmin = int(np.nanargmin(np.where(V.GRID > V.GRID[i0], y, np.nan)))
    notch_period[t] = dict(
        peak_s=float(V.GRID[i0]),
        notch_s=float(V.GRID[jmin]),
        notch_db=float(y[jmin]),
        gauges=count[f"deep_gt1000_{t}"],
    )
checks["floor_notch"] = notch_period
fl5.to_csv(INP / "floors_deep5.csv", index=False)
fl50.to_csv(INP / "floors_deep50.csv", index=False)
fln.to_csv(INP / "floors_notch.csv", index=False)

# gauge table
lim = pd.read_csv(DECK / "tables/rule_V_limits_per_gauge.csv").set_index("seed_id")
cl = pd.read_csv(DECK / "tables/cluster3_labels.csv").set_index("seed_id")
names = {1: "swell peak", 2: "weak notch", 3: "deep notch"}
gt = pd.DataFrame(
    {
        "gauge": g.seed_id.values,
        "depth_m": g.depth_m.values,
        "lat": g.lat.values,
        "lon": g.lon.values,
        "type": g.type.values,
        "brand": g.brand.values,
        "fs": g.fs.values,
        "net": g.net.values,
        "basin": g.basin.values,
        "record_days": kept * 1.5 / 24.0,  # 3-h windows at 50 % overlap
        "f_lo_hz": lim.loc[g.seed_id, "f_lo_hz"].values,
        "f_hi_hz": lim.loc[g.seed_id, "f_hi_hz"].values,
        "spectrum_group": [
            names.get(int(cl.group[s]), "not classified")
            if s in cl.index
            else "not classified"
            for s in g.seed_id
        ],
    }
)
gt.to_csv(INP / "gauges.csv", index=False)
np.savez_compressed(
    INP / "spectra.npz",
    periods_s=V.GRID,
    gauge=np.array(g.seed_id.tolist(), dtype=str),
    level_db=MED,
    own_floor_db=P5,
    p95_db=P95,
    n_windows=NW,
)
checks["spectrum_groups"] = gt.spectrum_group.value_counts().to_dict()
checks["seconds"] = time.time() - t0
(INP / "s01_checks.json").write_text(json.dumps(checks, indent=1, default=float))
print(json.dumps(checks, indent=1, default=float))
