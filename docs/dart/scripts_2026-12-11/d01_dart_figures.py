"""Figures and tables of the DART report (11 Dec 2026).

Usage: python d01_dart_figures.py <converted dir> <spectra dir> <out dir> [example seed id]
Reads the converted miniSEED + StationXML + JSON reports (compy-pressure-dart convert), the spectra
(compy-pressure-dart spectra, with windows_psd) and the inventory of 9 Dec 2026. Writes PNG figures and CSV tables.
"""

import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.dates as mdates  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from obspy import read, read_inventory  # noqa: E402
from scipy import signal  # noqa: E402

W = Path.home() / "Desktop/ComPy/code/ComPy-depth-limits"
sys.path.insert(0, str(W))
from compy_pressure.atlas import figures as afig  # noqa: E402

CONV, SPEC, OUT = (Path(a) for a in sys.argv[1:4])
EX = sys.argv[4] if len(sys.argv) > 4 else "DA.46414.01.UDH"
OUT.mkdir(parents=True, exist_ok=True)
INV = pd.read_csv(W / "docs/dart/dart_inventory_2026-12-09.csv")
LAB = "Pressure PSD (dB re 1 Pa$^2$/Hz)"


def save(fig, name):
    afig.save(fig, OUT / name, dpi=160)
    plt.close(fig)


# ------------------------------------------------------------------ table of all converted records
rows = []
for f in sorted(CONV.glob("*.UDH.json")):
    r = json.loads(f.read_text())
    if r.get("refused"):
        continue
    m, q = r["meta"], r["qc"]
    rows.append(
        dict(
            seed_id=f.name[:-5],
            deployment=m["deployment_id"],
            wmo=int(m["wmo"]),
            lat=m["latitude"],
            lon=m["longitude"],
            depth_m=m["depth_m"],
            start=m["start"][:10],
            end=m["end"][:10],
            days=q["record_days"],
            gap_fraction=q["gap_fraction"],
            spikes=q["spikes"],
            step_pa=q["resolution"]["step_pa"],
            white_floor_db=q["resolution"]["white_floor_db"],
            sensor_model=m.get("sensor_model") or "",
            serial=m.get("serial_number") or "",
            provider=m.get("provider") or "",
        )
    )
T = pd.DataFrame(rows)
T["year"] = (
    pd.to_datetime(T.start).dt.year + pd.to_datetime(T.start).dt.dayofyear / 365.25
)
summ = pd.read_csv(SPEC / "dart_summary.csv")
T = T.merge(
    summ[
        [
            "seed_id",
            "median_30_45s_db",
            "median_100s_db",
            "median_300s_db",
            "shortest_usable_s",
            "windows",
        ]
    ],
    on="seed_id",
    how="left",
)
QF = (
    CONV.parent / "quantum.csv"
)  # q01_quantum.py: grid the values sit on (dart_noise.pressure_quantum)
T = T.merge(
    pd.read_csv(QF)[["seed_id", "quantum_pa", "score"]], on="seed_id", how="left"
)


def qclass(q):
    if np.isfinite(q) and abs(q - 10.29) < 0.1:
        return "10.3 Pa grid"
    if np.isfinite(q):
        return "other grid (2-15 Pa)"
    return "finer than 1 Pa"


T["qclass"] = [qclass(q) for q in T.quantum_pa]
QC = {
    "10.3 Pa grid": "#d95f02",
    "other grid (2-15 Pa)": "#7570b3",
    "finer than 1 Pa": "#1b9e77",
}
T = T.merge(
    INV[["deployment_id", "basin"]].rename(columns={"deployment_id": "deployment"}),
    on="deployment",
    how="left",
)
T.to_csv(OUT / "dart_records.csv", index=False)
T.groupby("sensor_model").agg(
    records=("seed_id", "size"), years=("days", lambda d: d.sum() / 365.25)
).round(1).to_csv(OUT / "sensor_models.csv")
T.groupby("qclass").agg(
    records=("seed_id", "size"),
    first=("year", "min"),
    last=("year", "max"),
    years=("days", lambda d: d.sum() / 365.25),
    quantum_pa=("quantum_pa", "median"),
    floor_db=("median_30_45s_db", "median"),
    usable_s=("shortest_usable_s", "median"),
).round(2).to_csv(OUT / "steps.csv")
print(len(T), "records,", round(T.days.sum() / 365.25, 1), "record-years")

# ------------------------------------------------------------------ fig D1: map
try:
    import cartopy.crs as ccrs
    import cartopy.feature as cfeature

    fig = plt.figure(figsize=(12, 6.2))
    ax = plt.axes(projection=ccrs.Robinson(central_longitude=-155))
    ax.set_global()
    ax.add_feature(cfeature.LAND.with_scale("110m"), color="0.88")
    ax.coastlines("110m", lw=0.4, color="0.5")
    site = T.groupby("wmo").agg(
        lat=("lat", "median"),
        lon=("lon", "median"),
        depth=("depth_m", "median"),
        years=("days", lambda d: d.sum() / 365.25),
    )
    sc = ax.scatter(
        site.lon,
        site.lat,
        c=site.depth,
        s=12 + 6 * site.years,
        cmap=afig.DEPTH_CMAP,
        edgecolor="k",
        lw=0.5,
        transform=ccrs.PlateCarree(),
        zorder=4,
    )
    cb = plt.colorbar(sc, ax=ax, shrink=0.6, pad=0.02)
    cb.set_label("Water depth (m)")
    ex = T[T.seed_id == EX]
    if len(ex):
        ax.scatter(
            ex.lon,
            ex.lat,
            marker="*",
            s=260,
            color="#ff7f00",
            edgecolor="k",
            transform=ccrs.PlateCarree(),
            zorder=5,
            label=f"example record {EX}",
        )
        ax.legend(loc="lower left", fontsize=8)
    ax.set_title(
        f"DART sites with recovered 15-s data: {len(site)} sites, {len(T)} records, "
        f"{T.days.sum() / 365.25:.0f} record-years (symbol size: years of data)",
        fontsize=10,
    )
    save(fig, "D1_map.png")
except ImportError:
    print("no cartopy: map skipped")

# ------------------------------------------------------------------ fig D2: inventory overview
fig, axes = plt.subplots(1, 3, figsize=(15, 4.6))
ax = axes[0]
order = T.groupby("wmo").start.min().sort_values().index
ypos = {w: i for i, w in enumerate(order)}
for r in T.itertuples():
    ax.plot(
        [pd.Timestamp(r.start), pd.Timestamp(r.end)],
        [ypos[r.wmo]] * 2,
        lw=2.2,
        color=QC[r.qclass],
    )
for s, c in QC.items():
    ax.plot([], [], color=c, lw=3, label=s)
ax.set_yticks([])
ax.set_ylabel(f"{len(order)} sites (sorted by first deployment)")
ax.set_title(
    "(a) Records in time, coloured by recorder resolution", loc="left", fontsize=10
)
ax.legend(fontsize=8, loc="upper left")
ax = axes[1]
ax.hist(T.depth_m, bins=np.arange(0, 7000, 250), color="#1f5fa8")
ax.set_xlabel("Water depth (m)")
ax.set_ylabel("Records")
ax.set_title("(b) Depth of the records", loc="left", fontsize=10)
ax = axes[2]
for s, c in QC.items():
    m = T.qclass == s
    ax.scatter(
        T.year[m], T.median_30_45s_db[m], s=14, color=c, label=f"{s} ({m.sum()})"
    )
for s, c in ((10.29, "#d95f02"), (1.0, "#1b9e77")):
    ax.axhline(10 * np.log10(s**2 * 15 / 6), color=c, ls=":", lw=1)
ax.set_xlabel("Start of the record (year)")
ax.set_ylabel("Level at 30-45 s (dB re 1 Pa$^2$/Hz)")
ax.set_title(
    "(c) Floor at 30-45 s; dotted: rounding noise of 10.29 Pa and 1 Pa",
    loc="left",
    fontsize=10,
)
ax.legend(fontsize=8)
fig.tight_layout()
save(fig, "D2_inventory.png")

# ------------------------------------------------------------------ fig D3: response
inv = read_inventory(str(CONV / f"{EX.rsplit('.', 1)[0]}.xml"))
cha = inv[0][0][0]
resp = cha.response
f = np.logspace(-5, np.log10(1 / 30), 400)
h = resp.get_evalresp_response_for_frequencies(f, output="DEF")
box = np.sinc(15 * f)  # 15-s mean, normalised sinc
fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.4))
ax = axes[0]
ax.semilogx(
    1 / f,
    20 * np.log10(np.abs(h)),
    color="k",
    lw=2,
    label="StationXML response (counts/Pa)",
)
ax.semilogx(
    1 / f,
    20 * np.log10(np.abs(h) * np.abs(box)),
    color="#d95f02",
    lw=1.6,
    ls="--",
    label="with the 15-s average of the recorder",
)
ax.axvline(30, color="0.4", ls=":", lw=1)
ax.text(33, 2, "Nyquist 30 s", fontsize=8, color="0.3")
ax.set_xlabel("Period (s)")
ax.set_ylabel("Gain (dB re 1 count/Pa)")
ax.set_ylim(0, 25)
ax.grid(alpha=0.3, which="both")
ax.legend(fontsize=8, loc="lower right")
ax.set_title(
    f"(a) Amplitude: sensitivity {resp.instrument_sensitivity.value:g} counts/Pa "
    f"({1 / resp.instrument_sensitivity.value:g} Pa per count)",
    loc="left",
    fontsize=10,
)
ax = axes[1]
ax.semilogx(
    1 / f, np.degrees(np.angle(h)), color="k", lw=2, label="StationXML response"
)
ax.semilogx(
    1 / f,
    np.degrees(np.angle(h * np.exp(-1j * np.pi * f * 15))),
    color="#d95f02",
    ls="--",
    lw=1.6,
    label="if the time stamp is the start of the 15-s average (7.5 s delay)",
)
ax.axvline(30, color="0.4", ls=":", lw=1)
ax.set_xlabel("Period (s)")
ax.set_ylabel("Phase (degrees)")
ax.set_ylim(-100, 10)
ax.grid(alpha=0.3, which="both")
ax.legend(fontsize=8, loc="lower left")
ax.set_title("(b) Phase", loc="left", fontsize=10)
fig.tight_layout()
save(fig, "D3_response.png")
(OUT / "response_example.txt").write_text(
    f"{EX}\nsensor: {cha.sensor.description}\nsensitivity: {resp.instrument_sensitivity.value} "
    f"{resp.instrument_sensitivity.input_units}->{resp.instrument_sensitivity.output_units} at "
    f"{resp.instrument_sensitivity.frequency} Hz\nstages: {len(resp.response_stages)}\n"
    + "\n".join(str(s).splitlines()[0] for s in resp.response_stages)
    + f"\nsample rate {cha.sample_rate} Hz, "
    f"depth {-cha.elevation} m, start {cha.start_date}, end {cha.end_date}\n"
)

# ------------------------------------------------------------------ fig D4: time series of the example
st = read(str(CONV / f"{EX}__*.mseed"))
st.remove_sensitivity(inv)
tr = st[0]
t = mdates.date2num(pd.to_datetime(tr.times("timestamp"), unit="s"))
x = tr.data.astype(float)
fig, axes = plt.subplots(3, 1, figsize=(12.5, 8.6))
ax = axes[0]
k = max(1, x.size // 200000)
ax.plot(t[::k], x[::k] / 1e4, color="k", lw=0.3)
ax.set_ylabel("Bottom pressure (dbar)")
ax.set_title(
    f"(a) {EX}, whole record: tides, settling at the start, slow drift and steps of the gauge (absolute pressure, "
    f"{-cha.elevation:.0f} m)",
    loc="left",
    fontsize=10,
)
i0 = int(30 * 86400 / 15)
seg = slice(i0, i0 + int(7 * 86400 / 15))
ax = axes[1]
ax.plot(t[seg], x[seg] / 1e4, color="k", lw=0.6)
ax.set_ylabel("dbar")
ax.set_title(
    "(b) One week: the tide (about 1-3 dbar, i.e. 1-3 m of water)",
    loc="left",
    fontsize=10,
)
sos = signal.butter(4, 1 / 3600, "highpass", fs=1 / 15, output="sos")
res = signal.sosfiltfilt(sos, x - x.mean())
ax = axes[2]
seg2 = slice(i0, i0 + int(2 * 86400 / 15))
ax.plot(t[seg2], res[seg2], color="#1f5fa8", lw=0.5)
ax.set_ylabel("Pa")
ax.set_title(
    "(c) Two days, high-pass 1 h (tide removed): infragravity waves",
    loc="left",
    fontsize=10,
)
for a in axes[1:]:
    a.xaxis.set_major_formatter(
        mdates.ConciseDateFormatter(a.xaxis.get_major_locator())
    )
axes[0].xaxis.set_major_locator(mdates.AutoDateLocator(minticks=4, maxticks=10))
axes[0].xaxis.set_major_formatter(mdates.DateFormatter("%Y-%m"))
axes[0].set_xlim(t[0], t[-1])
for a in axes:
    a.grid(alpha=0.3)
fig.tight_layout()
save(fig, "D4_timeseries.png")
# zoom showing the resolution: one site, two recorder generations, 30 min with the tide removed (quadratic fit)
pair = [("DA.21413.02.UDH", "#d95f02"), ("DA.21413.06.UDH", "#1b9e77")]
fig, axes = plt.subplots(1, 2, figsize=(12.5, 3.4), sharey=True)
for ax, (sid, c) in zip(axes, pair):
    s2 = read(str(CONV / f"{sid}__*.mseed"))
    tr2 = max(s2, key=lambda t_: t_.stats.npts)
    n0 = tr2.stats.npts // 3
    v = tr2.data[n0 : n0 + 120].astype(float) / 10.0  # counts -> Pa
    mins = np.arange(v.size) * 0.25
    v = v - np.polyval(np.polyfit(mins, v, 2), mins)
    ax.step(mins, v, where="mid", color=c, lw=1)
    r = T.set_index("seed_id").loc[sid]
    qtxt = (
        f"values on a {r.quantum_pa:.2f} Pa grid"
        if np.isfinite(r.quantum_pa)
        else "no grid coarser than 1 Pa"
    )
    ax.set_title(f"{sid}, {r.start[:4]}: {qtxt}", loc="left", fontsize=10)
    ax.set_xlabel(
        f"Minutes from {(tr2.stats.starttime + n0 * 15).strftime('%Y-%m-%d %H:%M')} UTC"
    )
    ax.grid(alpha=0.3)
axes[0].set_ylabel("Pa (tide removed)")
fig.tight_layout()
save(fig, "D4b_steps.png")

# ------------------------------------------------------------------ fig D5: spectrogram + PPSD of the example
z = np.load(SPEC / f"{EX}_spectra.npz")
P, Wp, s0 = z["periods_s"], z["windows_psd"], z["window_start_s"]
keep = np.isfinite(Wp).any(axis=0) & (P >= 30) & (P <= 600)
D = 10 * np.log10(Wp[:, keep])
# daily medians for the spectrogram
day = np.floor(s0 / 86400).astype(int)
ud = np.unique(day)
S = np.array([np.nanmedian(D[day == d], axis=0) for d in ud])
fig, ax = plt.subplots(figsize=(12.5, 4.4))
tt = mdates.date2num(pd.to_datetime(ud * 86400, unit="s"))
pc = ax.pcolormesh(tt, P[keep], S.T, cmap="magma", vmin=10, vmax=55, shading="nearest")
ax.set_yscale("log")
ax.set_ylabel("Period (s)")
ax.xaxis_date()
ax.xaxis.set_major_formatter(mdates.ConciseDateFormatter(ax.xaxis.get_major_locator()))
cb = plt.colorbar(pc, ax=ax, pad=0.01)
cb.set_label(LAB)
ax.axhline(80, color="w", ls="--", lw=0.8)
ax.text(tt[2], 86, "80 s", color="w", fontsize=8)
ax.set_title(
    f"Spectrogram of {EX} (daily median of 3-h PSDs): IG energy beyond 80 s is stronger in winter",
    loc="left",
    fontsize=10,
)
fig.tight_layout()
save(fig, "D5_spectrogram.png")

edges = np.arange(0, 70.5, 1.0)
H = np.array(
    [
        np.histogram(D[:, j][np.isfinite(D[:, j])], bins=edges)[0]
        for j in range(D.shape[1])
    ],
    float,
)
H = H / np.maximum(H.sum(axis=1, keepdims=True), 1)
fig, axes = plt.subplots(1, 2, figsize=(13, 5))
ax = axes[0]
pc = ax.pcolormesh(
    P[keep], edges[:-1] + 0.5, H.T * 100, cmap="viridis", shading="nearest", vmax=12
)
q = np.nanpercentile(D, [5, 50, 95], axis=0)
for y, ls in zip(q, (":", "-", ":")):
    ax.plot(P[keep], y, color="w", ls=ls, lw=1.2)
ax.set_xscale("log")
ax.set_xlabel("Period (s)")
ax.set_ylabel(LAB)
ax.axvline(80, color="w", ls="--", lw=0.8)
plt.colorbar(pc, ax=ax, pad=0.01).set_label("Probability (%)")
ax.set_title(
    f"(a) PPSD of {EX}: {len(D)} 3-h windows; 5, 50, 95 %", loc="left", fontsize=10
)
ax = axes[1]
cm = plt.get_cmap(afig.DEPTH_CMAP)
norm = matplotlib.colors.Normalize(T.depth_m.min(), T.depth_m.max())
for r in T.itertuples():
    fz = SPEC / f"{r.seed_id}_spectra.npz"
    if fz.exists():
        zz = np.load(fz)
        ax.plot(
            zz["periods_s"], zz["p50_db"], color=cm(norm(r.depth_m)), lw=0.6, alpha=0.6
        )
ax.set_xscale("log")
ax.set_xlim(30, 600)
ax.set_ylim(5, 55)
ax.axvline(80, color="k", ls="--", lw=0.8)
ax.set_xlabel("Period (s)")
ax.set_ylabel(LAB)
sm = plt.cm.ScalarMappable(norm=norm, cmap=cm)
plt.colorbar(sm, ax=ax, pad=0.01).set_label("Water depth (m)")
ax.set_title(f"(b) Median spectrum of every record ({len(T)})", loc="left", fontsize=10)
for a in axes:
    a.grid(alpha=0.3, which="both")
fig.tight_layout()
save(fig, "D6_ppsd.png")

# ------------------------------------------------------------------ fig D7: usable band against depth and step
fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.4))
for s, c in QC.items():
    m = T.qclass == s
    axes[0].scatter(T.depth_m[m], T.shortest_usable_s[m], s=14, color=c, label=s)
    axes[1].scatter(T.depth_m[m], T.median_100s_db[m], s=14, color=c, label=s)
axes[0].set_yscale("log")
axes[0].set_ylabel("Shortest usable period (s)")
axes[0].set_title(
    "(a) Median 10 dB above the 30-45 s floor from (s), up to 300 s",
    loc="left",
    fontsize=10,
)
axes[1].set_ylabel("Median level at 100 s (dB re 1 Pa$^2$/Hz)")
axes[1].set_title("(b) IG level at 100 s", loc="left", fontsize=10)
for a in axes:
    a.set_xlabel("Water depth (m)")
    a.grid(alpha=0.3, which="both")
    a.legend(fontsize=8)
fig.tight_layout()
save(fig, "D7_usable.png")
print("figures written to", OUT)

# ------------------------------------------------------------------ fig D8: records with a high floor (problems)
bad = T[T.median_30_45s_db > 35].sort_values("median_30_45s_db", ascending=False)
bad[
    [
        "seed_id",
        "deployment",
        "start",
        "end",
        "depth_m",
        "spikes",
        "gap_fraction",
        "median_30_45s_db",
        "median_100s_db",
        "qclass",
    ]
].to_csv(OUT / "high_floor_records.csv", index=False)
show = bad.seed_id.tolist()[:4]
fig, axes = plt.subplots(len(show), 1, figsize=(12.5, 2.3 * len(show)))
for ax, sid in zip(np.atleast_1d(axes), show):
    s2 = read(str(CONV / f"{sid}__*.mseed"))
    i2 = read_inventory(str(CONV / f"{sid.rsplit('.', 1)[0]}.xml"))
    s2.remove_sensitivity(i2)
    tr2 = max(s2, key=lambda t_: t_.stats.npts)
    n0 = tr2.stats.npts // 2
    piece = tr2.data[n0 : n0 + int(2 * 86400 / 15)].astype(float)
    tt2 = mdates.date2num(
        pd.to_datetime(tr2.times("timestamp")[n0 : n0 + piece.size], unit="s")
    )
    hp = signal.sosfiltfilt(
        signal.butter(4, 1 / 3600, "highpass", fs=1 / 15, output="sos"),
        piece - piece.mean(),
    )
    ax.plot(tt2, hp, color="k", lw=0.4)
    r = T.set_index("seed_id").loc[sid]
    ax.set_title(
        f"{sid} ({r.deployment}, {r.depth_m:.0f} m): floor {r.median_30_45s_db:.0f} dB at 30-45 s, "
        f"{int(r.spikes)} spikes flagged; two days, high-pass 1 h",
        loc="left",
        fontsize=9,
    )
    ax.set_ylabel("Pa")
    ax.xaxis.set_major_formatter(
        mdates.ConciseDateFormatter(ax.xaxis.get_major_locator())
    )
    ax.grid(alpha=0.3)
fig.tight_layout()
save(fig, "D8_problem_records.png")
print("high-floor records:", len(bad))
