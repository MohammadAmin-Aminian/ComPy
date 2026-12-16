"""Step B.3: DART noise spectra, comparison with the nearest high-rate APG, aliasing of microseism energy into 30-60 s.

Part 1, the five converted DART records (whole span): 3-h windows, 50 % overlap; each window demeaned and linearly
detrended, then remove_sensitivity (a gain, 10 counts/Pa); PSD by Welch with 1-h Hann segments (50 %); averaged onto the
atlas period grid; 5/50/95 % over windows. Shortest usable period = shortest period from which the median stays at
least 10 dB (the SNR rule of the depth limits) above the recorder floor (median 30-45 s level).

Part 2 (point / point_q: instant samples every 15 s, added 10 Dec after the first run), DART 46414 (4667 m) vs APG XO.LA23.00.HDH (3977 m, 125 Hz, 222 km) in a quiet (2018-07) and a stormy (2019-01)
month, from the raw APG record on the drive, one day at a time:
  truth   : APG anti-alias filtered (FIR) and decimated to 1 Hz
  proper  : truth FIR-decimated to 1/15 Hz
  boxcar  : APG mean over 15-s blocks (what DART is assumed to record), 1/15 Hz
  boxcar_q: boxcar rounded to the DART step of 46414 (2 Pa)
  dart    : the real DART record, same month
alias = boxcar - proper; quantisation = boxcar_q - boxcar (dB, medians over windows).
Run: conda activate compy-analysis; PYTHONPATH=<worktree> python b04_dart_spectra.py   (one process, < 3 GB)
"""

import json
import sys
import warnings
import time
from pathlib import Path

import numpy as np
import pandas as pd
from obspy import UTCDateTime, read, read_inventory
from scipy import signal

sys.path.insert(0, str(Path.home() / "Desktop/ComPy/code/ComPy-depth-limits"))
from compy_pressure.atlas import native  # noqa: E402

RUN = Path(__file__).resolve().parent.parent
DART = RUN / "dart"
OUT = DART / "spectra"
OUT.mkdir(exist_ok=True)
GRID = np.asarray(native.GRID, float)
warnings.filterwarnings("ignore", category=RuntimeWarning)
SDS = Path("/Volumes/DATA_bruitfm/SDS")
WIN_S, SEG_S = 3 * 3600, 3600


def window_psds(x, fs, t0=0.0):
    """PSD (Pa^2/Hz) per 3-h window (50 % overlap) of a NaN-free stretch; demean + linear detrend per window."""
    n, seg = int(WIN_S * fs), int(SEG_S * fs)
    out, f = [], None
    for s in range(0, x.size - n + 1, n // 2):
        w = signal.detrend(x[s : s + n], type="linear")
        f, p = signal.welch(
            w, fs=fs, window="hann", nperseg=seg, noverlap=seg // 2, detrend=False
        )
        out.append(p)
    return f, np.array(out)


def to_grid(f, psd):
    """Average PSD in log-period bins centred on the atlas grid (half-bin edges); NaN where no frequency falls."""
    T = 1 / f[1:]
    P = psd[..., 1:]
    edges = np.sqrt(GRID[1:] * GRID[:-1])
    edges = np.concatenate(
        [[GRID[0] ** 2 / edges[0]], edges, [GRID[-1] ** 2 / edges[-1]]]
    )
    idx = np.digitize(T, edges) - 1
    res = np.full(P.shape[:-1] + (GRID.size,), np.nan)
    for j in range(GRID.size):
        m = idx == j
        if m.any():
            res[..., j] = P[..., m].mean(axis=-1)
    return res


def stretches(tr):
    """NaN-free pieces of a trace (gaps of the converted DART files are separate traces already)."""
    return [tr]


def pct_db(win):
    with np.errstate(divide="ignore"):
        return np.nanpercentile(10 * np.log10(win), [5, 50, 95], axis=0)


# ------------------------------------------------------------------ part 1: the five DART records
val = json.loads((DART / "validation.json").read_text())
summary = []
dart_win = {}
for r in val:
    sid = r["seed_id"]
    st = read(str(DART / f"converted/{sid}__*.mseed"))
    inv = read_inventory(str(DART / f"converted/{sid.rsplit('.', 1)[0]}.xml"))
    wins, starts = [], []
    for tr in st:
        tr = tr.copy()
        tr.data = tr.data.astype(float)
        tr.remove_sensitivity(
            inv
        )  # a gain: the windows are demeaned/detrended inside window_psds
        f, p = window_psds(tr.data, 1 / 15.0)
        if len(p):
            wins.append(to_grid(f, p))
            n = int(WIN_S / 15)
            starts += [
                tr.stats.starttime.timestamp + k * (n // 2) * 15 for k in range(len(p))
            ]
    W = np.vstack(wins)
    dart_win[sid] = (np.array(starts), W)
    q5, q50, q95 = pct_db(W)
    band = (GRID >= 30.5) & (GRID <= 45)
    floor = float(np.nanmedian(q50[band]))
    above = q50 - floor >= 10.0
    ok = np.where(above & (GRID > 30))[0]
    # shortest period from which the median stays >= 10 dB above the floor up to 300 s
    t_use = np.nan
    for j in ok:
        sel = (GRID >= GRID[j]) & (GRID <= 300) & np.isfinite(q50)
        if (q50[sel] - floor >= 10).all():
            t_use = float(GRID[j])
            break
    step = r["step_pa"]
    summary.append(
        dict(
            seed_id=sid,
            deployment=r["deployment"],
            depth_m=r["depth_m"],
            days=round(r["npts"] * 15 / 86400, 1),
            windows=len(W),
            step_pa=step,
            step_white_floor_db=round(10 * np.log10(step**2 * 15 / 6), 1),
            median_30_45s_db=round(floor, 1),
            p5_30_45s_db=round(float(np.nanmedian(q5[band])), 1),
            median_100s_db=round(float(q50[np.argmin(abs(GRID - 100))]), 1),
            median_300s_db=round(float(q50[np.argmin(abs(GRID - 300))]), 1),
            shortest_usable_s=t_use,
        )
    )
    np.savez_compressed(
        OUT / f"{sid}_spectra.npz",
        periods_s=GRID,
        p5_db=q5,
        p50_db=q50,
        p95_db=q95,
        n_windows=len(W),
    )
    print(summary[-1], flush=True)
pd.DataFrame(summary).to_csv(OUT / "dart_summary.csv", index=False)

# ------------------------------------------------------------------ part 2: 46414 vs XO.LA23, alias check
inv = read_inventory("/Volumes/DATA_bruitfm/INVENTORIES/XO.xml").select(
    station="LA23", channel="HDH"
)
STEP = 2.0
months = {"quiet 2018-07": ("2018-07-01", 31), "stormy 2019-01": ("2019-01-01", 31)}
res = {}
t00 = time.time()
for label, (day0, ndays) in months.items():
    acc = {k: [] for k in ("truth", "proper", "boxcar", "boxcar_q", "point", "point_q")}
    micro = []
    for d in range(ndays):
        t = UTCDateTime(day0) + d * 86400
        fn = (
            SDS
            / f"{t.year}/XO/LA23/HDH.D/XO.LA23.00.HDH.D.{t.year}.{t.julday:03d}.mseed"
        )
        if not fn.exists():
            continue
        st = read(str(fn))
        st.merge(method=0)
        for tr in st.split():
            if tr.stats.npts < WIN_S * tr.stats.sampling_rate:
                continue
            fs = tr.stats.sampling_rate
            assert abs(fs - 125.0) < 1e-6, fs
            tr.data = tr.data.astype(float)
            tr.remove_sensitivity(inv)
            x = tr.data - np.mean(tr.data)
            # truth: FIR anti-alias decimation 125 -> 25 -> 5 -> 1 Hz
            y = x
            for q in (5, 5, 5):
                y = signal.decimate(y, q, ftype="fir", zero_phase=True)
            # proper 1/15 Hz: 1 -> 1/5 -> 1/15
            z = signal.decimate(
                signal.decimate(y, 5, ftype="fir", zero_phase=True),
                3,
                ftype="fir",
                zero_phase=True,
            )
            # boxcar: means of 1875-sample blocks (15 s)
            nb = x.size // 1875
            b = x[: nb * 1875].reshape(nb, 1875).mean(axis=1)
            absolute = b + np.mean(tr.data)  # rounding acts on the absolute pressure
            bq = np.round(absolute / STEP) * STEP - np.mean(tr.data)
            # point samples every 15 s (no averaging at all: the other reading of assumption A3), and rounded
            pt = x[::1875]
            ptq = np.round((pt + np.mean(tr.data)) / STEP) * STEP - np.mean(tr.data)
            for k, (arr, f_s) in {
                "truth": (y, 1.0),
                "proper": (z, 1 / 15),
                "boxcar": (b, 1 / 15),
                "boxcar_q": (bq, 1 / 15),
                "point": (pt, 1 / 15),
                "point_q": (ptq, 1 / 15),
            }.items():
                f, p = window_psds(arr, f_s)
                if len(p):
                    acc[k].append(to_grid(f, p))
            # microseism level (2-10 s) from the full-rate record, 3-h windows (for the caption)
            f, p = window_psds(x[: int(86400 * fs) // 8 * 8], fs)
            micro.append(to_grid(f, p))
        print(label, d, f"{time.time() - t00:.0f}s", flush=True)
    res[label] = {k: np.vstack(v) for k, v in acc.items()}
    res[label]["micro"] = np.vstack(micro)
    sid = "DA.46414.01.UDH"
    s, W = dart_win[sid]
    t0 = UTCDateTime(day0).timestamp
    m = (s >= t0) & (s < t0 + ndays * 86400)
    res[label]["dart"] = W[m]

rows, curves = [], {}
for label, dct in res.items():
    med = {k: pct_db(v)[1] for k, v in dct.items()}
    curves[label] = {k: pct_db(v) for k, v in dct.items()}
    for T in (30.5, 35, 40, 45, 50, 60, 80, 100, 150, 300):
        j = int(np.argmin(abs(GRID - T)))
        rows.append(
            dict(
                month=label,
                period_s=round(float(GRID[j]), 1),
                truth=med["truth"][j],
                proper=med["proper"][j],
                boxcar=med["boxcar"][j],
                boxcar_q=med["boxcar_q"][j],
                dart=med["dart"][j],
                alias_db=med["boxcar"][j] - med["proper"][j],
                quant_db=med["boxcar_q"][j] - med["boxcar"][j],
                point=med["point"][j],
                point_q=med["point_q"][j],
                dart_minus_boxcar_q=med["dart"][j] - med["boxcar_q"][j],
                dart_minus_point_q=med["dart"][j] - med["point_q"][j],
                windows_apg=len(dct["proper"]),
                windows_dart=len(dct["dart"]),
            )
        )
    j6 = (GRID >= 4) & (GRID <= 8)
    print(
        label,
        "microseism peak (median, 4-8 s):",
        round(float(np.nanmax(med["micro"][j6])), 1),
        "dB",
    )
al = pd.DataFrame(rows).round(2)
al.to_csv(OUT / "alias_check_46414_LA23.csv", index=False)
print(al.to_string(index=False))
np.savez_compressed(
    OUT / "alias_curves.npz",
    periods_s=GRID,
    **{f"{lab}|{k}": v for lab, d in curves.items() for k, v in d.items()},
)
