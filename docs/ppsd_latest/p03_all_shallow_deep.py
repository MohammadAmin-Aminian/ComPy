"""Three figures with every PPSD there is: all depths, shallow (< 500 m), deep (> 1000 m).

python docs/ppsd_latest/p03_all_shallow_deep.py docs/ppsd_latest     (reads histograms.npz and stations.csv of p01_collect.py)

Same weight for each station. A buoy counts only at the periods where the waves reach the seafloor at its depth with a loss of
at most 20 dB, up to 25 s: elsewhere, the pressure of a real seafloor is not made by these waves. The gauges of the archive at IPGP are
not in the histograms; their 5 and 95 % are drawn as lines (the static limits of ComPy).
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from compy_pressure.acquisition.wave_ppsd import CMAP
from compy_pressure.acquisition.wave_figures import to_seafloor
from compy_pressure.atlas.depth_limits_formulas import pressure_noise_limits as limits

LOSS = 20.0  # dB
LONGEST = 25.0  # s, a buoy does not feel longer waves well
INK, GRID = "#191919", "#dcdbd4"
DEEP, SHALLOW = "#e0591a", "#1a8f63"
KINDS = {"DPG": "#257de0", "Hydrophone": "#f47230", "APG or other": "#1baf7a", "Wave buoy": "#0fb5c4"}  # fmt: skip
NAMES = {"Wave buoy": "Wave buoys, as pressure"}


def reaches(period, depth):
    """True where the waves of this period lose at most LOSS dB down to ``depth``."""
    f = 1 / np.asarray(period, float)
    with np.errstate(all="ignore"):
        loss = 10 * np.log10(to_seafloor(f, np.ones(len(f)), 0.01) / to_seafloor(f, np.ones(len(f)), depth))  # fmt: skip
    return (loss <= LOSS) & (1 / f <= LONGEST)


def pooled(h, level):
    """Mean histogram, its 5, 50, 95 % and the number of stations, per period."""
    n = np.isfinite(h[:, 0]).sum(axis=0)
    good = n >= max(5, 0.05 * n.max())
    mean = np.where(good, np.nansum(h, axis=0) / np.maximum(n, 1), np.nan)
    below = 1 - np.nansum(mean, axis=0)
    c = below + np.nancumsum(mean, axis=0)
    q = np.full((3, h.shape[2]), np.nan)
    for i, v in enumerate((0.05, 0.5, 0.95)):
        ok = good & (
            below < 0.6 * v
        )  # no line where it would rest on spectra rounded to zero
        q[i, ok] = level[np.argmax(c >= v, axis=0)[ok]]
    return mean, q


def figure(t, h, period, level, title, sets, path):
    mean, q = pooled(h, level)
    fig, (ax, low) = plt.subplots(2, 1, figsize=(10, 8.2), sharex=True, height_ratios=[4, 1], layout="constrained")  # fmt: skip
    edge = np.r_[period * 2 ** (-1 / 16), period[-1] * 2 ** (1 / 16)]
    m = ax.pcolormesh(edge, np.r_[level - 0.5, level[-1] + 0.5], np.ma.masked_less(np.nan_to_num(100 * mean), 0.03), cmap=CMAP, vmin=0, vmax=8, rasterized=True)  # fmt: skip
    for y, w, name in zip(q, (1.1, 2.6, 1.1), ("5 and 95 %", "median", None), strict=True):  # fmt: skip
        ax.plot(period, y, color=INK, linewidth=w, label=name)
    p = np.geomspace(0.03, 400, 600)
    for name, colour in sets.items():
        for kind in ("low", "high"):
            ax.plot(p, limits(p, kind=kind, set=name), color=colour, linestyle="--", linewidth=1.8,
                    label=f"{name} limits of ComPy (archive gauges)" if kind == "low" else None)  # fmt: skip
    ax.set_xscale("log")
    ax.set(xlim=(0.03, 400), ylim=(-65, 95), ylabel="Pressure PSD (dB re 1 Pa$^2$/Hz)")
    ax.set_title(title, loc="left", fontweight="bold", fontsize=12)
    ax.legend(loc="upper left", fontsize=9, framealpha=0.95, edgecolor="#deddd5")
    fig.colorbar(m, ax=ax, pad=0.01, aspect=30, extend="max", label="Share of the windows per dB (%)")  # fmt: skip
    base = np.zeros(len(period))
    for kind, colour in KINDS.items():
        n = np.isfinite(h[(t.type == kind).to_numpy()][:, 0]).sum(axis=0)
        if n.any():
            low.fill_between(period, base, base + n, step="mid", color=colour, linewidth=0, label=f"{NAMES.get(kind, kind)} ({(t.type == kind).sum()})")  # fmt: skip
        base = base + n
    fig.legend(*low.get_legend_handles_labels(), loc="outside lower center", ncol=4, fontsize=9.5, frameon=False)  # fmt: skip
    if (t.depth_m < 500).all():
        ax.annotate("flat lines: resolution of coastal gauges", (0.5, 35.5), (0.5, 47), ha="center", fontsize=8.5, color="#55544e", arrowprops=dict(arrowstyle="-", color="#77766f"))  # fmt: skip
    low.set(xlabel="Period (s)", ylabel="Stations", ylim=(0, None))
    low.set_xticks([0.1, 1, 10, 100], ["0.1", "1", "10", "100"])
    for a in (ax, low):
        a.grid(color=GRID, linewidth=0.6)
        a.set_axisbelow(True)
        a.spines[["top", "right"]].set_visible(False)
    fig.savefig(path, dpi=200)
    plt.close(fig)
    row = [int(np.argmin(np.abs(np.log(period / x)))) for x in (1, 5, 12, 20, 100)]
    return pd.DataFrame(np.c_[q[:, row].T, base[row]], columns=["p05", "median", "p95", "stations"], index=pd.Index((1, 5, 12, 20, 100), name="period_s"))  # fmt: skip


def main(folder):
    folder = Path(folder)
    t = pd.read_csv(folder / "stations.csv")
    t = t[t.ppsd].reset_index(drop=True)
    with np.load(folder / "histograms.npz") as z:
        period, level = z["period_s"], z["level_db"]
        h = np.where(z["share"] == 65535, np.nan, z["share"] / 1e4)
        assert list(z["id"]) == list(t.id)
    for i in np.flatnonzero(t.type == "Wave buoy"):
        h[i][:, ~reaches(period, t.depth_m[i])] = np.nan
    parts = {"all": (t.depth_m > 0, "All depths", {"shallow": SHALLOW, "deep": DEEP}), "shallow": (t.depth_m < 500, "Shallow, less than 500 m", {"shallow": SHALLOW}), "deep": (t.depth_m > 1000, "Deep, more than 1000 m", {"deep": DEEP})}  # fmt: skip
    out = {}
    for name, (g, title, sets) in parts.items():
        b = (t.type == "Wave buoy") & g
        buoys = f" and {b.sum()} wave buoys as pressure" if b.any() else ""
        out[name] = figure(t[g], h[g], period, level, f"{title}: {(g & ~b).sum()} gauges{buoys}", sets, folder / f"ppsd_{name}.png")  # fmt: skip
    out = pd.concat(out, names=["figure"])
    out.to_csv(folder / "ppsd_all_shallow_deep.csv")
    print(out.to_string())


if __name__ == "__main__":
    main(sys.argv[1])
