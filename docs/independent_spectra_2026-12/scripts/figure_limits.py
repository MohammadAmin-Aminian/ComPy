"""Figure: low and high limits of the archive stations alone, against the models.

usage: figure_limits.py <project> (after report_numbers.py and report_sensitivity.py)
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from models import PRIVATE

project = sys.argv[1]
q = pd.read_csv(project + "/results/independent_limits_deep.csv")
if not {"low79", "high79"} <= set(q):
    sys.exit("run report_sensitivity.py first")
BLUE, ORANGE = "#257de0", "#ec6a1f"
name = "private models" if PRIVATE else "ComPy limits, deeper than 1000 m"
fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.6), constrained_layout=True)
n = int(q.all_n.max())
a.fill_between(q.period_s, q.all_p05, q.all_p95, color=BLUE, alpha=0.18, lw=0, label=f"archive stations, 5 to 95 % ({n} stations)")  # fmt: skip
a.plot(
    q.period_s,
    q.low79,
    color=BLUE,
    lw=1.6,
    label="the same without Taiwan and São Jorge",
)
a.plot(q.period_s, q.high79, color=BLUE, lw=1.6)
a.plot(q.period_s, q.model_low, color=ORANGE, lw=1.8, label=name)
a.plot(q.period_s, q.model_high, color=ORANGE, lw=1.8)
a.set(xscale="log", xlim=(0.02, 446), ylim=(-80, 80), xlabel="Period (s)", ylabel="dB re 1 Pa²/Hz")  # fmt: skip
a.set_title("(a) Limits in deep water", loc="left", fontsize=10)
b.axhline(0, color="#8a8a8a", lw=0.8)
b.plot(q.period_s, q.low79 - q.model_low, color=BLUE, lw=1.6, label="low limit")
b.plot(q.period_s, q.high79 - q.model_high, color=BLUE, lw=1.6, ls=(0, (4, 2)), label="high limit")  # fmt: skip
b.set(xscale="log", xlim=(0.02, 446), ylim=(-30, 30), xlabel="Period (s)", ylabel="Archive stations − limits (dB)")  # fmt: skip
b.set_title("(b) Difference, without Taiwan and São Jorge", loc="left", fontsize=10)
for ax in (a, b):
    ax.grid(color="#e6e6e6", lw=0.6)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(fontsize=8, frameon=False, loc="upper left")
fig.savefig(project + "/figures/limits_against_archive.png", dpi=160)
