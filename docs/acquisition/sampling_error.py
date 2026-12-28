"""How many days are enough? Error of the median spectrum of a sample of days against the whole year.

Input: ``levels.npz`` with, for each gauge ``<id>``, ``<id>|d`` (window time in days) and ``<id>|l`` (windows x periods, dB),
and ``P`` (periods, s), made from one-year 1-Hz records with the 3-h windows of the atlas.
Usage: python sampling_error.py levels.npz sampling_error.csv
"""

import sys

import numpy as np
import pandas as pd

BANDS = {"4-10 s": (4, 10), "10-50 s": (10, 50), "50-300 s": (50, 300)}
DRAWS = 60


def main(source, target):
    z = np.load(source)
    periods = z["P"]
    rng = np.random.default_rng(3)
    rows = []
    for name in sorted(k[:-2] for k in z.files if k.endswith("|d")):
        day, level = z[name + "|d"], z[name + "|l"]
        year = np.percentile(level, [5, 50, 95], axis=0)
        first, last = day.min(), day.max()
        for days in (2, 4, 7, 14, 21, 28, 30, 60, 90, 120):
            for n in (1, 2, 4, 7):
                length, part = days / n, (last - first) / n
                if length < 1:
                    continue
                for _ in range(DRAWS):
                    if n == 1:
                        starts = [rng.uniform(first, last - length)]
                    else:
                        shift = rng.uniform(0, part - length) if part > length else 0
                        starts = [first + i * part + shift for i in range(n)]
                    use = np.any([(day >= s) & (day < s + length) for s in starts], axis=0)  # fmt: skip
                    if use.sum() < 10:
                        continue
                    error = np.percentile(level[use], [5, 50, 95], axis=0) - year
                    for band, (lo, hi) in BANDS.items():
                        j = (periods >= lo) & (periods <= hi)
                        rows.append((name, band, n, days, *(error[:, j] ** 2).mean(1)))
    t = pd.DataFrame(rows, columns=["gauge", "band", "blocks", "days", "p5_db", "p50_db", "p95_db"])  # fmt: skip
    per_gauge = t.groupby(["band", "blocks", "days", "gauge"]).mean() ** 0.5
    out = per_gauge.groupby(["band", "blocks", "days"]).median().round(2).reset_index()
    out.to_csv(target, index=False)


if __name__ == "__main__":
    main(*sys.argv[1:])
