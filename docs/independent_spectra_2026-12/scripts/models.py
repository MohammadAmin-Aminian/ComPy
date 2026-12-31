"""Low and high noise limits (dB re 1 Pa^2/Hz) that the spectra are compared with.

Default: the limits shipped with ComPy (``compy_pressure/reference_data``, 15 December 2026, 418 gauges).
To use other models, for example those of the manuscript, set ``PRESSURE_MODELS=/path/to/models_private.py``. That file must
define DEEP_LO, DEEP_HI, SHAL_LO, SHAL_HI (lists of (T1, T2, A, B), with P = A + B log10 T), line() and anydepth().
"""

import os
import runpy

import numpy as np

from compy_pressure.atlas.depth_limits_formulas import (
    load_formulas,
    pressure_noise_limits,
)

PRIVATE = os.environ.get("PRESSURE_MODELS", "")


def _table(which, kind):
    t = load_formulas().coefficients
    t = t[(t["set"] == which) & (t.kind == kind) & (t.term == "limit")]
    return [tuple(r) for r in t[["T_start_s", "T_end_s", "A", "B"]].to_numpy(float)]


def line(table, period):
    """Static limit at each period; NaN outside the table."""
    period = np.atleast_1d(np.asarray(period, float))
    out = np.full(period.shape, np.nan)
    for start, end, a, b in table:
        k = (period >= start) & (period <= end)
        out[k] = a + b * np.log10(period[k])
    return out


def anydepth(period, depth, which):
    """Limit at any water depth; ``which`` is "lo" or "hi"."""
    period = np.atleast_1d(np.asarray(period, float))
    kind = {"lo": "low", "hi": "high"}[which]
    return np.asarray(
        pressure_noise_limits(period, depth=float(depth), kind=kind, set="depth")
    )


if PRIVATE:
    _private = runpy.run_path(PRIVATE)
    DEEP_LO, DEEP_HI, SHAL_LO, SHAL_HI, line, anydepth = (
        _private[k]
        for k in ("DEEP_LO", "DEEP_HI", "SHAL_LO", "SHAL_HI", "line", "anydepth")
    )
else:
    DEEP_LO, DEEP_HI = _table("deep", "low"), _table("deep", "high")
    SHAL_LO, SHAL_HI = _table("shallow", "low"), _table("shallow", "high")

if __name__ == "__main__":
    print("models:", PRIVATE or "limits shipped with ComPy")
    for t in (1, 5, 15, 25, 50, 100, 200):
        print(
            t,
            line(DEEP_LO, t).round(1),
            line(DEEP_HI, t).round(1),
            anydepth(t, 4000, "lo").round(1),
            anydepth(t, 4000, "hi").round(1),
        )
