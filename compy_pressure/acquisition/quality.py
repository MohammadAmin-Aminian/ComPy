# SPDX-License-Identifier: GPL-3.0-only
"""The tests a downloaded piece must pass before it is kept (3-h windows of the atlas, 50 % overlap)."""

from __future__ import annotations

import warnings

import numpy as np
from scipy import signal

from ..atlas import native

FULL_SCALE_24 = 2**23
LIMIT_MARGIN_DB = 20.0  # same tolerance as the level gate of the atlas
MIN_GOOD_FRACTION = 0.6
TEST_BANDS_S = ((2.5, 8.0), (60.0, 150.0))
SEGMENT_S = 600.0


def expected_range(periods_s, depth_m, margin_db=LIMIT_MARGIN_DB):
    """Lowest and highest plausible level (dB re 1 Pa^2/Hz) from the seafloor limits of ComPy, widened by the margin."""
    from ..atlas.depth_limits_formulas import pressure_noise_limits

    kind = "deep" if depth_m >= 750 else "shallow"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        lo = pressure_noise_limits(periods_s, depth_m, "low", kind)
        hi = pressure_noise_limits(periods_s, depth_m, "high", kind)
    return np.asarray(lo, float) - margin_db, np.asarray(hi, float) + margin_db


def window_verdicts(stream, start, days, fs, response, depth_m, f_lo_hz=0.0):
    """Reason per 3-h window of a piece: "" (good), "gap", "dead", "clipped", "level low" or "level high".

    A band is only judged where the response is within 10 dB of its sensitivity, so a hydrophone is not refused for
    its own roll-off at long periods.
    """
    t0 = start.timestamp()
    n = int(round(native.WINDOW_S * fs))
    starts = np.arange(t0, t0 + days * 86400.0 - native.WINDOW_S + 1, native.STEP_S)
    runs, _ = native._contiguous(
        stream.copy(), fs
    )  # same merging as the atlas: overlaps joined, gaps kept
    pieces = [(a, a + len(x) / fs, x) for a, x in runs]
    reasons, tests = [], None
    for w in starts:
        data = None
        for a, b, x in pieces:
            if a <= w + 1.0 / fs and b >= w + native.WINDOW_S - 1.0 / fs:
                i = max(0, int(round((w - a) * fs)))
                data = np.asarray(x[i : i + n], float)
                break
        if data is None or len(data) < n - 2:
            reasons.append("gap")
            continue
        if np.ptp(data) == 0 or np.mean(np.diff(data[:: max(1, int(fs))]) == 0) > 0.95:
            reasons.append("dead")
            continue
        peak = np.max(np.abs(data))
        if 0.99 * FULL_SCALE_24 <= peak <= FULL_SCALE_24:
            reasons.append("clipped")
            continue
        f, p = signal.welch(data, fs, nperseg=int(SEGMENT_S * fs), detrend="linear")
        if tests is None:
            tests = _band_tests(f, response, depth_m, fs, f_lo_hz)
        reasons.append(_judge(p, tests))
    return reasons


def _band_tests(f, response, depth_m, fs, f_lo_hz):
    h = np.full(len(f), np.nan)
    h[1:] = np.abs(response.get_evalresp_response_for_frequencies(f[1:], output="DEF"))
    top = np.nanmax(h[1:])
    tests = []
    for lo, hi in TEST_BANDS_S:
        j = np.flatnonzero((f >= 1.0 / hi) & (f <= 1.0 / lo) & (f >= f_lo_hz) & (f <= 0.35 * fs))  # fmt: skip
        j = j[h[j] > top / 10**0.5] if len(j) else j
        if len(j) < 2:
            continue
        low, high = expected_range(1.0 / f[j], depth_m)
        if np.isfinite(low).any() and np.isfinite(high).any():
            tests.append((j, h[j], np.nanmedian(low), np.nanmedian(high)))
    return tests


def _judge(p, tests):
    for j, h, low, high in tests:
        level = np.median(10 * np.log10(np.maximum(p[j], 1e-300) / h**2))
        if level < low:
            return "level low"
        if level > high:
            return "level high"
    return ""


def passes(reasons, min_good=MIN_GOOD_FRACTION):
    return bool(reasons) and np.mean([r == "" for r in reasons]) >= min_good
