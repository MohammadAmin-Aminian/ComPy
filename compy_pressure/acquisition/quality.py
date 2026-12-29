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
FALLBACK_BAND_S = (0.4, 1.2)  # only where the other two cannot be judged
TEST_BANDS_S = (
    ((2.5, 8.0), 40.0),
    ((60.0, 150.0), 10.0),
    (FALLBACK_BAND_S, 20.0),
)  # and allowed response roll-off, dB
MIN_BUMP_DB = 10.0  # 94 random gauges: bad ones 0-6 dB, good ones 11 dB or more (docs/ACQUISITION.md)
SEGMENT_S = 600.0
SHAPE_PERIODS = 2.0 ** np.arange(-1, 5.9, 0.25)  # 0.5 to 54 s
SHAPE_FROM_S = (
    1.5  # without the short side of the peak (1-Hz channels) good gauges look flat
)
PEAK_BAND_S = (2.0, 20.0)  # microseisms; swell on the shelf


def expected_range(periods_s, depth_m, margin_db=LIMIT_MARGIN_DB):
    """Lowest and highest plausible level (dB re 1 Pa^2/Hz) from the seafloor limits of ComPy, widened by the margin."""
    from ..atlas.depth_limits_formulas import pressure_noise_limits

    kind = "deep" if depth_m >= 750 else "shallow"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        lo = pressure_noise_limits(periods_s, depth_m, "low", kind)
        hi = pressure_noise_limits(periods_s, depth_m, "high", kind)
    return np.asarray(lo, float) - margin_db, np.asarray(hi, float) + margin_db


def window_verdicts(stream, start, days, fs, response, depth_m, f_lo_hz=0.0, spectra=None):  # fmt: skip
    """Reason per 3-h window of a piece: "" (good), "gap", "dead", "clipped", "level low" or "level high".

    The microseism band is judged where the response is within 40 dB of its maximum (the correction is still good there:
    hydrophones with a corner above 10 Hz show the peak), the long periods only within 10 dB. ``spectra``: a list that
    receives the (frequencies, counts^2/Hz) of the windows without gap, dead signal or clipping.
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
        if spectra is not None:
            spectra.append((f, p))
        if tests is None:
            tests = _band_tests(f, response, depth_m, fs, f_lo_hz)
        reasons.append(_judge(p, tests))
    return reasons


def _band_tests(f, response, depth_m, fs, f_lo_hz):
    h = np.full(len(f), np.nan)
    h[1:] = np.abs(response.get_evalresp_response_for_frequencies(f[1:], output="DEF"))
    top = np.nanmax(h[1:])
    tests = []
    for (lo, hi), drop_db in TEST_BANDS_S:
        if (lo, hi) == FALLBACK_BAND_S and tests:
            continue
        j = np.flatnonzero((f >= 1.0 / hi) & (f <= 1.0 / lo) & (f >= f_lo_hz) & (f <= 0.35 * fs))  # fmt: skip
        j = j[h[j] > top / 10 ** (drop_db / 20)] if len(j) else j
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


def log_spectrum(f, power):
    """Level in dB of a response-corrected spectrum on ``SHAPE_PERIODS`` (means over a quarter octave; NaN: no data)."""
    out = np.full(len(SHAPE_PERIODS), np.nan)
    for i, t in enumerate(SHAPE_PERIODS):
        j = (f >= 2**-0.125 / t) & (f <= 2**0.125 / t)
        if j.any() and np.isfinite(power[j]).all():
            out[i] = 10 * np.log10(max(power[j].mean(), 1e-300))
    return out


def bump_db(periods, level):
    """Height of the microseism (or swell) peak above the noise curve under it, in dB.

    The noise curve is the lower convex envelope of the level against log period. Instrument noise alone (a straight
    line, or flat and then rising) is its own envelope and gives about 0; NaN if the band is not covered.
    """
    ok = np.isfinite(level)
    x, y = np.log10(periods[ok]), level[ok]
    if len(x) < 8 or periods[ok][0] > SHAPE_FROM_S or periods[ok][-1] < PEAK_BAND_S[1]:  # fmt: skip
        return np.nan
    hull = []
    for p in zip(x, y):
        while len(hull) > 1 and (hull[-1][0] - hull[-2][0]) * (p[1] - hull[-2][1]) <= (hull[-1][1] - hull[-2][1]) * (p[0] - hull[-2][0]):  # fmt: skip
            hull.pop()
        hull.append(p)
    above = y - np.interp(x, *zip(*hull))
    peak = (periods[ok] >= PEAK_BAND_S[0]) & (periods[ok] <= PEAK_BAND_S[1])
    return float(above[peak].max())


def passes(reasons, min_good=MIN_GOOD_FRACTION):
    return bool(reasons) and np.mean([r == "" for r in reasons]) >= min_good


def judge_piece(stream, start, days, fs, response, depth_m, f_lo_hz=0.0):
    """All tests of one piece: dict with ``verdict`` ("" = keep), ``bump_db`` and ``level_db``.

    ``level_db`` is the median level in 2.5-8 s above the low limit of that depth: a large negative value with a clear peak
    is a wrong response, not a bad sensor.
    """
    spectra = []
    reasons = window_verdicts(stream, start, days, fs, response, depth_m, f_lo_hz, spectra)  # fmt: skip
    bump = level = np.nan
    if spectra:
        f = spectra[0][0]
        h = np.full(len(f), np.nan)
        h[1:] = np.abs(response.get_evalresp_response_for_frequencies(f[1:], output="DEF"))  # fmt: skip
        with np.errstate(divide="ignore", invalid="ignore"):
            power = np.median([p for _, p in spectra], axis=0) / h**2
        power[f > 0.4 * fs] = np.nan
        curve = log_spectrum(f, power)
        bump = bump_db(SHAPE_PERIODS, curve)
        band = (SHAPE_PERIODS >= 2.5) & (SHAPE_PERIODS <= 8.0) & np.isfinite(curve)
        if band.any():
            low, _ = expected_range(SHAPE_PERIODS[band], depth_m, 0.0)
            level = float(np.median(curve[band] - low))
    if passes(reasons):
        verdict = "no microseism peak" if bump < MIN_BUMP_DB else ""
    else:
        bad = [r for r in reasons if r]
        verdict = max(set(bad), key=bad.count) if bad else "too short"
        if verdict.startswith("level") and bump >= MIN_BUMP_DB:
            verdict += ", peak present: wrong response?"
    return dict(verdict=verdict, bump_db=_rounded(bump), level_db=_rounded(level))


def _rounded(x):
    return round(float(x), 1) if np.isfinite(x) else None
