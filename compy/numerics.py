# SPDX-License-Identifier: GPL-3.0-only
"""Validated numerical primitives shared by ComPy's public modules.

All physical quantities use SI units. Coherence arguments are explicitly
amplitude coherence, rather than SciPy's magnitude-squared coherence.
"""

import operator

import numpy as np
from scipy.optimize import brentq

#: Gravitational acceleration [m/s²] used by the gravity-wave dispersion solver.
GRAVITY = 9.79329


#: Newtonian gravitational constant [m³/(kg s²)] (CODATA 2018).
GRAVITATIONAL_CONSTANT = 6.6743e-11


#: Free-air gravity gradient 2g/R [1/s²]; apparent acceleration per metre of
#: vertical seafloor displacement (Crawford et al. 1998).
FREE_AIR_GRADIENT = 3.07e-6


#: Equivalent number of independent averages contributed by each Hann window
#: at 50 % overlap, relative to non-overlapping segments (Welch 1967, eq. 17
#: with c(0.5) = 0.167): 1 / (1 + 2 c²) = 0.947. This is the limit for many
#: segments; K segments give K / (1 + 2 c² (K-1)/K) exactly, so K times this
#: factor is low by 5.3 % for K = 1 and 1.3 % for K = 4 (errors too large, safe).
HANN_HALF_OVERLAP_DOF = 1 / (1 + 2 * 0.167**2)


def positive(value, name):
    """Return ``value`` as a float, or raise ValueError naming ``name`` unless finite and > 0."""
    value = float(value)
    if not np.isfinite(value) or value <= 0:
        raise ValueError(f"{name} must be finite and positive")
    return value


def integer(value, name, minimum=1):
    """Return ``value`` as an int, or raise ValueError unless it is an integer >= ``minimum`` (bools rejected)."""
    try:
        result = operator.index(value)
    except TypeError as exc:
        raise ValueError(f"{name} must be an integer") from exc
    if isinstance(value, (bool, np.bool_)) or result < minimum:
        raise ValueError(f"{name} must be >= {minimum}")
    return result


def residual(d, m, s=1):
    """Normalized residual ``(d - m) / s`` after checking shapes, finiteness and positive ``s``."""
    d, m = np.asarray(d, dtype=float), np.asarray(m, dtype=float)
    s = np.asarray(s, dtype=float)
    if d.shape != m.shape or d.size == 0:
        raise ValueError("data and model must have equal, nonempty shapes")
    if not np.all(np.isfinite(d)) or not np.all(np.isfinite(m)):
        raise ValueError("data and model must be finite")
    if not np.all(np.isfinite(s)) or np.any(s <= 0):
        raise ValueError("uncertainty must be finite and positive")
    try:
        s = np.broadcast_to(s, d.shape)
    except ValueError as exc:
        raise ValueError("uncertainty must broadcast to the data shape") from exc
    return (d - m) / s


def log_likelihood(d, m, s=1):
    """Unnormalized independent Gaussian log likelihood for fixed uncertainty."""
    r = residual(d, m, s)
    return -0.5 * np.sum(r * r)


def roughness(vs, order=2):
    """Squared derivative energy on a uniform, unit-spaced depth grid."""
    order = integer(order, "order")
    values = np.asarray(vs, dtype=float).reshape(-1)
    if values.size == 0 or not np.all(np.isfinite(values)):
        raise ValueError("profile must be nonempty and finite")
    if values.size == 1:
        return 0.0
    for _ in range(order):
        values = np.gradient(values)
    return float(np.sum(values * values))


def wavenumber(omega, depth, gravity=GRAVITY):
    """Solve omega**2 = g*k*tanh(k*depth), including DC and scalar inputs.

    A dimensionless bracketed solve avoids the previous first-bin assumption
    and unbounded secant iteration. Returns an array with the input shape.
    """
    depth, gravity = positive(depth, "depth"), positive(gravity, "gravity")
    omega = np.asarray(omega, dtype=float)
    if np.any(~np.isfinite(omega)) or np.any(omega < 0):
        raise ValueError("angular frequencies must be finite and nonnegative")
    q = omega.ravel() ** 2 * depth / gravity
    roots = np.zeros_like(q)
    for i, value in enumerate(q):
        if value == 0:
            continue
        if value >= 20:
            roots[i] = value  # tanh(value) differs from 1 below double precision
        else:
            scale = max(np.sqrt(value), value)
            # Scale the unknown so tiny positive frequencies retain accuracy.
            roots[i] = scale * brentq(
                lambda y: y * np.tanh(scale * y) / (value / scale) - 1,
                0,
                2,
                xtol=1e-14,
                rtol=1e-14,
            )
    return (roots / depth).reshape(omega.shape)


def sliding_window(a, ws, ss=None, hann=True):
    """Copy complete windows; taper integer input in floating point."""
    ws = integer(ws, "window size")
    ss = ws if ss is None else integer(ss, "step size")
    a = np.asarray(a)
    if a.ndim != 1 or len(a) < ws:
        raise ValueError("input must be a 1D array at least as long as the window")
    out = np.lib.stride_tricks.sliding_window_view(a, ws)[::ss].copy()
    if hann:
        out = out * np.hanning(ws)
    return out, len(out)


def welch_averages(n_samples, nseg):
    """Effective independent averages of a 50 %-overlap Hann Welch estimate.

    Uses Welch's large-K limit. The exact count for K segments is
    K / (1 + 2 c² (K-1)/K), so the result is low by 5.3 % for one segment,
    2.6 % for two and 1.3 % for four (a 35-minute window at 1.25 Hz with
    1024-sample segments). A Bendat-Piersol error from it is then 2.8 %,
    1.4 % and 0.7 % too large: on the safe side.

    Args:
        n_samples (int): Samples in the record.
        nseg (int): Samples per Welch segment.

    Returns:
        float: Segment count multiplied by ``HANN_HALF_OVERLAP_DOF``.
    """
    n_samples, nseg = integer(n_samples, "n_samples"), integer(nseg, "nseg", 2)
    if n_samples < nseg:
        raise ValueError("record is shorter than one Welch segment")
    return (1 + (n_samples - nseg) // (nseg - nseg // 2)) * HANN_HALF_OVERLAP_DOF


def compliance_uncertainty(compliance, coherence, n_windows):
    """Amplitude-coherence error estimate; zero coherence gives infinity.

    n_windows is the independent spectral-average count. Overlapping windows
    must not be interpreted as independent observations without correction.
    """
    n_windows = positive(n_windows, "n_windows")
    com, coh = np.broadcast_arrays(
        np.asarray(compliance, float), np.asarray(coherence, float)
    )
    if (
        np.any(~np.isfinite(com))
        or np.any(~np.isfinite(coh))
        or np.any((coh < 0) | (coh > 1))
    ):
        raise ValueError(
            "compliance must be finite; amplitude coherence must be in [0, 1]"
        )
    result = np.full(com.shape, np.inf)
    np.divide(
        np.abs(com) * np.sqrt(1 - coh**2),
        coh * np.sqrt(2 * n_windows),
        out=result,
        where=coh > 0,
    )
    return result


def plot_smooth(data, window_length, polyorder, **kwargs):
    """Savitzky-Golay display smoothing bounded by the available axis length.

    Return unchanged values when there are too few samples for the requested
    polynomial. This helper is for plots, not inversion or scientific estimators.
    """
    from scipy.signal import savgol_filter

    values = np.asarray(data)
    axis = kwargs.get("axis", -1)
    width = min(int(window_length), values.shape[axis])
    if width % 2 == 0:
        width -= 1
    if width <= polyorder:
        return values.copy()
    return savgol_filter(values, width, polyorder, **kwargs)


def legacy_wave_attraction_correction(freq, depth, coherence=1.0):
    """Compliance missing from estimates made with ComPy before 1.2.0 (1/Pa).

    Before 1.2.0, the wave-attraction term (gravitational acceleration of the
    passing water mass per unit pressure, 2*pi*(G/g)*exp(-kH)*cosh(kH)) was
    added to the displacement/pressure ratio before the free-air factor
    omega**2/(omega**2 + 2g/R) was applied, so it entered multiplied by
    omega**2 and was effectively dropped. Version 1.2.0 adds it in
    acceleration/pressure units. The difference is largest at low frequency
    (tens of per cent near 7 mHz at 3 km water depth). Pass the amplitude
    coherence used in that estimate (scalar or per frequency).

    The released versions before 1.2.0 also wrote the free-air constant 2g/R
    as ``3.07 * 10e-6`` (3.07e-5, ten times too large), which the returned
    value does not undo. To obtain the 1.2.0 estimator, first multiply the
    old compliance by ``(omega**2 + 3.07e-5) / (omega**2 + 3.07e-6)``, then
    add the returned value. Adding the returned value alone leaves the result
    low by up to about 2.7 % at 5 mHz, 1.4 % at 7 mHz and 0.7 % at 10 mHz.

    The 1.2.0 estimator still multiplied the wave-attraction term by the
    coherence (fixed in 1.2.2, docs/AUDIT_2026-10.md D1). To reach the 1.2.2
    estimator, also add ``k (1 - coherence) a_w/p / (omega**2 + 2g/R)`` with
    a_w/p the first output of ``compy.gravitational_attraction``.
    """
    freq = np.asarray(freq, dtype=float)
    depth = positive(depth, "depth")
    coherence = np.asarray(coherence, dtype=float)
    if np.any(~np.isfinite(freq)) or np.any(freq <= 0):
        raise ValueError("frequencies must be finite and positive")
    if (
        np.any(~np.isfinite(coherence))
        or np.any(coherence < 0)
        or np.any(coherence > 1)
    ):
        raise ValueError("coherence must lie in [0, 1]")
    omega2 = (2 * np.pi * freq) ** 2
    k = wavenumber(2 * np.pi * freq, depth)
    kh = k * depth
    pa = 2 * np.pi * (6.6743e-11 / 9.8) * (1 + np.exp(-2 * kh)) / 2
    # new - old = k*gamma*pa/(w2+c) - k*gamma*w2*pa/(w2+c)  (legacy unit mix)
    return k * coherence * pa * (1 - omega2) / (omega2 + 3.07e-6)


def coherence_significance_level(n_windows, prob=0.95):
    """Legacy significance formula; n_windows denotes spectral degrees of freedom."""
    n_windows = positive(n_windows, "n_windows")
    if n_windows <= 2 or not np.isfinite(prob) or not 0 <= prob <= 1:
        raise ValueError("degrees of freedom must exceed 2 and prob must be in [0, 1]")
    return np.sqrt(1 - (1 - prob) ** (1 / (n_windows / 2 - 1)))


def rms(d):
    """Root-mean-square amplitude, including integer and complex input."""
    values = np.asarray(d, dtype=np.complex128)
    if not values.size or np.any(~np.isfinite(values)):
        raise ValueError("RMS input must be finite and nonempty")
    scale = np.max(np.abs(values))
    return 0.0 if scale == 0 else scale * np.sqrt(np.mean(np.abs(values / scale) ** 2))
