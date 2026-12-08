"""Compliance estimator and numerics: empty gate bins, legacy errors and conversion."""

import numpy as np
import pytest
from obspy import Stream, Trace, UTCDateTime

from compy.compliance import (
    SelectionCriteria,
    _covered_samples,
    estimate_compliance,
    gravitational_attraction,
    stacked_compliance_from_spectra,
)
from compy.numerics import (
    FREE_AIR_GRADIENT,
    compliance_uncertainty,
    legacy_wave_attraction_correction,
    wavenumber,
    welch_averages,
)

DEPTH = 2900.0


def _coupled_stream(n, coupling, noise, seed=0):
    """Z = coupling * P + white noise, P white, both in SI units (1 Hz)."""
    rng = np.random.default_rng(seed)
    p = rng.normal(0, 100, n)
    z = coupling * p + rng.normal(0, noise, n)
    header = {"network": "XX", "station": "TEST", "sampling_rate": 1.0,
              "starttime": UTCDateTime(0)}  # fmt: skip
    return Stream([Trace(z, header=dict(header, channel="BHZ")),
                   Trace(p, header=dict(header, channel="BDH"))])  # fmt: skip


def _split_coherence_windows(n_windows=5, nseg=1024):
    """Identical windows, coherence 0.95 in the lower band bins and 0.5 at the top."""
    f = np.fft.rfftfreq(nseg, 1.0)
    coh = np.where(f < 0.0095, 0.95, 0.5)
    pp = np.full_like(f, 1e3)
    zp = 1e-7 * pp + 0j
    zz = (1e-7) ** 2 * pp / coh**2
    return f, [(float(i), zz, pp, zp, coh) for i in range(n_windows)]


def test_exclusive_gate_bin_without_windows_is_nan_and_not_written(tmp_path):
    """A band bin no window kept used to show the gravity term as a compliance."""
    f, windows = _split_coherence_windows()
    band = (0.0065, 0.0105)
    criteria = SelectionCriteria(0.8, None, None, "test")
    result = stacked_compliance_from_spectra(
        f, windows, DEPTH, 1.0, band, criteria, 1024, n_samples=7200, gate="exclusive"
    )
    counts = result.bin_counts[np.isin(result.all_freqs, result.freqs)]
    empty = counts == 0
    assert empty.any() and (~empty).any()
    assert np.all(np.isnan(result.compliance[empty]))
    assert np.all(np.isfinite(result.compliance[~empty]))
    path = tmp_path / "curve.csv"
    with pytest.warns(UserWarning, match="no accepted window"):
        result.to_csv(path)
    table = np.atleast_2d(np.loadtxt(path, delimiter=",", skiprows=1))
    assert len(table) == int((~empty).sum())
    np.testing.assert_allclose(table[:, 0], result.freqs[~empty], rtol=1e-9)
    assert np.all(np.isfinite(table))


def test_legacy_theory_error_excludes_the_gravity_terms():
    """The legacy Bendat & Piersol error used to scale the gravity term as noise."""
    coupling = 1e-8
    st = _coupled_stream(4 * 3600, coupling, 30 * coupling, seed=7)
    curves, coherences, accepted, fc, f, _, theory, _, _ = estimate_compliance(
        st, DEPTH, 1.0, 1, 0.005, 0.02, True, 512
    )
    keep = np.isin(f, fc)
    omega2 = (2 * np.pi * fc) ** 2
    pa_ratio = gravitational_attraction(1.0, DEPTH, fc)[0]
    gravity = (
        wavenumber(2 * np.pi * fc, DEPTH) * pa_ratio / (omega2 + FREE_AIR_GRADIENT)
    )
    coh = np.asarray(coherences)[:, keep].mean(axis=0)
    averages = welch_averages(_covered_samples(accepted, len(accepted[0][0])), 512)
    expected = compliance_uncertainty(curves.mean(axis=0) - gravity, coh, averages)
    np.testing.assert_allclose(theory, expected, rtol=1e-9)
    full = compliance_uncertainty(curves.mean(axis=0), coh, averages)
    assert np.all(theory < full)


@pytest.mark.parametrize("depth", [2918.0, 4118.0])
def test_documented_recipe_converts_released_pre_120_compliance(depth):
    """Released pre-1.2.0 values used the free-air constant 3.07e-5, not 3.07e-6."""
    f = np.geomspace(0.005, 0.025, 12)
    ratio = 1e-7 * (1 + 3 * (f - 0.005) / 0.02)
    gamma = np.linspace(0.8, 0.97, 12)
    w2 = (2 * np.pi * f) ** 2
    k = wavenumber(2 * np.pi * f, depth)
    pa = 2 * np.pi * (6.6743e-11 / 9.8) * (1 + np.exp(-2 * k * depth)) / 2
    old = k * gamma * w2 / (w2 + 3.07 * 10e-6) * (pa + ratio)  # released before 1.2.0
    new = k * gamma * (w2 * ratio + pa) / (w2 + 3.07e-6)  # 1.2.0 estimator
    correction = legacy_wave_attraction_correction(f, depth, gamma)
    converted = old * (w2 + 3.07e-5) / (w2 + 3.07e-6) + correction
    np.testing.assert_allclose(converted, new, rtol=1e-12)
    assert (old + correction)[0] < 0.99 * new[0]
