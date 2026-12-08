"""compy-invert with --band, and the start of the Metropolis sampler with vs_bounds."""

import warnings

import numpy as np
import pytest

from compy.inversion import metropolis, propagator
from compy.inversion.cli import read_compliance
from compy.inversion.errors import default_covariance


def _stage_c_file(tmp_path):
    """A stage C .npz of ComPy 1.3 with a measured covariance unlike the default."""
    freqs = np.linspace(0.004, 0.015, 12)
    eta = 1e-10 * (1 + 10 * freqs)
    band = np.array([freqs[2], freqs[9]])
    cov_freqs = freqs[2:10]
    n = len(cov_freqs)
    cov_rel = np.diag(np.linspace(0.02, 0.05, n) ** 2) + 1e-4
    usable = np.ones(n, bool)
    usable[-1] = False  # a noisy edge bin, cut by usable_bins
    path = tmp_path / "STA_compliance_compy.npz"
    np.savez(path, freqs=freqs, compliance=eta, uncertainty=0.004 * eta, band=band,
             depth=3000.0, cov_freqs=cov_freqs, cov_rel=cov_rel, cov_usable=usable)  # fmt: skip
    return path, freqs, eta, band, cov_freqs, cov_rel, usable


def test_band_inside_the_measured_covariance_keeps_it(tmp_path):
    """Any --band used to replace the measured covariance by the default one."""
    path, freqs, eta, band, cov_freqs, cov_rel, usable = _stage_c_file(tmp_path)
    f0, e0, c0, d0, s0 = read_compliance(path)
    f1, e1, c1, d1, s1 = read_compliance(path, band=tuple(band))
    assert s0 == s1 == "bootstrap of the windows"
    np.testing.assert_array_equal(f1, f0)
    np.testing.assert_array_equal(e1, e0)
    np.testing.assert_array_equal(c1, c0)
    assert d1 == d0 == 3000.0
    # A narrower band gives the matching block, still without the noisy bin.
    f2, _, c2, _, s2 = read_compliance(path, band=(cov_freqs[1], cov_freqs[5]))
    keep = np.zeros(len(cov_freqs), bool)
    keep[1:6] = True
    assert s2 == "bootstrap of the windows"
    np.testing.assert_array_equal(f2, cov_freqs[keep])
    np.testing.assert_array_equal(c2, cov_rel[np.ix_(keep, keep)])


def test_rounded_band_keeps_the_measured_covariance(tmp_path):
    """The stored band typed with fewer digits selects the same bins and keeps it."""
    path, freqs, eta, band, cov_freqs, cov_rel, usable = _stage_c_file(tmp_path)
    f0, e0, c0, _, _ = read_compliance(path)
    # The margin holds no data bin (spacing 1e-3 Hz), only rounding.
    rounded = (cov_freqs[0] - 1e-5, cov_freqs[-1] + 1e-5)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        f1, e1, c1, _, s1 = read_compliance(path, band=rounded)
    assert s1 == "bootstrap of the windows"
    np.testing.assert_array_equal(f1, f0)
    np.testing.assert_array_equal(e1, e0)
    np.testing.assert_array_equal(c1, c0)


def test_band_beyond_the_measured_covariance_warns(tmp_path):
    """A band wider than the measured covariance falls back to the default, visibly."""
    path, freqs, eta, *_ = _stage_c_file(tmp_path)
    with pytest.warns(UserWarning, match="default_covariance"):
        f, e, c, _, source = read_compliance(path, band=(freqs[0], freqs[-1]))
    assert source == "default structure from uncertainties"
    np.testing.assert_array_equal(f, freqs)
    np.testing.assert_allclose(c, default_covariance(freqs, eta, 0.004 * eta))


@pytest.fixture
def problem():
    model = np.array(
        [
            [100.0, 2200.0, 3000.0, 1500.0],
            [1000.0, 2800.0, 6000.0, 3500.0],
            [0.0, 3300.0, 8000.0, 4500.0],
        ]
    )
    f = np.array([0.005, 0.007, 0.01, 0.015])
    return model, f, propagator.normalized_compliance(4000, f, model)


@pytest.mark.parametrize(
    "sampler",
    [metropolis.invert_compliance, metropolis.invert_compliance_broad_bounds],
)
def test_default_start_outside_vs_bounds_is_refused(problem, sampler):
    """The chain used to stay frozen at a start outside vs_bounds, acceptance 0."""
    model, f, data = problem
    kwargs = dict(starting_model=model, s=0.03 * data, iteration=200, alpha=0,
                  seed=1, return_profiles=False, sigma_v=50)  # fmt: skip
    with pytest.raises(ValueError, match="vs_bounds"):
        sampler(data, f, 4000, vs_bounds=(2000, 4400), **kwargs)
    out = sampler(data, f, 4000, vs_bounds=(1000, 4400), **kwargs)
    assert out[-1] > 0  # a start inside the bounds still runs and moves
