"""Saved inversion file names, and the periodic-transient template."""

import numpy as np
import pytest
from obspy import Trace, UTCDateTime

from compy import cleaning
from compy.inversion import auto, dram
from compy.inversion.errors import default_covariance

REFERENCE = np.array([
    [1170.0, 2400.0, 4700.0, 2540.0],
    [1170.0, 2760.0, 6300.0, 3590.0],
    [4560.0, 2960.0, 6900.0, 3940.0],
    [0.0, 3190.0, 7730.0, 4310.0],
])  # fmt: skip
DEPTH = 3000.0
FREQS = np.linspace(0.007, 0.017, 9)


@pytest.fixture(scope="module")
def two_results():
    model = auto.SeafloorModel(REFERENCE)
    eta = dram.forward(
        DEPTH, FREQS, model.layers(model.reference_theta(sediment=120.0))
    )
    cov_rel = default_covariance(FREQS, eta, 0.0015 * eta)
    data = auto.compliance_data(FREQS, eta, DEPTH, cov_rel=cov_rel)
    kwargs = dict(gain_sigma=0.05, processes=1, n_chains=4, n_iter=400, n_burn=100, thin=2,
                  max_rounds=1, n_prior=50)  # fmt: skip
    return auto.invert(data, model, seed=1, **kwargs), auto.invert(
        data, model, seed=2, **kwargs
    )


def test_save_keeps_a_dotted_stem(two_results, tmp_path):
    """A stem with a dot was cut at the dot for .npz/.json, so runs overwrote each other."""
    first, second = two_results
    first.save(tmp_path / "site.v1")
    second.save(tmp_path / "site.v2")
    for name in ("site.v1.npz", "site.v1.json", "site.v1_profile.csv", "site.v2.npz"):
        assert (tmp_path / name).exists(), name
    assert not (tmp_path / "site.npz").exists()
    back = auto.load_result(tmp_path / "site.v1")
    assert np.array_equal(back.posterior.theta, first.posterior.theta)


def test_save_accepts_a_stem_ending_in_npz(two_results, tmp_path):
    """A stem given with .npz must not be written as .npz.npz, as load_result accepts it."""
    first, _ = two_results
    first.save(tmp_path / "run.npz")
    assert (tmp_path / "run.npz").exists() and (tmp_path / "run.json").exists()
    assert (tmp_path / "run_profile.csv").exists()
    assert np.array_equal(auto.load_result(tmp_path / "run.npz").posterior.theta,
                          first.posterior.theta)  # fmt: skip


def test_posterior_save_keeps_a_dotted_stem(two_results, tmp_path):
    """Posterior.save also cut a dotted stem at the dot."""
    first, _ = two_results
    first.posterior.save(tmp_path / "XE.CC05_main")
    assert (tmp_path / "XE.CC05_main.npz").exists()
    assert (tmp_path / "XE.CC05_main.json").exists()
    assert not (tmp_path / "XE.npz").exists()


@pytest.mark.parametrize("ratio", [3.0, 30.0, 300.0])
def test_periodic_template_keeps_a_glitch_larger_than_the_clip(ratio):
    """The template was stacked from data clipped at 6 MAD, so large glitches stayed half removed."""
    fs, period, sigma = 1.0, 3600.0, 1.0
    rng = np.random.default_rng(7)
    t = np.arange(int(10 * 86400 * fs)) / fs
    phase = np.mod(t + 0.5 * period, period) - 0.5 * period
    glitch = ratio * sigma * np.exp(-0.5 * (phase / 20.0) ** 2)
    noise = rng.normal(0.0, sigma, len(t))
    trace = Trace(
        glitch + noise, header=dict(sampling_rate=fs, starttime=UTCDateTime(2019, 1, 1))
    )
    template = cleaning.periodic_template(trace, period_range=(period, period))
    peak = template.template.max() - np.median(template.template)
    assert peak == pytest.approx(ratio * sigma, rel=0.1)
    cleaned = cleaning.remove_periodic_transient(trace, template)
    assert np.std(cleaned.data - noise) < 0.3 * sigma
