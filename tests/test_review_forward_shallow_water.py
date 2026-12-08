"""Regression tests of the final code review (release 1.3.5.1): forward models in shallow water.

The minor vector of the propagator grows by exp(2 k d) across a layer. In shallow water
(large k) a stack reaching the Moho made it overflow: the compliance came out as 0, then as
an error, and the sampler silently lost every model with a deep half-space.
"""

import numpy as np
import pytest

from compy.inversion import dram, impedance, propagator

OCEANIC = np.array([
    [300.0, 1900.0, 2000.0, 500.0],
    [2000.0, 2600.0, 5000.0, 2700.0],
    [2000.0, 2800.0, 6200.0, 3500.0],
    [3000.0, 2950.0, 6900.0, 3850.0],
    [10000.0, 3300.0, 7900.0, 4500.0],
    [0.0, 3350.0, 8100.0, 4600.0],
])  # fmt: skip
CONTINENTAL = np.array([
    [1000.0, 2100.0, 2500.0, 900.0],
    [12000.0, 2700.0, 6000.0, 3500.0],
    [12000.0, 2850.0, 6500.0, 3700.0],
    [10000.0, 3000.0, 7000.0, 3900.0],
    [0.0, 3350.0, 8100.0, 4600.0],
])  # fmt: skip
SOLID = [2800.0, 6500.0, 3700.0]


def _band(depth, n=24):
    cutoff = np.sqrt(9.8 / (2 * np.pi * depth))
    return np.linspace(0.2 * cutoff, 0.8 * cutoff, n)


@pytest.mark.parametrize("depth", [50.0, 100.0, 150.0, 300.0])
@pytest.mark.parametrize(
    "model", [OCEANIC, CONTINENTAL], ids=["oceanic", "continental"]
)
def test_forward_models_agree_in_shallow_water(depth, model):
    freqs = _band(depth)
    reference = impedance.compliance_by_impedance(depth, freqs, model)
    eta = dram.forward(depth, freqs, model)
    legacy = propagator.normalized_compliance(depth, freqs, model)
    assert np.all(eta > 0) and np.all(legacy > 0)
    # the rounding noise of the minor-vector recursion is about 1e-7 at these depths
    np.testing.assert_allclose(eta, reference, rtol=2e-5)
    # the two codes run the same recursion but order their sums differently, so they
    # differ by that rounding noise (1e-8 was seen on Linux, 1e-10 on macOS)
    np.testing.assert_allclose(legacy, eta, rtol=1e-6)


@pytest.mark.parametrize("depth", [50.0, 300.0, 3000.0])
@pytest.mark.parametrize("cut_m", [5e3, 3e4, 2e5])
def test_a_solid_cut_into_layers_is_still_a_half_space(depth, cut_m):
    freqs = _band(depth, 10)
    half = dram.forward(depth, freqs, np.array([[0.0, *SOLID]]))
    layered = np.array([[cut_m, *SOLID], [cut_m, *SOLID], [0.0, *SOLID]])
    np.testing.assert_allclose(dram.forward(depth, freqs, layered), half, rtol=1e-8)
    np.testing.assert_allclose(
        propagator.normalized_compliance(depth, freqs, layered), half, rtol=1e-8
    )


def test_a_layer_thicker_than_the_exponent_range_is_the_half_space_of_its_material():
    depth = 100.0
    freqs = _band(depth, 10)
    model = np.array([[60000.0, *SOLID], [0.0, 3350.0, 8100.0, 4600.0]])
    half = dram.forward(depth, freqs, np.array([[0.0, *SOLID]]))
    np.testing.assert_allclose(dram.forward(depth, freqs, model), half, rtol=2e-5)
    np.testing.assert_allclose(
        propagator.normalized_compliance(depth, freqs, model), half, rtol=2e-5
    )


def test_a_non_positive_compliance_is_refused(monkeypatch):
    freqs = _band(3000.0, 5)
    monkeypatch.setattr(dram, "_eta_kernel", lambda k, *rest: np.zeros(len(k)))
    with pytest.raises(ValueError, match="propagator domain"):
        dram.forward(3000.0, freqs, OCEANIC)
    zeros = (np.zeros(6),) * 2 + (np.ones(6),) * 2
    monkeypatch.setattr(propagator, "raydep", lambda *args: zeros)
    with pytest.raises(ValueError, match="propagator domain"):
        propagator.normalized_compliance(3000.0, freqs, OCEANIC)


def test_depth_functions_do_not_depend_on_the_layering():
    # the same solid cut every 1 km and every 2 km: the fields at 0 and 2 km depth must agree,
    # whatever rescaling of the minor vector happened below or between them
    depth = 300.0
    fine = np.array([[1000.0, *SOLID]] * 12 + [[0.0, *SOLID]])
    coarse = np.array([[2000.0, *SOLID]] * 6 + [[0.0, *SOLID]])
    compared = 0
    for freq in np.linspace(0.008, 0.05, 43):
        omega = 2 * np.pi * freq
        k = propagator.gravd(np.array([omega]), depth)[0]
        a = propagator.raydep(k / omega, omega, fine[:, 0], fine[:, 1], fine[:, 2] ** 2, fine[:, 3] ** 2)  # fmt: skip
        b = propagator.raydep(k / omega, omega, coarse[:, 0], coarse[:, 1], coarse[:, 2] ** 2, coarse[:, 3] ** 2)  # fmt: skip
        for field_a, field_b in zip(a, b):
            assert np.all(np.isfinite(field_a)) and np.all(np.isfinite(field_b))
            np.testing.assert_allclose(field_a[0], field_b[0], rtol=1e-6)
            if field_b[1] != 0:  # the row at 2 km was reached
                np.testing.assert_allclose(field_a[2], field_b[1], rtol=1e-4)
                compared += 1
        assert a[0][0] == pytest.approx(1.0) and np.all(np.abs(a[0]) <= 1.0 + 1e-9)
    assert compared > 40
