"""Starting models, thin-layer grids and the bounds of the Occam inversion."""

import numpy as np
import pytest

from compy.inversion import impedance, minimum_structure, models, occam
from compy.inversion.propagator import normalized_compliance

SEDIMENT_OVER_CRUST = np.array(
    [
        [500.0, 1900.0, 1800.0, 500.0],
        [1500.0, 2600.0, 5000.0, 2700.0],
        [5000.0, 2900.0, 6800.0, 3750.0],
        [0.0, 3300.0, 8000.0, 4500.0],
    ]
)


@pytest.mark.parametrize(
    "sta", ["RR28", "RR29", "RR34", "RR36", "RR38", "RR40", "RR50", "RR52", "A422A"]
)
def test_station_starting_model_fills_every_depth_row(sta):
    """The deepest row used to stay at 0 m/s for five stations."""
    start = models.station_starting_model(sta)
    assert start.shape == (100,)
    assert np.all(start > 0)
    assert start[99] == start[98]


def test_thin_layers_keep_the_reference_interfaces():
    """Internal interfaces used to move to the nearest growth edge (500 m to 474 m)."""
    model, edges = minimum_structure.crawford_thin_layers(SEDIMENT_OVER_CRUST)
    tops = np.cumsum(SEDIMENT_OVER_CRUST[:-1, 0])
    for z in tops:
        assert np.any(np.isclose(edges, z, rtol=0, atol=1e-9)), z
    assert np.all(np.diff(edges) > 0)
    # Same number of layers as the plain growth grid, and no sliver.
    _, plain = minimum_structure.crawford_thin_layers(
        np.array([[tops[-1], 2600.0, 5000.0, 2700.0], SEDIMENT_OVER_CRUST[-1]])
    )
    assert len(edges) == len(plain)
    assert np.diff(edges).min() >= 0.5 * 50.0
    # With the reference Vs put back, the grid is the same Earth.
    rows = np.searchsorted(np.r_[0.0, tops], 0.5 * (edges[:-1] + edges[1:])) - 1
    model[:-1, 3] = SEDIMENT_OVER_CRUST[rows, 3]
    np.testing.assert_array_equal(model[:-1, 2], SEDIMENT_OVER_CRUST[rows, 2])
    freqs = np.geomspace(0.004, 0.015, 10)
    np.testing.assert_allclose(
        impedance.compliance_by_impedance(4500.0, freqs, model),
        impedance.compliance_by_impedance(4500.0, freqs, SEDIMENT_OVER_CRUST),
        rtol=1e-10,
    )


def test_thin_layers_add_an_interface_next_to_a_fixed_edge():
    """An interface whose nearest edge is the seafloor is added, not dropped."""
    reference = SEDIMENT_OVER_CRUST.copy()
    reference[0, 0] = 10.0
    model, edges = minimum_structure.crawford_thin_layers(reference)
    assert edges[1] == 10.0 and model[0, 2] == 1800.0 and model[1, 2] == 5000.0


def test_occam_keeps_a_non_negative_poisson_ratio_and_flags_a_misfit():
    """Stiff data used to drive Vp/Vs to 1.02 (negative bulk modulus) with no flag."""
    crust = SEDIMENT_OVER_CRUST[1:].copy()
    crust[0, 0] += SEDIMENT_OVER_CRUST[0, 0]
    grid, _ = minimum_structure.crawford_thin_layers(crust)
    freqs = np.geomspace(0.004, 0.015, 10)
    clean = normalized_compliance(4500.0, freqs, grid)
    data, sigma = 0.9 * clean, 0.01 * clean
    result = occam.invert_occam(data, freqs, 4500.0, grid, sigma, max_iter=15)
    out = result["model"][:-1]
    assert np.all(out[:, 2] / out[:, 3] >= np.sqrt(2) - 1e-9)
    assert result["reached_target"] is False
    assert result["target_chi2"] == len(freqs)
    assert result["chi2"] > len(freqs)
