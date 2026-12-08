"""Checks of the atlas analysis tools: data-chosen limits, the wave-plus-floor threshold, group order."""

import warnings

import numpy as np
import pytest

from compy_pressure.atlas import groups, swell
from compy_pressure.atlas import thresholds as th


def _labelled_and_unlabelled(seed=3):
    """56 gauges in 8 networks with a step at 1500 m, plus 8 gauges without a network at 1550-2100 m."""
    rng = np.random.default_rng(seed)
    x = rng.uniform(100, 4000, 56)
    y = np.where(x < 1500, 10.0, 0.0) + rng.normal(0, 1.0, 56)
    net = np.repeat([f"N{k}" for k in range(8)], 7).astype(object)
    x_none = np.linspace(1550, 2100, 8)
    y_none = np.full(8, 10.0)
    return (
        np.r_[x, x_none],
        np.r_[y, y_none],
        np.r_[net, np.array([None] * 8, dtype=object)],
        56,
    )


def test_best_split_groups_leaves_out_rows_without_group():
    """Rows without a group entered the threshold but never the resampling, without a warning."""
    x, y, net, n = _labelled_and_unlabelled()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        got = th.best_split_groups(x, y, net, n_boot=60, seed=1)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        ref = th.best_split_groups(x[:n], y[:n], net[:n], n_boot=60, seed=1)
    assert got["n_below"] + got["n_above"] == n
    for key in ("threshold", "low", "high", "n_groups"):
        assert got[key] == pytest.approx(ref[key])
    assert any("without a group" in str(w.message) for w in caught)


def test_split_by_period_min_groups_ignores_missing_group():
    """A missing network label (None or each NaN) counted as one more network in the min_groups gate."""
    x, y, net, n = _labelled_and_unlabelled()
    net = net.copy()
    net[n + 4 :] = [float("nan")] * 4  # four separate NaN objects next to four None
    level = y[:, None]
    usable = np.ones_like(level, dtype=bool)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        table = th.split_by_period(
            x, level, usable, net, [20.0], min_items=20, min_groups=9, n_boot=20
        )
    assert table.empty
    assert any("without a group" in str(w.message) for w in caught)
    with pytest.warns(UserWarning, match="without a group"):
        table = th.split_by_period(
            x, level, usable, net, [20.0], min_items=20, min_groups=8, n_boot=20
        )
    assert len(table) == 1 and table["n"].iloc[0] == n


def test_free_slope_threshold_is_where_waves_meet_floor():
    """With a free slope the threshold was S - F instead of (S - F) / slope, the loss where waves reach the floor."""
    rng = np.random.default_rng(7)
    loss = rng.uniform(0, 150, 600)
    level = swell.wave_plus_floor_db(loss, 75.0, 5.0, slope=0.8) + rng.normal(
        0, 0.5, 600
    )
    fit = swell.fit_wave_plus_floor(loss, level, free_slope=True)
    assert fit["slope"] == pytest.approx(0.8, abs=0.02)
    assert fit["threshold_loss_db"] == pytest.approx(87.5, abs=1.0)
    wave_at_threshold = fit["surface_db"] - fit["slope"] * fit["threshold_loss_db"]
    assert wave_at_threshold == pytest.approx(fit["floor_db"]["all"], abs=1e-6)
    assert fit["floor_gauges"]["all"] == int((loss > fit["threshold_loss_db"]).sum())
    fixed = swell.fit_wave_plus_floor(loss, level)
    assert fixed["threshold_loss_db"] == pytest.approx(
        fixed["surface_db"] - fixed["floor_db"]["all"]
    )


def test_order_groups_by_depth_ignores_a_missing_depth():
    """One NaN depth made its group's median NaN, so the shallowest group was numbered as the deepest."""
    labels = np.array([7, 7, 7, 3, 3, 5, 5])
    depth = np.array([50.0, 60.0, np.nan, 3000.0, 3100.0, 1000.0, 1100.0])
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        order = groups.order_groups_by_depth(labels, depth)
    assert list(order) == [0, 0, 0, 2, 2, 1, 1]
    assert any("without a depth" in str(w.message) for w in caught)
    with pytest.warns(UserWarning), pytest.raises(ValueError, match="finite depth"):
        groups.order_groups_by_depth(labels, np.r_[np.full(3, np.nan), depth[3:]])
