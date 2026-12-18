"""Tests of compy_pressure.atlas.surface_selection: which gauges make S_eta for a target depth (18 Dec 2026)."""

import numpy as np
import pandas as pd
import pytest

from compy_pressure.atlas import depth_limits as dl
from compy_pressure.atlas import surface_selection as ss
from compy_pressure.atlas import swell

G = 9.81
PERIODS = np.array([10.0, 15.0, 30.0, 60.0, 150.0])
DEPTHS = np.array([50.0, 100.0, 300.0, 600.0, 1200.0, 2500.0, 4000.0, 5500.0])


def all_valid():
    return np.ones((DEPTHS.size, PERIODS.size), dtype=bool)


# ------------------------------------------------------------------------------------------- visibility depth
def test_visibility_depth_is_where_cosh_reaches_the_cap():
    for cap in (10.0, 100.0, 1000.0):
        h = ss.visibility_depth_m(PERIODS, cap, G)
        kh = swell.wavenumber(PERIODS, h, G) * h
        assert np.cosh(kh) == pytest.approx(np.full(PERIODS.size, cap), rel=1e-6)


def test_visibility_depth_grows_as_period_squared():
    h = ss.visibility_depth_m(np.array([10.0, 20.0]))
    assert h[1] / h[0] == pytest.approx(4.0)
    assert h[0] == pytest.approx(
        131.5, abs=0.5
    )  # the 132 m of the microseism depth check


def test_visibility_depth_rejects_cap_of_one():
    with pytest.raises(ValueError):
        ss.visibility_depth_m(10.0, 1.0)


# ------------------------------------------------------------------------------------------- deepest fraction
def test_keep_deepest_and_remove_deepest_are_complements():
    for f in (0.0, 0.1, 0.25, 0.5, 0.9, 1.0):
        keep, _, nk = ss.deepest_fraction(DEPTHS, f, keep=True)
        drop, _, nd = ss.deepest_fraction(DEPTHS, f, keep=False)
        assert not np.any(keep & drop)
        assert np.all(keep | drop)
        assert nk + nd == DEPTHS.size


def test_keep_deepest_counts_and_cut():
    keep, cut, n = ss.deepest_fraction(DEPTHS, 0.25, keep=True)  # 2 of 8
    assert n == 2 and cut == 4000.0
    assert set(DEPTHS[keep]) == {4000.0, 5500.0}
    drop, cut2, n2 = ss.deepest_fraction(DEPTHS, 0.25, keep=False)
    assert n2 == 6 and cut2 == 2500.0


def test_keep_deepest_full_fraction_is_everything_and_zero_is_nothing():
    m, _, n = ss.deepest_fraction(DEPTHS, 1.0)
    assert m.all() and n == DEPTHS.size
    m0, cut0, n0 = ss.deepest_fraction(DEPTHS, 0.0)
    assert not m0.any() and n0 == 0 and np.isnan(cut0)


def test_deepest_fraction_rejects_bad_input():
    with pytest.raises(ValueError):
        ss.deepest_fraction(DEPTHS, 1.5)
    with pytest.raises(ValueError):
        ss.deepest_fraction(np.array([1.0, np.nan]), 0.5)


# ------------------------------------------------------------------------------------------- selection rules
def test_pooled_is_the_valid_mask():
    v = all_valid()
    v[0, 2] = False
    m = ss.selection_mask("pooled", DEPTHS, v, PERIODS, 3000.0)
    assert np.array_equal(m, v)
    assert m is not v


def test_invalid_values_never_count():
    v = np.zeros((DEPTHS.size, PERIODS.size), dtype=bool)
    for rule, kw in (("pooled", {}), ("depth_matched", {}), ("keep_deepest", {"fraction": 0.5}),
                     ("remove_deepest", {"fraction": 0.5}), ("eligible", {})):  # fmt: skip
        assert not ss.selection_mask(rule, DEPTHS, v, PERIODS, 1000.0, **kw).any()


def test_depth_matched_switches_at_750_m():
    v = all_valid()
    shallow = ss.selection_mask("depth_matched", DEPTHS, v, PERIODS, 500.0)
    deep = ss.selection_mask("depth_matched", DEPTHS, v, PERIODS, 750.0)
    assert set(DEPTHS[shallow[:, 0]]) == {50.0, 100.0, 300.0}  # < 500 m
    assert set(DEPTHS[deep[:, 0]]) == {1200.0, 2500.0, 4000.0, 5500.0}  # > 1000 m
    custom = ss.selection_mask("depth_matched", DEPTHS, v, PERIODS, 400.0,
                               depth_matched={"shallow_max_m": 350.0, "switch_m": 350.0, "deep_min_m": 2000.0})  # fmt: skip
    assert set(DEPTHS[custom[:, 0]]) == {2500.0, 4000.0, 5500.0}
    with pytest.raises(ValueError):
        ss.selection_mask(
            "depth_matched",
            DEPTHS,
            v,
            PERIODS,
            400.0,
            depth_matched={"switch_m": 2000.0},
        )


def test_fraction_rules_need_a_fraction():
    with pytest.raises(ValueError):
        ss.selection_mask("keep_deepest", DEPTHS, all_valid(), PERIODS, 1000.0)


def test_fraction_rules_do_not_depend_on_target_depth():
    v = all_valid()
    a = ss.selection_mask("keep_deepest", DEPTHS, v, PERIODS, 100.0, fraction=0.5)
    b = ss.selection_mask("keep_deepest", DEPTHS, v, PERIODS, 4000.0, fraction=0.5)
    assert np.array_equal(a, b)
    assert set(DEPTHS[a[:, 0]]) == {1200.0, 2500.0, 4000.0, 5500.0}


def test_eligible_rule_by_hand():
    """min(h, H(T/2)) <= h_i <= 2h, H(T/2) = H(T)/4 (about 0.33 T^2 m)."""
    v = all_valid()
    h_lower = ss.visibility_depth_m(PERIODS / 2.0)
    for h in (100.0, 1000.0, 4000.0):
        m = ss.selection_mask("eligible", DEPTHS, v, PERIODS, h)
        for j in range(PERIODS.size):
            lo = min(h, h_lower[j])
            expect = (DEPTHS >= lo) & (DEPTHS <= 2 * h)
            assert np.array_equal(m[:, j], expect), (h, PERIODS[j])


def test_eligible_rule_keeps_shelf_out_of_deep_targets_and_abyss_out_of_shelf_targets():
    v = all_valid()
    j60 = 3
    deep = ss.selection_mask("eligible", DEPTHS, v, PERIODS, 4000.0)[:, j60]
    assert not deep[DEPTHS < 1000.0].any()  # H(30 s) = 1185 m: shelf gauges out at 60 s
    shelf = ss.selection_mask("eligible", DEPTHS, v, PERIODS, 100.0)[:, j60]
    assert set(DEPTHS[shelf]) == {100.0}  # 100-200 m
    loose = ss.selection_mask(
        "eligible", DEPTHS, v, PERIODS, 100.0, eligible={"upper_factor": 100.0}
    )[:, j60]
    assert set(DEPTHS[loose]) == set(DEPTHS[DEPTHS >= 100.0])


def test_eligible_rule_rejects_bad_parameters():
    with pytest.raises(ValueError):
        ss.selection_mask(
            "eligible",
            DEPTHS,
            all_valid(),
            PERIODS,
            100.0,
            eligible={"upper_factor": 0.5},
        )


def test_unknown_rule_and_bad_shapes():
    with pytest.raises(ValueError):
        ss.selection_mask("median", DEPTHS, all_valid(), PERIODS, 100.0)
    with pytest.raises(ValueError):
        ss.selection_mask("pooled", DEPTHS, all_valid()[:, :2], PERIODS, 100.0)
    with pytest.raises(ValueError):
        ss.selection_mask("pooled", DEPTHS, all_valid(), PERIODS, -1.0)


# ------------------------------------------------------------------------------------------- percentiles
def test_percentiles_nan_below_min_sites():
    lv = np.tile(np.arange(DEPTHS.size, dtype=float)[:, None], (1, PERIODS.size))
    m = all_valid()
    m[2:, 0] = False  # 2 gauges at the first period
    out = ss.surface_percentiles_db(lv, m, (5, 95), min_sites=3)
    assert np.isnan(out[5][0]) and out["n_sites"][0] == 2
    assert out[5][1] == pytest.approx(np.percentile(np.arange(8.0), 5))
    assert out[95][1] == pytest.approx(np.percentile(np.arange(8.0), 95))


def test_percentiles_ignore_non_finite_levels():
    lv = np.tile(np.arange(DEPTHS.size, dtype=float)[:, None], (1, PERIODS.size))
    lv[0] = np.nan
    out = ss.surface_percentiles_db(lv, all_valid(), (50,), min_sites=1)
    assert out["n_sites"][0] == DEPTHS.size - 1
    assert out[50][0] == pytest.approx(np.median(np.arange(1.0, 8.0)))


def test_pooled_percentiles_match_depth_limits_surface_statistics():
    rng = np.random.default_rng(3)
    psd = 10 ** rng.normal(-3, 1, (DEPTHS.size, PERIODS.size))
    psd[rng.random(psd.shape) < 0.3] = np.nan
    table = pd.DataFrame({"all": "all", "record_days": 100.0}, index=range(DEPTHS.size))
    cfg = {
        "statistics": {
            **dl.DEFAULTS["statistics"],
            "percentiles": [5, 95],
            "min_sites": 3,
        }
    }
    ref = dl.surface_statistics(PERIODS, psd, table, ["all"], cfg).sort_values(
        "period_s"
    )
    valid = np.isfinite(psd)
    m = ss.selection_mask("pooled", DEPTHS, valid, PERIODS, 1000.0)
    out = ss.surface_percentiles_db(
        10 * np.log10(np.where(valid, psd, np.nan)), m, (5, 95), min_sites=3
    )
    np.testing.assert_allclose(out[5], ref.p5_db.to_numpy(float), equal_nan=True)
    np.testing.assert_allclose(out[95], ref.p95_db.to_numpy(float), equal_nan=True)
    np.testing.assert_array_equal(out["n_sites"], ref.n_sites.to_numpy(int))
