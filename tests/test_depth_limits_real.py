"""Tests of the real-data parts of the depth limits: inputs (station-balanced models, notch-held floor) and checks
(roll-off correction, outlier screen, significant wave height). Synthetic data only."""

import numpy as np
import pandas as pd
import pytest

from compy_pressure.atlas import depth_limits as dl
from compy_pressure.atlas import depth_limits_checks as dc
from compy_pressure.atlas import depth_limits_inputs as di


# ------------------------------------------------------------------------------------------- inputs
@pytest.mark.parametrize("depth, rng, expected", [
    (499.9, (None, 500.0, True), True), (500.0, (None, 500.0, True), False),
    (1000.0, (1000.0, None, False), False), (1000.1, (1000.0, None, False), True),
    (350.0, (350.0, None, True), True), (349.9, (350.0, None, True), False)])  # fmt: skip
def test_in_range(depth, rng, expected):
    assert di.in_range(depth, rng) is expected


def test_summarise_levels_needs_enough_windows():
    lv = np.array([[1.0, 5.0], [2.0, np.nan], [3.0, np.nan]])
    q, n = di.summarise_levels(lv, min_windows=2)
    assert list(n) == [3, 1]
    assert q[50][0] == pytest.approx(2.0) and np.isnan(q[50][1])


def test_balanced_model_counts_each_gauge_once():
    """Gauges at 0, 10 and 20 dB with 1000, 1 and 1 windows: the median is near 10 dB, not 0 dB."""
    m = di.BalancedModel(n_periods=1)
    for level, n in ((0.2, 1000), (10.2, 1), (20.2, 1)):
        m.add(np.full((n, 1), level))
    assert m.gauges == 3
    c = m.curves((5, 50, 95), min_gauges=3)
    assert 9.5 <= c[50][0] <= 11.5
    assert c[5][0] < 2 and c[95][0] > 19
    assert np.isnan(m.curves((50,), min_gauges=4)[50][0])


def test_notch_held_floor():
    P = np.geomspace(0.5, 500, 120)
    y = np.interp(
        np.log(P), np.log([0.5, 5, 20, 100, 500]), [0, 30, -10, 25, 30]
    )  # peak 5 s, notch 20 s, IG rise
    held, info = di.notch_held(P, y)
    assert info["peak_s"] == pytest.approx(5, rel=0.06) and info[
        "notch_s"
    ] == pytest.approx(20, rel=0.06)
    before = P <= info["peak_s"]
    assert np.array_equal(held[before], y[before])
    assert np.allclose(held[P >= 20.5], held[P >= 20.5][0]) and held[
        -1
    ] == pytest.approx(info["notch_db"])
    assert (np.diff(held[P >= info["peak_s"]]) <= 0).all()


def test_notch_held_needs_a_peak():
    with pytest.raises(ValueError, match="no finite value"):
        di.notch_held(np.array([20.0, 50.0]), np.array([1.0, 2.0]))


# ------------------------------------------------------------------------------------------- checks
def test_response_correction():
    P = np.geomspace(0.05, 1000, 50)
    flat = np.zeros((1, P.size))
    assert np.allclose(dc.response_correction_db(flat, P), 0.0)
    roll = np.where(P > 100, -20 * np.log10(P / 100), 0.0)[
        None, :
    ]  # 20 dB/decade below 10 mHz
    corr = dc.response_correction_db(np.vstack([roll, flat]), P)  # worst epoch counts
    assert corr[-1] == pytest.approx(20.0) and corr[0] == pytest.approx(0.0)


def test_significant_height_of_a_flat_spectrum():
    P = np.geomspace(30, 300, 40)
    S = 1e-3  # m^2/Hz
    h, n = dc.significant_height(
        P, np.full(P.size, 10 * np.log10(S)), np.ones(P.size, bool)
    )
    assert n == 40
    assert h == pytest.approx(4 * np.sqrt(S * (1 / 30 - 1 / 300)), rel=1e-9)
    assert np.isnan(
        dc.significant_height(P, np.full(P.size, np.nan), np.ones(P.size, bool))[0]
    )


def test_outlier_screen_flags_a_gauge_off_by_a_gain():
    P = np.geomspace(10, 400, 30)
    n = 6
    eta = np.full((n, P.size), 1e-4)
    eta[2] *= 1e-4  # 40 dB low, a unit or gain error
    valid = np.ones((n, P.size), bool)
    valid[5] = P < 25  # no IG bins: not screened
    g = pd.DataFrame(dict(gauge=[f"XX.S{i}..HDH" for i in range(n)], net="XX", type="APG", basin="Pacific",
                          depth_m=1000.0, record_days=100.0))  # fmt: skip
    stats = pd.DataFrame(dict(stratum="all", value="all", period_s=P, p50_db=-40.0))
    data = dict(
        gauges=g,
        periods=P,
        eta=eta,
        valid=valid,
        stats=stats,
        excluded=np.zeros(n, bool),
    )
    out = dc.outlier_screen(data)
    assert len(out) == 5 and "XX.S5..HDH" not in set(out.gauge)
    assert list(out.gauge[out.flag]) == ["XX.S2..HDH"]
    assert out.set_index("gauge").deviation_db["XX.S2..HDH"] == pytest.approx(-40.0)
    assert out.set_index("gauge").deviation_db["XX.S0..HDH"] == pytest.approx(0.0)


def test_band_closed_and_open():
    P = np.array([8.0, 30.0, 300.0])
    assert list(dc.band(P, 8, 30, closed_hi=False)) == [True, False, False]
    assert list(dc.band(P, 30, 300)) == [False, True, True]


def test_db_helpers_round_trip():
    x = np.array([1e-6, 1.0, 1e4])
    assert np.allclose(dl.db_to_psd(dl.psd_to_db(x)), x)
