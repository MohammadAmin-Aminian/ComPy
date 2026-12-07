# SPDX-License-Identifier: GPL-3.0-only
# ruff: noqa: F811  (the fixtures imported below are used as test arguments)
"""Things a new user met in ComPy 1.3.5.0 (ComPy 1.3.5.1).

Lost data and wrong units in stage A, a silent default gain, a coherence gate
that could not act, no route from a user's own curve to ``compy-invert``,
inputs accepted without a word and an unexplained failure of the inversion.
No computed value changes.
"""

import contextlib
import json
import warnings

import numpy as np
import pytest
from obspy import Stream, Trace, UTCDateTime, read
from obspy.core.inventory import Inventory, Network, Site, Station
from test_audit_2026_11 import (  # noqa: F401  (fixtures)
    CHANNELS,
    T0,
    _channel,
    _write_day,
    pipeline_module,
    run_dir,
)

from compy import compliance
from compy.inversion import auto
from compy.inversion.cli import read_compliance

DAYS = [T0, T0 + 86400]


def _qc(run_dir):
    return json.loads(
        next((run_dir / "work" / "OBS" / "qc").glob("*.json")).read_text()
    )


def test_stage_a_treats_non_finite_samples_as_a_gap(run_dir, pipeline_module, capfd):
    for day in range(2):
        _write_day(run_dir, day)
    path = next((run_dir / "SDS" / "2020" / "XX" / "OBS" / "BDH.D").glob("*.001"))
    trace = read(str(path))[0]
    trace.data = trace.data.astype(np.float32)
    trace.data[50000:50010] = np.nan
    trace.write(str(path), format="MSEED", encoding="FLOAT32")
    stage_a = pipeline_module("a_preprocess")
    _, written, status = stage_a.process_chunk("OBS", DAYS)
    assert status == "ok" and written
    phys = read(str(run_dir / "work" / "OBS" / "phys" / "*.mseed"))
    assert all(np.isfinite(tr.data).all() for tr in phys)
    assert phys.select(channel="BDH")  # only the bad samples are lost
    assert "not finite" in capfd.readouterr().out


def test_stage_a_says_which_channel_was_not_written(run_dir, pipeline_module, capfd):
    for day in range(2):
        _write_day(run_dir, day, channels=CHANNELS[:3])
    stage_a = pipeline_module("a_preprocess")
    stage_a.process_chunk("OBS", DAYS)
    assert "nothing written for channel(s) BDH" in capfd.readouterr().out
    assert _qc(run_dir)["channels_not_written"] == ["BDH"]


def test_stage_a_warns_when_pressure_is_not_declared_in_pascal(
    run_dir, pipeline_module, capfd
):
    channels = [
        _channel(c, "M/S", 4.0, T0 - 86400, T0 + 30 * 86400) for c in CHANNELS[:3]
    ]
    channels.append(_channel("BDH", "HPA", 4.0, T0 - 86400, T0 + 30 * 86400))
    station = Station(code="OBS", latitude=1, longitude=2, elevation=-3000,
                      site=Site(name="synthetic"), channels=channels)  # fmt: skip
    Inventory(networks=[Network(code="XX", stations=[station])], source="t").write(
        str(run_dir / "metadata" / "XX.xml"), format="STATIONXML"
    )
    for day in range(2):
        _write_day(run_dir, day)
    stage_a = pipeline_module("a_preprocess")
    stage_a.process_chunk("OBS", DAYS)
    assert "declares input units 'HPA'" in capfd.readouterr().out
    assert _qc(run_dir)["unexpected_units"] == {"BDH": "HPA"}


def _record(n=6000, rate=1.25, seed=0):
    rng = np.random.default_rng(seed)
    pressure = rng.standard_normal(n)
    vertical = -1e-9 * pressure + 1e-11 * rng.standard_normal(n)
    stats = dict(station="S", sampling_rate=rate, starttime=UTCDateTime(2020, 1, 1))
    return Stream([Trace(vertical, dict(stats, channel="BHZ")),
                   Trace(pressure, dict(stats, channel="BDH"))])  # fmt: skip


@pytest.mark.parametrize("name", ["calculate_compliance", "calculate_compliance_gated"])
def test_a_missing_gain_is_said_and_gives_the_historical_value(name, monkeypatch):
    used = []

    def fake(stream, depth, gain, *args):
        used.append(gain)
        return (None,) * 7

    monkeypatch.setattr(compliance, "estimate_compliance", fake)
    function = getattr(compliance, name)
    with pytest.warns(UserWarning, match="gain_factor not given"):
        function(_record(), depth=3000.0, plot=False)
    with warnings.catch_warnings():
        warnings.filterwarnings("error", message="gain_factor not given")
        function(_record(), gain_factor=1.0, depth=3000.0, plot=False)
    assert used == [compliance.LEGACY_GAIN, 1.0] and compliance.LEGACY_GAIN == 0.66


OPEN = compliance.SelectionCriteria(
    min_median_coherence=0.0,
    pressure_psd_db=None,
    acceleration_psd_db=None,
    name="open",
)


def test_one_segment_per_window_is_reported():
    windows = [_record(n=1500, seed=k) for k in range(3)]
    with pytest.warns(UserWarning, match="holds one segment"):
        compliance.stacked_compliance(windows, 3000.0, 1.0, (0.006, 0.02), OPEN, 1024)
    with warnings.catch_warnings():
        warnings.filterwarnings("error", message=".*holds one segment")
        compliance.stacked_compliance(windows, 3000.0, 1.0, (0.006, 0.02), OPEN, 512)


def test_a_curve_can_be_written_for_compy_invert(tmp_path):
    windows = [_record(n=2625, seed=k) for k in range(4)]
    result = compliance.stacked_compliance(
        windows, 3000.0, 1.0, (0.006, 0.02), OPEN, 1024
    )
    path = tmp_path / "curve.csv"
    result.to_csv(path)
    f, eta, cov_rel, depth, _ = read_compliance(path, depth=3000.0)
    np.testing.assert_allclose(f, result.freqs, rtol=1e-9)
    np.testing.assert_allclose(eta, result.compliance, rtol=1e-9)
    assert cov_rel.shape == (len(f), len(f)) and depth == 3000.0


def test_the_curve_written_holds_the_gate_band_only(tmp_path):
    windows = [_record(n=2625, seed=k) for k in range(4)]
    result = compliance.stacked_compliance(
        windows, 3000.0, 1.0, (0.006, 0.02), OPEN, 1024, output_band=(0.002, 0.04)
    )
    assert result.freqs[0] < 0.006 and result.freqs[-1] > 0.02
    path = tmp_path / "curve.csv"
    result.to_csv(path)
    f = read_compliance(path, depth=3000.0)[0]
    inside = (result.freqs >= 0.006) & (result.freqs <= 0.02)
    np.testing.assert_allclose(f, result.freqs[inside], rtol=1e-9)


def test_the_legacy_estimator_reports_one_segment_per_window():
    with pytest.warns(UserWarning, match="holds one segment") as caught:
        with contextlib.suppress(ValueError):  # noise may pass no window
            compliance.calculate_compliance(
                _record(), gain_factor=1.0, depth=3000.0, plot=False
            )
    assert any(w.filename == __file__ for w in caught)  # points at the caller


def test_a_sigma_of_a_dropped_bin_does_not_stop_the_inversion_data():
    f = np.linspace(0.006, 0.06, 28)  # above 0.8 f_c at 3000 m: dropped
    eta = np.full(28, 5e-12)
    sigma = 0.02 * eta
    sigma[-1] = np.nan
    data = auto.compliance_data(f, eta, 3000.0, sigma=sigma)
    assert 3 <= len(data.freqs) < 28 and np.isfinite(data.freqs).all()


def test_inputs_that_were_accepted_without_a_word():
    f = np.array([0.006, 0.008, 0.010, 0.012])
    eta = np.full(4, 3e-11)
    sigma = 0.01 * eta
    with pytest.raises(ValueError, match="repeat"):
        auto.compliance_data(f[[0, 0, 1, 2]], eta, 3000.0, sigma=sigma)
    with pytest.raises(ValueError, match="above zero"):
        auto.compliance_data(f, eta, 3000.0, sigma=sigma * np.array([1, 0, 1, 1]))
    with pytest.warns(UserWarning, match="metres"):
        auto.compliance_data(f, eta, 3.0, sigma=sigma)


#: CRUST1.0 column at the Alaska shelf station XO.LT04: 1 km of slow sediment.
SHELF = {
    "layers": [
        ["upper_sediments", 1000.0, 1970.0, 520.0, 1920.0],
        ["upper_crust", 7870.0, 6000.0, 3500.0, 2720.0],
        ["middle_crust", 7870.0, 6600.0, 3800.0, 2860.0],
        ["lower_crust", 7400.0, 7200.0, 4100.0, 3030.0],
    ],
    "mantle": [7950.0, 4420.0, 3280.0],
    "moho_depth": 24140.0,
    "sediment_thickness": 1000.0,
    "water_depth": 157.0,
}


def test_a_prior_without_any_valid_model_says_why():
    model = auto.model_from_crust1(SHELF)
    with pytest.raises(ValueError, match="allow-vs-decrease"):
        model.prior_draw(np.random.default_rng(0), max_tries=3000)
    free = auto.model_from_crust1(SHELF, monotonic=False)
    assert free.valid(free.prior_draw(np.random.default_rng(0), max_tries=3000))
