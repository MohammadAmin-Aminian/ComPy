"""Regression tests for the anomaly scan of compliance results (compy.anomaly)."""

import re
import warnings

import numpy as np
import pytest

from compy import anomaly as an
from compy.results import StationProducts

T0 = 1.35e9


def _station(*, phase_deg=0.0, summary=None, monthly=None):
    """A minimal StationProducts with a flat compliance in a 6-20 mHz band."""
    freqs = np.geomspace(0.006, 0.02, 8)
    z = np.zeros(len(freqs))
    return StationProducts(
        station="TEST", label="compy", depth=3000.0, gain=1.0, band=(0.006, 0.02),
        freqs=freqs, compliance=z + 1e-11, uncertainty=z + 1e-13, coherence=z + 0.9,
        phase_deg=z + phase_deg, window_mean=z + 1e-11, window_std=z + 1e-12,
        all_freqs=freqs, S_zz=z + 1, S_pp=z + 1, S_pz=z + 1,
        mean_coherence_all=z + 0.9, window_starts=np.arange(10.0),
        summary=summary or {}, monthly=monthly or {},
    )  # fmt: skip


def test_to_markdown_escapes_pipes_in_summary():
    """A '|Z/P|' in the summary used to add two cells to the Markdown row."""
    a = an.Anomaly(
        "A", "temporal", "changepoint", "|Z/P| level steps by +5.0 %", 6.0, 5.0
    )
    lines = an.to_markdown(an.rank([a])).splitlines()
    assert len(lines) == 3
    for line in lines:
        assert len(re.findall(r"(?<!\\)\|", line)) == 9  # 8 cells
    assert "\\|Z/P\\|" in lines[-1]


def test_scan_network_permutation_p_independent_of_dict_order():
    """The permutation p of the common-mode test used to depend on dict order."""
    rng = np.random.default_rng(0)
    keys = [f"2019-{m:02d}" for m in range(1, 13)]
    common = rng.normal(0, 1, len(keys))
    infos = {}
    for code in "ABCDE":
        values = 0.4 * common + rng.normal(0, 1, len(keys))
        infos[code] = {"monthly": {"keys": keys, "band_mean_pct": values}}
    reverse = dict(reversed(list(infos.items())))
    _, fwd = an.scan_network({}, infos, n_permutations=200, seed=0)
    _, rev = an.scan_network({}, reverse, n_permutations=200, seed=0)
    assert (
        fwd["common_mode"]["network_mean_corr"]
        == rev["common_mode"]["network_mean_corr"]
    )
    assert fwd["common_mode"]["p_value"] == rev["common_mode"]["p_value"]


def _phase_residual(s):
    found, _ = an.scan_phase(s)
    rec = [a for a in found if a.kind == "phase_residual"]
    assert len(rec) == 1
    return rec[0]


def test_scan_phase_flags_missing_n_averages():
    """Without n_averages the phase significance used 1e4 averages silently."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        known = _phase_residual(
            _station(phase_deg=4.0, summary={"results": {"compy": {"n_averages": 30}}})
        )
    sigma = np.degrees(np.sqrt(1 - 0.9**2) / (0.9 * np.sqrt(60)))
    assert abs(known.significance - 4.0 / sigma) < 1e-6
    assert "n_averages_assumed" not in known.evidence
    assert "unknown" not in known.summary

    with pytest.warns(UserWarning, match="n_averages"):
        assumed = _phase_residual(_station(phase_deg=4.0))
    assert abs(assumed.significance - 8.0) < 1e-6  # value kept: 4 deg / 0.5 deg floor
    assert assumed.evidence["n_averages_assumed"] is True
    assert "n_averages unknown" in assumed.summary


def _drifting_station(months):
    """Monthly band compliance drifting by exactly +1 % per calendar month."""
    monthly = {}
    for m in months:
        key = f"{2013 + (m - 1) // 12}-{(m - 1) % 12 + 1:02d}"
        monthly[key] = {
            "n": 100,
            "compliance": np.full(8, 1e-11) * (1 + 0.01 * (m - 1)),
        }
    return _station(monthly=monthly)


def test_scan_monthly_drift_uses_calendar_months():
    """A gap of missing months used to inflate the drift rate and its effect."""
    found, _ = an.scan_monthly(_drifting_station([1, 2, 3, 4, 9, 10, 11, 12, 13, 14]))
    drift = [a for a in found if a.kind == "monthly_drift"]
    assert len(drift) == 1
    assert "+1.00 %/month" in drift[0].summary
    assert abs(drift[0].effect_pct - 14.0) < 1e-6  # slope x calendar span

    found, _ = an.scan_monthly(_drifting_station(range(1, 13)))
    drift = [a for a in found if a.kind == "monthly_drift"]
    assert "+1.00 %/month" in drift[0].summary
    assert abs(drift[0].effect_pct - 12.0) < 1e-6  # consecutive months unchanged


def test_changepoint_index_refers_to_input_with_nans():
    """With NaN before the step, the index pointed into the finite subset."""
    rng = np.random.default_rng(4)
    t = T0 + np.arange(600) * 2100.0
    x = rng.normal(0, 0.01, 600) + np.where(np.arange(600) >= 300, 0.1, 0.0)
    x[[10, 20, 30]] = np.nan
    cps = an.changepoints(t, x)
    assert len(cps) == 1
    assert cps[0].time == t[300]
    assert cps[0].index == 300
