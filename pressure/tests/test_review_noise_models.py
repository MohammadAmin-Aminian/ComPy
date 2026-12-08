"""Screening and edge cases of the station and group pressure noise models."""

import warnings
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from obspy import UTCDateTime

from compy_pressure import group_noise_model as gnm
from compy_pressure import noise_model as noise
from compy_pressure.plot_network_ppsd import accumulate_histogram

DEAD_DB = -3077.0  # ObsPy's level for zero power


def ppsd_with_dropouts(n=40, dead=4, seed=0):
    periods = np.array([0.5, 1.0, 2.0, 10.0])
    start = UTCDateTime("2020-01-01")
    values = -40.0 + np.random.default_rng(seed).normal(0, 2, (n, 4))
    values[:dead] = DEAD_DB
    return SimpleNamespace(
        id="YV.RR52.00.BDH",
        special_handling="hydrophone",
        period_bin_centers=periods,
        period_bin_left_edges=periods / np.sqrt(2),
        period_bin_right_edges=periods * np.sqrt(2),
        period_xedges=np.array([0.35, 0.7, 1.4, 4.5, 14.0]),
        psd_values=values,
        times_processed=[start + 20 * i for i in range(n)],
        ppsd_length=10.0,
        db_bin_edges=np.arange(-250.0, 101.0),
    )


def approved_row(n=40):
    return {
        "Seed_id": "YV.RR52.00.BDH",
        "ppsd": {"units": "Pa^2/Hz"},
        "review_decision": {
            "approved_frequency_band_hz": [0.05, 3.0],
            "approved_time_range_utc": [
                "2020-01-01T00:00:00Z",
                str(UTCDateTime("2020-01-01") + 20 * n),
            ],
        },
    }


def test_constant_data_windows_do_not_enter_the_station_noise_model():
    """Constant-data windows at -3077 dB used to pin the low percentile."""
    ppsd = ppsd_with_dropouts()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        f, values, edges, _ = noise.selected_samples(ppsd, approved_row())
    assert values.min() > -250
    assert values.shape[0] == 36
    assert any("4 constant-data windows" in str(w.message) for w in caught)
    state = {}
    accumulate_histogram(state, f, values, edges)
    _, _, db, probability, coverage = noise.station_distribution([state])
    low, high = noise.quantile_curves(probability, db, coverage, (5, 95))
    order = np.argsort(1 / ppsd.period_bin_centers)
    clean = np.asarray(ppsd.psd_values)[4:][:, order]
    keep = np.isin(1 / ppsd.period_bin_centers[order], f)
    expected = np.percentile(clean[:, keep], 5, axis=0)
    np.testing.assert_allclose(low, expected, atol=1.0)
    assert len(db) < 100


def test_approved_range_of_only_constant_data_is_refused():
    """A range of only dead windows used to give a model at -3077 dB."""
    ppsd = ppsd_with_dropouts(n=10, dead=10)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with pytest.raises(ValueError, match="No fully"):
            noise.selected_samples(ppsd, approved_row(10))


def group_state(level, seed):
    f = np.array([0.1, 0.2, 0.4])
    edges = np.array([0.07, 0.14, 0.28, 0.56])
    values = level + np.random.default_rng(seed).normal(0, 1, (200, 3))
    s = {}
    accumulate_histogram(s, f, values, edges)
    return s


def group_results(n):
    f = np.array([0.1, 0.2, 0.4])
    return [
        {
            "Seed_id": f"XX.S{i}..BDH",
            "states": {"all": group_state(10 * i, i)},
            "medians": {"all": (f, np.full(3, 10.0 * i))},
        }
        for i in range(n)
    ]


def test_heatmap_with_too_few_stations_is_still_written(tmp_path):
    """With no group of three stations the heat map raised on an empty max()."""
    results = group_results(2)
    rows = pd.DataFrame({"Seed_id": [r["Seed_id"] for r in results]})
    models = gnm.build_models(results, rows, "all")
    assert models["all"].coverage.max() < gnm.MIN_STATIONS_PLOTTED
    gnm.plot_heatmaps(models, tmp_path / "heat.png", "test")
    assert (tmp_path / "heat.png").stat().st_size > 0


def test_depth_grouping_keeps_stations_with_unlisted_labels():
    """Depth labels not in the known order (or a missing depth) used to vanish."""
    results = group_results(3)
    rows = pd.DataFrame(
        {
            "Seed_id": [r["Seed_id"] for r in results],
            "depth_bin": ["2–3 km", "1-2 km", np.nan],
        }
    )
    models = gnm.build_models(results, rows, "depth_bin")
    assert sum(m.stations for m in models.values()) == 3
    assert list(models)[0] == "2–3 km"
    assert gnm.group_order("depth_bin", ["> 5 km", "< 1 km"]) == ["< 1 km", "> 5 km"]
