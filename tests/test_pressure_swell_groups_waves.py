"""Tests of compy_pressure.atlas.swell, groups and waves: swell-bump detection, spectrum groups and wave climate."""

import numpy as np
import pandas as pd
import pytest

from compy_pressure.atlas import groups, swell, waves

G = 9.81


# ---------------------------------------------------------------------------------------------------- swell
def _spectrum(bump_db=30.0, bump_period=15.0, base_db=10.0, slope_db_per_decade=8.0):
    """Smooth rising spectrum on a logarithmic period axis with an optional Gaussian bump (in log period)."""
    p = np.geomspace(1.0, 300.0, 120)
    y = base_db + slope_db_per_decade * np.log10(p)
    if bump_db:
        y = y + bump_db * np.exp(-0.5 * (np.log(p / bump_period) / 0.15) ** 2)
    return p, y


def test_swell_peak_is_found_at_the_bump():
    p, y = _spectrum()
    peak = swell.find_swell_peak(p, y)
    assert peak is not None and peak.found
    assert abs(np.log(peak.period_s / 15.0)) < 0.05
    assert peak.prominence_db > 20
    assert peak.is_bump()


def test_no_peak_on_a_rising_spectrum():
    p, y = _spectrum(bump_db=0.0)
    peak = swell.find_swell_peak(p, y)
    assert peak is not None and not peak.found
    assert peak.prominence_db == 0.0 and np.isnan(peak.period_s)
    assert not peak.is_bump()


def test_bump_needs_prominence_and_level():
    p, y = _spectrum(bump_db=6.0, base_db=-30.0)  # a peak of about 6 dB at a low level
    peak = swell.find_swell_peak(p, y)
    assert peak.found and peak.prominence_db >= 3 and peak.level_db < 20
    assert not peak.is_bump()
    assert peak.is_bump(min_level_db=-100.0)
    p, y = _spectrum(
        bump_db=2.0, base_db=40.0, slope_db_per_decade=0.0
    )  # a small ripple at a high level
    peak = swell.find_swell_peak(p, y)
    assert peak.found and peak.level_db > 20 and peak.prominence_db < 3
    assert not peak.is_bump()


def test_peak_outside_the_window_is_ignored():
    p, y = _spectrum(bump_db=30.0, bump_period=3.0)
    peak = swell.find_swell_peak(p, y)
    assert not peak.found


def test_too_little_data_gives_none():
    p, y = _spectrum()
    y = y.copy()
    y[(p > 5) & (p < 60)] = np.nan
    assert swell.find_swell_peak(p, y) is None


def test_swell_peak_validates_input():
    p, y = _spectrum()
    with pytest.raises(ValueError):
        swell.find_swell_peak(p[::-1], y)
    with pytest.raises(ValueError):
        swell.find_swell_peak(p, y[:-1])
    with pytest.raises(ValueError):
        swell.find_swell_peak(p, y, window_s=(30.0, 8.0))


def test_table_and_counts_by_depth():
    p, bump = _spectrum()
    _, flat = _spectrum(bump_db=0.0)
    empty = bump.copy()
    empty[:] = np.nan
    table = swell.swell_bump_table(
        p, np.vstack([bump, bump, flat, empty]), depth_m=[60.0, 150.0, 500.0, 700.0]
    )
    assert list(table.has_data) == [True, True, True, False]
    assert list(table.bump) == [True, True, False, False]
    counts = swell.bump_counts_by_depth(table, [0, 100, 300, 1000])
    assert list(counts.gauges) == [1, 1, 1] and list(counts.bumps) == [1, 1, 0]
    assert np.isnan(counts.median_period_s.iloc[2])
    with pytest.raises(ValueError):
        swell.swell_bump_table(p, np.vstack([bump, flat]), depth_m=[1.0])
    with pytest.raises(ValueError):
        swell.bump_counts_by_depth(table.drop(columns="depth_m"), [0, 1])


def _loss_reference(period_s, depth_m):
    """Independent solution of the dispersion relation by fixed-point iteration, then 20 log10 cosh(kh)."""
    omega = 2 * np.pi / period_s
    k = omega**2 / G
    for _ in range(2000):
        k = omega**2 / (G * np.tanh(k * depth_m))
    return 20 * np.log10(np.cosh(k * depth_m))


@pytest.mark.parametrize(
    "period_s,depth_m", [(15.0, 100.0), (18.0, 236.0), (10.0, 50.0), (25.0, 300.0)]
)
def test_bottom_loss_matches_an_independent_solution(period_s, depth_m):
    assert swell.bottom_pressure_loss_db(period_s, depth_m) == pytest.approx(
        _loss_reference(period_s, depth_m), abs=1e-6
    )


def test_bottom_loss_limits():
    # deep water: cosh(kh) -> exp(kh) / 2, k = omega**2 / g
    period, depth = 10.0, 2000.0
    k = (2 * np.pi / period) ** 2 / G
    assert swell.bottom_pressure_loss_db(period, depth) == pytest.approx(
        20 / np.log(10) * k * depth - 20 * np.log10(2), abs=1e-6
    )
    # shallow water: kh -> omega * sqrt(h / g), cosh(kh) - 1 -> (kh)**2 / 2, so the loss is 20 log10(e) * omega**2 h / (2 g)
    omega = 2 * np.pi / 100.0
    assert swell.bottom_pressure_loss_db(100.0, 1.0) == pytest.approx(
        20 / np.log(10) * omega**2 * 1.0 / (2 * G), rel=1e-3
    )
    # a short wave in deep water must not overflow
    assert np.isfinite(swell.bottom_pressure_loss_db(3.0, 6000.0))


def test_bottom_loss_orders_and_shapes():
    depth = np.array([50.0, 100.0, 200.0, 400.0])
    short, long = (
        swell.bottom_pressure_loss_db(15.0, depth),
        swell.bottom_pressure_loss_db(18.0, depth),
    )
    assert short.shape == depth.shape and np.all(np.diff(short) > 0)
    assert np.all(short > long)  # longer waves reach deeper
    assert isinstance(swell.bottom_pressure_loss_db(15.0, 100.0), float)
    # fall between two depths used in the pressure-noise report (15 s and 18 s waves, 67 m to 236 m)
    assert swell.bottom_pressure_loss_db(15.0, 236.0) - swell.bottom_pressure_loss_db(
        15.0, 67.0
    ) == pytest.approx(24.27, abs=0.01)
    assert swell.bottom_pressure_loss_db(18.0, 236.0) - swell.bottom_pressure_loss_db(
        18.0, 67.0
    ) == pytest.approx(15.44, abs=0.01)
    for bad in (0.0, -5.0, np.nan):
        with pytest.raises(ValueError):
            swell.bottom_pressure_loss_db(bad, 100.0)
        with pytest.raises(ValueError):
            swell.bottom_pressure_loss_db(15.0, bad)


# ---------------------------------------------------------------------------------------------------- groups
PERIODS = np.geomspace(1.5, 60.0, 90)


def _group_spectra(n_per_group=20, seed=0):
    """Three families of spectra with different mean levels in the bands A (3-10 s), B (10-20 s) and C (20-28 s)."""
    rng = np.random.default_rng(seed)
    levels = {
        0: (20.0, 55.0, 45.0),
        1: (25.0, 5.0, 0.0),
        2: (30.0, -5.0, -20.0),
    }  # level of A, B, C
    spectra, labels = [], []
    for g_, (a, b, c) in levels.items():
        for _ in range(n_per_group):
            y = np.interp(
                np.log(PERIODS), np.log([1.5, 3, 10, 20, 28, 60]), [a, a, b, c, c, c]
            )
            spectra.append(
                y + rng.normal(0, 0.3, y.size) + rng.normal(0, 2.0)
            )  # noise and a gain offset
            labels.append(g_)
    return np.array(spectra), np.array(labels)


def test_features_are_differences_of_band_means():
    y = np.where(PERIODS < 10, 30.0, np.where(PERIODS < 20, 20.0, 5.0))
    f = groups.level_difference_features(PERIODS, y)
    mask = {
        b: (PERIODS >= lo) & (PERIODS <= hi)
        for b, (lo, hi) in groups.DEFAULT_BANDS_S.items()
    }
    expected = [
        y[mask["A"]].mean() - y[mask["B"]].mean(),
        y[mask["B"]].mean() - y[mask["C"]].mean(),
    ]
    assert f.shape == (1, 2) and f[0] == pytest.approx(expected)


def test_features_ignore_a_gain_offset_and_need_usable_bands():
    spectra, _ = _group_spectra(5)
    f = groups.level_difference_features(PERIODS, spectra)
    shifted = groups.level_difference_features(PERIODS, spectra + 7.5)
    assert np.allclose(f, shifted)  # the gain cancels
    cut = spectra.copy()
    cut[0, PERIODS > 12] = np.nan  # band C unusable
    assert np.isnan(groups.level_difference_features(PERIODS, cut)[0]).all()
    cut = spectra.copy()
    cut[0, (PERIODS > 3) & (PERIODS < 3.3)] = (
        np.nan
    )  # a small hole in band A, more than 80 % still usable
    assert np.isfinite(groups.level_difference_features(PERIODS, cut)[0]).all()


def test_band_mean_level_validates_input():
    with pytest.raises(ValueError):
        groups.band_mean_level(PERIODS, PERIODS[:-1], (3, 10))
    with pytest.raises(ValueError):
        groups.band_mean_level(PERIODS, PERIODS, (3, 10), min_fraction=0.0)
    assert np.isnan(groups.band_mean_level(PERIODS, PERIODS, (100, 200)))


def test_standardise():
    x = np.random.default_rng(1).normal([10, -5], [4, 0.5], (50, 2))
    z, mean, std = groups.standardise(x)
    assert np.allclose(z.mean(axis=0), 0, atol=1e-12) and np.allclose(z.std(axis=0), 1)
    assert np.allclose(z * std + mean, x)
    with pytest.raises(ValueError):
        groups.standardise(np.column_stack([np.ones(5), np.arange(5.0)]))
    with pytest.raises(ValueError):
        groups.standardise(np.array([[np.nan, 1.0], [2.0, 3.0]]))


def test_order_groups_by_depth():
    labels = np.array([5, 5, 2, 2, 9, 9])
    depth = np.array([4000.0, 4200.0, 100.0, 150.0, 1500.0, 2000.0])
    assert list(groups.order_groups_by_depth(labels, depth)) == [2, 2, 0, 0, 1, 1]


def test_kmeans_recovers_the_three_families():
    pytest.importorskip("sklearn")
    spectra, truth = _group_spectra()
    z, _, _ = groups.standardise(groups.level_difference_features(PERIODS, spectra))
    depth = np.where(truth == 0, 100.0, np.where(truth == 1, 2000.0, 4500.0))
    labels = groups.kmeans_groups(z, 3, depth_m=depth)
    assert np.array_equal(labels, truth)  # exact, with the groups numbered by depth
    assert np.array_equal(
        groups.kmeans_groups(z, 3, depth_m=depth), labels
    )  # deterministic
    assert groups.adjusted_rand_index(labels, truth) == pytest.approx(1.0)
    with pytest.raises(ValueError):
        groups.kmeans_groups(z[:2], 3)


def test_stability_and_leave_one_network_out():
    pytest.importorskip("sklearn")
    spectra, truth = _group_spectra()
    z, _, _ = groups.standardise(groups.level_difference_features(PERIODS, spectra))
    networks = np.array(list("ABCD") * 15)
    assert groups.bootstrap_stability(z, 3, n_boot=20, seed=3) > 0.95
    lono = groups.leave_one_network_out_stability(z, 3, networks)
    assert lono.shape == (4,) and lono.min() > 0.95
    assert (
        groups.leave_one_network_out_stability(z, 3, networks, min_gauges=100).size == 0
    )
    with pytest.raises(ValueError):
        groups.leave_one_network_out_stability(z, 3, networks[:-1])


def test_quantiles_from_histogram():
    edges = np.arange(0.0, 101.0, 10.0)  # ten bins of 10 dB
    counts = np.tile(
        np.full(10, 5.0), (3, 1)
    )  # uniform: 50 windows at each of three periods
    q = groups.quantiles_from_histogram(
        counts, edges, [0.1, 0.5, 0.9], valid=[True, True, False], min_count=28
    )
    assert np.allclose(q[0], [10.0, 50.0, 90.0]) and np.allclose(q[1], q[0])
    assert np.isnan(q[2]).all()  # not valid
    few = groups.quantiles_from_histogram(counts / 5, edges, [0.5], min_count=28)
    assert np.isnan(few).all()  # 10 windows only
    with pytest.raises(ValueError):
        groups.quantiles_from_histogram(counts, edges[:-1], [0.5])
    with pytest.raises(ValueError):
        groups.quantiles_from_histogram(counts, edges, [0.0, 0.5])


def test_remove_level_offset_cancels_a_gain():
    rng = np.random.default_rng(2)
    q = np.sort(rng.normal(0, 5, (12, 19)), axis=1) + np.arange(12)[:, None]
    assert np.allclose(
        groups.remove_level_offset(q), groups.remove_level_offset(q + 13.0)
    )


def _quantile_cube(n_per_group=8):
    rng = np.random.default_rng(3)
    q = np.linspace(-6, 6, 19)
    cubes = []
    for shift in (
        0.0,
        15.0,
        40.0,
    ):  # three families that differ in the spread of levels
        for _ in range(n_per_group):
            width = 1.0 + shift / 10.0
            cube = np.tile(q * width, (10, 1)) + rng.normal(0, 0.1, (10, 19))
            cubes.append(groups.remove_level_offset(cube))
    return np.array(cubes)


def test_wasserstein_distance_matrix():
    cube = _quantile_cube(4)
    d = groups.wasserstein_distance_matrix(cube)
    assert np.allclose(d, d.T) and np.allclose(np.diag(d), 0)
    shifted = np.stack([cube[0], cube[0] + 2.5])
    assert groups.wasserstein_distance_matrix(shifted)[0, 1] == pytest.approx(2.5)
    cube[1, :, :] = np.nan
    with pytest.raises(ValueError):
        groups.wasserstein_distance_matrix(cube)
    with pytest.raises(ValueError):
        groups.wasserstein_distance_matrix(cube[0])


def test_kmedoids_recovers_the_families_and_is_deterministic():
    cube = _quantile_cube()
    d = groups.wasserstein_distance_matrix(cube)
    medoids, labels = groups.kmedoids(d, 3)
    truth = np.repeat([0, 1, 2], 8)
    assert len(set(zip(truth, labels))) == 3  # one label per family
    assert len(set(labels[medoids])) == 3  # one medoid in each group
    again = groups.kmedoids(d, 3)
    assert np.array_equal(medoids, again[0]) and np.array_equal(labels, again[1])
    with pytest.raises(ValueError):
        groups.kmedoids(d[:, :-1], 3)


def test_select_number_of_groups_and_alternative_partitions():
    pytest.importorskip("sklearn")
    spectra, truth = _group_spectra(15)
    z, _, _ = groups.standardise(groups.level_difference_features(PERIODS, spectra))
    networks = np.array(list("ABCDE") * 9)
    d = groups.wasserstein_distance_matrix(
        np.stack([_gauge_quantiles(s) for s in spectra])
    )
    table = groups.select_number_of_groups(z, networks, ks=(2, 3), distance=d)
    assert [r["k"] for r in table] == [2, 3]
    row = table[1]
    assert set(row) == {
        "k",
        "silhouette",
        "boot",
        "lono_median",
        "lono_min",
        "silhouette2",
        "boot2",
        "agree",
    }
    assert row["silhouette"] > 0.5 and row["boot"] > 0.9 and row["lono_min"] > 0.9
    assert row["agree"] > 0.9
    assert "silhouette2" not in groups.select_number_of_groups(z, networks, ks=(3,))[0]
    other = groups.alternative_partitions(z, truth, hdbscan_sizes=(5,))
    assert other["ward"] > 0.9 and other["gaussian_mixture"] > 0.9
    assert other["hdbscan"][0]["min_size"] == 5 and other["hdbscan"][0]["groups"] >= 2


def _gauge_quantiles(spectrum):
    """Level quantiles of a gauge from a synthetic spread around its spectrum (a stand-in for the window levels)."""
    p = PERIODS[(PERIODS >= 3) & (PERIODS <= 28)]
    base = np.interp(np.log(p), np.log(PERIODS), spectrum)
    spread = np.linspace(-1, 1, 19) * 4.0
    return groups.remove_level_offset(base[:, None] + spread[None, :])


def test_predict_group_from_variable():
    pytest.importorskip("sklearn")
    rng = np.random.default_rng(4)
    truth = np.repeat([0, 1, 2], 30)
    networks = np.tile(np.arange(6), 15)
    informative = truth * 10.0 + rng.normal(0, 1, truth.size)
    result = groups.predict_group_from_variable(informative, truth, networks)
    assert result["n"] == truth.size and result["share"] > 0.9
    noise = groups.predict_group_from_variable(
        rng.normal(size=truth.size), truth, networks
    )
    assert noise["share"] < 0.6
    with_nan = informative.copy()
    with_nan[:5] = np.nan
    assert (
        groups.predict_group_from_variable(with_nan, truth, networks)["n"]
        == truth.size - 5
    )
    with pytest.raises(ValueError):
        groups.predict_group_from_variable(informative, truth, np.zeros(truth.size))
    with pytest.raises(ValueError):
        groups.predict_group_from_variable(informative, truth[:-1], networks)


# ---------------------------------------------------------------------------------------------------- waves
def _haversine_km(lat1, lon1, lat2, lon2):
    la1, la2, dlon = np.radians(lat1), np.radians(lat2), np.radians(lon2 - lon1)
    a = np.sin((la2 - la1) / 2) ** 2 + np.cos(la1) * np.cos(la2) * np.sin(dlon / 2) ** 2
    return 2 * waves.EARTH_RADIUS_KM * np.arcsin(np.sqrt(a))


def test_nearest_sea_cell():
    glat = np.arange(40.0, 45.0, 0.5)
    glon = np.arange(-130.0, -125.0, 0.5)
    sea = np.ones((glat.size, glon.size), dtype=bool)
    sea[:, -3:] = False  # land in the east
    lat = np.array([42.01, 42.0])
    lon = np.array([-126.1, -129.76])
    i, j, dist = waves.nearest_sea_cell(lat, lon, glat, glon, sea)
    assert sea[i, j].all()
    assert (glat[i[0]], glon[j[0]]) == (
        42.0,
        -127.0,
    )  # the nearest sea column to a point over land
    assert (glat[i[1]], glon[j[1]]) == (
        42.0,
        -130.0,
    )  # 0.24 degrees from -130.0, 0.26 from -129.5
    ref = _haversine_km(lat, lon, glat[i], glon[j])
    assert np.allclose(dist, ref, rtol=1e-6)
    with pytest.raises(ValueError):
        waves.nearest_sea_cell(lat, lon, glat, glon, sea[:, :-1])
    with pytest.raises(ValueError):
        waves.nearest_sea_cell(lat, lon, glat, glon, np.zeros_like(sea))


def test_record_mean_window_and_minimum_length():
    t = np.datetime64("2018-01-01T00:00") + np.arange(0, 3 * 240, 3).astype(
        "timedelta64[h]"
    )  # 240 steps, 30 days
    y = np.arange(t.size, dtype=float)
    start, end = np.datetime64("2018-01-05T00:00"), np.datetime64("2018-01-20T00:00")
    inside = (t >= start) & (t <= end)
    assert inside.sum() == 121  # both ends included
    assert waves.record_mean(t, y, start, end) == pytest.approx(y[inside].mean())
    assert np.isnan(
        waves.record_mean(t, y, start, np.datetime64("2018-01-12T00:00"), min_steps=80)
    )  # a week only
    y2 = y.copy()
    y2[inside] = np.nan
    assert np.isnan(waves.record_mean(t, y2, start, end))  # no finite value
    y3 = y.copy()
    y3[np.flatnonzero(inside)[::2]] = np.nan  # every second step missing
    assert np.isfinite(waves.record_mean(t, y3, start, end))
    with pytest.raises(ValueError):
        waves.record_mean(t, y, end, start)
    with pytest.raises(ValueError):
        waves.record_mean(t, y[:-1], start, end)


def test_wave_period_classes_are_terciles():
    values = np.r_[np.arange(1.0, 10.0), np.nan]
    classes, limits = waves.wave_period_classes(values)
    assert limits == pytest.approx([1 + 8 / 3, 1 + 16 / 3])
    assert list(classes[:9]) == ["short"] * 3 + ["medium"] * 3 + ["long"] * 3
    assert classes[9] is None
    on_limit, _ = waves.wave_period_classes(
        np.array([1.0, 2.0, 3.0]), quantiles=(0.5,), labels=("low", "high")
    )
    assert list(on_limit) == [
        "low",
        "high",
        "high",
    ]  # a value equal to a limit goes to the class above
    with pytest.raises(ValueError):
        waves.wave_period_classes(values, labels=("a", "b"))
    with pytest.raises(ValueError):
        waves.wave_period_classes(np.array([1.0, np.nan]))


def test_bump_counts_on_a_minimal_table():
    table = pd.DataFrame(
        {
            "depth_m": [10.0],
            "has_data": [True],
            "bump": [True],
            "period_s": [15.0],
            "level_db": [50.0],
        }
    )
    assert swell.bump_counts_by_depth(table, [0, 100]).gauges.iloc[0] == 1
