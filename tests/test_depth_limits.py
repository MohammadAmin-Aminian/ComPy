"""Tests of compy_pressure.atlas.depth_limits: linear-wave transfer, masks, statistics and combined limits.

Synthetic data only: an IG + swell surface elevation spectrum is sent down to known depths and back.
"""

import numpy as np
import pandas as pd
import pytest

from compy_pressure.atlas import depth_limits as dl
from compy_pressure.atlas import swell

RHO, G = 1025.0, 9.81
PERIODS = np.geomspace(2.0, 1000.0, 160)


def synthetic_surface_psd(periods_s, hs_m=2.0, tp_s=12.0, ig_m2_hz=1e-3):
    """Pierson-Moskowitz swell (Hs, Tp) plus a broad IG plateau with roll-offs, in m^2/Hz (synthetic)."""
    f = 1.0 / np.asarray(periods_s, float)
    fp = 1.0 / tp_s
    pm = (5.0 / 16.0) * hs_m**2 * fp**4 * f**-5 * np.exp(-1.25 * (fp / f) ** 4)
    ig = ig_m2_hz / (1 + (f / 0.03) ** 4) / (1 + (0.004 / f) ** 4)
    return pm + ig


# ------------------------------------------------------------------------------------------- wavenumber
def test_wavenumber_deep_water_limit():
    period, depth = 5.0, 5000.0  # k h >> 1
    k = swell.wavenumber(period, depth, G)
    assert k == pytest.approx((2 * np.pi / period) ** 2 / G, rel=1e-10)


def test_wavenumber_shallow_water_limit():
    period, depth = 600.0, 10.0  # k h << 1
    k = swell.wavenumber(period, depth, G)
    assert k == pytest.approx(
        (2 * np.pi / period) / np.sqrt(G * depth), rel=1e-4
    )  # next term (kh)^2/6 ~ 2e-5


def test_wavenumber_satisfies_dispersion_everywhere_vectorised():
    depth = np.array([5.0, 50.0, 500.0, 5000.0])[:, None]
    k = swell.wavenumber(PERIODS[None, :], depth, G)
    omega = 2 * np.pi / PERIODS[None, :]
    assert k.shape == (4, PERIODS.size)
    np.testing.assert_allclose(
        G * k * np.tanh(k * depth), np.broadcast_to(omega**2, k.shape), rtol=1e-12
    )


def test_log10_cosh_does_not_overflow():
    out = dl.log10_cosh_kh(2.0, 6000.0, G)  # k h ~ 6000: cosh overflows float64
    assert np.isfinite(out) and out > 1000


# ------------------------------------------------------------------------------------------- transfer
def test_transfer_shallow_limit_is_hydrostatic():
    """For k h -> 0 the seafloor pressure is rho g eta: S_p = (rho g)^2 S_eta."""
    s = dl.surface_to_seafloor(
        np.array([3000.0]), np.array([1.0]), 5.0, density=RHO, gravity=G
    )
    assert s[0] == pytest.approx((RHO * G) ** 2, rel=1e-4)


@pytest.mark.parametrize("depth", [50.0, 200.0, 1000.0, 4000.0])
def test_round_trip_surface_seafloor_surface_inside_valid_band(depth):
    eta = synthetic_surface_psd(PERIODS)
    p = dl.surface_to_seafloor(PERIODS, eta, depth, density=RHO, gravity=G)
    back = dl.seafloor_to_surface(
        PERIODS, p, depth, density=RHO, gravity=G, max_cosh=100.0
    )
    ok = np.isfinite(back)
    assert ok.any()
    np.testing.assert_allclose(back[ok], eta[ok], rtol=1e-10)
    # every masked bin is a bin where cosh(kh) exceeds the cap
    assert np.all(dl.log10_cosh_kh(PERIODS[~ok], depth, G) > 2.0)


def test_round_trip_through_site_estimate_with_floor_subtraction():
    depth = 200.0
    eta = synthetic_surface_psd(PERIODS)
    wave = dl.surface_to_seafloor(PERIODS, eta, depth, density=RHO, gravity=G)
    floor = np.full(PERIODS.shape, 1e-2)  # Pa^2/Hz
    level_db = dl.psd_to_db(wave + floor)
    cfg = dl.load_settings(validity={"subtract_floor": True})
    est = dl.site_surface_estimate(
        PERIODS, level_db, dl.psd_to_db(floor), depth, swell_detected=True, settings=cfg
    )
    ok = est.valid
    assert ok.sum() > 20
    np.testing.assert_allclose(est.elevation_psd_m2_hz[ok], eta[ok], rtol=1e-9)
    assert np.all(np.isnan(est.elevation_psd_m2_hz[~ok]))


def test_without_floor_subtraction_bias_is_bounded_by_the_snr_threshold():
    # the mask compares (waves + floor) with the floor, so the bound is -10 log10(1 - 10**(-snr/10)) = 0.46 dB
    bound = -10 * np.log10(1 - 10 ** (-dl.DEFAULTS["validity"]["snr_db"] / 10))
    assert bound == pytest.approx(0.4576, abs=1e-4)
    depth = 100.0
    eta = synthetic_surface_psd(PERIODS)
    wave = dl.surface_to_seafloor(PERIODS, eta, depth, density=RHO, gravity=G)
    floor = np.full(PERIODS.shape, 1e-1)
    est = dl.site_surface_estimate(PERIODS, dl.psd_to_db(wave + floor), dl.psd_to_db(floor), depth,
                                   swell_detected=True)  # fmt: skip
    ok = est.valid
    bias = dl.psd_to_db(est.elevation_psd_m2_hz[ok]) - dl.psd_to_db(eta[ok])
    assert np.all(bias >= -1e-9) and np.all(bias <= bound + 1e-9)
    # the bound is reached where the measured level is exactly snr_db above the floor
    t = np.array([100.0])
    w = dl.surface_to_seafloor(t, np.array([1.0]), depth, density=RHO, gravity=G)
    f = w / 9.0 * (1 - 1e-9)  # waves + floor = 10 x floor: just valid
    est = dl.site_surface_estimate(
        t, dl.psd_to_db(w + f), dl.psd_to_db(f), depth, swell_detected=False
    )
    assert est.valid[0]
    assert dl.psd_to_db(est.elevation_psd_m2_hz)[0] == pytest.approx(bound, abs=1e-6)


# ------------------------------------------------------------------------------------------- masks
def test_mask_low_snr():
    depth = 10.0  # shallow enough that cosh(kh) passes at every period of the bands
    level = np.full(PERIODS.shape, 5.0)
    floor = np.full(PERIODS.shape, 0.0)  # 5 dB above the floor < 10 dB
    m = dl.validity_mask(PERIODS, level, floor, depth, swell_detected=True)
    assert not m.valid.any()
    assert set(m.reason()[m.in_band]) == {"snr"}


def test_mask_cosh_explodes_in_deep_water():
    depth = 4000.0
    level = np.full(PERIODS.shape, 60.0)
    floor = np.full(PERIODS.shape, 0.0)
    m = dl.validity_mask(PERIODS, level, floor, depth, swell_detected=True)
    assert not m.valid[
        (PERIODS >= 8) & (PERIODS <= 30)
    ].any()  # swell cannot be brought up from 4 km
    assert m.valid[(PERIODS >= 150) & (PERIODS <= 300)].all()  # long IG can
    assert "cosh" in set(m.reason())


def test_swell_band_only_when_detected():
    level, floor = np.full(PERIODS.shape, 60.0), np.zeros(PERIODS.shape)
    yes = dl.validity_mask(PERIODS, level, floor, 30.0, swell_detected=True).valid
    no = dl.validity_mask(PERIODS, level, floor, 30.0, swell_detected=False).valid
    swell_band = (PERIODS >= 8) & (PERIODS < 30)
    assert yes[swell_band].any() and not no[swell_band].any()


def test_instrument_band_masks_hydrophone_rolloff():
    level, floor = np.full(PERIODS.shape, 60.0), np.zeros(PERIODS.shape)
    band = dl.instrument_band_s(
        brand="HTI hydrophone", sensor_type="Hydrophone", fs_hz=100.0
    )
    assert band[1] == 50.0
    m = dl.validity_mask(
        PERIODS, level, floor, 30.0, swell_detected=False, usable_band_s=band
    )
    assert not m.valid[PERIODS > 50.0].any()
    assert set(m.reason()[(PERIODS > 50) & (PERIODS <= 300)]) == {"instrument"}


def test_instrument_band_precedence_and_unknown():
    # channel's own f_lo_hz wins over the model default; Nyquist caps the short side
    lo, hi = dl.instrument_band_s(brand="Generic DPG", f_lo_hz=1 / 500.0, fs_hz=1.0)
    assert hi == pytest.approx(500.0) and lo == pytest.approx(2.5)
    assert dl.instrument_band_s(sensor_type="APG") == (0.0, np.inf)
    with pytest.raises(KeyError):
        dl.instrument_band_s(brand="mystery", sensor_type="Other")


def test_swell_flag_from_group_and_bump():
    t = pd.DataFrame(
        dict(
            spectrum_group=["swell peak", "deep notch", "2", None],
            swell_bump=[False, True, False, False],
        )
    )
    np.testing.assert_array_equal(dl.swell_detected(t), [True, True, False, False])


# ------------------------------------------------------------------------------------------- statistics
def _site_table(n=12, seed=1):
    rng = np.random.default_rng(seed)
    t = pd.DataFrame(dict(lat=rng.uniform(-60, 60, n), lon=rng.uniform(-180, 180, n),
                          type=rng.choice(["APG", "DPG"], n), record_days=rng.uniform(1, 300, n)))  # fmt: skip
    return dl.add_strata(t)


def test_statistics_counts_and_percentiles():
    t = _site_table()
    s = np.tile(np.geomspace(1e-4, 1e-2, len(t))[:, None], (1, 5))
    s[0, 2] = np.nan
    stats = dl.surface_statistics(np.arange(1.0, 6.0), s, t, strata=["all"])
    assert len(stats) == 5
    row = stats.iloc[2]
    assert row.n_sites == len(t) - 1
    assert row.record_days == pytest.approx(t.record_days.iloc[1:].sum())
    assert row.n_short == int((t.record_days.iloc[1:] < 7).sum())
    np.testing.assert_allclose(stats.p50_db.iloc[0], np.median(dl.psd_to_db(s[:, 0])))
    assert (
        stats.p5_db.iloc[0]
        < stats.p25_db.iloc[0]
        < stats.p50_db.iloc[0]
        < stats.p75_db.iloc[0]
        < stats.p95_db.iloc[0]
    )


def test_statistics_min_sites_and_short_records():
    t = _site_table(n=4)
    t["record_days"] = [2.0, 2.0, 2.0, 2.0]
    s = np.ones((4, 3))
    stats = dl.surface_statistics(
        np.arange(3.0),
        s,
        t,
        strata=["all"],
        settings=dl.load_settings(statistics={"min_sites": 5}),
    )
    assert stats.p50_db.isna().all() and stats.short_only.all()


def test_statistics_ignore_zero_psd():
    t = _site_table(n=5)
    s = np.ones((5, 1))
    s[0, 0] = 0.0  # -inf dB: not a value
    stats = dl.surface_statistics(np.array([1.0]), s, t, strata=["all"])
    assert stats.n_sites.iloc[0] == 4 and stats.p5_db.iloc[0] == pytest.approx(0.0)


def test_depth_class_stratum():
    t = dl.add_strata(pd.DataFrame(dict(lat=[45.0] * 4, lon=[-125.0] * 4, type=["DPG"] * 4,
                                        depth_m=[80.0, 499.0, 500.0, 4200.0], record_days=[30.0] * 4)))  # fmt: skip
    assert list(t.depth_class) == [
        "<500 m (shallow)",
        "<500 m (shallow)",
        "500-1000 m",
        ">1000 m (deep)",
    ]
    assert "depth_class" in dl.DEFAULTS["statistics"]["strata"]
    stats = dl.surface_statistics(np.array([100.0]), np.ones((4, 1)), t, strata=["depth_class"],
                                  settings=dl.load_settings(statistics={"min_sites": 1}))  # fmt: skip
    assert dict(zip(stats.value, stats.n_sites)) == {
        "<500 m (shallow)": 2,
        "500-1000 m": 1,
        ">1000 m (deep)": 1,
    }


def test_strata_columns():
    t = dl.add_strata(pd.DataFrame(dict(lat=[45.0, -45.0], lon=[-125.0, 150.0], type=["DPG", "APG"],
                                        season=["winter", "summer"])))  # fmt: skip
    assert list(t.hemisphere_season) == ["north winter", "south summer"]
    assert list(t.basin) == ["Pacific", "Pacific"]
    assert list(t.abs_latitude) == ["40-55", "40-55"]


# ------------------------------------------------------------------------------------------- limits
def test_combine_rules():
    w = np.array([1.0, 5.0, np.nan, np.nan])
    f = np.array([2.0, 2.0, 3.0, np.nan])
    lim, src = dl.combine(w, f, "max")
    np.testing.assert_array_equal(lim[:3], [2.0, 5.0, 3.0])
    assert np.isnan(lim[3]) and list(src) == ["floor", "wave", "floor", "none"]
    lim, _ = dl.combine(w, f, "sum")
    np.testing.assert_array_equal(lim[:3], [3.0, 7.0, 3.0])
    with pytest.raises(ValueError):
        dl.combine(w, f, "mean")


def test_depth_limits_fall_back_to_floor_and_decrease_with_depth():
    eta = synthetic_surface_psd(PERIODS)
    floor = np.full(PERIODS.shape, 1e-3)
    res = dl.depth_limits(PERIODS, eta, floor, [50, 500, 4000])
    lim = res["limit_pa2_hz"]
    assert lim.shape == (3, PERIODS.size)
    assert np.all(lim >= floor - 1e-15)
    assert np.all(
        np.diff(res["wave_pa2_hz"], axis=0) <= 1e-12
    )  # deeper is never louder for free waves
    assert (
        res["source"][2, PERIODS < 20] == "floor"
    ).all()  # short waves are gone at 4 km
    table = dl.limits_table(res)
    assert len(table) == 3 * PERIODS.size and set(table.rule) == {"max"}


def test_settings_reject_unknown_rule():
    with pytest.raises(ValueError):
        dl.load_settings(limits={"rule": "average"})


# ------------------------------------------------------------------------------------------- runner
def test_cli_synthetic_dry_run_and_run(tmp_path, capsys):
    from compy_pressure.atlas import depth_limits_cli as cli

    paths = cli.synthetic_inputs(tmp_path / "in", n_sites=25)
    cfg = dl.load_settings(inputs=paths)
    assert cli.run(cfg, tmp_path / "out", dry_run=True) == {}
    assert (
        "nothing written" in capsys.readouterr().out and not (tmp_path / "out").exists()
    )
    res = cli.run(cfg, tmp_path / "out", make_figures=False)
    assert (tmp_path / "out" / "limits.csv").exists() and (
        tmp_path / "out" / "surface_statistics.csv"
    ).exists()
    lim = res["limits"]
    assert set(lim.sensor_type) == {"APG", "DPG", "Hydrophone"} and set(
        lim.surface_percentile
    ) == {5, 50, 95}
    assert (lim.limit_db >= lim.floor_db - 1e-9).all()
    z = np.load(tmp_path / "out" / "site_surface.npz")
    assert z["elevation_psd_m2_hz"].shape == (25, z["periods_s"].size)
    # hydrophones never give a surface value beyond their usable band (default 30 s)
    hyd = res["summary"].type.eq("Hydrophone").to_numpy()
    p = z["periods_s"]
    assert not np.isfinite(z["elevation_psd_m2_hz"][hyd][:, p > 30.0]).any()


def test_cli_input_checks(tmp_path):
    from compy_pressure.atlas import depth_limits_cli as cli

    paths = cli.synthetic_inputs(tmp_path / "in", n_sites=5)
    with pytest.raises(ValueError, match="inputs.gauges_csv"):
        cli.read_inputs(dl.load_settings())
    g = pd.read_csv(paths["gauges_csv"])
    g.drop(columns="record_days").to_csv(paths["gauges_csv"], index=False)
    with pytest.raises(ValueError, match="record_days"):
        cli.read_inputs(dl.load_settings(inputs=paths))


# ------------------------------------------------------------------------------------------- 10 Dec 2026 additions
def _edge_case(decades):
    """Wave term finite up to 300 s (flat 40 dB), floor at 0 dB, on the test periods."""
    wave = np.where(PERIODS <= 300.0, 1e4, np.nan)[None, :]
    floor = np.ones((1, PERIODS.size))
    cfg = dl.load_settings(limits={"taper_decades": decades})
    gain_db = dl.elevation_to_pressure_db(PERIODS, 1.0, RHO, G)
    eta = wave / dl.db_to_psd(gain_db)  # surface elevation giving `wave` at 1 m
    return dl.depth_limits(PERIODS, eta, floor[0], [1.0], settings=cfg), cfg


def test_taper_is_smooth_and_ends_under_the_floor():
    res, cfg = _edge_case(0.25)
    p, w = PERIODS, dl.psd_to_db(res["wave_pa2_hz"][0])
    e = np.where(p <= 300.0)[0][-1]
    k = res["tapered"][0]
    assert k.any() and not k[: e + 1].any()
    x = np.log10(p[k] / p[e]) / 0.25
    assert x.max() <= 1.0 and np.isnan(w[(np.log10(p / p[e]) / 0.25) > 1]).all()
    # monotonic fall from the edge value towards floor - 20 dB, first step small (zero slope at the edge)
    seg = np.concatenate([[w[e]], w[k]])
    assert np.all(np.diff(seg) < 0)
    assert w[e] - w[k][0] < 0.05 * (w[e] - (0.0 - 20.0))
    expected = w[e] + 0.5 * (1 - np.cos(np.pi * x)) * (-20.0 - w[e])
    np.testing.assert_allclose(w[k], expected, atol=1e-9)
    # the limit (rule max) never jumps by more than the largest taper step
    lim = res["limit_db"][0]
    assert np.max(np.abs(np.diff(lim[e:]))) < 8.0


def test_untapered_option_keeps_the_hard_edge():
    res, _ = _edge_case(0)
    w = res["wave_pa2_hz"][0]
    assert not res["tapered"].any()
    assert np.isnan(w[PERIODS > 300.0]).all()
    lim = res["limit_db"][0]
    e = np.where(PERIODS <= 300.0)[0][-1]
    assert lim[e] - lim[e + 1] == pytest.approx(
        40.0
    )  # 40 dB wave -> 0 dB floor in one bin


def test_target_surface_depth_matched_and_pooled():
    rows = []
    for stratum, value, level in (("all", "all", 1.0), ("depth_class", "<500 m (shallow)", 10.0),
                                  ("depth_class", ">1000 m (deep)", 0.1)):  # fmt: skip
        for per in PERIODS[:4]:
            rows.append(
                dict(stratum=stratum, value=value, period_s=per, p50_m2_hz=level)
            )
    st = pd.DataFrame(rows)
    surf, used = dl.target_surface(
        st, [50, 500, 1000, 4000], 50, settings=dl.load_settings()
    )
    assert used == [
        "<500 m (shallow)",
        "<500 m (shallow)",
        ">1000 m (deep)",
        ">1000 m (deep)",
    ]
    np.testing.assert_array_equal(surf[:, 0], [10.0, 10.0, 0.1, 0.1])
    surf, used = dl.target_surface(
        st, [50, 4000], 50, settings=dl.load_settings(limits={"statistics": "pooled"})
    )
    assert used == ["all", "all"] and (surf == 1.0).all()
    # a class without rows falls back to the pooled curve, and says so
    cfg = dl.load_settings(limits={"depth_matched_classes": [[0.0, 1e9, "500-1000 m"]]})
    surf, used = dl.target_surface(st, [50], 50, settings=cfg)
    assert used == ["all"] and (surf == 1.0).all()
    with pytest.raises(ValueError):
        dl.target_surface(
            st, [50], 50, settings=dl.load_settings(limits={"statistics": "mixed"})
        )


def test_cli_excluded_gauges_leave_the_statistics(tmp_path):
    from compy_pressure.atlas import depth_limits_cli as cli

    paths = cli.synthetic_inputs(tmp_path / "in", n_sites=25)
    base = cli.run(dl.load_settings(inputs=paths), tmp_path / "a", make_figures=False)
    valid = base["summary"][base["summary"].n_valid > 0].gauge.tolist()
    drop = {valid[0]: "test", valid[1]: "test"}
    cfg = dl.load_settings(inputs=paths, statistics={"exclude_gauges": drop})
    res = cli.run(cfg, tmp_path / "b", make_figures=False)
    a = base["statistics"].query("stratum == 'all'").n_sites.to_numpy()
    b = res["statistics"].query("stratum == 'all'").n_sites.to_numpy()
    assert (b <= a).all() and (a - b).max() == 2
    assert set(res["summary"].query("excluded_reason != ''").gauge) == set(drop)
    with pytest.raises(ValueError, match="exclude_gauges"):
        cli.run(
            dl.load_settings(
                inputs=paths, statistics={"exclude_gauges": {"nope": "x"}}
            ),
            tmp_path / "c",
        )
