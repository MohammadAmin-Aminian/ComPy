"""Tests of compy_pressure.atlas.depth_limits_formulas: explicit wavenumber, Peterson tables and the limit formulas.

Synthetic data only. The real coefficient tables are made by ``compy-pressure-depth-limits formulas --config ...``.
"""

import json

import numpy as np
import pandas as pd
import pytest

from compy_pressure.atlas import depth_limits as dl
from compy_pressure.atlas import depth_limits_formulas as dlf
from compy_pressure.atlas import swell
from compy_pressure.atlas.depth_limits_cli import synthetic_surface_psd

RHO, G = 1025.0, 9.81
PERIODS = np.geomspace(0.5, 1000.0, 140)


@pytest.fixture(scope="module")
def synthetic_run(tmp_path_factory):
    """The whole chain on synthetic inputs (no figures), shared by several tests."""
    out = tmp_path_factory.mktemp("formulas")
    return dlf.run_synthetic(out, make_figures=False), out


# ------------------------------------------------------------------------------------------- explicit wavenumber
def test_explicit_wavenumber_deep_and_shallow_limits():
    for method in ("guo2002", "eckart1952"):
        k_deep = dlf.wavenumber_explicit(5.0, 5000.0, G, method)
        assert k_deep == pytest.approx((2 * np.pi / 5.0) ** 2 / G, rel=1e-12)
        k_shallow = dlf.wavenumber_explicit(2000.0, 10.0, G, method)
        assert k_shallow == pytest.approx(
            2 * np.pi / 2000.0 / np.sqrt(G * 10.0), rel=1e-4
        )


def test_explicit_wavenumber_against_newton_solution():
    """Largest errors over 0.5-2000 s and 1-11000 m: Guo 0.79 % in k (0.12 dB), Eckart 4.98 % (0.40 dB)."""
    check, grids = dlf.wavenumber_check(
        np.geomspace(0.5, 2000.0, 300), np.linspace(1.0, 11000.0, 300), gravity=G
    )
    guo, eck = check["guo2002"], check["eckart1952"]
    assert guo["max_rel_error_percent"] < 0.80
    assert guo["max_transfer_error_db"] < 0.125
    assert eck["max_rel_error_percent"] < 5.0
    assert eck["max_transfer_error_db"] < 0.41
    assert (
        0.2 < guo["at_kh"] < 1.0
    )  # the error of Guo's formula peaks in intermediate water
    # the error depends on x = omega sqrt(h / g) only: a fine scan of x gives the same maximum
    x = np.geomspace(1e-3, 30, 20001)
    period = 2 * np.pi / x  # with h = g, x = omega
    rel = (
        dlf.wavenumber_explicit(period, G, G, "guo2002")
        / swell.wavenumber(period, G, G)
        - 1
    )
    assert 100 * np.max(np.abs(rel)) == pytest.approx(
        guo["max_rel_error_percent"], abs=0.01
    )


def test_wavenumber_exact_option_is_newton():
    k = dlf.wavenumber(PERIODS, 3000.0, G, "exact")
    np.testing.assert_allclose(k, swell.wavenumber(PERIODS, 3000.0, G), rtol=0)


def test_log10_cosh_does_not_overflow():
    assert dlf.log10_cosh(2000.0) == pytest.approx(
        (2000.0 - np.log(2.0)) / np.log(10.0)
    )
    assert dlf.log10_cosh(0.0) == 0.0


# ------------------------------------------------------------------------------------------- round trips
@pytest.mark.parametrize("depth", [50.0, 250.0, 1000.0, 4000.0])
def test_round_trip_surface_to_depth_to_surface(depth):
    """S_eta -> S_p(h) with Guo's k -> S_eta with the Newton k: error within Guo's transfer error (<= 0.12 dB)."""
    eta = synthetic_surface_psd(PERIODS)
    down_db = dl.psd_to_db(eta) + dlf.transfer_db(
        PERIODS, depth, density=RHO, gravity=G, method="guo2002"
    )
    up = dl.seafloor_to_surface(
        PERIODS, dl.db_to_psd(down_db), depth, density=RHO, gravity=G, max_cosh=100.0
    )
    ok = np.isfinite(up)
    assert ok.sum() > 20
    assert np.max(np.abs(dl.psd_to_db(up[ok]) - dl.psd_to_db(eta[ok]))) < 0.125
    # the same wavenumber both ways: exact to rounding
    down = dl.surface_to_seafloor(PERIODS, eta, depth, density=RHO, gravity=G)
    back = dl.seafloor_to_surface(
        PERIODS, down, depth, density=RHO, gravity=G, max_cosh=100.0
    )
    np.testing.assert_allclose(back[ok], eta[ok], rtol=1e-9)


def test_round_trip_through_the_tables():
    """Gauges at many depths see one surface spectrum: the tabulated S_eta and the wave term at any depth recover it."""
    cfg = dlf.load_settings(formulas={"min_sites": 5})
    p = np.geomspace(1.0, 500.0, 90)
    eta_true = synthetic_surface_psd(p)
    depth = np.geomspace(60.0, 5000.0, 40)
    floor = dl.psd_to_db(1e-6 * np.ones_like(p))  # far below the waves: no floor bias
    est = [dl.site_surface_estimate(p, dl.psd_to_db(dl.surface_to_seafloor(p, eta_true, h, density=RHO, gravity=G)),
                                    floor, h, swell_detected=True, settings=cfg) for h in depth]  # fmt: skip
    eta = np.vstack([e.elevation_psd_m2_hz for e in est])
    gauges = pd.DataFrame(dict(gauge=[f"G{i}" for i in range(depth.size)], depth_m=depth, type="APG",
                               record_days=30.0, lat=0.0, lon=0.0))  # fmt: skip
    levels = np.full((depth.size, p.size), 20.0)
    static = pd.DataFrame({"period_s": p})
    for label in ("shallow <500 m", "deep >1000 m"):
        for q in (5, 50, 95):
            static[f"{label} p{q}"] = 10.0 + q / 10 - 5 * np.log10(p)
    formulas, curves = dlf.build_formulas(
        p, eta, gauges, levels, levels + 5, static, cfg
    )
    tol = cfg["formulas"]["fit"]["tolerance_db"]
    for kind in dlf.KINDS:
        got = formulas.surface_db(p, kind)
        ok = np.isfinite(got)
        assert ok.sum() > 40
        assert np.max(np.abs(got[ok] - dl.psd_to_db(eta_true[ok]))) <= tol + 1e-9
        for h in (100.0, 2000.0):
            wave = formulas.wave_db(p, h, kind)
            truth = dl.psd_to_db(
                dl.surface_to_seafloor(p, eta_true, h, density=RHO, gravity=G)
            )
            m = np.isfinite(wave)
            assert np.max(np.abs(wave[m] - truth[m])) <= tol + 0.125


# ------------------------------------------------------------------------------------------- Peterson fit
def test_round_sig():
    assert dlf._round_sig(0.020975, 3, "floor") == 0.0209
    assert dlf._round_sig(1260.56, 3, "ceil") == 1270.0
    assert dlf._round_sig(13.927, 3) == 13.9
    assert dlf._round_sig(300.0, 3, "ceil") == 300.0


def test_fit_recovers_a_piecewise_line():
    T = np.geomspace(0.1, 300.0, 120)
    x = np.log10(T)
    y = np.interp(x, np.log10([0.1, 2.0, 20.0, 300.0]), [-30.0, 10.0, -20.0, 40.0])
    f = dlf.fit_peterson(T, y, 0.3)
    assert f.segments <= 4
    assert f.max_misfit_db <= 0.3
    edges = np.r_[f.rows.T_start_s.to_numpy(), f.rows.T_end_s.to_numpy()[-1]]
    for knot in (2.0, 20.0):
        assert (
            np.min(np.abs(np.log10(edges) - np.log10(knot))) < 0.06
        )  # within one or two samples


def test_fit_tolerance_and_noise():
    rng = np.random.default_rng(3)
    T = np.geomspace(0.05, 300.0, 128)
    y = 20 * np.sin(np.log10(T) * 2.0) + rng.normal(0, 0.3, T.size)
    for tol in (2.0, 1.0):
        f = dlf.fit_peterson(T, y, tol)
        assert f.max_misfit_db <= tol
    assert dlf.fit_peterson(T, y, 2.0).segments <= dlf.fit_peterson(T, y, 1.0).segments


def test_fit_follows_a_step_between_two_samples():
    """A step of a percentile curve (a group of gauges leaving the population) carries little squared misfit; the
    table must still be within the tolerance there, with few bands (seen in the real shallow 5 % curve at 43-47 s)."""
    rng = np.random.default_rng(11)
    T = np.geomspace(0.02, 450.0, 116)
    x = np.log10(T)
    y = np.interp(x, np.log10([0.02, 0.2, 5.0, 450.0]), [-40.0, -55.0, 20.0, 45.0])
    y = y + rng.normal(0, 0.3, T.size)
    y[T > 45.0] += 7.0  # 7 dB step between two samples
    f = dlf.fit_peterson(T, y, 1.5)
    assert f.max_misfit_db <= 1.5
    assert f.segments <= 10


def test_coefficients_reproduce_the_fitted_curves(synthetic_run, tmp_path):
    """Every table, evaluated from its rounded coefficients (also after a CSV/JSON round trip), stays within the
    tolerance of the curve it was fitted to, at every finite point."""
    res, out = synthetic_run
    formulas, curves = res["formulas"], res["curves"]
    tol = formulas.parameters["fit"]["tolerance_db"]
    p = curves["periods_s"]
    reread = dlf.LimitFormulas.from_files(out)
    for key, item in curves["fits"].items():
        y = item["curve"]
        rows = formulas.rows(item["set"], item["kind"], item["term"])
        if item["term"] == "surface":
            rows = rows[rows.depth_min_m == 0.0]
        fitted = dlf.evaluate_peterson(rows, p)
        ok = np.isfinite(y)
        assert np.all(np.isfinite(fitted[ok])), key
        assert np.max(np.abs(fitted[ok] - y[ok])) <= tol + 1e-9, key
        assert np.all(np.isnan(fitted[~ok])), key  # no extrapolation into NaN periods
        rows2 = reread.rows(item["set"], item["kind"], item["term"])
        if item["term"] == "surface":
            rows2 = rows2[rows2.depth_min_m == 0.0]
        np.testing.assert_allclose(
            dlf.evaluate_peterson(rows2, p), fitted, atol=1e-9, equal_nan=True
        )
    for set_name in ("deep", "shallow"):
        for kind in dlf.KINDS:
            got = dlf.pressure_noise_limits(
                p, kind=kind, set=set_name, coefficients=out
            )
            np.testing.assert_allclose(
                got, formulas.static(p, set_name, kind), equal_nan=True
            )


def test_tables_are_continuous_and_ordered(synthetic_run):
    res, _ = synthetic_run
    c = res["formulas"].coefficients
    for (s, k, t, dmin), g in c.groupby(["set", "kind", "term", "depth_min_m"]):
        g = g.sort_values("T_start_s")
        assert np.all(g.T_end_s.to_numpy() > g.T_start_s.to_numpy())
        same = np.isclose(g.T_start_s.to_numpy()[1:], g.T_end_s.to_numpy()[:-1])
        x = np.log10(g.T_start_s.to_numpy()[1:][same])
        left = g.A.to_numpy()[:-1][same] + g.B.to_numpy()[:-1][same] * x
        right = g.A.to_numpy()[1:][same] + g.B.to_numpy()[1:][same] * x
        assert np.max(np.abs(left - right), initial=0) < 0.05, (
            s,
            k,
            t,
        )  # rounding of A and B only


# ------------------------------------------------------------------------------------------- NaN handling
def test_fit_does_not_bridge_nan_gaps_and_drops_short_runs():
    T = np.geomspace(1.0, 1000.0, 60)
    y = 40 - 10 * np.log10(T)
    y[20:30] = np.nan
    y[45] = np.nan
    y[47:] = np.nan
    y[50] = 12.0  # isolated point: dropped
    f = dlf.fit_peterson(T, y, 0.5, min_points=3)
    assert (
        f.rows.run.nunique() == 2
    )  # runs 0-19 and 30-44; the single points 46 and 50 are dropped
    assert f.dropped_periods_s == [pytest.approx(T[46]), pytest.approx(T[50])]
    out = dlf.evaluate_peterson(f.rows, T)
    assert np.all(
        np.isnan(out[21:29])
    )  # inside the gap (its edges may round onto the neighbours)
    assert np.isnan(out[50]) and np.all(np.isnan(out[48:]))
    assert np.all(np.isfinite(out[:20])) and np.all(np.isfinite(out[30:45]))
    assert np.isnan(dlf.evaluate_peterson(f.rows, [0.5])[0])  # before the first band


def test_all_nan_curve_gives_an_empty_table():
    f = dlf.fit_peterson(PERIODS, np.full(PERIODS.size, np.nan))
    assert f.segments == 0 and np.isnan(f.max_misfit_db)
    assert np.all(np.isnan(dlf.evaluate_peterson(f.rows, PERIODS)))


def test_public_function_nan_and_errors(synthetic_run):
    res, out = synthetic_run
    lim = dlf.pressure_noise_limits(
        np.array([1e-4, 1e5]), kind="low", set="deep", coefficients=out
    )
    assert np.all(np.isnan(lim))
    assert np.isfinite(
        dlf.pressure_noise_limits(
            5.0, depth=3000.0, kind="high", set="depth", coefficients=out
        )
    )
    with pytest.raises(ValueError, match="depth"):
        dlf.pressure_noise_limits(10.0, kind="low", set="depth", coefficients=out)
    with pytest.raises(ValueError, match="positive"):
        dlf.pressure_noise_limits(
            10.0, depth=-5.0, kind="low", set="depth", coefficients=out
        )
    with pytest.raises(ValueError, match="kind"):
        dlf.pressure_noise_limits(10.0, kind="median", coefficients=out)
    with pytest.raises(ValueError, match="set"):
        dlf.pressure_noise_limits(10.0, set="abyssal", coefficients=out)
    with pytest.warns(UserWarning, match="outside"):
        dlf.pressure_noise_limits(10.0, depth=100.0, set="deep", coefficients=out)


def test_unconstrained_waves_are_nan_only_where_waves_reach(synthetic_run):
    res, out = synthetic_run
    f = res["formulas"]
    t_long = 900.0  # beyond the last S_eta band: waves reach every depth, S_eta unknown
    assert np.isnan(f.surface_db(t_long, "high"))
    r = f.evaluate(t_long, 4000.0, "high", "depth", return_terms=True)
    assert np.isnan(r["limit_db"]) and r["source"] == "unconstrained"
    t_short = 1.0  # waves of 1 s never reach 1000 m: the floor alone
    r = f.evaluate(t_short, 1000.0, "high", "depth", return_terms=True)
    assert np.isfinite(r["limit_db"]) and r["source"] == "floor"
    assert r["limit_db"] == pytest.approx(r["floor_db"])
    floor_only = dlf.LimitFormulas(
        f.coefficients, dict(f.parameters, unconstrained_waves="floor")
    )
    assert np.isfinite(floor_only.evaluate(t_long, 4000.0, "high", "depth"))


def test_combine_db_nan_rules_and_sum_minus_max():
    w = np.array([10.0, np.nan, 10.0, np.nan])
    f = np.array([10.0, 5.0, np.nan, np.nan])
    np.testing.assert_allclose(
        dlf.combine_db(w, f, "max"), [10.0, 5.0, 10.0, np.nan], equal_nan=True
    )
    np.testing.assert_allclose(dlf.combine_db(w, f, "sum"), [10 + 10 * np.log10(2), 5.0, 10.0, np.nan],
                               equal_nan=True)  # fmt: skip
    gap = np.linspace(-30, 30, 601)
    d = dlf.sum_minus_max_db(gap, 0.0)
    assert d.max() == pytest.approx(10 * np.log10(2)) and d.min() > 0
    assert (
        dlf.sum_minus_max_db(6.0, 0.0) < 1.0
    )  # terms 6 dB apart differ by less than 1 dB


def test_sum_rule_differs_from_max_by_at_most_3_db(synthetic_run):
    res, out = synthetic_run
    mvs = res["max_vs_sum"]
    assert mvs.max_db.max() <= 10 * np.log10(2) + 1e-9
    f = res["formulas"]
    p = res["curves"]["periods_s"]
    a = f.evaluate(p, 500.0, "low", "depth", rule="max")
    b = f.evaluate(p, 500.0, "low", "depth", rule="sum")
    ok = np.isfinite(a)
    assert np.all(b[ok] >= a[ok] - 1e-12) and np.all(
        b[ok] - a[ok] <= 10 * np.log10(2) + 1e-9
    )


# ------------------------------------------------------------------------------------------- floor and its depth law
def _gauges_with_slope(slope, n=150, seed=0):
    rng = np.random.default_rng(seed)
    depth = rng.uniform(300.0, 5500.0, n)
    types = rng.choice(["APG", "DPG", "Hydrophone"], n)
    offset = (
        pd.Series(types).map({"APG": 0.0, "DPG": 4.0, "Hydrophone": -3.0}).to_numpy()
    )
    p = np.geomspace(0.5, 50.0, 60)
    level = (
        20.0
        + offset[:, None]
        + slope * (depth[:, None] - 3000.0) / 1000.0
        + rng.normal(0, 2.0, (n, 1))
    )
    level = np.broadcast_to(level, (n, p.size)).copy()
    gauges = pd.DataFrame(
        dict(gauge=[f"G{i}" for i in range(n)], depth_m=depth, type=types)
    )
    return p, level, gauges


def test_floor_depth_law_found_when_present():
    cfg = dlf.load_settings()
    p, level, gauges = _gauges_with_slope(2.5)
    law = dlf.floor_depth_law(p, level, gauges, cfg)
    assert law["applied"]
    assert law["slope_db_per_km"] == pytest.approx(2.5, abs=0.3)
    assert law["regression"]["covariate"] == "type"
    h = law["h_ref_m"] + 1000.0
    assert law["h_min_m"] < h < law["h_max_m"]
    dF = dlf.depth_law_offset_db([5.0, 100.0], [h, h], law)
    assert (
        dF[0] == pytest.approx(law["slope_db_per_km"]) and dF[1] == 0.0
    )  # zero far outside the band
    deeper = dlf.depth_law_offset_db(5.0, 50000.0, law)  # clipped at h_max
    assert deeper == pytest.approx(
        law["slope_db_per_km"] * (law["h_max_m"] - law["h_ref_m"]) / 1000
    )


def test_floor_depth_law_not_applied_without_slope():
    cfg = dlf.load_settings()
    p, level, gauges = _gauges_with_slope(0.0)
    law = dlf.floor_depth_law(p, level, gauges, cfg)
    assert not law["applied"] and law["slope_db_per_km"] == 0.0
    assert np.all(dlf.depth_law_offset_db(p, 100.0, law) == 0.0)
    forced = dlf.floor_depth_law(
        p, level, gauges, dlf.load_settings(formulas={"floor": {"depth_law": "on"}})
    )
    assert forced["applied"] and abs(forced["slope_db_per_km"]) < 0.5


def test_floor_regression_ignores_dead_channels_and_shallow_gauges():
    cfg = dlf.load_settings()
    p, level, gauges = _gauges_with_slope(2.5)
    level[0] = -3000.0  # a dead channel stored as -3000 dB
    gauges.loc[1, "depth_m"] = 20.0  # wind waves of 10 s reach 20 m: not a floor gauge
    law = dlf.floor_depth_law(p, level, gauges, cfg)
    assert law["regression"]["n"] == len(gauges) - 2
    assert law["slope_db_per_km"] == pytest.approx(2.5, abs=0.3)


def test_depth_law_weight():
    w = dlf.depth_law_weight(
        [1.0, 2.0, 5.0, 10.0, 10 ** (1 + 0.075), 20.0], (2.0, 10.0), 0.15
    )
    np.testing.assert_allclose(w, [0.0, 1.0, 1.0, 1.0, 0.5, 0.0], atol=1e-12)


def test_synthetic_depth_law_recovered(synthetic_run):
    res, _ = synthetic_run
    for kind in dlf.KINDS:
        law = res["curves"]["depth_law"][kind]
        assert law["applied"]
        assert law["regression"]["slope_db_per_km"] == pytest.approx(2.5, abs=0.3)


# ------------------------------------------------------------------------------------------- files and settings
def test_files_latex_and_markdown(synthetic_run):
    res, out = synthetic_run
    tex = (out / "pressure_noise_limit_tables.tex").read_text()
    md = (out / "pressure_noise_limit_tables.md").read_text()
    assert tex.count("\\begin{table}") == 4 and "Guo 2002" in tex
    assert "| low |" in md and "| high |" in md
    params = json.loads((out / dlf.PARAMETERS_FILE).read_text())
    assert params["format"] == dlf.FORMAT and params["wavenumber"] == "guo2002"
    coef = pd.read_csv(out / dlf.COEFFICIENTS_FILE)
    assert set(coef.set) == set(dlf.SETS)
    assert set(coef.term) == {"limit", "surface", "floor"}
    for name in ("fit_report.csv", "wavenumber_check.json", "floor_depth_regression.json", "max_vs_sum.csv",
                 "floor_depth_slopes.csv", "depth_set_vs_gauges.csv", "summary.json"):  # fmt: skip
        assert (out / name).exists(), name


def test_depth_matched_surface_statistics(tmp_path):
    cfg = dlf.load_settings(formulas={"surface_statistics": "depth_matched"})
    res = dlf.run_synthetic(tmp_path, cfg, make_figures=False)
    f = res["formulas"]
    rows = f.rows("depth", "high", "surface")
    assert set(rows.depth_min_m) == {0.0, 750.0}
    a = f.surface_db(100.0, "high", 200.0)
    b = f.surface_db(100.0, "high", 3000.0)
    assert (
        np.isfinite(a) and np.isfinite(b) and a > b
    )  # stronger IG on the synthetic shelf


def test_match_gauges_patterns():
    ids = ["YR.S005..EDH", "YR.S017..EDH", "XO.LT03.00.HDH"]
    assert dlf.match_gauges(ids, {"YR.*": "band edge"}) == {
        "YR.S005..EDH": "band edge",
        "YR.S017..EDH": "band edge",
    }
    assert set(dlf.match_gauges(ids, ["XO.LT03.00.HDH"])) == {"XO.LT03.00.HDH"}
    assert dlf.match_gauges(ids, None) == {} and dlf.match_gauges(ids, {}) == {}


def test_surface_exclusion_applies_to_s_eta_only(synthetic_run, tmp_path):
    """Gauges left out of S_eta only: fewer sites in the surface statistics, static and floor tables unchanged."""
    res0, _ = synthetic_run
    cfg = dlf.load_settings(formulas={"surface_exclude_gauges": {"SYN0[0-4]*": "test"}})
    res = dlf.run_synthetic(tmp_path, cfg, make_figures=False)
    n0 = res0["curves"]["surface"]["all"]["n_sites"]
    n1 = res["curves"]["surface"]["all"]["n_sites"]
    assert np.all(n1 <= n0) and np.any(n1 < n0)
    assert len(res["formulas"].parameters["surface_excluded_gauges"]) == 50
    c0, c1 = res0["formulas"].coefficients, res["formulas"].coefficients
    for term in ("limit", "floor"):
        pd.testing.assert_frame_equal(
            c0[c0.term == term].reset_index(drop=True),
            c1[c1.term == term].reset_index(drop=True),
        )


def test_thresholds_are_parameters(tmp_path):
    cfg = dlf.load_settings(
        formulas={"depth_thresholds_m": {"shallow_max": 350.0, "deep_min": 2000.0}}
    )
    res = dlf.run_synthetic(tmp_path, cfg, make_figures=False)
    c = res["formulas"].coefficients
    assert c[(c.set == "deep")].depth_min_m.unique().tolist() == [2000.0]
    assert c[(c.set == "shallow")].depth_max_m.unique().tolist() == [350.0]


def test_missing_static_columns_give_a_clear_error():
    static = pd.DataFrame({"period_s": PERIODS, "deep >1000 m p5": 0.0})
    with pytest.raises(KeyError, match="rebuild the inputs"):
        dlf.static_curve(static, "deep >1000 m", 10)


@pytest.mark.parametrize("bad", [{"depth_thresholds_m": {"shallow_max": 1500.0, "deep_min": 1000.0}},
                                 {"percentiles": {"low": 95, "high": 5}}, {"wavenumber": "newton"},
                                 {"rule": "mean"}, {"unconstrained_waves": "zero"},
                                 {"surface_statistics": "by_basin"}])  # fmt: skip
def test_settings_are_checked(bad):
    with pytest.raises(ValueError):
        dlf.load_settings(formulas=bad)


def test_static_ranges_helper():
    from compy_pressure.atlas.depth_limits_inputs import (
        DEFAULT_STATIC_RANGES,
        in_range,
        static_ranges,
    )

    assert static_ranges() == DEFAULT_STATIC_RANGES
    r = static_ranges(250.0, 2000.0)
    assert in_range(249.0, r["shallow <250 m"]) and not in_range(
        250.0, r["shallow <250 m"]
    )
    assert in_range(2001.0, r["deep >2000 m"]) and not in_range(
        2000.0, r["deep >2000 m"]
    )


def test_cli_formulas_synthetic(tmp_path):
    from compy_pressure.atlas.depth_limits_cli import main

    assert (
        main(["formulas", "--synthetic", "--out", str(tmp_path), "--no-figures"]) == 0
    )
    assert (tmp_path / dlf.COEFFICIENTS_FILE).exists()


def test_packaged_coefficients_load_and_evaluate():
    """The tables shipped in reference_data: readable, and a finite deep limit at 100 s."""
    if not (dlf.DEFAULT_COEFFICIENTS_DIR / dlf.COEFFICIENTS_FILE).exists():
        pytest.skip("no packaged coefficient table")
    f = dlf.load_formulas()
    assert f.parameters["format"] == dlf.FORMAT
    from compy_pressure import pressure_noise_limits

    lo = pressure_noise_limits(100.0, kind="low", set="deep")
    hi = pressure_noise_limits(100.0, kind="high", set="deep")
    assert np.isfinite(lo) and np.isfinite(hi) and lo < hi
    d = pressure_noise_limits(
        [10.0, 100.0], depth=[3000.0, 3000.0], kind="low", set="depth"
    )
    assert d.shape == (2,)
