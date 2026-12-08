"""Regression tests of the corrections of release 1.3.5.1."""

import importlib
import json
import os
import re
import subprocess
import sys
import warnings
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import obspy
import pandas as pd
import pytest
import tiskitpy

import compy
from compy_pressure import common, inventory, network
from compy_pressure.atlas import (
    band_rule,
    cli,
    config,
    dependence,
    dependence_figures,
    groups,
    models,
    native,
    network_skill,
    pipeline,
    swell,
    thresholds,
)

GRID = np.asarray(native.GRID)
REPOSITORY = Path(__file__).resolve().parents[1]


# --------------------------------------------------------------------------- atlas band rule
def _verified_dpg_db():
    """A DPG response with a 29.5 s pole and a 595 s leak."""
    return -(band_rule.correction_db(GRID, 29.5) + band_rule.correction_db(GRID, 595.0))


def _channels(tmp_path, response_db, types, **columns):
    """A channel table whose native files all hold ``response_db``."""
    np.savez(tmp_path / "ch.npz", periods=GRID, response_db=response_db[None, :])
    n = len(types)
    table = dict(
        seed_id=[f"XX.S{i}..BDH" for i in range(n)],
        type=types,
        fs=[40.0] * n,
        f_lo_hz=[0.005] * n,
        f_hi_hz=[15.0] * n,
        product=[str(tmp_path / "ch.npz")] * n,
    )
    table.update(columns)
    return pd.DataFrame(table)


def _quiet_add_limits(table, cfg):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        return band_rule.add_limits(table, cfg)


def test_an_empty_dpg_validated_cell_is_not_a_verified_gauge(tmp_path):
    flags = pd.Series([True, False, np.nan, "", "True", "False"], dtype=object)
    t = _channels(tmp_path, _verified_dpg_db(), ["DPG"] * 6, dpg_validated=flags)
    out = _quiet_add_limits(t, {"rule": "V"})
    verified = out.f_lo_hz < 1.0 / 400.0  # a verified gauge reaches the estimator limit
    assert list(verified) == [True, False, False, False, True, False]


def test_rule_v_warns_about_the_columns_compy_does_not_compute(tmp_path):
    t = _channels(tmp_path, _verified_dpg_db(), ["DPG", "APG"])
    with warnings.catch_warnings(record=True) as seen:
        warnings.simplefilter("always")
        band_rule.add_limits(t, {"rule": "V"})
    messages = [str(w.message) for w in seen if w.category is UserWarning]
    assert any("f_hi_data_hz" in m and "XX.S0..BDH" in m for m in messages)
    assert any("dpg_validated" in m and "XX.S0..BDH" in m for m in messages)
    assert not any("XX.S1..BDH" in m for m in messages)  # an APG needs neither

    t["dpg_validated"], t["f_hi_data_hz"] = False, 3.0
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        band_rule.add_limits(t, {"rule": "V"})
        band_rule.add_limits(t.drop(columns="f_hi_data_hz"), {"rule": "W"})


def test_a_response_outside_the_tolerance_everywhere_gives_an_empty_band(tmp_path):
    low = np.full(len(GRID), -3.2)
    assert band_rule.response_band_hz(low) == (np.inf, 0.0)
    lim = band_rule.channel_limits("Hydrophone", 100.0, low)
    assert lim.f_lo_hz[0] == np.inf and lim.f_hi_hz[0] == 0.0
    assert lim.lo_by == lim.hi_by == ["response outside tolerance"]
    assert not band_rule.band_mask(lim.f_lo_hz, lim.f_hi_hz).any()

    t = _channels(tmp_path, low, ["Hydrophone"])
    with pytest.warns(UserWarning, match="usable band is empty"):
        out = band_rule.add_limits(t)
    f_lo, f_hi = pipeline.usable_limits(out, config.load())
    assert not models.band_taper(f_lo[0], f_hi[0]).any()


def test_a_zero_of_the_response_keeps_a_high_limit():
    db = np.where(GRID < 1.0, -np.inf, 0.0)  # no response at all below 1 s
    f_lo, f_hi = band_rule.response_band_hz(db)
    assert np.isnan(f_lo)
    assert 0.9 <= f_hi <= 1.1


def test_overriding_one_self_noise_cap_keeps_the_others():
    flat = np.zeros(len(GRID))
    cfg = {"self_noise_cap_hz": {"APG": 0.5}}
    assert band_rule.channel_limits("APG", 100.0, flat, cfg=cfg).f_hi_hz[0] == 0.5
    assert band_rule.channel_limits("DPG", 100.0, flat, cfg=cfg).f_hi_hz[0] == 13.0
    assert band_rule.DEFAULTS["self_noise_cap_hz"]["APG"] == 0.745


def test_unknown_band_rule_names_are_refused(tmp_path):
    cfg = config.load(population={"band_rule": "w"})
    with pytest.raises(ValueError, match="band_rule"):
        pipeline.build(tmp_path / "none.csv", tmp_path / "atlas", cfg)
    with pytest.raises(ValueError, match="band rule"):
        band_rule.channel_limits("DPG", 40.0, np.zeros(len(GRID)), cfg={"rule": "v"})


def test_band_rule_command_applies_the_rule_of_the_settings(tmp_path, monkeypatch):
    for name in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
        "MKL_NUM_THREADS",
    ):
        monkeypatch.setenv(name, "1")
    t = _channels(
        tmp_path,
        _verified_dpg_db(),
        ["DPG"],
        dpg_validated=[True],
        f_hi_data_hz=[3.0],
    )
    t.to_csv(tmp_path / "channels.csv", index=False)
    (tmp_path / "atlas.json").write_text(json.dumps({"population": {"band_rule": "V"}}))
    cli.main(
        [
            "band-rule",
            str(tmp_path / "channels.csv"),
            "--out",
            str(tmp_path / "out.csv"),
            "--config",
            str(tmp_path / "atlas.json"),
        ]
    )
    out = pd.read_csv(tmp_path / "out.csv")
    assert out.f_hi_hz[0] == pytest.approx(3.0)  # the noise floor is a rule V limit
    assert out.f_lo_hz[0] == pytest.approx(band_rule.welch_limit_hz())


def test_applying_the_band_rule_twice_changes_nothing(tmp_path):
    t = _channels(
        tmp_path,
        _verified_dpg_db(),
        ["DPG", "Hydrophone"],
        f_lo_source=["response 20 dB limit", "validated hydrophone cut-off"],
        dpg_validated=[True, False],
        f_hi_data_hz=[3.0, np.nan],
    )
    once = band_rule.add_limits(t, {"rule": "V"})
    twice = band_rule.add_limits(once, {"rule": "V"})
    pd.testing.assert_frame_equal(once, twice)
    # and the other rule on a processed table gives what it gives on the original one
    pd.testing.assert_frame_equal(
        band_rule.add_limits(once, {"rule": "W"}),
        band_rule.add_limits(t, {"rule": "W"}),
    )


# --------------------------------------------------------------------------- dependence analysis
def test_a_floor_that_no_gauge_constrains_is_not_averaged():
    rng = np.random.default_rng(1)
    # waves at 60 dB over a floor of -10 dB for both labels; the "shallow" gauges never reach the floor
    loss = np.r_[rng.uniform(0, 130, 200), rng.uniform(0, 45, 200)]
    label = np.array(["deep"] * 200 + ["shallow"] * 200, dtype=object)
    level = swell.wave_plus_floor_db(loss, 60.0, -10.0) + rng.normal(0, 0.5, 400)
    fit = swell.fit_wave_plus_floor(loss, level, label)
    assert fit["floor_gauges"]["shallow"] == 0 and fit["floor_gauges"]["deep"] > 50
    assert np.isnan(fit["floor_db"]["shallow"])
    assert fit["floor_db"]["deep"] == pytest.approx(-10.0, abs=0.3)
    assert fit["threshold_loss_db"] == pytest.approx(70.0, abs=0.5)
    unseen = swell.predict_wave_plus_floor(
        fit, [200.0], np.array(["new"], dtype=object)
    )
    assert unseen == pytest.approx([-10.0], abs=0.3)

    waves_only = swell.fit_wave_plus_floor(loss[200:], level[200:])
    assert np.isnan(waves_only["floor_db"]["all"])
    assert np.isnan(waves_only["threshold_loss_db"])
    assert np.isnan(swell.depth_of_loss_m(20.0, waves_only["threshold_loss_db"]))
    assert swell.predict_wave_plus_floor(waves_only, 10.0) == pytest.approx(
        50.0, abs=0.2
    )
    ax = dependence_figures.plot_level_against_loss(loss, level, fit=fit)
    assert np.isfinite(ax.lines[0].get_ydata()).all()
    plt.close(ax.figure)


def _network_data():
    rng = np.random.default_rng(7)
    loss = rng.uniform(0, 120, 90)
    networks = np.array(["A", "B", "C"] * 30, dtype=object)
    sensor = np.array(["DPG"] * 45 + ["APG"] * 45, dtype=object)
    level = swell.wave_plus_floor_db(loss, 60.0, np.where(sensor == "DPG", -20.0, 0.0))
    return loss, level + rng.normal(0, 1.0, 90), networks, sensor


def test_rows_without_a_network_or_a_floor_class_are_left_out():
    loss, level, networks, sensor = _network_data()
    no_net = networks.copy()
    no_net[:6] = None
    with pytest.warns(UserWarning, match="6 row"):
        s = network_skill.level_skill(loss, level, no_net)
    assert (s.n, s.n_groups) == (84, 3)
    assert s.skill == network_skill.level_skill(loss[6:], level[6:], networks[6:]).skill

    no_sensor = sensor.copy()
    no_sensor[:6] = np.nan
    with pytest.warns(UserWarning, match="floor_class"):
        s = network_skill.wave_plus_floor_skill(loss, level, networks, no_sensor)
    clean = network_skill.wave_plus_floor_skill(
        loss[6:], level[6:], networks[6:], sensor[6:]
    )
    assert s.n == 84 and s.skill == pytest.approx(clean.skill, abs=1e-9)


def test_class_and_tree_tests_leave_out_rows_without_a_network():
    pytest.importorskip("sklearn")
    loss, level, networks, sensor = _network_data()
    no_net = networks.copy()
    no_net[:6] = np.nan
    with pytest.warns(UserWarning, match="6 row"):
        s = network_skill.class_skill(loss, sensor, no_net)
    assert s.n == 84
    with pytest.warns(UserWarning, match="6 row"):
        t, _ = thresholds.tree_skill(loss[:, None], level, no_net, ["loss"], "level")
    assert t.n == 84


def test_one_infinite_value_does_not_erase_a_spline_feature():
    x = np.linspace(1.0, 3.0, 40)
    x[5] = -np.inf  # log10(0)
    cols = network_skill.hinge_columns(x)
    assert np.isnan(cols[5]).all()
    assert np.isfinite(np.delete(cols, 5, axis=0)).all()


def test_forward_selection_never_adds_a_candidate_without_a_score():
    gain = {"a": 0.5, "c": 0.2}

    def score(chosen):
        return np.nan if "bad" in chosen else sum(gain[k] for k in chosen)

    first = network_skill.forward_selection(["a", "c", "bad"], score)
    other = network_skill.forward_selection(["bad", "a", "c"], score)
    assert list(first.added) == ["a", "c", "(stop)"]
    pd.testing.assert_frame_equal(first, other)

    alone = network_skill.forward_selection(["bad"], score)
    assert list(alone.added) == ["(stop)"]


def test_permutation_p_value_counts_ties_that_differ_by_rounding():
    # every shuffle inside the groups gives the same information as the observed table
    r = dependence.within_group_link(
        [1, 0, 1, 0, 0, 1, 1, 1],
        [1, 1, 0, 1, 1, 1, 0, 0],
        [0, 0, 0, 0, 0, 0, 1, 1],
        n_shuffles=200,
    )
    assert r["p_value"] == 1.0


def test_skill_heat_map_leaves_untested_periods_blank():
    table = pd.DataFrame(
        dict(feature="depth", period_s=[10.0, 11.0, 100.0, 110.0], skill=0.5)
    )
    ax = dependence_figures.plot_skill_by_period(table)
    mesh = ax.collections[0]
    edges = mesh.get_coordinates()[0, :, 0]
    values = np.ma.asarray(mesh.get_array()).reshape(1, len(edges) - 1)
    gap = int(np.searchsorted(edges, 30.0)) - 1
    assert values.mask[0, gap]
    assert edges[gap] < 12.0 and edges[gap + 1] > 90.0
    assert any(patch.get_hatch() for patch in ax.patches)
    plt.close(ax.figure)

    ax = dependence_figures.plot_skill_by_period(table.iloc[:1])
    assert ax.collections[0].get_coordinates().shape[1] == 2  # one cell
    plt.close(ax.figure)


def test_level_offset_needs_the_same_periods_for_every_gauge():
    q = np.arange(12.0)[:, None] + np.linspace(-1, 1, 5)[None, :]
    short = q.copy()
    short[8:] = np.nan  # the same spectrum, with a band that ends earlier
    assert np.isnan(groups.remove_level_offset(short)).all()
    common = np.arange(8)
    np.testing.assert_allclose(
        groups.remove_level_offset(short, common)[:8],
        groups.remove_level_offset(q, common)[:8],
    )


def test_swell_search_can_require_a_period_to_be_reached():
    periods = np.arange(6.0, 41.0)
    level = 40.0 + 10.0 * np.exp(-(((periods - 15.0) / 2.0) ** 2))
    short = np.where(periods <= 14.0, level, np.nan)  # the band ends below the bump
    assert swell.find_swell_peak(periods, level, reach_s=20.0).is_bump()
    assert swell.find_swell_peak(periods, short, reach_s=20.0) is None
    table = swell.swell_bump_table(periods, short, reach_s=20.0)
    assert not table.has_data[0] and not table.bump[0]


# --------------------------------------------------------------------------- stage B and cleaning
def _obs_stream(hours, seed=11):
    rng = np.random.default_rng(seed)
    n = int(hours * 3600 * 1.25)
    stream = obspy.Stream()
    for channel in ("BHZ", "BH1", "BH2", "BDH"):
        data = rng.standard_normal(n).astype(np.float32)
        header = dict(network="XX", station="OBS", channel=channel)
        header.update(sampling_rate=1.25, starttime=obspy.UTCDateTime(2019, 1, 1))
        stream.append(obspy.Trace(data, header=header))
    return stream


def test_stage_b_fails_when_no_hour_gives_a_tilt_estimate(tmp_path):
    phys = tmp_path / "work" / "OBS" / "phys"
    phys.mkdir(parents=True)
    _obs_stream(26).write(str(phys / "OBS.day.mseed"), format="MSEED")
    catalog = tmp_path / "work" / "catalog_usgs_M5.85_2018-04-01_2019-06-30.qml"
    obspy.Catalog().write(str(catalog), format="QUAKEML")
    stage = REPOSITORY / "pipeline" / "b_clean.py"
    # run the real stage with a tilt estimator that always raises
    wrapper = tmp_path / "run_stage_b.py"
    wrapper.write_text(
        "import runpy, sys\n"
        "import tiskitpy\n"
        "def broken(*args, **kwargs):\n"
        "    raise RuntimeError('no rotation today')\n"
        "tiskitpy.CleanRotator = broken\n"
        f"sys.path.insert(0, {str(stage.parent)!r})\n"
        "sys.argv = ['b_clean.py', 'OBS']\n"
        f"runpy.run_path({str(stage)!r}, run_name='__main__')\n"
    )
    env = dict(os.environ, COMPY_RUN_DIR=str(tmp_path), PYTHONPATH=str(REPOSITORY))
    env.pop("COMPY_PIPELINE_CONFIG", None)
    done = subprocess.run(
        [sys.executable, str(wrapper)], env=env, capture_output=True, text=True
    )
    assert done.returncode != 0, done.stdout + done.stderr
    assert "no rotation today" in done.stderr
    summary = json.loads(
        (tmp_path / "work" / "OBS" / "clean" / "summary.json").read_text()
    )
    assert summary["tilt_hours_failed"] == summary["tilt_hours_tried"] >= 25
    assert "no rotation today" in summary["tilt_first_error"]
    assert summary["segments"][0]["rotated"] is False


def test_cleaning_without_the_avoided_spans_is_announced(monkeypatch):
    class Cleaner:
        def __init__(self, stream, channels, **kwargs):
            if "avoid_spans" in kwargs:
                raise ValueError("spans refused")

        def apply(self, stream, **kwargs):
            return stream

    monkeypatch.setattr(tiskitpy, "DataCleaner", Cleaner)
    stream = _obs_stream(2)
    t0 = stream[0].stats.starttime
    spans = tiskitpy.TimeSpans(start_times=[t0 + 600], end_times=[t0 + 900])
    with pytest.warns(UserWarning, match="spans refused"):
        compy.remove_coherent_noise(stream, 2, avoid_spans=spans, cover_all=True)
    fallbacks = []
    with pytest.warns(UserWarning, match="without them"):
        compy.remove_coherent_noise(
            stream, 2, avoid_spans=spans, cover_all=True, fallbacks=fallbacks
        )
    assert [f["kind"] for f in fallbacks] == ["without_spans"]


# --------------------------------------------------------------------------- input folders
def test_pressure_tools_have_no_built_in_data_folder(tmp_path, monkeypatch, capsys):
    monkeypatch.delenv("COMPY_PRESSURE_DATA_DIR", raising=False)
    monkeypatch.delenv("COMPY_PRESSURE_INVENTORY_DIR", raising=False)
    monkeypatch.setattr(sys, "argv", ["compy-pressure", "check"])
    with pytest.raises(SystemExit):
        network.main()
    error = capsys.readouterr().err
    assert "--data-dir" in error and "COMPY_PRESSURE_DATA_DIR" in error
    monkeypatch.setattr(sys, "argv", ["compy-pressure-inventory"])
    with pytest.raises(SystemExit):
        inventory.main()
    assert "COMPY_PRESSURE_INVENTORY_DIR" in capsys.readouterr().err

    assert common.input_folder(tmp_path, "COMPY_PRESSURE_DATA_DIR", "-d") == tmp_path
    monkeypatch.setenv("COMPY_PRESSURE_DATA_DIR", str(tmp_path))
    assert common.input_folder(None, "COMPY_PRESSURE_DATA_DIR", "-d") == tmp_path
    assert tmp_path in common.protected_input_folders()


def test_installed_files_name_no_folder_of_one_machine():
    private = re.compile(r"Desktop[/\"' ]+(/ )?[\"']?ComPy|Projects/pressure-qc")
    found = [
        str(path.relative_to(REPOSITORY))
        for path in (REPOSITORY / "compy_pressure").rglob("*")
        if path.suffix in (".py", ".csv", ".json")
        and private.search(path.read_text(encoding="utf-8"))
    ]
    assert found == []


@pytest.mark.parametrize("module", ["tilt", "ppsd"])
def test_the_waveform_folder_of_the_environment_is_taken(
    module, monkeypatch, tmp_path, capsys
):
    tool = importlib.import_module(f"compy_pressure.{module}")
    seen = {}

    def fake(*args, **kwargs):
        seen["values"] = [*args, *kwargs.values()]
        return []

    monkeypatch.setattr(
        tool, "run_tilt" if module == "tilt" else "run_processing", fake
    )
    base = ["x", "--master-dir", str(tmp_path), "--results-dir", str(tmp_path)]
    monkeypatch.setattr(sys, "argv", base)
    monkeypatch.delenv("COMPY_PRESSURE_DATA_DIR", raising=False)
    with pytest.raises(SystemExit):
        tool.main()
    assert "COMPY_PRESSURE_DATA_DIR" in capsys.readouterr().err
    monkeypatch.setenv("COMPY_PRESSURE_DATA_DIR", str(tmp_path / "sds"))
    tool.main()
    assert tmp_path / "sds" in seen["values"]
