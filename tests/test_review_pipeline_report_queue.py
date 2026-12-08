"""Pipeline stages F and G and the inversion queue: gain, window count, locks, figures."""

import importlib
import json
import os
import sys
import time
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[1]
PIPELINE = REPO / "pipeline"
NAMES = ("config", "e_invert", "e_alternative_inversions", "f_figures", "g_report",
         "run_inversions")  # fmt: skip


@pytest.fixture
def pipeline(tmp_path, monkeypatch):
    """Import pipeline scripts against a run folder in tmp_path."""
    monkeypatch.setenv("COMPY_RUN_DIR", str(tmp_path))
    monkeypatch.setenv("COMPY_STATIONS", "AA01,AA02,AA03")
    monkeypatch.delenv("COMPY_PIPELINE_CONFIG", raising=False)
    monkeypatch.syspath_prepend(str(PIPELINE))

    def load(*names):
        for name in NAMES:
            sys.modules.pop(name, None)
        return [importlib.import_module(n) for n in names]

    yield load
    for name in NAMES:
        sys.modules.pop(name, None)


def _result(n, gain):
    return dict(gain=gain, n_windows=n, band_hz=[0.0049, 0.0147], threshold=0.9,
                median_coherence_in_band=0.95, median_relative_uncertainty=0.05,
                monthly={})  # fmt: skip


def _summary(root, station, results):
    path = root / "results" / station / f"{station}_summary.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps({"gains": {}, "results": results}))
    return path


class _Posterior:
    """Just what f_figures.tables reads of a posterior."""

    names = ["gain"]

    def __init__(self, seed=0):
        self._gain = np.random.default_rng(seed).normal(1.0, 0.01, (4000, 1))

    def flat(self):
        return self._gain

    def vs_draws(self, z, n):
        return np.full((n, len(z)), 3000.0)


def test_sampled_gain_is_scaled_by_the_gain_of_the_inverted_result(pipeline, tmp_path):
    """The factor was multiplied by the Rayleigh gain (or 1), not by the gain inverted."""
    (f_figures,) = pipeline("f_figures")
    # AA01: the Rayleigh gain exists but its stage C result failed the gates.
    cal = tmp_path / "work" / "AA01" / "calibration" / "compy_gain.json"
    cal.parent.mkdir(parents=True)
    cal.write_text(
        json.dumps({"gain": 1.30, "gain_std": 0.02, "events_used": [1, 2, 3]})
    )
    _summary(tmp_path, "AA01", {"compy": {"gain": 1.30, "attempts": {}},
                                "pressure": _result(520, 1.10)})  # fmt: skip
    # AA02: stage D failed, the PressureQC gain was used.
    cal = tmp_path / "work" / "AA02" / "calibration" / "compy_gain.json"
    cal.parent.mkdir(parents=True)
    cal.write_text(json.dumps({"error": "no event"}))
    _summary(tmp_path, "AA02", {"pressure": _result(600, 3.51)})
    c = {s: (1.0, 2.0, 4000.0) for s in ("AA01", "AA02", "AA03")}
    column = {"sediment_thickness": 100.0, "moho_depth": 6000.0}
    store = {"AA01": (_Posterior(1), column), "AA02": (_Posterior(2), column)}
    rows = {r["station"]: r for r in f_figures.tables(c, store)}
    assert rows["AA01"]["gain_sampled"][1] == pytest.approx(1.10, abs=0.01)
    assert rows["AA02"]["gain_sampled"][1] == pytest.approx(3.51, abs=0.04)


def test_window_minimum_is_tested_on_the_inverted_result(pipeline, tmp_path):
    """A 320-window compy result passed because the pressure result had 610 windows."""
    f_figures, g_report = pipeline("f_figures", "g_report")
    _summary(tmp_path, "AA01", {"compy": _result(320, 1.06),
                                "pressure": _result(610, 1.20)})  # fmt: skip
    np.savez(tmp_path / "results" / "AA01" / "AA01_compliance_compy.npz",
             freqs=np.array([0.005, 0.01]), band=np.array([0.0049, 0.0147]),
             compliance=np.array([1e-11, 2e-11]))  # fmt: skip
    inv = tmp_path / "results" / "AA01" / "inversion" / "AA01_auto.json"
    inv.parent.mkdir()
    inv.write_text(json.dumps({"quality": {"label": "good", "reasons": []}}))
    assert f_figures.result_label(f_figures.compliance_summary("AA01")) == "compy"
    assert f_figures.n_windows("AA01") == 320
    assert not f_figures.usable("AA01")
    rec = g_report.station_record("AA01", {"AA01": (1.0, 2.0, 4000.0)})
    assert rec["n_windows"] == 320
    assert rec["status"] == "rejected: 320 windows < 500"
    assert f_figures.n_windows("AA02") == 0  # no stage C output


def _ready_station(root, station):
    summary = _summary(root, station, {"compy": _result(600, 1.0)})
    log = root / "logs" / f"c_compliance_{station}.log"
    log.parent.mkdir(exist_ok=True)
    log.write_text("done\n")
    old = time.time() - 3600
    os.utime(log, (old, old))
    os.utime(summary, (old + 10, old + 10))


def _queue(run_inversions, monkeypatch, exit_codes, calls):
    def run(args, log):
        station = args[1]
        calls.append(station)
        code = exit_codes.get(station, 0)
        if code == 0:
            out = (
                run_inversions.RESULTS / station / "inversion" / f"{station}_auto.json"
            )
            out.write_text("{}")
        return code

    monkeypatch.setattr(run_inversions, "run", run)
    monkeypatch.setattr(sys, "argv", ["run_inversions.py", "--max-hours", "0.01"])


@pytest.mark.skipif(sys.platform == "win32", reason="file locks need fcntl")
def test_inversion_queue_reruns_stations_left_by_a_stopped_queue(
    pipeline, tmp_path, monkeypatch, capsys
):
    """A lock file left by a crash or a failed inversion skipped the station forever."""
    (run_inversions,) = pipeline("run_inversions")
    for s in ("AA01", "AA02", "AA03"):
        _ready_station(tmp_path, s)
    lock = tmp_path / "results" / "AA01" / "inversion" / ".auto.lock"
    lock.parent.mkdir(parents=True)
    lock.touch()  # left by a queue that was killed
    calls = []
    _queue(run_inversions, monkeypatch, {"AA02": 1}, calls)
    run_inversions.main()
    out = capsys.readouterr().out
    assert sorted(calls) == ["AA01", "AA02", "AA03"]
    assert "INVERSIONS_DONE ['AA01', 'AA03']" in out
    assert "INVERSIONS_FAILED ['AA02']" in out
    calls.clear()
    _queue(run_inversions, monkeypatch, {}, calls)
    run_inversions.main()  # the next call retries the failed station
    assert calls == ["AA02"]
    assert "INVERSIONS_DONE ['AA01', 'AA02', 'AA03']" in capsys.readouterr().out


@pytest.mark.skipif(sys.platform == "win32", reason="file locks need fcntl")
def test_inversion_queue_leaves_a_station_held_by_a_running_queue(
    pipeline, tmp_path, monkeypatch, capsys
):
    """A station held by another running queue is skipped and not reported as inverted."""
    import fcntl

    monkeypatch.setenv("COMPY_STATIONS", "AA01")
    (run_inversions,) = pipeline("run_inversions")
    _ready_station(tmp_path, "AA01")
    lock = tmp_path / "results" / "AA01" / "inversion" / ".auto.lock"
    lock.parent.mkdir(parents=True)
    with lock.open("a") as other:
        fcntl.flock(other, fcntl.LOCK_EX | fcntl.LOCK_NB)
        calls = []
        _queue(run_inversions, monkeypatch, {}, calls)
        run_inversions.main()
    out = capsys.readouterr().out
    assert calls == []
    assert "INVERSIONS_DONE []" in out
    assert "INVERSIONS_HELD_BY_OTHER_QUEUES ['AA01']" in out


def test_inversion_queue_waits_while_stage_c_reruns(pipeline, tmp_path):
    """An old summary counted as ready while stage C rewrote the station's results."""
    (run_inversions,) = pipeline("run_inversions")
    summary = _summary(tmp_path, "AA01", {"compy": _result(600, 1.0)})
    day_ago = time.time() - 86400
    os.utime(summary, (day_ago, day_ago))
    log = tmp_path / "logs" / "c_compliance_AA01.log"
    log.parent.mkdir()
    log.write_text("")  # stage C has just started again
    assert not run_inversions.ready("AA01")
    finished = time.time() - 60
    os.utime(summary, (finished, finished))
    os.utime(log, (finished - 1, finished - 1))
    assert run_inversions.ready("AA01")


def test_compliance_figure_shows_every_inverted_bin(pipeline, tmp_path, monkeypatch):
    """Fig. 8 cut its axis at 17 mHz, hiding the inverted bins of shallow stations."""
    (f_figures,) = pipeline("f_figures")
    f_figures.FIGURES.mkdir()
    freqs = np.arange(4, 19) * 1.25 / 1024  # up to 0.8 f_c at 2000 m depth
    data = SimpleNamespace(
        freqs=freqs, eta=np.full(freqs.size, 1e-11), sigma=np.full(freqs.size, 1e-12)
    )
    store = {"AA01": (SimpleNamespace(data=data), {})}
    figures = []
    monkeypatch.setattr(f_figures.plt, "close", figures.append)
    f_figures.fig08_compliance(store, {})
    assert figures[0].axes[0].get_xlim()[1] >= freqs.max()


def test_psd_figure_shades_the_stored_compliance_band(pipeline, tmp_path, monkeypatch):
    """Fig. 3 shaded a fixed 5-15 mHz span labelled as the station's compliance band."""
    (f_figures,) = pipeline("f_figures")
    f_figures.FIGURES.mkdir()
    _summary(
        tmp_path, "AA01", {"compy": dict(_result(600, 1.0), band_hz=[0.0049, 0.0220])}
    )
    for sub, name in (("clean", "AA01_seg000.mseed"), ("phys", "AA01.2020.001.mseed")):
        (tmp_path / "work" / "AA01" / sub).mkdir(parents=True, exist_ok=True)
        (tmp_path / "work" / "AA01" / sub / name).touch()
    f = np.linspace(0.001, 0.625, 513)
    psd = np.ones((3, f.size))
    monkeypatch.setattr(f_figures, "_psd_windows", lambda *a, **k: (f, psd))
    start = SimpleNamespace(year=2020, month=1, day=1)
    monkeypatch.setattr(f_figures, "read", lambda *a, **k: [SimpleNamespace(
        stats=SimpleNamespace(starttime=start))])  # fmt: skip
    figures = []
    monkeypatch.setattr(f_figures.plt, "close", figures.append)
    f_figures.fig03_psd("AA01")
    for ax in figures[0].axes:
        (span,) = ax.patches  # the shaded band; curves are collections
        if hasattr(span, "get_width"):  # Rectangle (matplotlib >= 3.9)
            lo, hi = span.get_x(), span.get_x() + span.get_width()
        else:  # Polygon
            x = np.asarray(span.get_xy())[:, 0]
            lo, hi = x.min(), x.max()
        assert (lo, hi) == pytest.approx((0.0049, 0.0220))
    assert (
        figures[0].axes[0].get_legend_handles_labels()[1].count("compliance band") == 1
    )


def test_window_figure_keeps_a_large_compliance_on_the_axis(
    pipeline, tmp_path, monkeypatch
):
    """Fig. 7 fixed the compliance axis at 1e-10 1/Pa and clipped larger stacks."""
    (f_figures,) = pipeline("f_figures")
    f_figures.FIGURES.mkdir()
    summ = {"results": {"compy": _result(600, 1.0)}}
    _summary(tmp_path, "AA01", summ["results"])
    freqs = np.arange(4, 13) * 1.25 / 1024
    np.savez(tmp_path / "results" / "AA01" / "AA01_compliance_compy.npz",
             freqs=freqs, compliance=np.full(freqs.size, 2e-10),
             window_std=np.full(freqs.size, 5e-11), band=np.array([0.0049, 0.0147]),
             gain=1.0, depth=1500.0, window_starts=np.arange(3) * 2100.0)  # fmt: skip
    figures = []
    monkeypatch.setattr(f_figures.plt, "close", figures.append)
    f_figures.fig07_windows("AA01", summ)
    assert figures[0].axes[3].get_ylim()[1] >= 2.5e-10
