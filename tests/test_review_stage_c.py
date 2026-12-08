"""Stage C of the pipeline: threshold fallback and the gain of a stable epoch."""

import csv
import importlib
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from obspy.core.inventory import Inventory, Network, Station


@pytest.fixture
def stage_c(tmp_path, monkeypatch):
    monkeypatch.setenv("COMPY_RUN_DIR", str(tmp_path))
    monkeypatch.delenv("COMPY_PIPELINE_CONFIG", raising=False)
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "pipeline"))
    for name in ("config", "c_compliance"):
        sys.modules.pop(name, None)
    yield importlib.import_module("c_compliance")
    for name in ("config", "c_compliance"):
        sys.modules.pop(name, None)


def test_run_gain_keeps_the_09_stack_when_the_08_attempt_fails(stage_c, monkeypatch):
    """A valid 0.9 stack below MIN_WINDOWS was discarded when the 0.8 final stack failed."""
    calls = []

    def fake_stack(
        windows, depth, gain, band, criteria, nseg, output_band=None, gate=None
    ):
        threshold = criteria.min_median_coherence
        calls.append(threshold)
        if threshold == 0.8 and output_band is not None:
            raise ValueError("no windows passed the gates")
        f = np.linspace(0.001, 0.05, 50)
        return SimpleNamespace(all_freqs=f, mean_coherence_all=np.ones_like(f),
                               n_windows=300, band=band)  # fmt: skip

    monkeypatch.setattr(stage_c, "stacked_compliance", fake_stack)
    monkeypatch.setattr(stage_c, "coherent_band", lambda f, c, t, s: (0.005, 0.015))
    result, threshold, attempts = stage_c.run_gain([], 4000.0, 1.0, 0.0198)
    assert calls == [0.9, 0.9, 0.8, 0.8]
    assert result is not None and result.n_windows == 300
    assert threshold == 0.9
    assert attempts[0.9]["n_windows"] == 300
    assert "error" in attempts[0.8]


def test_run_gain_still_returns_none_when_every_threshold_fails(stage_c, monkeypatch):
    def failing(*args, **kwargs):
        raise ValueError("no windows passed the gates")

    monkeypatch.setattr(stage_c, "stacked_compliance", failing)
    result, threshold, attempts = stage_c.run_gain([], 4000.0, 1.0, 0.0198)
    assert result is None and threshold is None
    assert set(attempts) == {0.9, 0.8}


END = "2020-01-02T12:00:00"
BEFORE = ["2020-01-01T00:00:00", "2020-01-01T06:00:00", "2020-01-02T00:00:00"]
AFTER = ["2020-01-03T01:00:00", "2020-01-03T05:00:00", "2020-01-03T09:00:00"]


def _run_epoch(stage_c, monkeypatch, tmp_path, calibration, pressure_gain=None):
    """Run stage C's main() with --end on a station without waveforms."""
    inventory = Inventory(
        networks=[Network("XE", stations=[Station("SYN", 0.0, 0.0, -3000.0)])],
        source="test",
    )
    monkeypatch.setattr(stage_c, "read_inventory", lambda path: inventory)
    monkeypatch.setattr(stage_c, "load_windows", lambda station: ([], 0))
    used = {}

    def fake_run_gain(windows, depth, gain, fc):
        used[gain] = True
        return None, None, {}

    monkeypatch.setattr(stage_c, "run_gain", fake_run_gain)
    if pressure_gain is None:
        monkeypatch.setattr(stage_c, "PRESSURE_GAINS", None)
    else:
        table = tmp_path / "pressure_gains.csv"
        with open(table, "w", newline="") as fh:
            writer = csv.DictWriter(fh, ["Seed_id", "gain_status", "gain_applied"])
            writer.writeheader()
            writer.writerow({"Seed_id": stage_c.seed_id("SYN"), "gain_status": "applied",
                             "gain_applied": str(pressure_gain)})  # fmt: skip
        monkeypatch.setattr(stage_c, "PRESSURE_GAINS", table)
    folder = stage_c.WORK / "SYN" / "calibration"
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "compy_gain.json").write_text(json.dumps(calibration))
    monkeypatch.setattr(sys, "argv", ["c_compliance.py", "SYN", "--end", END])
    stage_c.main()
    path = stage_c.RESULTS / "SYN" / "epoch" / "SYN_summary.json"
    return json.loads(path.read_text())


def test_epoch_without_events_before_the_end_drops_the_whole_record_gain(
    stage_c, monkeypatch, tmp_path
):
    """The whole-record gain, made from events after --end, was used silently."""
    cal = {"gain": 1.6, "event_gains": [1.6, 1.6, 1.6], "events_used": AFTER}
    summary = _run_epoch(stage_c, monkeypatch, tmp_path, cal)
    assert summary["gains"] == {"nominal": 1.0}
    assert summary["epoch_gain"] == {"events_before_end": 0, "compy_source": "dropped"}


def test_epoch_with_two_events_before_the_end_has_no_compy_gain(
    stage_c, monkeypatch, tmp_path
):
    """The median of one or two events became the epoch gain (stage D needs three)."""
    cal = {"gain": 1.6, "event_gains": [1.1, 1.2, 1.6, 1.6, 1.6],
           "events_used": BEFORE[:2] + AFTER}  # fmt: skip
    summary = _run_epoch(stage_c, monkeypatch, tmp_path, cal)
    assert "compy" not in summary["gains"]
    assert summary["epoch_gain"]["events_before_end"] == 2


def test_epoch_with_a_failed_calibration_uses_the_pressure_gain(
    stage_c, monkeypatch, tmp_path
):
    """A failed calibration (no events_used) stopped the epoch run with a KeyError."""
    cal = {"error": "Fewer than 3 QC-accepted independent events"}
    summary = _run_epoch(stage_c, monkeypatch, tmp_path, cal, pressure_gain=1.2)
    assert summary["gains"] == {"pressure": 1.2}
    assert summary["epoch_gain"]["events_before_end"] == 0


def test_epoch_gain_is_the_median_of_events_before_the_end(
    stage_c, monkeypatch, tmp_path
):
    cal = {"gain": 1.6, "event_gains": [1.1, 1.3, 1.2, 1.6, 1.6, 1.6],
           "events_used": BEFORE + AFTER}  # fmt: skip
    summary = _run_epoch(stage_c, monkeypatch, tmp_path, cal)
    assert summary["gains"] == {"compy": pytest.approx(1.2)}
    assert summary["epoch_gain"] == {"events_before_end": 3,
                                     "compy_source": "epoch median"}  # fmt: skip
