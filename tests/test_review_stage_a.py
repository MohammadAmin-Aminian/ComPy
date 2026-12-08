# SPDX-License-Identifier: GPL-3.0-only
# ruff: noqa: F811  (the fixtures imported below are used as test arguments)
"""Bookkeeping of the stage A drivers a_fast.py and a_download.py."""

import importlib
import json
import sys

import pytest
from test_audit_2026_11 import T0, _write_day, run_dir  # noqa: F401  (fixtures)

DAYS = [T0, T0 + 86400]
MODULES = ("config", "a_preprocess", "a_fast", "a_download")


@pytest.fixture
def stage_a_modules(run_dir):
    """Stage A and its two drivers, imported against the test run folder."""
    for name in MODULES:
        sys.modules.pop(name, None)
    yield {name: importlib.import_module(name) for name in MODULES[1:]}
    for name in MODULES:
        sys.modules.pop(name, None)


def test_drivers_redo_a_chunk_that_stopped_before_writing(
    run_dir, stage_a_modules, monkeypatch
):
    """A chunk that failed after its QC file was written was taken as done."""
    stage_a = stage_a_modules["a_preprocess"]
    a_fast, a_download = stage_a_modules["a_fast"], stage_a_modules["a_download"]
    for day in range(len(DAYS)):
        _write_day(run_dir, day)

    def fail(trace):
        raise RuntimeError("worker stopped")

    with monkeypatch.context() as patch:
        patch.setattr(stage_a, "decimate_segment", fail)
        with pytest.raises(RuntimeError):
            stage_a.process_chunk("OBS", DAYS)
    qc_files = list((run_dir / "work" / "OBS" / "qc").glob("*.json"))
    assert len(qc_files) == 1
    assert not list((run_dir / "work" / "OBS").glob("phys/*.mseed"))
    assert a_fast.remaining("OBS") == DAYS
    assert a_download.remaining("OBS") == DAYS

    _, written, status = stage_a.process_chunk("OBS", DAYS)
    assert status == "ok" and written
    assert json.loads(qc_files[0].read_text())["complete"] is True
    assert a_fast.remaining("OBS") == []
    assert a_download.remaining("OBS") == []


def test_qc_files_without_the_complete_key_still_count_as_done(
    run_dir, stage_a_modules
):
    """QC files of earlier runs have no "complete" key and must not be redone."""
    for day in range(len(DAYS)):
        _write_day(run_dir, day)
    folder = run_dir / "work" / "OBS" / "qc"
    folder.mkdir(parents=True)
    (folder / "OBS.2020.001.json").write_text(json.dumps({"days": [str(DAYS[0])]}))
    assert stage_a_modules["a_fast"].remaining("OBS") == DAYS[1:]
    assert stage_a_modules["a_download"].remaining("OBS") == DAYS[1:]
