"""Pipeline consumers of stage C and stage A outputs: empty bins and unfinished chunks."""

import importlib
import json
import os
import sys
import time
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

PIPELINE = Path(__file__).resolve().parents[1] / "pipeline"
NAMES = ("config", "a_preprocess", "run_bdc", "c_compliance", "e_invert",
         "e_alternative_inversions", "f_figures", "g_report")  # fmt: skip
FREQS = np.array([0.006, 0.008, 0.010, 0.012])
BAND = np.array([0.0055, 0.0125])
ETA = np.array([4e-11, 3e-11, 2.5e-11, 2e-11])


@pytest.fixture
def pipeline(tmp_path, monkeypatch):
    """Import pipeline scripts against a run folder in tmp_path."""
    monkeypatch.setenv("COMPY_RUN_DIR", str(tmp_path))
    monkeypatch.setenv("COMPY_STATIONS", "AA01")
    monkeypatch.delenv("COMPY_PIPELINE_CONFIG", raising=False)
    monkeypatch.delenv("COMPY_SDS", raising=False)
    monkeypatch.syspath_prepend(str(PIPELINE))

    def load(*names):
        for name in NAMES:
            sys.modules.pop(name, None)
        return [importlib.import_module(n) for n in names]

    yield load
    for name in NAMES:
        sys.modules.pop(name, None)


def _station_with_months(root, n_windows=600):
    """Stage C output of AA01: four whole months and one with an empty bin."""
    out = root / "results" / "AA01"
    out.mkdir(parents=True)
    np.savez(out / "AA01_compliance_compy.npz", freqs=FREQS, band=BAND,
             compliance=ETA, uncertainty=0.05 * ETA, depth=4000.0, gain=1.0)  # fmt: skip
    rng = np.random.default_rng(0)
    monthly = {
        f"2019-{m:02d}": {"n": 100, "compliance": (ETA * (1 + 0.05 * rng.standard_normal(4))).tolist(),
                          "uncertainty": (0.1 * ETA).tolist()}
        for m in range(1, 5)
    }  # fmt: skip
    empty = ETA.copy()
    empty[0] = np.nan  # a bin no window of that month kept (exclusive gate)
    monthly["2019-05"] = {"n": 100, "compliance": empty.tolist(),
                          "uncertainty": (0.1 * ETA).tolist()}  # fmt: skip
    result = dict(gain=1.0, n_windows=n_windows, band_hz=BAND.tolist(), threshold=0.9,
                  median_coherence_in_band=0.95, median_relative_uncertainty=0.05,
                  monthly=monthly)  # fmt: skip
    (out / "AA01_summary.json").write_text(
        json.dumps({"gains": {"compy": 1.0}, "results": {"compy": result}})
    )


def test_inversion_input_skips_a_month_with_an_empty_bin(pipeline, tmp_path):
    """A monthly stack with a NaN bin made the monthly covariance NaN (build raised)."""
    (e_invert,) = pipeline("e_invert")
    _station_with_months(tmp_path)
    data, info = e_invert.load_data("AA01")
    assert info["months"] == 4
    assert np.isfinite(data.covariance).all()


def test_alternative_inversions_skip_a_month_with_an_empty_bin(pipeline, tmp_path):
    """A monthly stack with a NaN bin made the monthly standard deviation NaN."""
    (alternatives,) = pipeline("e_alternative_inversions")
    _station_with_months(tmp_path)
    _, freqs, eta, sigma = alternatives.monthly_data("AA01")
    assert len(freqs) == 4 and np.isfinite(eta).all()
    assert np.isfinite(sigma).all() and np.all(sigma > 0)


def test_report_skips_a_month_with_an_empty_bin(pipeline, tmp_path):
    """The report counted a month with a NaN bin and its deviation range became NaN."""
    (g_report,) = pipeline("g_report")
    _station_with_months(tmp_path, n_windows=320)
    rec = g_report.station_record("AA01", {"AA01": (1.0, 2.0, 4000.0)})
    assert rec["months"] == 4
    assert np.isfinite(rec["monthly_dev"]).all()


@pytest.mark.parametrize("bootstrap", [True, False])
def test_auto_inversion_input_drops_an_empty_bin(pipeline, tmp_path, bootstrap):
    """A band bin of the full stack with NaN compliance stopped the default inversion."""
    (e_invert,) = pipeline("e_invert")
    out = tmp_path / "results" / "AA01"
    out.mkdir(parents=True)
    freqs = np.array([0.006, 0.008, 0.010, 0.012, 0.014])
    eta = np.array([4e-11, np.nan, 2.5e-11, 2e-11, 1.8e-11])  # no window kept 8 mHz
    stored = dict(freqs=freqs, band=np.array([0.0055, 0.0145]), compliance=eta,
                  uncertainty=np.where(np.isfinite(eta), 0.05 * eta, np.inf),
                  depth=4000.0, gain=1.0)  # fmt: skip
    if bootstrap:  # stage C since ComPy 1.3; the bootstrap also cut the last bin
        stored.update(cov_freqs=freqs, cov_rel=0.01 * np.eye(5),
                      cov_usable=np.array([True, True, True, True, False]))  # fmt: skip
    np.savez(out / "AA01_compliance_compy.npz", **stored)
    result = dict(gain=1.0, n_windows=600, band_hz=[0.0055, 0.0145], monthly={})
    (out / "AA01_summary.json").write_text(
        json.dumps({"gains": {"compy": 1.0}, "results": {"compy": result}})
    )
    data, info = e_invert.load_auto_data("AA01")
    assert np.isfinite(data.eta).all() and np.isfinite(data.covariance).all()
    assert 0.008 not in data.freqs
    assert info["noisy_bins_cut"] == (1 if bootstrap else 0)


def test_report_deviation_ignores_a_bin_empty_in_the_full_stack(pipeline, tmp_path):
    """A NaN bin of the full stack made every monthly deviation NaN."""
    (g_report,) = pipeline("g_report")
    _station_with_months(tmp_path, n_windows=320)
    path = tmp_path / "results" / "AA01" / "AA01_compliance_compy.npz"
    eta = ETA.copy()
    eta[0] = np.nan  # empty in the full stack, so empty in every month
    np.savez(path, freqs=FREQS, band=BAND, compliance=eta, uncertainty=0.05 * ETA,
             depth=4000.0, gain=1.0)  # fmt: skip
    summary_path = path.with_name("AA01_summary.json")
    summary = json.loads(summary_path.read_text())
    for month in summary["results"]["compy"]["monthly"].values():
        month["compliance"][0] = np.nan
    summary_path.write_text(json.dumps(summary))
    rec = g_report.station_record("AA01", {"AA01": (1.0, 2.0, 4000.0)})
    assert rec["months"] == 5
    assert np.isfinite(rec["monthly_dev"]).all()


class _Inventory:
    """Just what c_compliance.main reads of a StationXML."""

    def select(self, **kwargs):
        return [] if "channel" in kwargs else self  # no pressure response stages

    def __getitem__(self, i):
        return [SimpleNamespace(elevation=-4000.0)]


def test_stage_c_summary_uncertainty_ignores_empty_bins(
    pipeline, tmp_path, monkeypatch
):
    """A band bin with NaN compliance turned median_relative_uncertainty into NaN."""
    (stage_c,) = pipeline("c_compliance")
    eta = ETA.copy()
    eta[0] = np.nan  # no accepted window kept this bin
    uncertainty = np.r_[np.inf, 0.05 * ETA[1:]]
    result = SimpleNamespace(
        freqs=FREQS, band=tuple(BAND), n_windows=600, n_averages=1200, rejected=0,
        coherence=np.array([0.0, 0.9, 0.9, 0.9]), phase_deg=np.zeros(4),
        compliance=eta, uncertainty=uncertainty, window_mean=eta, window_std=eta,
        all_freqs=FREQS, mean_coherence_all=np.full(4, 0.9),
        stack={"S_zz": np.ones(4), "S_pp": np.ones(4), "S_pz": np.ones(4)},
        window_starts=[],
    )  # fmt: skip
    monkeypatch.setattr(stage_c, "read_inventory", lambda path: _Inventory())
    monkeypatch.setattr(stage_c, "load_windows", lambda station: ([], 0))
    monkeypatch.setattr(stage_c, "gains_for", lambda station: {"compy": 1.0})
    monkeypatch.setattr(stage_c, "run_gain", lambda *a: (result, 0.9, {}))
    monkeypatch.setattr(stage_c, "monthly", lambda *a: {})
    monkeypatch.setattr(stage_c, "response_check", lambda *a: None)
    monkeypatch.setattr(stage_c, "accepted_spectra", lambda *a: None)
    monkeypatch.setattr(stage_c, "stack_errors", lambda *a: None)
    monkeypatch.setattr(stage_c, "SAVE_WINDOW_LEVELS", False)
    monkeypatch.setattr(sys, "argv", ["c_compliance.py", "AA01"])
    stage_c.main()
    summary = json.loads(
        (tmp_path / "results" / "AA01" / "AA01_summary.json").read_text()
    )
    value = summary["results"]["compy"]["median_relative_uncertainty"]
    assert value == pytest.approx(0.05)


def test_stage_a_done_waits_for_complete_qc_files(pipeline, tmp_path):
    """A QC file left by a chunk that stopped part-way counted the station as done."""
    (run_bdc,) = pipeline("run_bdc")
    from obspy import UTCDateTime

    chunks = [UTCDateTime(2019, 1, 1), UTCDateTime(2019, 1, 7)]
    qc = tmp_path / "work" / "AA01" / "qc"
    qc.mkdir(parents=True)
    paths = [qc / f"AA01.{d.year}.{d.julday:03d}.json" for d in chunks]

    def write(flags):
        old = time.time() - 2 * run_bdc.SETTLE_S
        for path, flag in zip(paths, flags):
            body = {"days": []} if flag is None else {"days": [], "complete": flag}
            path.write_text(json.dumps(body))
            os.utime(path, (old, old))

    write([True, False])
    assert not run_bdc.stage_a_done("AA01", chunks)
    write([True, True])
    assert run_bdc.stage_a_done("AA01", chunks)
    write([None, True])  # files of earlier runs have no "complete" key
    assert run_bdc.stage_a_done("AA01", chunks)


def test_stage_c_response_check_ignores_an_empty_bin(pipeline):
    """The phase 0 of a bin no window kept entered the fit and pulled k far from the truth."""
    from compy.response_check import predicted_residual

    (stage_c,) = pipeline("c_compliance")
    stages = [(np.array([0j]), np.array([-2 * np.pi * 0.002 + 0j]), True)]
    f = np.arange(0.005, 0.0151, 0.00122)
    phase = 180.0 + predicted_residual(stages, f, 0.5)
    phase = (phase + 180.0) % 360.0 - 180.0
    eta = np.full(len(f), 2e-11)
    eta[-1], phase[-1] = np.nan, 0.0  # no accepted window kept this bin
    result = SimpleNamespace(
        freqs=f, band=(f[0], f[-1]), phase_deg=phase, compliance=eta
    )
    check = stage_c.response_check(result, stages)
    assert check["polarity_deg"] == 180.0
    assert check["k"] == pytest.approx(0.5, rel=0.03)
