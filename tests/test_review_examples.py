# SPDX-License-Identifier: GPL-3.0-only
"""Example scripts: gaps, dropped tails, missing options and legacy imports."""

import ast
import importlib.util
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from obspy import Stream, Trace, UTCDateTime, read
from obspy.core.inventory import Channel, Inventory, Network, Site, Station
from obspy.core.inventory.response import Response

REPO = Path(__file__).resolve().parents[1]
EXAMPLES = REPO / "examples"


def load_example(name):
    spec = importlib.util.spec_from_file_location(
        name.removesuffix(".py").replace("-", "_"), EXAMPLES / name
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


# -- 0_Download_data.py ------------------------------------------------------

START = UTCDateTime("2012-12-01")
RATE = 62.5
GAIN = 4.0  # counts per Pa


def _inventory():
    response = Response.from_paz(
        zeros=[], poles=[], stage_gain=GAIN, input_units="PA", output_units="COUNTS"
    )
    response.instrument_sensitivity.frequency = 0.1
    channel = Channel(
        code="BDH",
        location_code="00",
        latitude=1,
        longitude=2,
        elevation=-4000,
        depth=0,
        sample_rate=RATE,
        start_date=START - 1000,
        end_date=START + 86400,
        response=response,
    )
    station = Station(
        code="RR52",
        latitude=1,
        longitude=2,
        elevation=-4000,
        site=Site(name="x"),
        channels=[channel],
    )
    return Inventory([Network(code="YV", stations=[station])], source="test")


def _waveforms(gap_s):
    t = np.arange(int(3600 * RATE)) / RATE
    counts = GAIN * 100 * np.sin(2 * np.pi * 0.02 * t)  # 100 Pa at 20 mHz
    header = dict(
        network="YV",
        station="RR52",
        location="00",
        channel="BDH",
        sampling_rate=RATE,
        starttime=START,
    )
    trace = Trace(counts, header=header)
    if not gap_s:
        return Stream([trace])
    n0, ng = int(1800 * RATE), int(gap_s * RATE)
    first, second = trace.copy(), trace.copy()
    first.data = trace.data[:n0]
    second.data = trace.data[n0 + ng :]
    second.stats.starttime = START + (n0 + ng) / RATE
    return Stream([first, second])


def _run_download(monkeypatch, tmp_path, gap_s):
    example = load_example("0_Download_data.py")

    class FakeClient:
        def __init__(self, server):
            pass

        def get_stations(self, **kwargs):
            return _inventory()

        def get_waveforms(self, *args, **kwargs):
            return _waveforms(gap_s)

    monkeypatch.setattr(example, "Client", FakeClient)
    out = tmp_path / f"gap_{gap_s:g}.mseed"
    argv = ["0_Download_data.py", "YV", "RR52", "2012-12-01", "2012-12-01T01", str(out)]
    monkeypatch.setattr(sys, "argv", argv)
    example.main()
    return out


@pytest.mark.filterwarnings("ignore")
def test_download_example_stops_on_a_gap_instead_of_writing_nan(monkeypatch, tmp_path):
    """A one-second gap used to give a trace written entirely as NaN, silently."""
    out = _run_download(monkeypatch, tmp_path, 0)
    trace = read(str(out))[0]
    assert np.isfinite(trace.data).all()
    middle = trace.data[len(trace.data) // 4 : len(trace.data) // 4 + 500]
    assert np.std(middle) * np.sqrt(2) == pytest.approx(100, rel=0.02)

    with pytest.raises(ValueError, match="gap"):
        _run_download(monkeypatch, tmp_path, 1.0)
    assert not (tmp_path / "gap_1.mseed").exists()


# -- 2_Rotation.py -----------------------------------------------------------


@pytest.mark.filterwarnings("ignore")
def test_rotation_example_reports_the_tail_it_leaves_out(monkeypatch, tmp_path, capsys):
    """The half hour after the last complete window used to be dropped unreported."""
    fs, n = 1.25, int(3.5 * 3600 * 1.25)
    rng = np.random.default_rng(0)
    h1, h2 = rng.standard_normal(n) * 1e-6, rng.standard_normal(n) * 1e-6
    z = rng.standard_normal(n) * 1e-7 + 0.02 * h1 + 0.01 * h2
    header = dict(network="XX", station="SYN", sampling_rate=fs, starttime=START)
    stream = Stream(
        [
            Trace(data, header=dict(header, channel=code))
            for data, code in ((z, "HHZ"), (h1, "HH1"), (h2, "HH2"))
        ]
    )
    inp, out = tmp_path / "in.mseed", tmp_path / "out.mseed"
    stream.write(str(inp), format="MSEED")
    example = load_example("2_Rotation.py")
    argv = ["2_Rotation.py", str(inp), str(out), "--clean-hours", "3"]
    monkeypatch.setattr(sys, "argv", argv)
    example.main()
    assert read(str(out))[0].stats.npts == 3 * 4500
    printed = capsys.readouterr().out
    assert "1800 s" in printed and "left out" in printed


# -- 5_Pressure_QC.py --------------------------------------------------------


def test_pressure_qc_example_asks_for_the_inventory_folder(
    monkeypatch, tmp_path, capsys
):
    """--data-dir without --inventory-dir used to stop with a TypeError on Path(None)."""
    pytest.importorskip("pandas")
    example = load_example("5_Pressure_QC.py")
    monkeypatch.delenv("COMPY_PRESSURE_INVENTORY_DIR", raising=False)
    (tmp_path / "sds").mkdir()
    argv = ["5_Pressure_QC.py", "--output", str(tmp_path / "o")]
    monkeypatch.setattr(sys, "argv", [*argv, "--data-dir", str(tmp_path / "sds")])
    with pytest.raises(SystemExit) as stop:
        example.main()
    assert stop.value.code == 2
    assert "--inventory-dir" in capsys.readouterr().err


# -- 1_Transients_EQ.py ------------------------------------------------------


def test_interactive_transients_honour_the_earthquake_options(monkeypatch, tmp_path):
    """--interactive used to query USGS despite --no-eqs, with 0.5 d per magnitude."""
    tiskitpy = pytest.importorskip("tiskitpy")
    example = load_example("1_Transients_EQ.py")
    calls, treated = [], []

    def fake_spans(start, end, minmag, days_per_magnitude):
        calls.append(days_per_magnitude)
        return []

    class FakeTransient:
        def __init__(self, *args):
            pass

        def calc_timing(self, trace, eq_spans=None):
            pass

        def calc_transient(self, trace, eq_spans=None, plots=False):
            pass

        def remove_transient(self, trace, plots=False):
            treated.append(trace.stats.channel)
            return trace.copy()

    monkeypatch.setattr(example, "earthquake_spans", fake_spans)
    monkeypatch.setattr(tiskitpy, "PeriodicTransient", FakeTransient)
    monkeypatch.setattr(tiskitpy, "TimeSpans", lambda spans=None: spans)
    header = dict(network="XX", station="S", sampling_rate=1.0, starttime=START)
    stream = Stream(
        [
            Trace(np.ones(100, dtype=np.float32), header=dict(header, channel=code))
            for code in ("BH1", "BH2", "BHZ", "BDH")
        ]
    )
    stream.write(str(tmp_path / "in.mseed"), format="MSEED")
    base = [str(tmp_path / "in.mseed"), "--interactive", "--clip", "-1", "1"]

    argv = ["1_Transients_EQ.py", *base, str(tmp_path / "a.mseed"), "--no-eqs"]
    monkeypatch.setattr(sys, "argv", argv)
    example.main()
    assert calls == []

    argv = ["1_Transients_EQ.py", *base, str(tmp_path / "b.mseed")]
    monkeypatch.setattr(sys, "argv", [*argv, "--days-per-magnitude", "1.5"])
    example.main()
    assert calls == [1.5]
    assert treated == ["BHZ", "BHZ"]


# -- every example -----------------------------------------------------------

LEGACY_MODULES = {
    "inv_compy",
    "ffplot",
    "compy_numerics",
    "compy_streams",
    "compy_processing",
    "compy_diagnostics",
    "compy_cleaning",
    "compy_inversion",
}


def _imported_modules(path):
    for node in ast.walk(ast.parse(path.read_text(), filename=str(path))):
        if isinstance(node, ast.Import):
            yield from (alias.name.split(".")[0] for alias in node.names)
        elif isinstance(node, ast.ImportFrom) and node.module and not node.level:
            yield node.module.split(".")[0]
        elif (
            isinstance(node, ast.Call)
            and isinstance(node.func, ast.Name)
            and node.func.id == "__import__"
            and node.args
            and isinstance(node.args[0], ast.Constant)
        ):
            yield str(node.args[0].value).split(".")[0]


def test_examples_do_not_import_deprecated_modules():
    """plot_deep_posterior.py used to take gravd from the deprecated inv_compy."""
    found = {
        path.name: sorted(set(_imported_modules(path)) & LEGACY_MODULES)
        for path in sorted(EXAMPLES.glob("*.py"))
    }
    assert {name: mods for name, mods in found.items() if mods} == {}
