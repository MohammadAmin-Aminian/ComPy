"""Tilt triplets, archive discovery, response checks and pressure-unit selection."""

import numpy as np
import pytest
from obspy import Stream, Trace, UTCDateTime

from compy_pressure import tilt


@pytest.mark.parametrize("offset", [0.5, 0.9995, 0.002])
def test_to_target_rate_keeps_off_grid_one_hertz_traces(offset):
    """1 Hz traces starting more than 1 ms after a whole second were dropped."""
    trace = Trace(np.random.default_rng(0).normal(size=3600), {"sampling_rate": 1.0})
    trace.stats.starttime = UTCDateTime(2012, 1, 1) + offset
    out = tilt.to_target_rate(Stream([trace]))
    assert len(out) == 1
    assert out[0].stats.sampling_rate == 1.0
    assert out[0].stats.starttime.timestamp % 1 == 0
    assert out[0].stats.npts >= 3598
    assert np.isfinite(out[0].data).all()


def test_to_target_rate_snaps_on_grid_one_hertz_trace_unchanged():
    """A 1 Hz trace within 1 ms of a whole second keeps its samples."""
    data = np.random.default_rng(1).normal(size=3600)
    trace = Trace(data.copy(), {"sampling_rate": 1.0})
    trace.stats.starttime = UTCDateTime(2012, 1, 1) + 0.0005
    out = tilt.to_target_rate(Stream([trace]))
    assert out[0].stats.starttime == UTCDateTime(2012, 1, 1)
    assert out[0].stats.npts == 3600


def test_day_key_accepts_daily_mseed_names():
    """Daily NET.STA.LOC.CHA.YYYYMMDD.mseed names raised ValueError."""
    assert tilt.day_key("XX.A..LHZ.20200301.mseed") == "2020.061"
    assert tilt.day_key("XX.A..LHZ.D.2020.061") == "2020.061"
    assert tilt.day_key("/x/XX.A.00.LHZ.20191231.MSEED") == "2019.365"


def _row(seed, start, end, inventory="a.xml"):
    return {
        "Seed_id": seed,
        "channel_start_time": start,
        "channel_end_time": end,
        "ppsd_status": "complete",
        "ppsd_npz_file": f"/r/{seed}/{start[:4]}/ppsd.npz",
        "inventory_file": inventory,
    }


def _split_horizontal_master():
    import pandas as pd

    return pd.DataFrame(
        [
            _row("XX.A..LHZ", "2012-01-01T00:00:00", ""),
            _row("XX.A..LH1", "2012-01-01T00:00:00", "2013-01-01T00:00:00"),
            _row("XX.A..LH2", "2012-01-01T00:00:00", "2013-01-01T00:00:00"),
            _row("XX.A..LH1", "2013-01-01T00:00:00", ""),
            _row("XX.A..LH2", "2013-01-01T00:00:00", ""),
        ]
    )


def test_choose_triplets_warns_when_later_horizontal_epochs_are_unused():
    """Horizontal epochs after the first were left out without any message."""
    with pytest.warns(UserWarning, match="horizontal epochs overlap"):
        triplets = tilt.choose_triplets(_split_horizontal_master())
    assert len(triplets) == 1


def test_choose_triplets_does_not_warn_for_one_epoch_listed_twice(recwarn):
    """The same horizontal epoch from two StationXML files is one epoch."""
    import pandas as pd

    master = pd.DataFrame(
        [
            _row("XX.A..LHZ", "2012-01-01T00:00:00", ""),
            _row("XX.A..LH1", "2012-01-01T00:00:00", ""),
            _row("XX.A..LH2", "2012-01-01T00:00:00", ""),
            _row("XX.A..LH1", "2012-01-01T00:00:00", "", inventory="b.xml"),
        ]
    )
    assert len(tilt.choose_triplets(master)) == 1
    assert not [w for w in recwarn if "horizontal" in str(w.message)]


def test_run_tilt_records_unused_horizontal_epochs(tmp_path, monkeypatch):
    """tilt.json did not say that part of a vertical epoch was never processed."""
    import json
    from concurrent.futures import ThreadPoolExecutor

    from compy_pressure import network

    monkeypatch.setattr(
        tilt, "load_master_dataset", lambda _: _split_horizontal_master()
    )
    monkeypatch.setattr(network, "scan_files", lambda *args: {})
    monkeypatch.setattr(
        tilt, "safe_job", lambda z, one, two, files: {"status": "complete"}
    )
    monkeypatch.setattr(
        tilt,
        "ProcessPoolExecutor",
        lambda max_workers, mp_context: ThreadPoolExecutor(max_workers),
    )
    report = tilt.run_tilt(tmp_path, tmp_path, tmp_path, workers=1)
    saved = json.loads((tmp_path / "_workflow" / "tilt.json").read_text())
    for content in (report, saved):
        (message,) = content["unused_horizontal_epochs"]
        assert "XX.A..LHZ" in message


def _write_day(folder, name, network, station, location):
    trace = Trace(np.arange(60, dtype=np.int32))
    trace.stats.update(
        dict(network=network, station=station, location=location, channel="BDH")
    )
    folder.mkdir(parents=True, exist_ok=True)
    trace.write(str(folder / name), format="MSEED")


def test_discover_waveforms_selects_location_alias_files(tmp_path):
    """Files named "00" for a blank header location were skipped by the id filter."""
    from compy_pressure.archive import discover_waveforms

    _write_day(
        tmp_path / "2012/7D/J28A/BDH.D", "7D.J28A.00.BDH.D.2012.001", "7D", "J28A", ""
    )
    _write_day(
        tmp_path / "2012/7D/J29A/BDH.D", "7D.J29A..BDH.D.2012.001", "7D", "J29A", ""
    )
    records = discover_waveforms(tmp_path, seed_ids={"7D.J28A..BDH", "7D.J29A..BDH"})
    assert {r.seed_id for r in records} == {"7D.J28A..BDH", "7D.J29A..BDH"}
    records = discover_waveforms(tmp_path, seed_ids={"7D.J28A..BDH"})
    assert [r.seed_id for r in records] == ["7D.J28A..BDH"]


def test_discover_waveforms_keeps_real_00_channel_identity(tmp_path):
    """A real location 00 file is still selected under its own id."""
    from compy_pressure.archive import discover_waveforms

    _write_day(
        tmp_path / "2012/7D/J28A/BDH.D", "7D.J28A.00.BDH.D.2012.001", "7D", "J28A", "00"
    )
    records = discover_waveforms(tmp_path, seed_ids={"7D.J28A.00.BDH"})
    assert [r.seed_id for r in records] == ["7D.J28A.00.BDH"]
    # Its header is not blank, so it does not stand for the blank-location id.
    with pytest.raises(FileNotFoundError):
        discover_waveforms(tmp_path, seed_ids={"7D.J28A..BDH"})


def _planted_triplet(tmp_path):
    rows = []
    for code in ("LHZ", "LH1", "LH2"):
        folder = tmp_path / code
        folder.mkdir()
        (folder / "inventory.xml").write_text(f"<{code}/>")
        rows.append(
            {
                "Seed_id": f"XX.A..{code}",
                "channel_start_time": "2012-01-01T00:00:00",
                "channel_end_time": "",
                "ppsd_npz_file": str(folder / "ppsd.npz"),
            }
        )
    day = tmp_path / "XX.A..LHZ.D.2012.001"
    day.write_bytes(b"x")
    files = {"XX.A..LHZ": [day]}
    summary = tmp_path / "LHZ" / "tilt" / "summary.json"
    summary.parent.mkdir()
    return rows, files, summary


def _refuse_recompute(*args, **kwargs):
    raise RuntimeError("recomputed")


def test_triplet_job_recomputes_complete_result_without_matching_fingerprint(
    tmp_path, monkeypatch
):
    """A complete summary was reused whatever the code, settings or inputs."""
    import json

    rows, files, summary = _planted_triplet(tmp_path)
    old = {"status": "complete", "channels": [r["Seed_id"] for r in rows]}
    summary.write_text(json.dumps(old))
    monkeypatch.setattr(tilt, "read_inventory", _refuse_recompute)
    with pytest.raises(RuntimeError, match="recomputed"):
        tilt.triplet_job(*rows, files)


def test_triplet_job_reuses_result_only_while_fingerprint_matches(
    tmp_path, monkeypatch
):
    """A matching fingerprint is reused; a changed setting or input is not."""
    import json

    rows, files, summary = _planted_triplet(tmp_path)
    old = {
        "status": "complete",
        "channels": [r["Seed_id"] for r in rows],
        "fingerprint": tilt.triplet_fingerprint(rows, files),
    }
    summary.write_text(json.dumps(old))
    monkeypatch.setattr(tilt, "read_inventory", _refuse_recompute)
    assert tilt.triplet_job(*rows, files) == old
    monkeypatch.setattr(tilt, "WINDOW_HOURS", 3)
    with pytest.raises(RuntimeError, match="recomputed"):
        tilt.triplet_job(*rows, files)
    monkeypatch.setattr(tilt, "WINDOW_HOURS", 6)
    files["XX.A..LHZ"][0].write_bytes(b"xy")
    with pytest.raises(RuntimeError, match="recomputed"):
        tilt.triplet_job(*rows, files)


def _channel(stage_gain, declared, units="PA"):
    from obspy.core.inventory import Channel
    from obspy.core.inventory.response import Response

    response = Response.from_paz(
        zeros=[],
        poles=[],
        stage_gain=stage_gain,
        input_units=units,
        output_units="COUNTS",
    )
    response.instrument_sensitivity.frequency = 1.0
    response.instrument_sensitivity.value = declared
    return Channel(
        code="BDH",
        location_code="",
        latitude=0,
        longitude=0,
        elevation=-1000,
        depth=0,
        sample_rate=8,
        response=response,
    )


def test_sensitivity_inconsistent_with_stages_is_flagged():
    """A declared sensitivity 100 times off the stage gains passed without a word."""
    from compy_pressure.ppsd import response_handling

    with pytest.warns(UserWarning, match="100 times the declared sensitivity"):
        assert response_handling(_channel(100.0, 1.0)) == ("hydrophone", "Pa^2/Hz")


@pytest.mark.parametrize(
    ("gain", "declared", "units"),
    [(100.0, 100.0, "PA"), (-4.0, -4.0, "PA"), (100.0, 103.0, "M/S")],
)
def test_consistent_sensitivity_is_not_flagged(recwarn, gain, declared, units):
    """Consistent or signed responses, and mismatches within 5 percent, stay quiet."""
    from compy_pressure.ppsd import response_handling

    response_handling(_channel(gain, declared, units))
    assert not [w for w in recwarn if "declared sensitivity" in str(w.message)]


def test_pressure_only_reports_unsupported_pressure_units(tmp_path, monkeypatch):
    """A gauge declared in hPa vanished from --pressure-only runs without a word."""
    import json

    from obspy.core.inventory import Channel, Inventory, Network, Site, Station
    from obspy.core.inventory.response import Response

    from compy_pressure import network
    from compy_pressure.inventory import synchronize_inventory

    start = UTCDateTime("2020-01-01")
    inventories, data, exports = (tmp_path / n for n in ("inv", "Data", "exports"))
    inventories.mkdir()
    channels = []
    for location, code, units in (("00", "BDH", "PA"), ("10", "BDH", "HPA")):
        response = Response.from_paz(
            zeros=[], poles=[], stage_gain=4, input_units=units, output_units="COUNTS"
        )
        response.instrument_sensitivity.frequency = 1
        channels.append(
            Channel(
                code=code,
                location_code=location,
                latitude=1,
                longitude=2,
                elevation=-1000,
                depth=0,
                sample_rate=8,
                start_date=start,
                end_date=start + 4096,
                response=response,
            )
        )
        trace = Trace(np.zeros(4096, dtype=np.int32))
        trace.stats.update(
            dict(
                network="XX",
                station="TEST",
                location=location,
                channel=code,
                sampling_rate=8,
                starttime=start,
            )
        )
        folder = data / "XX" / "TEST" / f"{code}.D"
        folder.mkdir(parents=True, exist_ok=True)
        trace.write(
            str(folder / f"XX.TEST.{location}.{code}.D.2020.001"), format="MSEED"
        )
    station = Station(
        code="TEST",
        latitude=1,
        longitude=2,
        elevation=-1000,
        site=Site(name="TEST"),
        channels=channels,
    )
    Inventory([Network(code="XX", stations=[station])], source="Test").write(
        str(inventories / "XX.xml"), format="STATIONXML"
    )
    synchronize_inventory(inventories, exports)
    processed = []

    def fake_job(row, paths, results_directory, options):
        processed.append(row["Seed_id"])
        return {n: row[n] for n in network.KEYS} | {"ppsd_status": "failed"}

    monkeypatch.setattr(network, "ppsd_job", fake_job)
    results = tmp_path / "results"
    report = network.run_stage(
        "ppsd",
        exports,
        results,
        network.scan_files(data),
        workers=1,
        pressure_only=True,
    )
    assert processed == ["XX.TEST.00.BDH"]
    assert report["unsupported_pressure_units"] == ["XX.TEST.10.BDH"]
    saved = json.loads((results / "_workflow" / "ppsd.json").read_text())
    assert saved["unsupported_pressure_units"] == ["XX.TEST.10.BDH"]
