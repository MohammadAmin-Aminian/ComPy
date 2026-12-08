"""Nearby-station pairing in time, peer-set reporting, failed targets and coherence."""

import json
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
from obspy import Trace, UTCDateTime
from obspy.core.inventory import (
    Channel,
    Equipment,
    Inventory,
    Network,
    Site,
    Station,
)
from obspy.core.inventory.response import Response
from obspy.signal import PPSD

from compy_pressure import nearby_test as nearby
from compy_pressure import paired_spectra
from compy_pressure.inventory import (
    build_master_dataset,
    load_master_dataset,
    save_master_dataset,
    synchronize_inventory,
    update_processing_results,
)

START = UTCDateTime("2020-01-01")
CRITERIA = replace(
    nearby.Criteria(), minimum_common_days=4, minimum_daily_coverage_hours=0.25
)


def saved_archive(tmp_path, specs):
    """Saved PPSDs of stations given as (net, sta, lon, days, hours, gain(hour))."""
    inventory_dir = tmp_path / "inventories"
    inventory_dir.mkdir()
    networks = {}
    for net, name, lon, *_ in specs:
        response = Response.from_paz(
            zeros=[], poles=[], stage_gain=4, input_units="PA", output_units="COUNTS"
        )
        response.instrument_sensitivity.frequency = 1
        channel = Channel(
            code="BDH",
            location_code="00",
            latitude=0,
            longitude=lon,
            elevation=-1000,
            depth=0,
            sample_rate=8,
            start_date=START,
            end_date=START + 31 * 86400,
            response=response,
            sensor=Equipment(type="Hydrophone"),
        )
        station = Station(
            code=name,
            latitude=0,
            longitude=lon,
            elevation=-1000,
            site=Site(name=name),
            channels=[channel],
        )
        networks.setdefault(net, []).append(station)
    inv = Inventory(
        [Network(code=n, stations=s) for n, s in networks.items()], source="Test"
    )
    inv.write(str(inventory_dir / "all.xml"), format="STATIONXML")
    master = build_master_dataset(inventory_dir).astype(object).fillna("")
    base = np.random.default_rng(5).integers(-1000, 1000, 4096, dtype=np.int32)
    for index, record in master.iterrows():
        net, sta, _, _ = record.Seed_id.split(".")
        _, _, _, days, hours, gain = next(
            s for s in specs if s[0] == net and s[1] == sta
        )
        trace = Trace(base.copy())
        trace.stats.update(
            dict(
                network=net,
                station=sta,
                location="00",
                channel="BDH",
                sampling_rate=8,
                starttime=START,
            )
        )
        ppsd = PPSD(
            trace.stats,
            inv,
            special_handling="hydrophone",
            ppsd_length=512,
            period_limits=(0.25, 50),
        )
        for day in days:
            for hour in hours:
                trace.data = base * gain(hour)
                trace.stats.starttime = START + day * 86400 + hour * 3600
                ppsd.add(trace)
        directory = tmp_path / "results" / net / sta / f"{record.Seed_id}__epoch"
        directory.mkdir(parents=True)
        ppsd.save_npz(str(directory / "ppsd.npz"))
        inv.select(network=net, station=sta).write(
            str(directory / "inventory.xml"), format="STATIONXML"
        )
        master.loc[index, "ppsd_units"] = "Pa^2/Hz"
        master.loc[index, "ppsd_status"] = "complete"
        master.loc[index, "ppsd_npz_file"] = str(directory / "ppsd.npz")
    exports = tmp_path / "exports"
    save_master_dataset(master, exports)
    return exports


def ocean(hour):
    """The same ocean at every station: 12 dB louder in the second half of the day."""
    return 1 if hour < 12 else 4


def test_daily_pairing_requires_hours_recorded_at_the_same_time(tmp_path):
    """Days covered at opposite hours were paired, so the daily cycle read as 12 dB."""
    days = range(5)
    exports = saved_archive(
        tmp_path,
        [
            ("NN", "A", 0, days, [1, 5, 9], ocean),
            ("NN", "B", 0.1, days, [13, 17, 21], ocean),
            ("NN", "C", 0.1, days, [1, 5, 9], ocean),
        ],
    )
    rows = {r.Seed_id: r for _, r in load_master_dataset(exports).iterrows()}
    target, apart, together = (
        nearby.load_daily(rows[f"NN.{s}.00.BDH"], CRITERIA) for s in "ABC"
    )
    aligned, reason = nearby.align_pair(target, apart, CRITERIA)
    assert reason == "insufficient_common_days"
    assert len(aligned["days"]) == 0
    aligned, reason = nearby.align_pair(target, together, CRITERIA)
    assert not reason
    assert len(aligned["days"]) == 5
    np.testing.assert_allclose(aligned["difference"], 0, atol=1e-9)


def test_changing_reference_set_is_counted_in_the_summary(tmp_path):
    """A reference leaving the peer median put an unreported step in the residual."""
    every_day, first_days = range(8), range(4)
    exports = saved_archive(
        tmp_path,
        [
            ("NN", "A", 0, every_day, [2, 10, 18], lambda hour: 1),
            ("NN", "B", 0.1, every_day, [2, 10, 18], lambda hour: 1),
            ("NN", "C", 0.2, first_days, [2, 10, 18], lambda hour: 1),
            ("NN", "D", 0.3, every_day, [2, 10, 18], lambda hour: 4),
        ],
    )
    summary = nearby.run_nearby_test(
        exports,
        network="NN",
        station="A",
        criteria=CRITERIA,
        update_master=False,
        show=False,
    )[0]
    assert summary["status"] == "comparison_only"
    assert summary["reference_stations"] == 3
    with Path(summary["files"]["daily_comparison"]).open() as stream:
        lines = stream.read().splitlines()
    header = lines[0].split(",")
    steps = [
        float(line.split(",")[header.index("median_difference_db")])
        for line in lines[1:]
    ]
    np.testing.assert_allclose(steps[:4], 0, atol=1e-4)
    np.testing.assert_allclose(steps[4:], -6.0206, atol=1e-3)
    assert summary["partial_reference_set_days"] == 4
    saved = json.loads(
        Path(summary["files"]["spectra_comparison"])
        .with_name("comparison.json")
        .read_text()
    )
    assert saved["partial_reference_set_days"] == 4


def test_narrower_reference_band_is_not_a_changing_reference_set(tmp_path, monkeypatch):
    """A reference absent at some frequencies on every day is no step in time."""
    every_day = range(8)
    exports = saved_archive(
        tmp_path,
        [
            ("NN", "A", 0, every_day, [2, 10, 18], lambda hour: 1),
            ("NN", "B", 0.1, every_day, [2, 10, 18], lambda hour: 1),
            ("NN", "C", 0.2, every_day, [2, 10, 18], lambda hour: 1),
            ("NN", "D", 0.3, every_day, [2, 10, 18], lambda hour: 4),
        ],
    )
    load_daily = nearby.load_daily

    def narrow_d(row, criteria):
        data = load_daily(row, criteria)
        if row["Seed_id"].startswith("NN.D."):
            data.band = {**data.band, "maximum_hz": 0.05}
        return data

    monkeypatch.setattr(nearby, "load_daily", narrow_d)
    summary = nearby.run_nearby_test(
        exports,
        network="NN",
        station="A",
        criteria=CRITERIA,
        update_master=False,
        show=False,
    )[0]
    assert summary["reference_stations"] == 3
    frequencies = np.loadtxt(
        summary["files"]["frequency_comparison"],
        delimiter=",",
        skiprows=1,
        usecols=0,
    )
    assert (frequencies > 0.05).any() and (frequencies < 0.05).any()
    assert summary["joint_common_days"] == 8
    assert summary["partial_reference_set_days"] == 0


def test_target_without_depth_keeps_the_master_entries_of_the_others(tmp_path):
    """A blank water depth on one target stopped the run before any master update."""
    every_day = range(5)
    exports = saved_archive(
        tmp_path,
        [
            ("NN", "A", 0, every_day, [2, 10, 18], lambda hour: 1),
            ("NN", "B", 0.1, every_day, [2, 10, 18], lambda hour: 1),
            ("NN", "C", 0.2, every_day, [2, 10, 18], lambda hour: 1),
        ],
    )
    master = load_master_dataset(exports)
    master.loc[master.Seed_id.eq("NN.A.00.BDH"), "Profondeur"] = ""
    master.to_csv(exports / "master_inventory.csv", index=False)
    # The run still reports the failure, after the others are saved.
    with pytest.raises(ValueError, match="float"):
        nearby.run_nearby_test(exports, criteria=CRITERIA, show=False)
    after = load_master_dataset(exports).set_index("Seed_id")
    assert "nearby_result_file" in after, "no nearby result reached the master"
    for seed in ("NN.B.00.BDH", "NN.C.00.BDH"):
        assert Path(after.loc[seed, "nearby_result_file"]).is_file()
        assert after.loc[seed, nearby.STATUS_COLUMN] == after.loc[seed, "nearby_status"]
    assert not after.loc["NN.A.00.BDH", "nearby_result_file"]


@pytest.fixture
def unrelated_pair(tmp_path):
    """One day of pressure and vertical records of independent noise."""
    start = UTCDateTime("2020-01-02T00:00:00.100000")
    rate = 2
    data, inventories, exports, results = [
        tmp_path / n for n in ("data", "inventories", "exports", "results")
    ]
    data.mkdir()
    inventories.mkdir()
    rng = np.random.default_rng(11)
    channels = []
    for code, unit, gain, dip in [("BDH", "PA", 4, 0), ("BHZ", "M", 8, -90)]:
        response = Response.from_paz(
            zeros=[], poles=[], stage_gain=gain, input_units=unit, output_units="COUNTS"
        )
        response.instrument_sensitivity.frequency = 0.2
        channels.append(
            Channel(
                code=code,
                location_code="00",
                latitude=1,
                longitude=2,
                elevation=-1000,
                depth=0,
                sample_rate=rate,
                dip=dip,
                start_date=start - 86400,
                end_date=start + 2 * 86400,
                response=response,
            )
        )
        trace = Trace(
            rng.normal(size=86400 * rate + 8) * gain,
            header={
                "network": "XX",
                "station": "PAIR",
                "location": "00",
                "channel": code,
                "sampling_rate": rate,
                "starttime": start,
            },
        )
        trace.write(str(data / f"XX.PAIR.00.{code}.D.2020.002"), format="MSEED")
    station = Station(
        "PAIR",
        latitude=1,
        longitude=2,
        elevation=-1000,
        site=Site(name="Pair"),
        channels=channels,
    )
    inv = Inventory([Network("XX", stations=[station])], "Test")
    inv.write(str(inventories / "XX.xml"), format="STATIONXML")
    synchronize_inventory(inventories, exports)
    master = load_master_dataset(exports)
    patches = []
    for i, row in master.iterrows():
        folder = results / "XX" / "PAIR" / str(i)
        folder.mkdir(parents=True)
        inv.select(channel=row.Seed_id.split(".")[-1]).write(
            str(folder / "inventory.xml"), format="STATIONXML"
        )
        (folder / "ppsd.npz").write_bytes(b"saved product")
        patches.append(
            {n: row[n] for n in paired_spectra.KEYS}
            | {"ppsd_status": "complete", "ppsd_npz_file": str(folder / "ppsd.npz")}
        )
    update_processing_results(exports, patches)
    return data, exports, start


@pytest.mark.parametrize("segment_seconds, segments", [(43200, 2), (3600, 24)])
def test_coherence_noise_level_is_saved_with_the_segment_count(
    unrelated_pair, segment_seconds, segments
):
    """Two-segment coherence of pure noise (median 0.5) was saved with no noise level."""
    data, exports, start = unrelated_pair
    summary = paired_spectra.run_paired_spectra(
        exports,
        data_dir=data,
        network="XX",
        station="PAIR",
        start=start,
        days=1,
        segment_seconds=segment_seconds,
    )
    assert summary["status"] == "comparison_only"
    assert summary["retained_segments"] == segments
    saved = json.loads(Path(summary["files"]["result"]).read_text())
    assert saved["coherence_noise_mean"] == pytest.approx(1 / segments)
    null = 1 - 0.05 ** (1 / (segments - 1))
    assert saved["coherence_noise_95th_percentile"] == pytest.approx(null)
    assert any("1/N" in line for line in saved["limitations"])
    # Independent records: the microseism median stays below the noise level.
    assert summary["microseism_median_coherence"] < null
