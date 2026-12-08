import csv
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from obspy import UTCDateTime
from obspy.core.inventory import Channel, Inventory, Network, Site, Station
from obspy.taup import TauPyModel

from compy_pressure import local_p_check as lc
from compy_pressure.local_p_reference import simulate_plane_wave


@pytest.fixture(scope="module")
def taup():
    return TauPyModel("iasp91")


def open_epoch(latitude, longitude):
    """An open-ended channel epoch at a station position."""
    return SimpleNamespace(
        channel=SimpleNamespace(start_date=None, end_date=None),
        station=SimpleNamespace(latitude=latitude, longitude=longitude),
    )


def reason_of(event, ctx):
    """Reason with which process_event stops for an event."""
    with pytest.raises(lc.EventRejected) as info:
        lc.process_event(event, ctx)
    return info.value.reason, info.value.detail


def test_screening_list_does_not_reject_the_event_itself(taup, monkeypatch):
    """The event's own entry in the screening catalogue used to screen it out."""

    def no_data(*args, **kwargs):
        raise lc.EventRejected("stub_no_data")

    monkeypatch.setattr(lc, "load_pair", no_data)
    t = UTCDateTime("2020-03-01T00:00:00")
    event = {
        "id": "us1000abcd",
        "time": t,
        "latitude": 44.0,
        "longitude": -129.0,
        "depth_km": 10.0,
        "magnitude": 5.8,
        "horizontal_error_km": None,
        "depth_error_km": None,
    }
    epoch = open_epoch(45.0, -129.0)

    def ctx(screening):
        return SimpleNamespace(
            options=dict(lc.DEFAULTS),
            p_epochs=[epoch],
            v_epochs=[epoch],
            model=taup,
            screening=screening,
            rate=100.0,
            quantum=0.01,
            depth=3000.0,
            p_index=None,
            v_index=None,
            current={},
        )

    own = dict(event)
    assert reason_of(event, ctx([own]))[0] == "stub_no_data"
    # Same earthquake, other id, origin 2 s earlier in the screening catalogue.
    copy = dict(event, id="ak0201", time=t - 2.0, latitude=44.05)
    assert reason_of(event, ctx([copy]))[0] == "stub_no_data"
    # A different, earlier large event still screens the event.
    earlier = dict(event, id="us_other", time=t - 600.0, latitude=10.0)
    assert reason_of(event, ctx([earlier])) == ("screening_catalogue_event", "us_other")


def flat_responses(pressure_gain, vertical_gain):
    """Counts per Pa and counts per (m/s), flat and real."""

    def evaluate(f):
        rp = np.full(f.shape, pressure_gain, dtype=complex)
        rv = np.full(f.shape, vertical_gain, dtype=complex)
        return rp, rv, np.ones(f.shape), np.ones(f.shape)

    return evaluate


@pytest.fixture(scope="module")
def plane_wave():
    """FDTD seafloor p and v (3000 m water) on a 100 Hz grid, onset index."""
    t, p, v, onset = simulate_plane_wave(
        depth=3000.0,
        dz=4.0,
        duration=14.0,
        peak_frequency=6.0,
        source_below_seafloor=800.0,
        solid_speed=3000.0,
        solid_density=2200.0,
    )
    grid = np.arange(0, t[-1], 0.01)
    return np.interp(grid, t, p), np.interp(grid, t, v), int(round(onset * 100))


def run_delayed_event(plane_wave, taup, monkeypatch, delay_samples):
    """process_event on the plane wave placed at the predicted P, pressure late."""
    p_sim, v_sim, i_sim = plane_wave
    k_p, k_v = 500.0, 6e8
    rng = np.random.default_rng(3)

    def segment(start, seconds, rate):
        n = int(round(seconds * rate))
        i_pred = int(round((t_pred - start) * rate))
        p = 1e-4 * np.max(np.abs(p_sim)) * rng.standard_normal(n)
        v = 1e-4 * np.max(np.abs(v_sim)) * rng.standard_normal(n)
        at = i_pred - i_sim
        p[at + delay_samples : at + delay_samples + p_sim.size] += p_sim
        v[at : at + v_sim.size] += v_sim
        return k_p * p, k_v * v

    def load(p_index, v_index, p_epoch, v_epoch, start, seconds, rate, lag, o):
        p, v = segment(start, seconds, rate)
        return p, v, "synthetic", start

    monkeypatch.setattr(lc, "load_pair", load)
    event = {
        "id": "ev",
        "time": UTCDateTime("2020-03-01T00:00:00"),
        "latitude": 46.35,
        "longitude": -129.0,
        "depth_km": 10.0,
        "magnitude": 4.5,
        "horizontal_error_km": None,
        "depth_error_km": None,
    }
    geometry = lc.event_geometry(taup, event, 45.0, -129.0)
    t_pred = event["time"] + geometry.p_travel_s
    epoch = open_epoch(45.0, -129.0)
    ctx = SimpleNamespace(
        options=dict(lc.DEFAULTS),
        p_epochs=[epoch],
        v_epochs=[epoch],
        model=taup,
        screening=[],
        catalog=[event],
        rate=100.0,
        quantum=0.01,
        depth=3000.0,
        p_index=None,
        v_index=None,
        responses_for=lambda p_epoch, v_epoch: flat_responses(k_p, k_v),
        current={},
    )
    lc.process_event(event, ctx)
    return ctx.current


def test_band_polarity_indeterminate_beyond_onset_timing(plane_wave, taup, monkeypatch):
    """An accepted 0.08 s pressure delay used to vote polarity -1 at 4-8 Hz."""
    record = run_delayed_event(plane_wave, taup, monkeypatch, 8)
    delta = record["onset_difference_s"]
    assert 0.05 < delta <= lc.DEFAULTS["onset_tolerance_s"]
    classified = [b for b in record["bands"] if "polarity" in b]
    assert classified
    for band in classified:
        assert band["polarity"] != -1
        if 360 * band["band_hz"][0] * delta > 45:
            assert band["polarity"] == 0
    # Without a delay the correct sign is still read.
    record = run_delayed_event(plane_wave, taup, monkeypatch, 0)
    assert record["onset_difference_s"] == 0
    assert all(b["polarity"] == 1 for b in record["bands"] if "polarity" in b)


def test_band_polarity_indeterminate_for_scattered_phase(plane_wave):
    """A band whose phases spread round the circle (R 0.37) used to vote +1."""
    p_sim, v_sim, i_sim = plane_wave
    rng = np.random.default_rng(3)
    pad, shift = 800, 9
    k_p, k_v = 500.0, 6e8
    p = np.concatenate([np.zeros(pad + shift), p_sim[: p_sim.size - shift]])
    v = np.concatenate([np.zeros(pad), v_sim])
    p += 1e-4 * np.max(np.abs(p_sim)) * rng.standard_normal(p.size)
    v += 1e-4 * np.max(np.abs(v_sim)) * rng.standard_normal(v.size)
    i_on = i_sim + pad
    n = int(round(0.9 * lc.lp.round_trip_time(3000.0) * 100))
    bands, arrays, _ = lc.analyse_event(
        k_p * p,
        k_v * v,
        slice(i_on - 20, i_on - 20 + n),
        slice(i_on - 120 - n, i_on - 120),
        100.0,
        flat_responses(k_p, k_v),
        "pre_multiple",
        3000.0,
        1.0,
        lc.DEFAULTS,
    )
    f, phase, valid = (
        arrays["frequency_hz"],
        arrays["phase_obs_minus_pred_deg"],
        arrays["valid"],
    )
    (high,) = [b for b in bands if b["band_hz"] == [8.0, 16.0]]
    sel = valid & (f >= 8.0) & (f < 16.0)
    resultant = np.abs(np.mean(np.exp(1j * np.deg2rad(phase[sel]))))
    assert resultant < 0.5
    assert high["polarity"] == 0


DEPLOY_A = (45.0, -125.0, -2000.0, "2020-01-01", "2020-06-30T23:59:59")
DEPLOY_B = (47.5, -125.0, -500.0, "2020-07-01", "2020-12-31T23:59:59")


def station_inputs(tmp_path, deployments, rows, rate=100.0):
    """StationXML of ZZ.S01 deployments, empty day files and a ComCat CSV."""
    stations = []
    for lat, lon, elev, start, end in deployments:
        channels = [
            Channel(
                code=code,
                location_code="",
                latitude=lat,
                longitude=lon,
                elevation=elev,
                depth=0.0,
                sample_rate=rate,
                start_date=UTCDateTime(start),
                end_date=UTCDateTime(end),
            )
            for code in ("HDH", "HHZ")
        ]
        stations.append(
            Station(
                code="S01",
                latitude=lat,
                longitude=lon,
                elevation=elev,
                site=Site(name="s"),
                channels=channels,
                start_date=UTCDateTime(start),
                end_date=UTCDateTime(end),
            )
        )
    inventory = tmp_path / "inv.xml"
    Inventory(networks=[Network(code="ZZ", stations=stations)], source="t").write(
        str(inventory), format="STATIONXML"
    )
    waveforms = tmp_path / "wf"
    waveforms.mkdir()
    for code in ("HDH", "HHZ"):
        for day in ("001", "366"):
            (waveforms / f"ZZ.S01..{code}.D.2020.{day}").write_bytes(b"")
    catalog = tmp_path / "cat.csv"
    lines = ["time,latitude,longitude,depth,mag,magType,net,id,type,"]
    lines[0] += "horizontalError,depthError"
    for event_id, time, lat, lon, mag, kind in rows:
        lines.append(f"{time},{lat},{lon},10,{mag},ml,us,{event_id},{kind},,")
    catalog.write_text("\n".join(lines) + "\n")
    return inventory, waveforms, catalog


def run_probe_station(tmp_path, monkeypatch, deployments, rows, rate=100.0):
    """run_station with no waveform data; each candidate stops at choose_window
    and records the water depth it was given as its rejection detail."""
    inventory, waveforms, catalog = station_inputs(tmp_path, deployments, rows, rate)

    def load(p_index, v_index, p_epoch, v_epoch, start, seconds, rate, lag, o):
        zeros = np.zeros(int(round(seconds * rate)))
        return zeros, zeros, "synthetic", start

    def onset(data, rate, start_index, stop_index, band, snr_min):
        return start_index + int(4 * rate), 10.0

    def probe(geometry, onset_offset_s, depth, options):
        raise lc.EventRejected("depth_probe", f"{depth:.1f}")

    monkeypatch.setattr(lc, "load_pair", load)
    monkeypatch.setattr(lc, "measure_onset", onset)
    monkeypatch.setattr(lc, "choose_window", probe)
    monkeypatch.setattr(lc, "git_state", lambda: {"commit": None, "dirty": None})
    out = tmp_path / "results" / "LOCAL_P" / "run"
    summary = lc.run_station(
        pressure="ZZ.S01..HDH",
        vertical="ZZ.S01..HHZ",
        inventory=inventory,
        waveform_dirs=[waveforms],
        catalog=catalog,
        results_dir=out,
        protected=[],
        options={"event_plots": 0},
    )
    events = []
    if (out / "events.csv").is_file():
        with (out / "events.csv").open(newline="") as stream:
            events = list(csv.DictReader(stream))
    return summary, json.loads((out / "summary.json").read_text()), events


def test_catalogue_rows_dropped_before_ranking_are_counted(tmp_path, monkeypatch):
    """Rows without magnitude, of another type, too far or outside the coverage
    used to vanish without a count."""
    rows = [
        ("ev_ok", "2020-03-01T00:00:00", 45.5, -125.0, 4.0, "earthquake"),
        ("ev_no_mag", "2020-03-02T00:00:00", 45.5, -125.0, "", "earthquake"),
        ("ev_blast", "2020-03-03T00:00:00", 45.5, -125.0, 3.0, "explosion"),
        ("ev_far", "2020-03-04T00:00:00", 50.0, -125.0, 5.0, "earthquake"),
        ("ev_late", "2021-03-01T00:00:00", 45.5, -125.0, 4.0, "earthquake"),
    ]
    _, saved, events = run_probe_station(tmp_path, monkeypatch, [DEPLOY_A], rows)
    assert saved["catalogue_excluded_counts"] == {
        "outside_coverage": 1,
        "not_earthquake": 1,
        "no_magnitude": 1,
        "beyond_max_distance": 1,
    }
    assert saved["catalogue_events"] == saved["candidates_within_distance"] + sum(
        saved["catalogue_excluded_counts"].values()
    )
    assert [e["event_id"] for e in events] == ["ev_ok"]


def test_each_event_uses_the_depth_and_position_of_its_own_deployment(
    tmp_path, monkeypatch
):
    """With two deployments, every event used the first epoch in the file for
    depth and distance."""
    rows = [
        # 56 km from A, 278 km from B, during A.
        ("ev_a", "2020-03-01T00:00:00", 45.5, -125.0, 4.0, "earthquake"),
        # 167 km from A, 445 km from B, during A.
        ("ev_a_south", "2020-03-05T00:00:00", 43.5, -125.0, 4.0, "earthquake"),
        # 56 km from B, during B.
        ("ev_b", "2020-09-01T00:00:00", 47.0, -125.0, 4.0, "earthquake"),
    ]
    # The later deployment comes first in the file.
    _, saved, events = run_probe_station(
        tmp_path, monkeypatch, [DEPLOY_B, DEPLOY_A], rows
    )
    depths = {e["event_id"]: float(e["detail"]) for e in events}
    assert depths == {"ev_a": 2000.0, "ev_a_south": 2000.0, "ev_b": 500.0}
    assert sorted(d for _, _, d in saved["vertical_epoch_water_depths_m"]) == [
        500.0,
        2000.0,
    ]


@pytest.mark.parametrize("rate", [100.0, 1.0])
def test_summary_names_events_file_only_when_written(tmp_path, monkeypatch, rate):
    """With no event row (no candidate, or a skipped pair) the summary used to
    name an events.csv that was never written."""
    rows = [("ev_far", "2020-03-04T00:00:00", 10.0, -100.0, 5.0, "earthquake")]
    summary, saved, events = run_probe_station(
        tmp_path, monkeypatch, [DEPLOY_A], rows, rate
    )
    assert not events
    assert saved["execution_status"] == ("completed" if rate > 1 else "skipped")
    assert saved["events_file"] is None or Path(saved["events_file"]).is_file()
