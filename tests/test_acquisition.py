"""Tests of compy_pressure.acquisition without network access: selection rules, plan, tests of the pieces, downloader."""

import io
import json
import re
import urllib.error

import numpy as np
import pandas as pd
import pytest
from obspy import Stream, Trace, UTCDateTime
from obspy.core.inventory import Channel, Inventory, Network, Response, Site, Station
from scipy import signal

from compy_pressure.acquisition import catalogue, cli, download, holdings, plan, probe, quality, sources  # fmt: skip

HEADER = "#Network|Station|Location|Channel|Latitude|Longitude|Elevation|Depth|Azimuth|Dip|SensorDescription|Scale|ScaleFreq|ScaleUnits|SampleRate|StartTime|EndTime\n"  # fmt: skip


def line(net, sta, cha, elev, sensor, fs=1.0, start="2012-01-01T00:00:00", end="2012-12-31T00:00:00", loc=""):  # fmt: skip
    return f"{net}|{sta}|{loc}|{cha}|10.0|-150.0|{elev}|0.0|0.0|0.0|{sensor}|1.0|1.0|PA|{fs}|{start}|{end}\n"  # fmt: skip


def channels(*lines):
    return sources.parse_channels((HEADER + "".join(lines)).encode(), "EARTHSCOPE")


def gauge(**change):
    row = dict(seed_id="ZZ.A01..BDH", net="ZZ", sta="A01", loc="", cha="BDH", type="DPG", lat=10.0, lon=-150.0,
               depth_m=3000.0, fs=2.0, start=pd.Timestamp("2012-01-01"), end=pd.Timestamp("2012-12-31"), centre="EARTHSCOPE",
               status="new", access="ok", hits=3, tries=3, bytes_per_sample=2.0, dead=False, record_days=365.0,
               sensor="Differential pressure gauge")  # fmt: skip
    return dict(row, **change)


def test_clean_keeps_seafloor_pressure_and_gives_a_reason_for_the_rest():
    kept, dropped = sources.clean(channels(
        line("7D", "J28A", "LDH", -2800, "Differential pressure gauge/QEP - Q330 Environ"),
        line("IU", "ANMO", "LDO", 1800, "barometer"),
        line("XB", "ELYSE", "BDO", -2613, "Pressure sensor"),
        line("IM", "H01W1", "EDH", -1000, "Hydrophone"),
        line("YQ", "103B", "BDH", -230, "Differential pressure gauge").replace("10.0|-150.0", "-10.2|34.3"),
    ))  # fmt: skip
    assert list(kept.sta) == ["J28A"]
    assert (
        set(dropped.sta) == {"ANMO", "ELYSE", "H01W1", "103B"}
        and dropped.reason.ne("").all()
    )


def test_choose_takes_the_widest_or_the_smallest_channel():
    kept, _ = sources.clean(channels(
        line("ZZ", "A01", "LDH", -3000, "Differential pressure gauge", 1.0),
        line("ZZ", "A01", "BDH", -3000, "Differential pressure gauge", 40.0),
    ))  # fmt: skip
    spans = catalogue.spans(kept)
    assert catalogue.choose(spans, "native").cha.tolist() == ["BDH"]
    assert catalogue.choose(spans, "light").cha.tolist() == ["LDH"]


def test_reused_codes_are_two_gauges_and_split_epochs_one_record():
    away = line("ZZ", "A01", "BDH", -3000, "Hydrophone", start="2020-01-01T00:00:00", end="2020-06-01T00:00:00").replace("-150.0", "20.0")  # fmt: skip
    kept, _ = sources.clean(channels(
        line("ZZ", "A01", "BDH", -3000, "Hydrophone", end="2012-03-01T00:00:00"),
        line("ZZ", "A01", "BDH", -3000, "Hydrophone", start="2012-03-01T00:00:01", end="2012-05-01T00:00:00"),
        away,
    ))  # fmt: skip
    t = catalogue.choose(catalogue.spans(kept)).sort_values("start")
    assert len(t) == 2 and t.epochs.tolist() == [2, 1] and t.record_days.round().tolist() == [121, 152]  # fmt: skip


def test_an_empty_answer_is_an_empty_table():
    t = sources.parse_channels(b"", "EARTHSCOPE")
    assert t.empty and not (t.start < pd.Timestamp("2020-01-01")).any()


def test_holdings_status(tmp_path):
    held = pd.DataFrame(dict(net=["ZZ"], sta=["A01"], lat=[10.0], lon=[-150.0], depth_m=[3000.0], type=["DPG"], year=[2012]))  # fmt: skip
    t = pd.DataFrame([gauge(), gauge(sta="A02", lat=12.0), gauge(net="ZY", sta="B01", lat=50.0)])  # fmt: skip
    assert list(holdings.mark(t, held)) == ["held", "network held", "new"]
    folder = tmp_path / "2012" / "ZZ" / "A02" / "BDH.D"
    folder.mkdir(parents=True)
    (folder / "ZZ.A02..BDH.D.2012.001").write_bytes(b"x")
    assert "A02" in set(holdings.from_sds(tmp_path).sta)
    assert {"net", "sta", "lat", "lon", "type"} <= set(holdings.shipped().columns)


def test_pieces_are_spread_and_stay_inside_the_record():
    start, end = pd.Timestamp("2012-01-01T05:00"), pd.Timestamp("2012-12-31T07:00")
    p = plan.pieces(start, end, 14)
    assert len(p) == 7 and sum(n for _, n in p) == 14
    assert all(start <= d and d + pd.Timedelta(days=n) <= end for d, n in p)
    gaps = np.diff([d.value for d, _ in p]) / 86400e9
    assert gaps.min() >= 45 and gaps.max() - gaps.min() <= 1
    short = plan.pieces(start, start + pd.Timedelta(days=6), 14)
    assert sum(n for _, n in short) == 5
    whole = plan.pieces(start, end, None)
    assert sum(n for _, n in whole) == 364
    assert plan.pieces(start, start + pd.Timedelta(hours=20), 14) == []


def test_scenario_sizes():
    t = pd.DataFrame([gauge(fs=10.0), gauge(fs=10.0, record_days=5.0), gauge(hits=0)])
    s = plan.scenario_table(t).set_index("scenario")
    assert s.loc["14 days", "gauge_days"] == 19 and s.loc["14 days", "gauges"] == 2
    assert plan.scenario_bytes(t, 14).iloc[0] == pytest.approx(14 * 10 * 86400 * 2)
    assert s.loc["whole record", "gauge_days"] == 370


def test_order_serves_every_network_early():
    t = pd.DataFrame([gauge(net=n, sta=f"S{i}") for n in ("AA", "BB") for i in range(5)])  # fmt: skip
    o = plan.order(t)
    assert set(o.net[:2]) == {"AA", "BB"} and list(o.order) == list(range(1, 11))


def test_instants_sample_each_record_three_times():
    t = pd.DataFrame([gauge(sta="A"), gauge(sta="B"), gauge(sta="C", start=pd.Timestamp("2012-10-01"))])  # fmt: skip
    rows = list(t.itertuples())
    chosen, taken = probe.instants(rows)
    assert all(len(taken[r.Index]) == 3 for r in rows) and len(chosen) < 9
    assert all(r.start < u < r.end for r in rows for u in taken[r.Index])


# ---- a fake data centre: 2-Hz pressure noise, flat response of 1 count/Pa -------------------------------------------


def inventory(fs=2.0):
    response = Response.from_paz(
        [], [], 1000.0, input_units="PA", output_units="COUNTS"
    )
    cha = Channel("BDH", "", 10.0, -150.0, -3000.0, 0.0, sample_rate=fs, response=response,
                  start_date=UTCDateTime(2012, 1, 1), end_date=UTCDateTime(2013, 1, 1))  # fmt: skip
    sta = Station("A01", 10.0, -150.0, -3000.0, channels=[cha], site=Site("x"), start_date=UTCDateTime(2012, 1, 1))  # fmt: skip
    return Inventory(networks=[Network("ZZ", stations=[sta])], source="test")


def day_of_data(day, scale=1000.0, fs=2.0, peak=8.0):
    """White noise of a plausible seafloor level with a microseism peak at 5-8 s, times the sensitivity."""
    rng = np.random.default_rng(int(UTCDateTime(day).julday))
    n = int(86400 * fs)
    sos = signal.butter(2, (1 / 8, 1 / 5), "bandpass", fs=fs, output="sos")
    noise = rng.normal(0, 1.0, n) + peak * signal.sosfilt(sos, rng.normal(0, 1.0, n))
    x = np.round(scale * noise).astype(np.int32)
    head = dict(network="ZZ", station="A01", channel="BDH", sampling_rate=fs, starttime=UTCDateTime(day))  # fmt: skip
    return Stream([Trace(x, head)])


class Centre:
    def __init__(self, scale=1000.0, empty=(), peak=8.0):
        self.scale, self.empty, self.peak, self.calls = scale, set(empty), peak, []

    def __call__(self, url, **_):
        self.calls.append(url)
        out = io.BytesIO()
        if "/station/" in url:
            inventory().write(out, format="STATIONXML")
            return out.getvalue()
        day = re.search(r"start=(\d{4}-\d\d-\d\d)", url).group(1)
        if day in self.empty:
            return b""
        day_of_data(day, self.scale, peak=self.peak).write(out, format="MSEED")
        return out.getvalue()


@pytest.mark.parametrize("scale, verdict", [(1000.0, ""), (0.0, "dead"), (3e6, "level high"), (3.0, "level low")])  # fmt: skip
def test_window_verdicts(scale, verdict):
    response = inventory()[0][0][0].response
    reasons = quality.window_verdicts(day_of_data("2012-05-01", scale), pd.Timestamp("2012-05-01"), 1, 2.0, response, 3000.0)  # fmt: skip
    assert len(reasons) == 15 and set(reasons) == {verdict}
    assert quality.passes(reasons) == (verdict == "")


def judged(stream, response=None):
    response = response or inventory()[0][0][0].response
    return quality.judge_piece(stream, pd.Timestamp("2012-05-01"), 1, 2.0, response, 3000.0)  # fmt: skip


def test_bump_is_zero_for_instrument_noise_and_the_height_of_a_peak():
    t = quality.SHAPE_PERIODS
    x = np.log10(t)
    line, elbow = -20 + 30 * x, -20 + 40 * np.maximum(x - 1, 0)
    assert quality.bump_db(t, line) < 0.01 and quality.bump_db(t, elbow) < 0.01
    peak = 25 * np.exp(-(((x - np.log10(6)) / 0.12) ** 2))
    assert 20 < quality.bump_db(t, line + peak) < 27
    assert np.isnan(
        quality.bump_db(t[t > 2], (line + peak)[t > 2])
    )  # 1-Hz channel: not judged


def test_a_dead_sensor_with_a_plausible_level_is_refused():
    good, bad = judged(day_of_data("2012-05-01")), judged(day_of_data("2012-05-01", peak=0.0))  # fmt: skip
    assert good["verdict"] == "" and good["bump_db"] > quality.MIN_BUMP_DB
    assert bad["verdict"] == "no microseism peak" and bad["bump_db"] < 3


def test_a_clear_peak_at_a_wrong_level_points_to_the_response():
    r = judged(day_of_data("2012-05-01", scale=5.0))
    assert r["verdict"] == "level low, peak present: wrong response?"
    assert r["level_db"] < -quality.LIMIT_MARGIN_DB


def test_a_hydrophone_with_a_high_corner_is_judged():
    corner = 2 * np.pi * 2.0  # 2 Hz, one pole: 15-20 dB down in the microseism band
    response = Response.from_paz([0], [-corner], 1000.0, stage_gain_frequency=20.0, input_units="PA", output_units="COUNTS")  # fmt: skip
    f = np.fft.rfftfreq(1200, 0.5)
    tests = quality._band_tests(f, response, 3000.0, 2.0, 0.02)
    assert len(tests) == 1 and 2.4 < 1 / f[tests[0][0]].max() < 3.5


def test_window_verdicts_see_gaps_and_clipping():
    response = inventory()[0][0][0].response
    st = day_of_data("2012-05-01")
    st[0].data = st[0].data[: 2 * 43200]
    reasons = quality.window_verdicts(st, pd.Timestamp("2012-05-01"), 1, 2.0, response, 3000.0)  # fmt: skip
    assert reasons.count("gap") == 8 and not quality.passes(reasons)
    st = day_of_data("2012-05-01")
    st[0].data[::5000] = 2**23 - 1
    reasons = quality.window_verdicts(st, pd.Timestamp("2012-05-01"), 1, 2.0, response, 3000.0)  # fmt: skip
    assert set(reasons) == {"clipped"}


def test_a_repeated_sample_between_files_is_not_a_gap():
    response = inventory()[0][0][0].response
    whole = day_of_data("2012-05-01")[0]
    parts = [whole.slice(whole.stats.starttime + a, whole.stats.starttime + a + 7200) for a in range(0, 86400, 7200)]  # fmt: skip
    reasons = quality.window_verdicts(Stream(parts), pd.Timestamp("2012-05-01"), 1, 2.0, response, 3000.0)  # fmt: skip
    assert set(reasons) == {""}


def test_download_keeps_good_pieces_and_resumes(tmp_path, monkeypatch):
    t = pd.DataFrame([gauge()])
    first = plan.pieces(t.start[0], t.end[0], 4)[0][0]
    centre = Centre(empty=[f"{first + pd.Timedelta(days=k):%Y-%m-%d}" for k in (0, 1)])
    monkeypatch.setattr(download, "http", centre)
    r = download.run(t, tmp_path, 4, min_free_gb=0, log=lambda m: None)
    assert r.status.tolist() == ["done"] and r.days_kept.tolist() == [4] and r.main_reason.tolist() == ["no data"]  # fmt: skip
    files = sorted((tmp_path / "SDS").rglob("ZZ.A01..BDH.D.*"))
    assert len(files) == 4
    table = pd.read_csv(tmp_path / "native_plan.csv")
    assert (
        table.seed_id.tolist() == ["ZZ.A01..BDH"]
        and len(table.files[0].split(";")) == 4
    )
    n = len(centre.calls)
    download.run(t, tmp_path, 4, min_free_gb=0, log=lambda m: None)
    assert len(centre.calls) == n  # nothing is fetched twice


def test_download_gives_up_on_a_bad_gauge_and_leaves_no_file(tmp_path, monkeypatch):
    centre = Centre(scale=0.0)
    monkeypatch.setattr(download, "http", centre)
    r = download.run(pd.DataFrame([gauge()]), tmp_path, 14, min_free_gb=0, log=lambda m: None)  # fmt: skip
    assert r.status.tolist() == ["failed"] and r.main_reason.tolist() == ["dead"]
    assert sum("dataselect" in c for c in centre.calls) == 2 * download.GIVE_UP_AFTER
    assert not list(tmp_path.rglob("ZZ.A01..BDH.D.*"))


def test_download_refuses_a_gauge_without_a_peak(tmp_path, monkeypatch):
    monkeypatch.setattr(download, "http", Centre(peak=0.0))
    r = download.run(pd.DataFrame([gauge()]), tmp_path, 14, min_free_gb=0, log=lambda m: None)  # fmt: skip
    assert r.status.tolist() == ["failed"] and r.main_reason.tolist() == ["no microseism peak"]  # fmt: skip
    assert r.bump_db[0] < 3 and not list(tmp_path.rglob("ZZ.A01..BDH.D.*"))


def test_a_gauge_that_dies_after_its_first_days_is_left_out(tmp_path, monkeypatch):
    dead, alive = Centre(peak=0.0), Centre()
    monkeypatch.setattr(download, "http", lambda url, **_: (alive if "start=2012-01" in url or "/station/" in url else dead)(url))  # fmt: skip
    r = download.run(pd.DataFrame([gauge()]), tmp_path, 14, min_free_gb=0, log=lambda m: None)  # fmt: skip
    assert r.status.tolist() == ["mostly refused"] and r.refused[0] == 2 * download.GIVE_UP_AFTER  # fmt: skip
    assert r.days_kept[0] == 2
    assert "ZZ.A01" not in (tmp_path / "native_plan.csv").read_text()


def test_download_stops_at_the_size_limit_and_can_continue(tmp_path, monkeypatch):
    monkeypatch.setattr(download, "http", Centre())
    t = pd.DataFrame([gauge()])
    r = download.run(t, tmp_path, 14, max_gb=1e-4, min_free_gb=0, log=lambda m: None)
    assert r.status[0].startswith("stopped") and r.days_kept[0] == 2
    r = download.run(t, tmp_path, 14, min_free_gb=0, log=lambda m: None)
    assert r.status[0] == "done" and r.days_kept[0] == 14


def test_http_waits_when_told_too_many_requests(monkeypatch):
    slept, answers = [], [429, 429, None]

    def urlopen(request, timeout):
        code = answers.pop(0)
        if code:
            raise urllib.error.HTTPError("u", code, "slow down", {"Retry-After": "7"}, None)  # fmt: skip
        return io.BytesIO(b"ok")

    monkeypatch.setattr(sources.urllib.request, "urlopen", urlopen)
    monkeypatch.setattr(sources.time, "sleep", slept.append)
    assert sources.http("https://example.org") == b"ok" and slept == [7.0, 7.0]


def test_command_plan_dry_run_and_maps(tmp_path, capsys):
    pytest.importorskip("cartopy")
    t = pd.DataFrame([gauge(sta=f"S{i}", seed_id=f"ZZ.S{i}..BDH", lat=float(i)) for i in range(4)] + [gauge(sta="X", access="restricted")])  # fmt: skip
    t["basin"], t["epochs"], t["fs_data"] = "Pacific", 1, 2.0
    cli.write_catalogue(t, tmp_path / "catalogue.csv")
    cli.main(["plan", "--out", str(tmp_path), "--days", "7"])
    planned = cli.read_catalogue(tmp_path / "plan.csv")
    assert len(planned) == 4 and set(planned.planned_days) == {7.0}
    cli.main(["download", "--out", str(tmp_path), "--dry-run", "--limit", "2"])
    assert "2 gauges" in capsys.readouterr().out
    assert not (tmp_path / "SDS").exists()


def test_shipped_catalogue_is_consistent():
    t = cli.read_catalogue()
    assert {"new", "network held", "held"} >= set(t.status)
    assert not t.duplicated(["net", "sta", "type", "start"]).any()
    new = cli.downloadable(t)
    assert len(new) > 1000 and new.lat.between(-90, 90).all() and (new.fs > 0).all()
    json.dumps(new.seed_id.tolist())
