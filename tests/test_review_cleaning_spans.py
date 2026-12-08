"""Regression tests of the final code review (release 1.3.5.1): event spans and cleaning.

The earthquake mask of stage B was shortened by TiSKitPy's span merging: a small event
inside the span of a large one ended the large span at the small one's end.
"""

import importlib
import json
import sys
import types
from pathlib import Path

import numpy as np
import obspy
import pytest
import tiskitpy
from obspy import UTCDateTime
from obspy.core.event import Catalog, Event, Magnitude, Origin

import compy
import compy.cleaning as cleaning

HOUR, DAY = 3600.0, 86400.0
T0 = UTCDateTime(2018, 8, 19)


def _catalog(events):
    catalog = Catalog()
    for time, magnitude in events:
        origin, mag = Origin(time=time), Magnitude(mag=magnitude)
        event = Event(origins=[origin], magnitudes=[mag])
        event.preferred_origin_id = origin.resource_id
        event.preferred_magnitude_id = mag.resource_id
        catalog.append(event)
    return catalog


@pytest.fixture
def stage_b(tmp_path, monkeypatch):
    monkeypatch.setenv("COMPY_RUN_DIR", str(tmp_path))
    monkeypatch.delenv("COMPY_PIPELINE_CONFIG", raising=False)
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "pipeline"))
    for name in ("config", "b_clean"):
        sys.modules.pop(name, None)
    module = importlib.import_module("b_clean")
    yield module
    for name in ("config", "b_clean"):
        sys.modules.pop(name, None)


def test_merge_spans_is_the_union():
    spans = [(10, 12), (0, 5), (1, 2), (4, 7), (7, 8), (20, 21)]
    assert cleaning.merge_spans(spans) == [(0, 8), (10, 12), (20, 21)]
    assert cleaning.merge_spans([]) == []


@pytest.mark.parametrize("newest_first", [True, False])
def test_an_aftershock_does_not_shorten_the_span_of_its_mainshock(newest_first):
    # M 8.0, an M 6.0 two hours later, and an unrelated M 6.5 twenty days later
    events = [(T0, 8.0), (T0 + 2 * HOUR, 6.0), (T0 + 20 * DAY, 6.5)]
    if newest_first:  # the order in which the USGS returns a catalogue
        events = events[::-1]
    spans = cleaning.earthquake_spans(_catalog(events), 5.85, 1.5)
    expected = [
        (T0, T0 + 1.5 * DAY * 2.15),
        (T0 + 20 * DAY, T0 + 20 * DAY + 1.5 * DAY * 0.65),
    ]
    assert len(spans) == 2
    for (start, end), (start_0, end_0) in zip(spans, expected):
        assert abs(start - start_0) < 1e-3 and abs(end - end_0) < 1e-3
    # the first span is 77.4 h long; TiSKitPy 2.4 ended it after 7.4 h
    assert spans[0][1] - spans[0][0] == pytest.approx(77.4 * HOUR)


def test_events_below_the_threshold_or_without_magnitude_give_no_span():
    catalog = _catalog([(T0, 5.85), (T0 + DAY, 5.0)])
    assert cleaning.earthquake_spans(catalog) == []
    catalog.append(Event(origins=[Origin(time=T0)]))
    with pytest.warns(UserWarning, match="1 catalogue events without"):
        assert cleaning.earthquake_spans(catalog) == []


def test_stage_b_avoids_the_union_of_earthquake_and_local_spans(stage_b):
    # a local-event span that starts inside an earthquake span, and a later span
    pairs = [
        (T0, T0 + 3 * DAY),
        (T0 + 10 * DAY, T0 + 10.5 * DAY),
        (T0 + 600, T0 + 3600),
    ]
    spans = stage_b.as_timespans(pairs)
    assert spans.start_times == [T0, T0 + 10 * DAY]
    assert spans.end_times == [T0 + 3 * DAY, T0 + 10.5 * DAY]
    assert stage_b.as_timespans([]) is None


def test_stage_b_stops_without_a_catalogue_that_covers_the_data(
    stage_b, tmp_path, monkeypatch
):
    first, last = T0, T0 + 200 * DAY
    # (i) no file and no connection: stop, never continue without a mask
    import obspy.clients.fdsn

    def no_service(*args, **kwargs):
        raise OSError("no network")

    monkeypatch.setattr(obspy.clients.fdsn, "Client", no_service)
    monkeypatch.setattr(stage_b, "CATALOG", tmp_path / "missing.qml")
    with pytest.raises(SystemExit, match="fetch_catalog.py"):
        stage_b.earthquake_mask(first, last)
    # (ii) a catalogue that ends 100 days before the data end
    short = tmp_path / "short.qml"
    _catalog([(T0 + k * DAY, 6.5) for k in range(0, 100, 5)]).write(
        str(short), format="QUAKEML"
    )
    monkeypatch.setattr(stage_b, "CATALOG", short)
    with pytest.raises(SystemExit, match="does not cover the data"):
        stage_b.earthquake_mask(first, last)
    # (iii) a catalogue that covers the data
    full = tmp_path / "full.qml"
    _catalog([(T0 + k * DAY, 6.5) for k in range(0, 200, 5)]).write(
        str(full), format="QUAKEML"
    )
    monkeypatch.setattr(stage_b, "CATALOG", full)
    spans, record = stage_b.earthquake_mask(first, last)
    assert len(spans) == 40 and record["earthquake_spans"] == 40
    assert record["catalog"] == "full.qml" and record["catalog_events"] == 40
    json.dumps(record)  # goes into summary.json


def test_coherent_noise_removal_avoids_the_union_of_overlapping_spans(monkeypatch):
    seen = []

    class Cleaner:
        def __init__(self, stream, channels, **kwargs):
            seen.append(kwargs["avoid_spans"])

        def apply(self, stream, **kwargs):
            return stream

    monkeypatch.setattr(tiskitpy, "DataCleaner", Cleaner)
    rng = np.random.default_rng(3)
    stream = obspy.Stream()
    for channel in ("BHZ", "BH1", "BH2", "BDH"):
        header = dict(network="XX", station="OBS", channel=channel, sampling_rate=1.25,
                      starttime=T0)  # fmt: skip
        stream.append(
            obspy.Trace(rng.standard_normal(int(6 * HOUR * 1.25)), header=header)
        )
    # a long span, a short one inside it, and a separate one (not yet merged)
    starts = [T0 + 600, T0 + 900, T0 + 4 * HOUR]
    ends = [T0 + 3 * HOUR, T0 + 1200, T0 + 4.5 * HOUR]
    avoid = types.SimpleNamespace(start_times=starts, end_times=ends)
    compy.remove_coherent_noise(stream, 6, avoid_spans=avoid, cover_all=True)
    (spans,) = seen
    assert spans.start_times == [T0 + 600, T0 + 4 * HOUR]
    assert spans.end_times == [T0 + 3 * HOUR, T0 + 4.5 * HOUR]


@pytest.mark.parametrize("period", [3600.37, 3599.81, 3600.0])
def test_periodic_template_is_not_shifted(period):
    # a noise-free periodic pulse must be removed almost completely
    fs = 1.25
    n = int(15 * DAY * fs)
    start = UTCDateTime(2019, 1, 1)
    t = np.arange(n) / fs
    phase = np.mod(t + 0.5 * period, period) - 0.5 * period
    glitch = np.exp(-0.5 * (phase / 2.0) ** 2)
    trace = obspy.Trace(glitch.copy(), header=dict(sampling_rate=fs, starttime=start))
    template = cleaning.periodic_template(trace, period_range=(period, period))
    cleaned = cleaning.remove_periodic_transient(trace, template)
    residual = cleaned.data - np.mean(cleaned.data)
    assert np.std(residual) < 0.03 * np.std(glitch)


def _hourly_glitch_trace(days, channel):
    fs = 1.25
    n = int(days * DAY * fs)
    rng = np.random.default_rng(5)
    t = np.arange(n) / fs
    phase = np.mod(t + 1800.0, 3600.2) - 1800.0
    # weaker than the 6-MAD clip of the stack, so that the template is complete
    data = 0.55 * np.exp(-0.5 * (phase / 60.0) ** 2) + 0.1 * rng.standard_normal(n)
    header = dict(network="XX", station="OBS", channel=channel, sampling_rate=fs,
                  starttime=UTCDateTime(2019, 1, 1))  # fmt: skip
    return obspy.Trace(data, header=header)


def test_deglitching_reaches_the_end_of_a_segment(stage_b, monkeypatch):
    # blocks of 3.5 d on a 5.5 d segment: the last 2 d used to be left untouched
    monkeypatch.setattr(stage_b, "DEGLITCH_BLOCK_D", 3.5)
    trace = _hourly_glitch_trace(5.5, stage_b.P)
    before = trace.data.copy()
    report = stage_b.deglitch(obspy.Stream([trace]), [])
    assert [r["applied"] for r in report] == [True]
    assert UTCDateTime(report[0]["end"]) == trace.stats.endtime
    tail = slice(int(4.0 * DAY * 1.25), None)
    assert np.std(trace.data[tail]) < 0.85 * np.std(before[tail])


def test_a_segment_too_short_for_deglitching_is_reported(stage_b):
    trace = _hourly_glitch_trace(2.5, stage_b.P)
    report = stage_b.deglitch(obspy.Stream([trace]), [])
    assert len(report) == 1 and report[0]["applied"] is False
    assert "shorter than 3 d" in report[0]["reason"] and report[0]["strength"] is None
