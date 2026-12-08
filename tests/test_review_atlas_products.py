"""Tests of the atlas day screen, native products, channel selection and sensor classes."""

import numpy as np
import pandas as pd
from obspy import Stream, Trace, UTCDateTime
from obspy.core.inventory.response import Response
from scipy import signal

from compy_pressure.atlas import classify, config, native, pipeline, screens
from compy_pressure.atlas.models import GRID


def _flat_response():
    import warnings

    warnings.filterwarnings("ignore", message="ObsPy can not map unit")
    return Response.from_paz(
        [],
        [],
        1.0,
        input_units="PA",
        output_units="COUNTS",
        normalization_frequency=1.0,
    )


def _day_cfg():
    cfg = config.load()
    cfg["bands"] = {"ig_100_300s": [100.0, 300.0]}
    return cfg


def _daily_table(levels, f_lo):
    days = np.arange(100)
    daily = {k: pd.DataFrame({"ig_100_300s": v}, index=days) for k, v in levels.items()}
    t = pd.DataFrame(dict(key=list(levels), net="N", depth_bin="<200 m", depth_m=100.0,
                          f_lo=[f_lo[k] for k in levels], f_hi=1.0))  # fmt: skip
    return daily, t


def test_day_screen_ignores_peers_outside_their_usable_band():
    """A shared ocean storm was dropped because the peer median came from gauges blind to the band."""
    rng = np.random.default_rng(1)
    ocean = 60.0 + rng.normal(0, 2.0, 100)
    ocean[50] += 25.0
    levels = {"A": ocean + rng.normal(0, 0.5, 100)}
    levels.update({k: 80.0 + rng.normal(0, 0.5, 100) for k in "BCD"})
    daily, t = _daily_table(levels, dict(A=1e-3, B=1 / 50, C=1 / 50, D=1 / 50))
    drops, summary = screens.day_screen(daily, t, _day_cfg())
    assert 50 not in drops["A"]
    # a shallow gauge without usable peers is not tested
    assert summary.set_index("key").tests["A"] == ""

    # with peers that see the band, a level only A sees is still dropped
    levels = {k: ocean + rng.normal(0, 0.5, 100) for k in "ABCD"}
    levels["A"][30] += 40.0
    daily, t = _daily_table(levels, dict(A=1e-3, B=1e-3, C=1e-3, D=1e-3))
    drops, _ = screens.day_screen(daily, t, _day_cfg())
    assert 30 in drops["A"] and 50 not in drops["A"]


def test_location_code_is_decided_for_the_whole_channel(tmp_path):
    """Chunks holding only another sensor's location code were stored as the requested channel."""
    fs = 1.0
    t0 = UTCDateTime(2020, 1, 1)

    def trace(loc, sigma, day, seed):
        x = np.random.default_rng(seed).normal(0, sigma, int(86400 * fs))
        return Trace(x, header=dict(network="XX", station="T", location=loc, channel="HDH",
                                    sampling_rate=fs, starttime=t0 + day * 86400))  # fmt: skip

    data = {("00", d): trace("00", 1.0, d, d) for d in (0, 1)}
    data.update({("10", d): trace("10", 100.0, d, 10 + d) for d in (0, 1, 4, 5)})

    def reader(p):
        parts = str(p).split(".")
        return Stream([data[(parts[2], int(parts[-1]) - 1)].copy()])

    files = [f"XX.T.{loc}.HDH.D.2020.{d + 1:03d}" for loc, d in data]
    meta = native.process_channel(
        files, _flat_response(), "XX.T.00.HDH", fs, tmp_path / "a.npz", read=reader
    )
    z = native.load(tmp_path / "a.npz")
    day = (z["starts"] - t0.timestamp) // 86400
    assert len(day) and day.max() < 2  # no window from the days of sensor 10 alone
    assert abs(np.nanmedian(z["levels_db"]) - 10 * np.log10(2 / fs)) < 1.5
    assert meta["windows_other_location"] > 0


def test_blank_pa_units_counts_as_not_pressure(tmp_path):
    """A blank pa_units cell (NaN after read_csv) passed the unit check as a pressure unit."""
    (tmp_path / "t.csv").write_text("seed_id,cha,type,pa_units\nXX.A..HDH,HDH,DPG,True\n"
                                    "XX.B..HDH,HDH,DPG,False\nXX.C..HDH,HDH,DPG,\n")  # fmt: skip
    t = pd.read_csv(tmp_path / "t.csv")
    t["gain_db"], t["basin"], t["depth_m"] = 0.0, "Pacific", 3000.0
    t["f_lo"], t["f_hi"] = 1e-3, 1.0
    cfg = config.load()
    edges = config.db_edges(cfg)
    counts = pd.DataFrame(dict(seed_id=t.seed_id, n_kept=500, status="ok"))
    cube = np.zeros((len(t), 12, len(GRID), len(edges) - 1), np.float32)
    d, _ = pipeline.select(t, counts, cfg, edges, cube)
    d = d.set_index("seed_id")
    assert list(d.index[d.in_atlas]) == ["XX.A..HDH"]
    assert d.drop_reason["XX.C..HDH"] == "StationXML input units not pressure"


def test_short_sensor_keys_match_at_word_starts():
    """Words such as precision, version or coastal gave the SIO brand or the hydrophone type."""
    assert (
        classify.brand("High precision differential pressure gauge", "DPG")
        == "Generic DPG"
    )
    assert classify.brand("DPG version 2", "DPG") == "Generic DPG"
    assert classify.brand("SIO Cox-Webb DPG", "DPG") == "SIO Cox-Webb DPG"
    assert classify.brand("Scripps SIO-DPG", "DPG") == "SIO Cox-Webb DPG"
    assert classify.sensor_type("Coastal pressure sensor", "BDH") == "Other"
    assert classify.sensor_type("Pressure switch", "BDH") == "Other"
    assert classify.sensor_type("HTI-90-U hydrophone", "HDH") == "Hydrophone"
    assert classify.brand("OAS E-2PD", "Hydrophone") == "OAS hydrophone"


def test_highpass_correction_matches_the_forward_backward_filter():
    """Only one pass of the high-pass was divided out, leaving about -1e-4 dB at 1260 s."""
    f = np.fft.rfftfreq(int(native.SEGMENT_S), 1.0)
    rt = native.ResponseTable(
        f, np.ones(len(f)), f, np.ones(len(f)), 1.0, "PA", np.zeros(len(GRID))
    )
    est = native._Estimator(rt, 1.0)
    _, h = signal.sosfreqz(native.highpass_sos(), worN=f, fs=1.0)
    v = est.wl @ np.abs(h) ** 4  # power of a flat spectrum after sosfiltfilt
    lv = 10 * np.log10(v[est.wl_valid])
    assert GRID[est.long_idx][est.wl_valid].max() > 1200
    assert np.abs(lv).max() < 1e-6
