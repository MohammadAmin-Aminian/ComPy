# SPDX-License-Identifier: GPL-3.0-only
"""Sources outside the FDSN centres: lists, readers (on made-up files, no network), output."""

from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from compy_pressure.acquisition import cli, waves


def row(**k):
    base = dict(id="T_1", kind="seafloor", source="test", station="A", sta="P0001", sensor="gauge", lat=45.0, lon=-125.0,
                depth_m=30.0, fs=1.0, start=pd.Timestamp("2020-01-01"), end=pd.Timestamp("2020-03-01"), reader="usgs",
                variable="P_1", url="https://x.org/a.nc", licence="", note="")  # fmt: skip
    return SimpleNamespace(**dict(base, **k))


@pytest.mark.parametrize("kind", list(waves.LISTS))
def test_shipped_lists_are_consistent(kind):
    t = waves.read_list(kind)
    assert t.id.is_unique and t.sta.is_unique
    assert t.sta.str.fullmatch(r"[A-Z0-9]{1,5}").all()
    assert set(t.reader) - {""} <= set(waves.READERS)
    assert t.lat.between(-90, 90).all() and t.lon.between(-180, 180).all()
    assert (t.end > t.start).all()
    assert t.url.str.startswith("https://").all()
    assert set(t.setting) <= set(waves.SETTINGS) | {""}


def test_seafloor_and_surface_are_not_mixed():
    assert not set(waves.read_list("seafloor").reader) & {"cdip", "aodn", "ndbc"}
    assert not set(waves.read_list("surface").reader) & {"ooi_wb", "ooi_botpt", "usgs"}


def test_wave_bursts_of_ooi():
    values = " ".join(["14.7"] * 200)
    text = f"header\n*  1 {86400} 1.0 200\n{values}\n*  2 {90000} 1.0 200\n14.7 14.7\n*  3 {93600} 1.0 4\n1 2 3 4\n"
    out = waves.parse_wb(text)
    assert len(out) == 1  # the second is cut, the third too short
    assert out[0].start == pd.Timestamp("2000-01-02") and out[0].fs == 1.0
    assert out[0].data[0] == pytest.approx(101352.9, abs=1)


def test_botpt_text_across_midnight_with_a_short_hole():
    t = pd.date_range("2020-03-04 23:58:00", periods=20 * 240, freq="50ms")
    lines = [
        f"NANO,P,{x:%Y/%m/%d %H:%M:%S}.{x.microsecond // 1000:03d},2252.885,2.7613"
        for x in t
    ]
    del lines[1000:1010]
    out = waves.parse_nano("IRIS,noise\n" + "\n".join(lines))
    assert len(out) == 1 and out[0].fs == 2.0 and len(out[0].data) == 480
    assert np.allclose(out[0].data, 2252.885 * waves.PSI)


def test_no_ringing_at_the_ends_of_a_file():
    t = np.arange(20 * 1200) / 20
    x = 1.55e7 + 2.0 * t + 50 * np.sin(2 * np.pi * t / 12)  # tide and swell
    y = waves.slower(x, 10)
    assert len(y) == 2400 and np.abs(y - x[::10]).max() < 5


def test_glitches_go_and_earthquakes_stay():
    t = np.arange(20 * 600) / 20
    clean = 1.55e7 + 50 * np.sin(2 * np.pi * t / 12)
    x = clean.copy()
    x[4000:4007] += [
        11811,
        31766,
        26539,
        13784,
        5519,
        1871,
        559,
    ]  # as recorded at ASHES
    quake = 5000 * np.exp(-(((t - 400) / 5) ** 2)) * np.sin(2 * np.pi * 3 * t)
    y = waves.without_glitches(x + quake, 20.0)
    assert np.abs(y - clean - quake).max() < 10


def dods(kind, values, dims):
    head = f"Dataset {{\n    {kind} v{dims};\n}} x;\n\nData:\n".encode()
    a = np.asarray(values, dtype=waves.XDR[kind])
    n = a.size.to_bytes(4, "big")
    return head + n + n + a.tobytes()


def test_opendap_binary():
    a = np.arange(6).reshape(2, 3)
    assert np.array_equal(
        waves.parse_dods(dods("Float32", a, "[time = 2][sample = 3]")), a
    )
    assert np.array_equal(
        waves.parse_dods(dods("Byte", [1, 4, 9], "[xyzCount = 3]")), [1, 4, 9]
    )
    with pytest.raises(ValueError, match="not found"):
        waves.parse_dods(b'Error { message = "not found"; };')


def test_times_keep_their_milliseconds():
    t = waves.cf_times([27913.5], "days since 1950-01-01 00:00:00 UTC")
    assert t[0] == pd.Timestamp("2026-06-04 12:00")
    t = waves.cf_times([1_700_000_000_123_000], "microseconds since 1970-01-01")
    assert t[0] == pd.Timestamp("2023-11-14 22:13:20.123")


def test_ndbc_spectra_old_and_new_headers():
    new = "#YY  MM DD hh mm  .0200  .0325\n2024 01 01 00 40 0.10 999.00\n2024 01 01 01 40 0.20 1.50\n"
    s = waves.parse_ndbc(new)
    assert s.times[0] == pd.Timestamp("2024-01-01 00:40") and np.isnan(s.psd[0, 1])
    old = "YY MM DD hh .03 .04\n96 01 01 00 0.1 0.2\n"
    s = waves.parse_ndbc(old)
    assert s.times[0] == pd.Timestamp("1996-01-01") and s.psd[0].tolist() == [0.1, 0.2]


def test_usgs_reader_scales_and_masks(monkeypatch):
    n, m = 60, 300
    das = 'Attributes {\n    time {\n        String units "True Julian Day";\n    }\n    P_4022 {\n        Float32 _FillValue 1.0E35;\n        String units "mbar";\n    }\n}\n'  # fmt: skip
    dds = f"Dataset {{\n Int32 time[time = {n}][sample = {m}];\n Int32 time2[time = {n}][sample = {m}];\n Float32 P_4022[time = {n}][sample = {m}];\n}} a;"  # fmt: skip
    monkeypatch.setattr(
        waves, "dap_text", lambda url, what: dict(das=das, dds=dds)[what]
    )

    def dap(url, variable, *ranges):
        i = np.arange(ranges[0][0], ranges[0][1] + 1)
        if variable == "time":
            return (2458850 + i)[:, None]
        if variable == "time2":
            return np.zeros((len(i), 1)) + 3600000
        x = np.full((len(i), m), 4000.0) + np.sin(np.arange(m))
        x[0, :100] = 1e35
        x[1] = 1000.0 + np.sin(np.arange(m))  # on deck
        return x

    monkeypatch.setattr(waves, "dap", dap)
    out = waves.read_usgs(row(variable="P_4022"), 10, "2020-01-05")
    assert (
        out[0].start == pd.Timestamp("2020-01-05 01:01:40") and len(out[0].data) == 200
    )
    assert out[0].data.mean() == pytest.approx(4e5, rel=1e-3)
    assert len(out) == 9  # ten bursts less the one on deck


def test_whole_second_stamps_go_to_an_even_grid():
    true = np.arange(0, 7200, 2.07)
    keep = np.r_[0:1000, 1300 : len(true)]  # a long hole stays a hole
    t = pd.Timestamp("2024-02-05") + pd.to_timedelta(np.round(true[keep]), "s")
    x = 2e7 + 100 * np.sin(2 * np.pi * true[keep] / 300)
    out = waves.regular(t, x, 0.5)
    assert len(out) == 2 and out[0].fs == 0.5
    for s in out:
        seconds = (s.start - t[0]).total_seconds() + np.arange(len(s.data)) * 2
        assert np.abs(s.data - 2e7 - 100 * np.sin(2 * np.pi * seconds / 300)).max() < 6


def test_erddap_reader(monkeypatch):
    urls = []

    def http(url, timeout=0):
        urls.append(url)
        if len(urls) == 2:
            return b""  # two days without data
        first = pd.Timestamp(url.split("%3E=")[1][:19])
        t = pd.date_range(first, periods=5760 * 2, freq="15s")
        rows = "".join(f"{x:%Y-%m-%dT%H:%M:%SZ},{2067 + 1e-3 * (i % 7)}\n" for i, x in enumerate(t))  # fmt: skip
        return ("time,PRES\nUTC,decibar\n" + rows).encode()

    monkeypatch.setattr(waves, "http", http)
    r = row(
        reader="erddap",
        variable="PRES",
        fs=0.066667,
        url="https://x.org/erddap/tabledap/a",
    )
    out = waves.read(r, 6, "2020-01-05")
    assert len(urls) == 3 and len(out) == 2 and len(out[0].data) == 11520
    assert out[1].start == pd.Timestamp("2020-01-09")
    assert out[0].data.mean() == pytest.approx(2.067e7, rel=1e-5)


def test_spectrum_has_the_variance_of_the_signal():
    rng = np.random.default_rng(1)
    s = [
        waves.Segment(pd.Timestamp("2020-01-01"), 2.0, rng.normal(0, 3, 2048))
        for _ in range(200)
    ]
    f, p = waves.spectrum(s)
    assert np.trapezoid(p, f) == pytest.approx(9.0, rel=0.05)


def test_spectrum_table_of_bursts(tmp_path):
    rng = np.random.default_rng(2)
    s = [
        waves.Segment(pd.Timestamp("2020-01-01"), 1.0, rng.normal(0, 10, 1024))
        for _ in range(300)
    ]
    waves.write_spectrum(row(), s, tmp_path)
    t = pd.read_csv(tmp_path / "spectra" / "T_1.csv")
    assert (t.windows == 300).all() and t.period_s.max() == pytest.approx(
        1024, rel=0.01
    )
    good = t[t.lines > 30]  # white noise: 100 Pa2 over 0.5 Hz
    assert np.allclose(good.p50_db, 10 * np.log10(200), atol=0.5)
    assert (t.p05_db < t.p50_db).all() and (t.p50_db < t.p95_db).all()


def test_seafloor_goes_to_sds_with_a_response(tmp_path):
    import obspy

    n = 7200
    x = 3e5 + 100 * np.sin(np.arange(n) / 10)
    record = [waves.Segment(pd.Timestamp("2020-01-01 23:00"), 1.0, x)]
    waves.write_seafloor(row(), record, tmp_path)
    files = sorted((tmp_path / "SDS").rglob("*.D.2020.*"))
    assert [f.name for f in files] == [
        "XX.P0001..LDH.D.2020.001",
        "XX.P0001..LDH.D.2020.002",
    ]
    st = obspy.read(files[0]) + obspy.read(files[1])
    assert sum(tr.stats.npts for tr in st) == n
    inv = obspy.read_inventory(str(tmp_path / "StationXML" / "XX.P0001..LDH.xml"))
    gain = inv[0][0][0].response.instrument_sensitivity.value
    st.merge()
    assert np.allclose(st[0].data / gain, x, atol=0.01)
    assert inv[0][0].elevation == -30.0 and "DART" not in inv[0][0].site.name


def test_fetch_keeps_a_log_and_goes_on(tmp_path, monkeypatch):
    def read(r, days, start):
        if r.id == "bad":
            raise OSError("server down")
        return [
            waves.Segment(
                pd.Timestamp("2020-01-01"),
                1.0,
                1e5 + np.random.default_rng(0).normal(0, 5, 3600),
            )
        ]

    calls = []
    monkeypatch.setitem(
        waves.READERS, "usgs", lambda r, d, s: calls.append(r.id) or read(r, d, s)
    )
    t = pd.DataFrame([vars(row(id="good")), vars(row(id="bad", sta="P0002")), vars(row(id="sea", kind="surface", sta="S0001"))])  # fmt: skip
    log = waves.fetch(t, tmp_path, 1, min_free_gb=0, log=lambda *a: None).set_index(
        "id"
    )
    assert log.verdict["good"] == "kept" and log.verdict["bad"].startswith(
        "error: OSError"
    )
    assert (tmp_path / "surface" / "sea.mseed").exists() and not list((tmp_path / "SDS").rglob("*S0001*"))  # fmt: skip
    calls.clear()
    waves.fetch(t, tmp_path, 1, min_free_gb=0, log=lambda *a: None)
    assert calls == ["bad"]
    assert {p.stem for p in (tmp_path / "spectra").iterdir()} == {"good", "sea"}


def test_command_line_dry_run(tmp_path, capsys):
    cli.main(
        [
            "fetch",
            "--out",
            str(tmp_path),
            "--sources",
            "USGS moorings",
            "--one-per-station",
            "--dry-run",
        ]
    )
    assert "nothing downloaded" in capsys.readouterr().out
    assert not (tmp_path / "SDS").exists()
