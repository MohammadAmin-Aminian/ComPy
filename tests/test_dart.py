"""Tests of compy_pressure.dart on small synthetic files written in the NOAA formats (FORMAT_ASSUMPTIONS.md)."""

import gzip
import json

import numpy as np
import pytest

from compy_pressure import dart

HEADER = """// Location Name: DART Bottom Pressure Recorder (BPR) Deployment {dep}
// Latitude: 30.5139
// Longitude: 152.1314
// Horizontal Datum: WGS-84
// Operator: DOC>NOAA>NWS>NDBC
// datetime [ISO8601], seafloor_pressure_abs_raw [dbar], temperature [K]
"""


def write_raw(path, dep="21413_20230712to20230714", n=6 * 3600 // 15, interval=15, pre=8, deck=8, gzip_it=True,
              extra_lines=(), base=5982.95):  # fmt: skip
    """Synthetic raw NCEI file: zeros before deployment, a 12.42-h tide, on-deck values after recovery."""
    t0 = np.datetime64("2023-07-12T07:00:00")
    rows = []
    for i in range(pre + n + deck):
        t = t0 + np.timedelta64(i * interval, "s")
        if i < pre:
            p, temp = 0.0, 273.15
        elif i >= pre + n:
            p, temp = 7.62, 288.75
        else:
            p = base + 0.5 * np.sin(2 * np.pi * i * interval / (12.42 * 3600))
            temp = 274.86
        rows.append(f"{t}Z\t{p:.4f}\t{temp:.4f}")
    text = HEADER.format(dep=dep) + "\n".join(list(rows) + list(extra_lines)) + "\n"
    if gzip_it:
        path.write_bytes(gzip.compress(text.encode()))
    else:
        path.write_text(text)
    return path


@pytest.fixture
def raw15(tmp_path):
    return write_raw(tmp_path / "21413_20230712to20230714.csv.gz")


# ------------------------------------------------------------------------------------------- parsing
def test_parse_raw_csv(raw15):
    rec = dart.read_ncei_csv(raw15)
    assert rec.kind == "ncei_raw"
    assert rec.header["Latitude"] == "30.5139"
    assert [c[0] for c in rec.columns] == ["seafloor_pressure_abs_raw", "temperature"]
    assert rec.times.dtype == np.dtype("datetime64[ms]")
    assert dart.sampling_interval_s(rec.times) == (15.0, 1.0)


def test_parse_qc_csv(tmp_path):
    text = (HEADER.replace("seafloor_pressure_abs_raw [dbar], temperature [K]",
                           "seafloor_pressure_abs_quality_controlled [dbar], seafloor_pressure_abs_modelled [dbar], "
                           "seafloor_pressure_residual [dbar], temperature [K]").format(dep="x")
            + "2023-07-12T09:22:00Z\t5983.6017\t5983.0751\t0.5266\t281.7805\n")  # fmt: skip
    p = tmp_path / "21413_20230712to20240626_qc.csv"
    p.write_text(text)
    rec = dart.read_ncei_csv(p)
    assert rec.kind == "ncei_qc" and rec.pressure_dbar()[0] == pytest.approx(5983.6017)


@pytest.mark.parametrize(
    "bad, message",
    [
        ("2023-07-12T09:22:00Z\t5983.6\n", "fields"),  # missing a column
        ("2023-07-12 09:22:00\t5983.6\t281.0\n", "ISO 8601"),  # not ISO / no Z
        ("2023-07-12T09:22:00Z\tabc\t281.0\n", "non-numeric"),
    ],
)
def test_parser_fails_loudly_on_bad_rows(tmp_path, bad, message):
    p = tmp_path / "21413_20230712to20230714.csv"
    p.write_text(HEADER.format(dep="x") + bad)
    with pytest.raises(dart.DartFormatError, match=message):
        dart.read_ncei_csv(p)


def test_parser_fails_on_wrong_unit_and_missing_column_line(tmp_path):
    p = tmp_path / "a.csv"
    p.write_text(
        HEADER.replace("[dbar]", "[psia]").format(dep="x")
        + "2023-07-12T09:22:00Z\t1\t2\n"
    )
    with pytest.raises(dart.DartFormatError, match="expected 'dbar'"):
        dart.read_ncei_csv(p)
    p.write_text("// Latitude: 1\n2023-07-12T09:22:00Z\t1\t2\n")
    with pytest.raises(dart.DartFormatError, match="before the column line"):
        dart.read_ncei_csv(p)


def test_fill_values_become_nan(tmp_path):
    p = write_raw(
        tmp_path / "21413_20230712to20230714.csv", gzip_it=False, n=10, pre=0, deck=0
    )
    text = p.read_text().replace("\t5982.9500\t", "\t9999.0000\t", 1)
    p.write_text(text)
    assert np.isnan(dart.read_ncei_csv(p).pressure_dbar()).sum() == 1


def test_ndbc_realtime_reader(tmp_path):
    p = tmp_path / "56001t2019.txt"
    p.write_text("#YY  MM DD hh mm ss T   HEIGHT\n#yr  mo dy hr mn  s -        m\n"
                 "2019 04 01 00 00 00 1 9999.000\n2019 04 01 00 15 00 1 5080.545\n2019 04 01 00 16 00 2 5080.540\n")  # fmt: skip
    rec = dart.read_any(p)
    assert rec.kind == "ndbc_realtime" and list(rec.sample_type) == [1, 1, 2]
    pr = rec.pressure_dbar()
    assert np.isnan(pr[0]) and pr[1] == pytest.approx(
        5080.545 / 0.670 * 6894.757293168 / 1e4
    )
    p.write_text(
        "#YY  MM DD hh mm ss T   HEIGHT\n#yr  mo dy hr mn  s -        m\n2019 04 01 00 00 00 7 1.0\n"
    )
    with pytest.raises(dart.DartFormatError, match="measurement type"):
        dart.read_ndbc_realtime(p)


# ------------------------------------------------------------------------------------------- timing
def test_regularise_gaps_duplicates_and_off_grid():
    t = np.array(["2023-01-01T00:00:00", "2023-01-01T00:00:15", "2023-01-01T00:00:15", "2023-01-01T00:01:00"],
                 dtype="datetime64[ms]")  # fmt: skip
    t0, grid, rep = dart.regularise(t, [1.0, 2.0, 2.0, 5.0], 15.0)
    assert (
        grid.size == 5 and np.isnan(grid[2:4]).all() and rep["duplicates_dropped"] == 1
    )
    with pytest.raises(dart.DartFormatError, match="different values"):
        dart.regularise(t, [1.0, 2.0, 3.0, 5.0], 15.0)
    t2 = t.copy()
    t2[3] = np.datetime64("2023-01-01T00:01:07", "ms")
    with pytest.raises(dart.DartFormatError, match="not on the 15-s grid"):
        dart.regularise(t2[[0, 1, 3]], [1.0, 2.0, 5.0], 15.0)


def test_on_bottom_span_trims_deck_and_zeros(raw15):
    rec = dart.read_ncei_csv(raw15)
    t0, grid, _ = dart.regularise(rec.times, rec.pressure_dbar(), 15.0)
    span, p, rep = dart.on_bottom(grid, 15.0)
    assert span.start == 8 and span.stop == 8 + 6 * 240
    assert np.isfinite(p).all() and rep["spikes"] == 0


def test_band_codes_and_usable_band():
    assert dart.band_code(1 / 15) == "U" and dart.band_code(1 / 60) == "U"
    assert dart.band_code(1 / 900) == "W" and dart.band_code(1.0) == "L"
    assert dart.band_code(1.0000005) == "L" and dart.band_code(0.9999995) == "L"
    assert dart.band_code(2.0) == "M" and dart.band_code(0.5) == "V"
    assert dart.channel_code(15.0) == "UDH"
    b = dart.usable_band(15.0, 300.0)
    assert b["shortest_period_s"] == pytest.approx(37.5)
    assert (
        b["bands"]["swell (8-30 s)"] == "none"
        and b["bands"]["infragravity (100-300 s)"] == "full"
    )
    assert b["bands"]["secondary microseism (3-10 s)"] == "none"
    assert dart.boxcar_attenuation_db(30.0, 15.0) == pytest.approx(
        20 * np.log10(2 / np.pi)
    )


def test_depth_from_pressure_is_close():
    # 21413 (Dec 2026 check): netCDF depth 5814 m, median raw pressure 5982.95 dbar -> estimate within 1 %
    assert dart.depth_from_pressure(5982.95) == pytest.approx(5814.0, rel=0.01)


def test_parse_deployment_id():
    d = dart.parse_deployment_id("21413_20230712to20240626")
    assert d["wmo"] == "21413" and d["start"] == np.datetime64("2023-07-12")
    with pytest.raises(dart.DartFormatError):
        dart.parse_deployment_id("21413-2023")


# ------------------------------------------------------------------------------------------- conversion
def test_convert_round_trip_mseed_and_stationxml(raw15, tmp_path):
    from obspy import read, read_inventory

    out = tmp_path / "out"
    r = dart.convert(raw15, out, location="3", depth_m=5814.0)
    assert r.seed_id == "DA.21413.03.UDH" and not r.refused
    st = read(r.files[0])
    inv = read_inventory(r.files[1])
    assert len(st) == 1 and st[0].stats.delta == 15.0 and st[0].stats.npts == 6 * 240
    assert str(st[0].stats.starttime) == "2023-07-12T07:02:00.000000Z"
    tr = st[0].copy()
    tr.remove_sensitivity(inv)
    rec = dart.read_ncei_csv(raw15)
    np.testing.assert_allclose(
        tr.data / 1e4, rec.pressure_dbar()[8 : 8 + 6 * 240], atol=1e-5
    )
    cha = inv.select(network="DA", station="21413", location="03", channel="UDH")[0][0][
        0
    ]
    assert cha.elevation == -5814.0 and cha.sample_rate == pytest.approx(1 / 15)
    resp = inv.get_response("DA.21413.03.UDH", st[0].stats.starttime)
    np.testing.assert_allclose(
        np.abs(
            resp.get_evalresp_response_for_frequencies([1e-3, 1e-2, 3e-2], output="DEF")
        ),
        10.0,
    )
    assert (
        "parosci" in (cha.sensor.description + cha.sensor.manufacturer).lower()
    )  # classify.sensor_type -> APG
    # the written StationXML validates against the schema and round-trips
    inv2 = read_inventory(r.files[1])
    assert inv2[0][0][0].code == "UDH" and inv2[0].code == "DA"
    from obspy.io.stationxml.core import validate_stationxml

    ok, errors = validate_stationxml(r.files[1])
    assert ok, errors
    report = json.loads((out / "DA.21413.03.UDH.json").read_text())
    assert (
        report["meta"]["depth_source"] == "given"
        and "tides not removed" in report["meta"]["notes"]
    )


def test_convert_gaps_split_traces(tmp_path):
    p = write_raw(tmp_path / "21413_20230712to20230714.csv", gzip_it=False)
    lines = p.read_text().splitlines()
    data_start = next(i for i, ln in enumerate(lines) if not ln.startswith("//"))
    del lines[data_start + 500 : data_start + 520]  # 20 missing samples in the middle
    p.write_text("\n".join(lines) + "\n")
    r = dart.convert(p, tmp_path / "o", location="1", depth_m=5000.0)
    assert r.traces == 2 and r.timing["missing_on_grid"] == 20


def test_convert_refuses_low_rate(tmp_path):
    p = write_raw(
        tmp_path / "21413_20210724to20230712.csv", interval=900, n=200, gzip_it=False
    )
    r = dart.convert(p, tmp_path / "o", location="1", depth_m=5000.0)
    assert "LO-RES" in r.refused and r.files == [] and not (tmp_path / "o").exists()


def test_convert_dry_run_writes_nothing(raw15, tmp_path):
    r = dart.convert(raw15, tmp_path / "o", location="1", dry_run=True)
    assert r.files == [] and not (tmp_path / "o").exists()
    assert r.meta["depth_source"] == "pressure estimate"


def test_file_without_header_lines_needs_a_position(tmp_path):
    # files of 2012-2015 (seen: 46404_20121007to20150308) start at the column line: no Latitude / Longitude
    p = write_raw(tmp_path / "46404_20121007to20121009.csv", gzip_it=False)
    lines = [
        ln
        for ln in p.read_text().splitlines()
        if not ln.startswith("//") or ln.startswith("// datetime")
    ]
    p.write_text("\n".join(lines) + "\n")
    rec = dart.read_ncei_csv(p)
    assert rec.header == {} and rec.kind == "ncei_raw"
    with pytest.raises(dart.DartFormatError, match="no position"):
        dart.convert(p, tmp_path / "o", location="1", depth_m=2780.0, dry_run=True)
    r = dart.convert(p, tmp_path / "o", location="1", depth_m=2780.0, latitude=45.853, longitude=-128.78,
                     dry_run=True)  # fmt: skip
    assert r.meta["latitude"] == 45.853 and "position_source=given" in r.meta["notes"]
    with pytest.raises(dart.DartFormatError, match="out of range"):
        dart.convert(
            p,
            tmp_path / "o",
            location="1",
            depth_m=2780.0,
            latitude=145.0,
            longitude=0.0,
            dry_run=True,
        )


def test_header_position_wins_and_is_noted(raw15, tmp_path):
    r = dart.convert(
        raw15,
        tmp_path / "o",
        location="1",
        depth_m=5814.0,
        latitude=0.0,
        longitude=0.0,
        dry_run=True,
    )
    assert (
        r.meta["latitude"] == 30.5139
        and "position_source=csv header" in r.meta["notes"]
    )


def test_pressure_resolution_of_a_quantised_record():
    rng = np.random.default_rng(3)
    t = np.arange(20000) * 15.0
    p_pa = (
        6.0e7
        + 5000.0 * np.sin(2 * np.pi * t / (12.42 * 3600))
        + rng.normal(0, 3.0, t.size)
    )
    step = 14.0
    r = dart.pressure_resolution(np.round(p_pa / step) * step / 1e4, 15.0)
    assert r["step_pa"] == pytest.approx(step, abs=0.11)
    assert r["white_floor_pa2_hz"] == pytest.approx(step**2 * 15.0 / 6.0, rel=0.02)
    assert (
        r["white_floor_db"] == pytest.approx(26.9, abs=0.1)
        and 0.0 < r["zero_step_fraction"] < 1.0
    )
    flat = dart.pressure_resolution(np.full(10, 6000.0), 15.0)
    assert np.isnan(flat["step_pa"]) and flat["zero_step_fraction"] == 1.0


def test_convert_reports_the_resolution(raw15, tmp_path):
    r = dart.convert(raw15, tmp_path / "o", location="1", depth_m=5814.0, dry_run=True)
    assert set(r.qc["resolution"]) == {
        "step_pa",
        "zero_step_fraction",
        "white_floor_pa2_hz",
        "white_floor_db",
    }


# ------------------------------------------------------------------------------------------- inventory
def _ncei_json():
    dep = lambda i, cls, s, e, cap="&nbsp;": dict(id=f"21413_{s}to{e}", group="21413", parentGroup="21413",  # noqa: E731
                                                  className=cls, content=f'<span class="bpr_caveat">{cap}</span>',
                                                  start=f"{s[:4]}-{s[4:6]}-{s[6:]}", end=f"{e[:4]}-{e[4:6]}-{e[6:]}",
                                                  latitude=30.5, longitude=152.1)  # fmt: skip
    return {"regions": {"Pacific": {
        "wmoCodes": [dict(id="21413", content="21413", className="21413", latitude=30.5, longitude=152.1,
                          deployed="Y", provider="NDBC")],
        "deployments": [dep(2, "report_15sec", "20230712", "20240626"), dep(1, "report_15min", "20210724", "20230712", "LO-RES")],
        "runups": [],
    }}}  # fmt: skip


def test_inventory_parsers_and_locations():
    from compy_pressure import dart_inventory as di

    t = di.parse_ncei_inventory(_ncei_json())
    assert list(t.location) == ["01", "02"]  # numbered by start date
    assert list(t.lo_res) == [True, False] and list(t.interval_s) == [900.0, 15.0]
    html = '<a href="21413t2023.txt.gz">x</a><a href="56001t2019.txt.gz">y</a><a href="56001t2020.txt.gz">z</a>'
    page = ("<b>Station 56001 - Indian Ocean 1</b> Owned and maintained by Australian Bureau of Meteorology  STB "
            "14.046 S 110.028 E (14&#176;2'46\" S) Water depth: 5633 m")  # fmt: skip
    dep, sites = di.build_inventory(_ncei_json(), html, {"56001": page})
    s = sites.set_index("wmo")
    assert (
        s.loc["56001", "basin"] == "Indian"
        and s.loc["56001", "water_depth_m"] == 5633.0
    )
    assert s.loc["56001", "ndbc_files"] == 2 and not s.loc["56001", "in_ncei"]
    assert s.loc["21413", "basin"] == "Pacific" and s.loc["21413", "recovered_15s"] == 1
    assert dep.raw_csv.iloc[0].endswith("rawdata/21413/21413_20210724to20230712.csv.gz")


def test_inventory_rejects_unknown_class():
    from compy_pressure import dart_inventory as di

    bad = _ncei_json()
    bad["regions"]["Pacific"]["deployments"][0]["className"] = "report_1hz"
    with pytest.raises(ValueError, match="unknown deployment class"):
        di.parse_ncei_inventory(bad)


def test_dart_basin_philippine_sea_is_pacific():
    from compy_pressure import dart_inventory as di

    assert di.dart_basin(28.9, 135.0) == "Pacific"  # 21420
    assert di.dart_basin(-14.0, 110.0) == "Indian"  # 56001
    assert di.dart_basin(8.9, 88.6) == "Indian"  # 23401


def test_cli_download_dry_run(capsys, tmp_path):
    from compy_pressure import dart_inventory as di

    assert (
        di.main(
            [
                "download",
                "21413_20230712to20240626",
                "--out",
                str(tmp_path),
                "--dry-run",
            ]
        )
        == 0
    )
    out = capsys.readouterr().out
    assert "rawdata/21413/21413_20230712to20240626.csv.gz" in out and not any(
        tmp_path.iterdir()
    )


def test_cli_convert(raw15, tmp_path, capsys):
    from compy_pressure import dart_inventory as di

    assert (
        di.main(
            [
                "convert",
                str(raw15),
                "--out",
                str(tmp_path / "db"),
                "--location",
                "2",
                "--depth-m",
                "5800",
            ]
        )
        == 0
    )
    assert "DA.21413.02.UDH" in capsys.readouterr().out
    assert len(list((tmp_path / "db").glob("*.mseed"))) == 1


def test_cli_convert_takes_location_and_position_from_the_inventory(tmp_path, capsys):
    from compy_pressure import dart_inventory as di

    p = write_raw(tmp_path / "46404_20121007to20121009.csv", gzip_it=False)
    lines = [
        ln
        for ln in p.read_text().splitlines()
        if not ln.startswith("//") or ln.startswith("// datetime")
    ]
    p.write_text("\n".join(lines) + "\n")
    inv = tmp_path / "inventory.csv"
    inv.write_text(
        "wmo,deployment_id,location,latitude,longitude\n46404,46404_20121007to20121009,07,45.8525,-128.78\n"
    )
    args = [
        "convert",
        str(p),
        "--out",
        str(tmp_path / "db"),
        "--inventory",
        str(inv),
        "--depth-m",
        "2780",
    ]
    assert di.main(args) == 0
    out = capsys.readouterr().out
    assert "DA.46404.07.UDH" in out and "step ~" in out
    report = json.loads((tmp_path / "db" / "DA.46404.07.UDH.json").read_text())
    assert (
        report["meta"]["latitude"] == 45.8525
        and "position_source=given" in report["meta"]["notes"]
    )
    with pytest.raises(SystemExit, match="go together"):
        di.main(
            ["inventory", "--out", str(tmp_path / "i.csv"), "--offline-json", "x.json"]
        )


def test_convert_ignores_a_repeated_hour_after_recovery(tmp_path):
    """52406_20230821to20240806 (10 Dec 2026): after recovery the file repeats one hour many times with deck values."""
    t_end = np.datetime64("2023-07-12T07:00:00") + np.timedelta64(
        (8 + 6 * 3600 // 15) * 15, "s"
    )
    repeat = []
    for k in range(
        3
    ):  # the same four on-deck times written three times, with different values
        for i in range(4):
            t = t_end + np.timedelta64(i * 15, "s")
            repeat.append(f"{t}Z\t{10.77 + 0.001 * k:.4f}\t300.33")
    path = write_raw(
        tmp_path / "21413_20230712to20230714.csv.gz", deck=0, extra_lines=repeat
    )
    with pytest.raises(dart.DartFormatError, match="duplicated times"):
        rec = dart.read_ncei_csv(path)
        dart.regularise(
            rec.times, rec.pressure_dbar(), 15.0
        )  # the strict grid check alone refuses the file
    res = dart.convert(path, tmp_path / "out", location="01")
    assert not res.refused
    assert (
        res.timing["rows_off_bottom_cut_before_grid"] == 12 + 8
    )  # repeated rows + pre-deployment zeros
    # a clash on the bottom is still refused
    t_mid = np.datetime64("2023-07-12T07:00:00") + np.timedelta64(100 * 15, "s")
    (tmp_path / "b").mkdir()
    bad = write_raw(
        tmp_path / "b" / "21413_20230712to20230714.csv.gz",
        extra_lines=[f"{t_mid}Z\t5990.0000\t274.86"],
    )
    with pytest.raises(dart.DartFormatError, match="duplicated times"):
        dart.convert(bad, tmp_path / "out2", location="01")


def test_dart1_deployment_takes_the_wmo_station_given(tmp_path):
    """DART I files are named by the buoy (d165_...): the station is the WMO number given (from the inventory)."""
    assert dart.parse_deployment_id("d165_20000718to20010701")["wmo"] == "D165"
    raw = write_raw(tmp_path / "d165_20000718to20010701.csv.gz", dep="D165_2000")
    with pytest.raises(dart.DartFormatError, match="DART I"):
        dart.convert(raw, tmp_path / "db", location="2", depth_m=4936)
    r = dart.convert(raw, tmp_path / "db", location="2", depth_m=4936, wmo="46402")
    assert r.seed_id == "DA.46402.02.UDH"
    assert r.meta["deployment_id"] == "d165_20000718to20010701"
