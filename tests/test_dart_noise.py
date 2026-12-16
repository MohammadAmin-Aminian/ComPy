"""Tests of compy_pressure.dart_noise: window spectra, recorder floor, DART-like versions of an APG, CLI subcommands.

Synthetic data only; the known answers are the one-sided PSD of white noise (2 sigma^2 / fs), the PSD of uniform
rounding errors (q^2 dt / 6) and the zeros of a 15-s boxcar average (periods 15/n s).
"""

import json

import numpy as np
import pandas as pd
import pytest

from compy_pressure import dart_noise as dn

RNG = np.random.default_rng(42)


def test_white_noise_psd_is_two_sigma_squared_over_fs():
    fs, sigma = 1 / 15, 3.0
    x = RNG.normal(0, sigma, int(20 * 86400 * fs))
    f, p = dn.window_psds(x, fs)
    assert p.shape[0] == 20 * 16 - 1  # 3-h windows every 1.5 h
    level = p[:, 1:-1].mean()
    assert level == pytest.approx(2 * sigma**2 / fs, rel=0.03)


def test_window_psds_short_series_gives_no_window():
    f, p = dn.window_psds(np.ones(100), 1 / 15)
    assert f is None and len(p) == 0


def test_rounding_noise_level_is_q2_dt_over_6():
    fs, q = 1 / 15, 2.0
    x = 1.0e5 + np.cumsum(
        RNG.normal(0, 30.0, int(30 * 86400 * fs))
    )  # moves many steps between samples
    err = np.round(x / q) * q - x
    f, p = dn.window_psds(err, fs)
    level_db = 10 * np.log10(p[:, 1:-1].mean())
    assert level_db == pytest.approx(dn.white_floor_db(q), abs=0.3)
    assert dn.white_floor_db(2.0) == pytest.approx(
        10.0, abs=1e-9
    )  # 2^2 * 15 / 6 = 10 Pa^2/Hz


def test_to_grid_keeps_a_constant_level():
    f = np.linspace(0, 1 / 30, 2000)
    res = dn.to_grid(f, np.full((2, f.size), 7.0))
    assert res.shape == (2, dn.atlas_grid().size)
    fin = np.isfinite(res)
    assert fin.any() and np.allclose(res[fin], 7.0)
    assert not fin[
        :, dn.atlas_grid() < 29
    ].any()  # nothing below the shortest period given


def test_floor_and_usable():
    P = dn.atlas_grid()
    m = np.where(P < 60, 20.0, 40.0)
    floor, usable = dn.floor_and_usable(P, m)
    assert floor == 20.0
    assert usable == pytest.approx(P[P >= 60][0])
    m2 = m.copy()
    m2[(P > 150) & (P < 200)] = (
        25.0  # a dip under floor + 10 dB pushes the usable band past it
    )
    assert dn.floor_and_usable(P, m2)[1] > 150
    assert np.isnan(dn.floor_and_usable(P, np.full(P.size, 20.0))[1])


@pytest.mark.parametrize(
    "n, factors", [(125, [5, 5, 5]), (15, [5, 3]), (1, []), (40, [5, 2, 2, 2])]
)
def test_prime_factors(n, factors):
    assert dn._prime_factors(n) == factors


def test_prime_factor_too_large():
    with pytest.raises(ValueError, match="prime factor 17"):
        dn._prime_factors(17)


def _amplitude(y, fs, period):
    t = np.arange(y.size) / fs
    c = np.exp(-2j * np.pi * t / period)
    return 2 * abs(np.mean(y * c))


def test_dart_like_versions_alias_and_boxcar_zero():
    """A 4.9-s microseism sine: point samples every 15 s fold it to |1/4.9 - 3/15| Hz (a 245-s period, in the IG
    band) at full size; a 15-s boxcar keeps |sinc(15/4.9)| ~ 2 % of it; a 300-s IG sine passes the truth, proper and
    boxcar versions (boxcar gain sinc(15/300) ~ 0.996)."""
    fs = 10
    t = np.arange(int(6 * 3600 * fs)) / fs
    micro = 50.0 * np.sin(2 * np.pi * t / 4.9 + 0.3)
    ig = 1.0 * np.sin(2 * np.pi * t / 300.0)
    v = dn.dart_like_versions(micro + ig, fs, step_pa=1e-6)
    assert set(v) == set(dn.VERSIONS)
    assert v["truth"][1] == 1.0 and v["boxcar"][1] == pytest.approx(1 / 15)
    alias_period = 1 / abs(1 / 4.9 - 3 / 15)
    y, f_s = v["point"]
    assert _amplitude(y, f_s, alias_period) == pytest.approx(
        50.0, rel=0.05
    )  # folded at full size
    y, f_s = v["boxcar"]
    sinc = abs(np.sinc(15 / 4.9))
    assert _amplitude(y, f_s, alias_period) == pytest.approx(
        50.0 * sinc, rel=0.1
    )  # ~1 Pa left after averaging
    for k in ("truth", "proper", "boxcar"):
        y, f_s = v[k]
        n = int(y.size * 0.1)
        assert _amplitude(y[n:-n], f_s, 300.0) == pytest.approx(1.0, rel=0.02), k


def test_dart_like_versions_rounding_acts_on_absolute_pressure():
    fs = 1
    x = np.linspace(-3, 3, 15 * 400)
    v = dn.dart_like_versions(x, fs, step_pa=2.0, offset_pa=1.0)
    absolute = v["point_q"][0] + 1.0
    assert np.allclose(absolute / 2.0, np.round(absolute / 2.0))


def test_dart_like_versions_needs_integer_rate():
    with pytest.raises(ValueError, match="integer"):
        dn.dart_like_versions(np.zeros(1000), 12.5, 2.0)


def test_shortest_clean_period():
    rows = []
    for month in ("quiet", "stormy"):
        for T, alias in (
            (30.0, 9.0),
            (50.0, 3.0),
            (80.0, 0.4),
            (100.0, 0.1),
            (300.0, 0.0),
        ):
            rows.append(dict(month=month, period_s=T, alias_db=alias if month == "stormy" or T > 30 else 0.2,
                             dart=10.0, proper=9.0))  # fmt: skip
    assert dn.shortest_clean_period(pd.DataFrame(rows)) == 80.0


# ------------------------------------------------------------------------------------------- commands
@pytest.fixture
def converted(tmp_path):
    from test_dart import write_raw

    from compy_pressure import dart_inventory as di

    raw = write_raw(tmp_path / "21413_20230712to20230714.csv.gz")
    assert (
        di.main(
            [
                "convert",
                str(raw),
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
    return tmp_path


def test_cli_validate_and_spectra(converted, capsys):
    from compy_pressure import dart_inventory as di

    out = converted / "validation.json"
    assert (
        di.main(
            [
                "validate",
                str(converted / "db"),
                "--raw",
                str(converted),
                "--out",
                str(out),
            ]
        )
        == 0
    )
    rows = json.loads(out.read_text())
    assert (
        rows[0]["schema_valid"]
        and rows[0]["max_diff_dbar_vs_csv"] < 1e-6
        and rows[0]["compared"] > 0
    )
    assert (
        di.main(["spectra", str(converted / "db"), "--out", str(converted / "spectra")])
        == 0
    )
    s = pd.read_csv(converted / "spectra" / "dart_summary.csv")
    assert list(s.seed_id) == ["DA.21413.02.UDH"] and s.windows[0] == 3
    z = np.load(converted / "spectra" / "DA.21413.02.UDH_spectra.npz")
    assert (
        z["windows_psd"].shape == (3, dn.atlas_grid().size)
        and z["window_start_s"].size == 3
    )
    assert "DA.21413.02.UDH" in capsys.readouterr().out


def test_spectra_lists_a_record_without_any_window(converted):
    """A record cut into pieces shorter than one window gets a summary row with 0 windows and no npz (was a crash)."""
    from obspy import Stream, read

    db = converted / "db"
    (mseed,) = db.glob("DA.21413.02.UDH__*.mseed")
    st = read(str(mseed))
    pieces = Stream(
        [
            st[0].slice(
                st[0].stats.starttime + k * 7200,
                st[0].stats.starttime + k * 7200 + 3600,
            )
            for k in range(10)
        ]
    )
    pieces.write(str(mseed), format="MSEED")
    s = dn.spectra_of_converted(db, converted / "spectra")
    assert s.windows.tolist() == [0] and np.isnan(s.median_30_45s_db[0])
    assert not (converted / "spectra" / "DA.21413.02.UDH_spectra.npz").exists()


def test_pressure_quantum_finds_the_grid_and_says_nan_without_one():
    rng = np.random.default_rng(1)
    t = np.arange(200_000) * 15.0
    p = 6e7 + 15000 * np.sin(2 * np.pi * t / 44712) + rng.normal(0, 20, t.size)
    on_grid = np.round(
        np.round(p / 10.29) * 10.29
    )  # recorder step, then the 1-Pa CSV rounding
    r = dn.pressure_quantum(on_grid)
    assert r["quantum_pa"] == pytest.approx(10.29, abs=0.01) and r["score"] > 0.9
    fine = np.round(np.round(p / 0.37) * 0.37)  # finer than the CSV: no grid to see
    assert np.isnan(dn.pressure_quantum(fine)["quantum_pa"])
