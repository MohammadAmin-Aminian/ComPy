"""Public functions of compy that no other test runs, each against a known answer."""

import logging
import warnings

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pytest
from obspy import Stream, Trace, UTCDateTime

from compy.compliance import (
    select_coherent_windows,
    select_windows_by_rms,
    uncorrected_compliance,
)
from compy.numerics import coherence_significance_level
from compy.plotting import inversion as inv
from compy.preprocessing import estimate_tilt_angles
from compy.streams import trim_streams_to_same_length


def _trace(data, channel, fs=1.0, start=0.0):
    header = dict(network="XX", station="T", channel=channel, sampling_rate=fs,
                  starttime=UTCDateTime(start))  # fmt: skip
    return Trace(np.asarray(data, float), header=header)


def test_coherence_significance_level_matches_the_null_distribution():
    """The 95 % level for incoherent noise was never checked against its distribution."""
    # 4 degrees of freedom (2 segments): (1 - c**2)**(2 - 1) = 0.05
    assert coherence_significance_level(4, 0.95) == pytest.approx(np.sqrt(0.95))
    # Monte Carlo: n independent segments of two incoherent complex Gaussians
    rng = np.random.default_rng(0)
    n = 10
    level = coherence_significance_level(2 * n, 0.95)
    x = rng.normal(size=(40000, n)) + 1j * rng.normal(size=(40000, n))
    y = rng.normal(size=(40000, n)) + 1j * rng.normal(size=(40000, n))
    coh = np.abs((x * y.conj()).sum(1)) / np.sqrt(
        (np.abs(x) ** 2).sum(1) * (np.abs(y) ** 2).sum(1)
    )
    assert np.mean(coh > level) == pytest.approx(0.05, abs=0.004)
    with pytest.raises(ValueError):
        coherence_significance_level(2, 0.95)


def test_select_coherent_windows_applies_each_of_its_three_tests():
    """Each test of the coherence selector (mean, 25-30 mHz, minimum) was unchecked."""
    f = np.linspace(0, 0.05, 101)
    band = (f >= 0.007) & (f <= 0.018)
    good = np.full(len(f), 0.99)
    good[(f >= 0.025) & (f <= 0.03)] = 0.2
    coherent_high = np.full(len(f), 0.99)  # coherent at 25-30 mHz too
    low = good.copy()
    low[band] = 0.9  # mean in the band below alpha, minimum above zeta
    dip = good.copy()
    dip[np.flatnonzero(band)[5]] = 0.3  # mean still above alpha, minimum below zeta
    assert dip[band].mean() > 0.95
    czp = [good, coherent_high, low, dip]
    com = [np.full(len(f), float(i)) for i in range(4)]
    kept_com, kept_czp, kept = select_coherent_windows(
        com, czp, ["a", "b", "c", "d"], f
    )
    assert kept == ["a"]
    assert kept_com[0] is com[0] and kept_czp[0] is czp[0]


def test_select_windows_by_rms_keeps_windows_near_the_median_curve():
    """The RMS selector was never run: it keeps windows within 10 % of the median RMS."""
    f = np.linspace(0, 0.05, 10)
    com = np.array(
        [np.ones(10), 1.02 * np.ones(10), 3.0 * np.ones(10), 1.01 * np.ones(10)]
    )
    czp = np.full((4, 10), 0.95)
    czp[3] = 0.6  # close to the median curve, but incoherent
    # median curve 1.015: 1.0 and 1.02 are within 10 %, 3.0 is not
    kept_com, kept_czp, kept = select_windows_by_rms(
        com, czp, ["a", "b", "c", "d"], f, 0, 10
    )
    assert kept == ["a", "b"]
    np.testing.assert_array_equal(kept_com, com[:2])
    np.testing.assert_array_equal(kept_czp, czp[:2])


def test_uncorrected_compliance_of_z_proportional_to_p_is_k_times_the_ratio():
    """For Z = c P the uncorrected compliance must be k c, k from the dispersion relation."""
    rng = np.random.default_rng(3)
    c, depth = 2.5e-7, 4000.0
    p = rng.normal(size=4096)
    st = Stream([_trace(c * p, "BHZ"), _trace(p, "BDH")])
    out = uncorrected_compliance(st, depth, nseg=512)
    f = np.fft.rfftfreq(512, 1.0)
    assert out.shape == f.shape
    k = out / c  # coherence 1 and |Z/P| = c, so this is the wavenumber
    omega = 2 * np.pi * f
    np.testing.assert_allclose(9.79329 * k * np.tanh(k * depth), omega**2, rtol=1e-9)
    # equal independent noise on Z: amplitude coherence 1/sqrt(2) cancels |Z/P| = sqrt(2) c
    p = rng.normal(size=2**15)
    z = c * p + c * rng.normal(size=p.size)
    clean = uncorrected_compliance(
        Stream([_trace(c * p, "BHZ"), _trace(p, "BDH")]), depth, nseg=512
    )
    noisy = uncorrected_compliance(
        Stream([_trace(z, "BHZ"), _trace(p, "BDH")]), depth, nseg=512
    )
    assert np.median(noisy[1:] / clean[1:]) == pytest.approx(1, abs=0.05)


def test_trim_streams_to_same_length_cuts_to_the_common_span():
    """The four-channel trim was never run: output spans max(start) to min(end)."""
    rng = np.random.default_rng(0)
    spans = {"BH1": (0, 100), "BH2": (5, 120), "BDH": (10, 90), "BHZ": (2, 110)}
    st = Stream(
        [_trace(rng.normal(size=n), ch, start=s) for ch, (s, n) in spans.items()]
    )
    original = [tr.data.copy() for tr in st]
    out = trim_streams_to_same_length(st[::-1])
    assert [tr.stats.channel for tr in out] == ["BH1", "BH2", "BDH", "BHZ"]
    for tr in out:
        assert tr.stats.starttime == UTCDateTime(10)
        assert tr.stats.endtime == UTCDateTime(99)  # BDH: 90 samples from 10 s
        assert len(tr) == 90
    # the samples are those of the input at the same times; the input is not cut
    np.testing.assert_array_equal(out.select(channel="BH2")[0].data, original[1][5:95])
    assert all(len(tr) == spans[tr.stats.channel][1] for tr in st)
    with pytest.raises(ValueError):
        trim_streams_to_same_length(
            st + Stream([_trace(np.zeros(10), "BHZ", start=200)])
        )
    with pytest.raises(ValueError):
        far = st.copy()
        far.select(channel="BDH")[0].stats.starttime = UTCDateTime(500)
        trim_streams_to_same_length(far)


def _band_noise(rng, n, lo=0.002, hi=0.008):
    """White noise restricted to lo-hi Hz (fs = 1 Hz), inside the rotation band."""
    x = np.fft.rfft(rng.normal(size=n))
    f = np.fft.rfftfreq(n, 1.0)
    x[(f < lo) | (f > hi)] = 0
    return np.fft.irfft(x, n)


def test_estimate_tilt_angles_recovers_a_known_tilt():
    """Tilt estimation was never run: a 2 degree tilt toward azimuth 200 must come back."""
    rng = np.random.default_rng(0)
    n = 2 * 3600
    h1, h2 = _band_noise(rng, n), _band_noise(rng, n)
    scale = h1.std()
    h1, h2 = h1 / scale, h2 / scale
    angle, azimuth = np.radians(2.0), np.radians(200.0)
    z0 = 0.1 * angle * _band_noise(rng, n) / scale  # 1 % of the tilt noise power
    z = z0 + angle * (np.cos(azimuth) * h1 + np.sin(azimuth) * h2)
    st = Stream([_trace(z, "BHZ"), _trace(h1, "BH1"), _trace(h2, "BH2"),
                 _trace(rng.normal(size=n), "BDH")])  # fmt: skip
    before = [tr.data.copy() for tr in st]
    logging.disable(logging.CRITICAL)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            az, ang, var_red = estimate_tilt_angles(st, 1)
    finally:
        logging.disable(logging.NOTSET)
    assert len(az) == len(ang) == len(var_red) == 2  # two one-hour windows
    np.testing.assert_allclose(ang, 2.0, atol=0.1)
    np.testing.assert_allclose(az, 200.0, atol=2.0)
    # the vertical left after rotation is z0: variance reduction 1 - 0.01 / 1.01
    np.testing.assert_allclose(var_red, 1 - 0.01 / 1.01, atol=0.005)
    assert all(np.array_equal(b, tr.data) for b, tr in zip(before, st))


def _container(station, kept, rejected, threshold=1.0):
    """Legacy inversion result: depth-constant Vs per draw, misfit below or above the threshold."""
    values = np.r_[kept, rejected]
    vs = values[:, None, None] * np.ones((1, 10000, 1))
    misfit = np.r_[np.full(len(kept), 0.5), np.full(len(rejected), 2.0)][None, :]
    return {"Shear Velocity": vs, "Misfit Fucntion": misfit, "Station": station,
            "mis_fit_trsh": threshold}  # fmt: skip


@pytest.fixture
def _light_figures(monkeypatch):
    """Draw the legacy 300-dpi figures at low resolution and close them."""
    figure = plt.figure

    def small_figure(*args, **kwargs):
        kwargs["dpi"] = min(kwargs.get("dpi", 20), 20)
        return figure(*args, **kwargs)

    monkeypatch.setattr(plt, "figure", small_figure)
    monkeypatch.setattr(plt, "show", lambda *a, **k: None)
    plt.close("all")
    yield
    plt.close("all")


def _lines(label):
    return [line for ax in plt.gcf().axes for line in ax.get_lines()
            if line.get_label() == label]  # fmt: skip


def test_plot_inversion_all_draws_the_median_of_the_kept_draws(_light_figures):
    """The all-station median figure was never drawn; it plots median(kept Vs) / 50."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        inv.plot_inversion_all(
            [
                _container("RR28", [2000.0, 3000.0, 4500.0], [4900.0, 4900.0]),
                _container("RR40", [2500.0, 3500.0, 3600.0], [100.0]),
            ]
        )
    for station, median in (("RR28", 3000.0), ("RR40", 3500.0)):
        (line,) = _lines(station)
        np.testing.assert_allclose(line.get_xdata(), median / 50)
        np.testing.assert_array_equal(line.get_ydata(), np.arange(100))


def test_plot_inversion_density_mean_all_draws_one_panel_per_station(_light_figures):
    """The per-station median panels were never drawn; each shows median(kept Vs) / 50."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        inv.plot_inversion_density_mean_all(
            [
                _container("RR28", [2000.0, 3000.0, 4500.0], [4900.0, 4900.0]),
                _container("RR40", [2500.0, 3500.0, 3600.0], [100.0]),
            ]
        )
    axes = plt.gcf().axes
    assert [ax.get_title() for ax in axes] == ["YV.RR28", "YV.RR40"]
    for ax, median in zip(axes, (3000.0, 3500.0)):
        (line,) = [
            ln for ln in ax.get_lines() if ln.get_label() == "Median (This Study)"
        ]
        np.testing.assert_allclose(line.get_xdata(), median / 50)
