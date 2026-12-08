"""Diagnostic figures and the station figure show what their labels say."""

import types
import warnings

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pytest  # noqa: E402
from scipy import signal  # noqa: E402

from compy import anomaly as an  # noqa: E402
from compy import timefreq  # noqa: E402
from compy.plotting import diagnostics as dg  # noqa: E402
from compy.results import StationProducts  # noqa: E402

T0 = 1.35e9
N_BAND = 12
F = np.linspace(0.006, 0.02, N_BAND)
ETA = 1e-11 * (1 + 20 * F)


class _Station:
    """Duck-typed station products with given monthly stacks."""

    station, label = "TEST", "compy"
    freqs = F
    in_band = np.ones(N_BAND, bool)
    compliance = ETA
    uncertainty = 0.002 * ETA
    monthly_matrix = StationProducts.monthly_matrix

    def __init__(self, months):
        self.monthly = {k: {"n": 100, "compliance": v} for k, v in months.items()}


def _texts(fig):
    out = [t.get_text() for t in fig.texts]
    for ax in fig.axes:
        legend = ax.get_legend()
        if legend is not None:
            out += [t.get_text() for t in legend.get_texts()]
        out += [ax.get_title(loc=loc) for loc in ("left", "center", "right")]
        out += [ax.get_xlabel(), ax.get_ylabel()]
    if fig._suptitle is not None:
        out.append(fig._suptitle.get_text())
    return out


def test_window_levels_top_panel_is_the_exact_percent_change():
    """A +30 % |Z/P| step used to be drawn as +26.2 % (ln10 linearisation)."""
    rng = np.random.default_rng(0)
    n = 1000
    t = T0 + np.arange(n) * 7200.0
    r = np.where(np.arange(n) < 600, 0.0, np.log10(1.3)) + 1e-4 * rng.standard_normal(n)
    s = types.SimpleNamespace(
        station="TEST",
        window_levels=np.column_stack(
            [t, r, 40 + rng.standard_normal(n), -150 + rng.standard_normal(n)]
        ),
    )
    found, info = an.scan_levels(s)
    effect = [a.effect_pct for a in found if a.kind == "changepoint"]
    fig = dg.plot_window_levels(s, info)
    pts = np.asarray(fig.axes[0].lines[0].get_ydata())
    plt.close(fig)
    step = np.median(pts[600:]) - np.median(pts[:600])
    assert step == pytest.approx(30.0, abs=0.5)
    assert len(effect) == 1 and step == pytest.approx(effect[0], abs=0.5)


def test_periodicity_value_must_match_the_results():
    """Rayleigh results with value="amplitude" used to show 200 R labelled amplitude."""
    rng = np.random.default_rng(4)
    grid = T0 + np.arange(0, 60 * 86400, 2100.0)
    ray = {"A": an.rayleigh_periodicity(grid[rng.random(grid.size) < 0.5])}
    with pytest.raises(ValueError):
        dg.plot_periodicity(ray, value="amplitude")
    t = T0 + np.sort(rng.uniform(0, 60 * 86400, 800))
    per = {"A": an.periodicity(t, rng.normal(0, 0.05, t.size))}
    with pytest.raises(ValueError):
        dg.plot_periodicity(per, value="modulation")
    for results, value in ((ray, "modulation"), (per, "amplitude")):
        fig = dg.plot_periodicity(results, value=value)
        assert isinstance(fig, plt.Figure)
        plt.close(fig)


def test_tilt_histogram_colour_bar_counts_windows():
    """The folded-azimuth colour bar said "Hours" for counts of 2 h windows."""
    rng = np.random.default_rng(8)
    fs, n = 0.5, 30000
    b, a = signal.butter(2, [0.004, 0.05], btype="band", fs=fs)
    p = signal.lfilter(b, a, rng.standard_normal(n))
    tilt = signal.lfilter(b, a, rng.standard_normal(n))
    ch = {"Z": p + 0.4 * tilt, "P": p, "1": tilt, "2": 0.3 * tilt}
    spec = timefreq.window_spectra(ch, fs, 7200, 512, t0=T0)
    td = timefreq.tilt_direction(spec, (0.005, 0.035))
    fig = dg.plot_tilt(spec["times"], td["azimuth"], td["admittance"])
    labels = [ax.get_ylabel() for ax in fig.axes]
    counts = fig.axes[2].collections[0].get_array()
    plt.close(fig)
    assert "Windows" in labels and "Hours" not in labels
    assert np.nansum(counts) == len(spec["times"])


def test_phase_diagnostic_names_omitted_stations_and_shows_whole_bias_range():
    """Stations over 45 deg vanished without a note and bias ranges were cut at +15 %."""
    f = np.linspace(0.005, 0.015, 9)
    good = an.phase_models(f, 180 + 2 * np.sin(40 * f))
    bad = an.phase_models(f, 180 + np.linspace(60, 10, 9))
    wide = an.phase_models(f, 180 + 2 * np.sin(40 * f))
    wide["dpg_corner"] = dict(wide["dpg_corner"])
    high = np.array(wide["dpg_corner"]["bias_high_pct"], float)
    high[0] = 40.0
    wide["dpg_corner"]["bias_high_pct"] = high
    fig = dg.plot_phase_diagnostic({"GOOD": good, "BAD": bad, "WIDE": wide})
    ax2 = fig.axes[1]
    ticks = [t.get_text() for t in ax2.get_yticklabels()]
    texts = _texts(fig)
    right = ax2.get_xlim()[1]
    plt.close(fig)
    assert "BAD" not in ticks
    assert any("BAD" in t for t in texts)
    assert right >= 40.0


def test_error_budget_flags_a_missing_monthly_term():
    """With fewer than 3 months the monthly term was zero with no word, legend included."""
    s = _Station({"2019-01": ETA * 1.01, "2019-02": ETA * 0.99})
    with pytest.warns(UserWarning, match="monthly"):
        b = dg.error_budget(s)
    assert b["months_available"] is False
    assert np.all(b["months"] == 0)
    assert np.allclose(b["total"], np.hypot(b["random"], b["floor"]))
    with pytest.warns(UserWarning):
        fig = dg.plot_compliance_confidence(s)
    texts = _texts(fig)
    plt.close(fig)
    assert not any("months" in t or "monthly SEM" in t for t in texts)
    assert any("no monthly term" in t for t in texts)
    full = _Station({f"2019-{m:02d}": ETA * (1 + 0.01 * (m - 2)) for m in (1, 2, 3)})
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert dg.error_budget(full)["months_available"] is True


def test_stability_band_mean_bar_is_labelled_and_ignores_nan_bins():
    """The bar was labelled only "band mean" and one NaN bin hid the month's point."""
    month = ETA * 1.02
    month[3] = np.nan
    s = _Station({"2019-01": month, "2019-02": ETA * 1.0})
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        fig = dg.plot_compliance_stability(s, min_windows=1)
    ax2 = next(a for a in fig.axes if a.containers)
    y = np.asarray(ax2.containers[0].lines[0].get_ydata(), float)
    texts = _texts(fig)
    plt.close(fig)
    assert any("s.d. across bins" in t for t in texts)
    assert np.all(np.isfinite(y)) and y[0] == pytest.approx(2.0, abs=1e-6)


def test_station_figure_default_depth_covers_the_deepest_moho():
    """The Vs panel stopped 500 m below the deepest Moho below basement, not seafloor."""
    from compy.inversion import auto, dram
    from compy.inversion.errors import default_covariance
    from compy.plotting.auto import station_figure

    reference = np.array([[1170.0, 2400.0, 4700.0, 2540.0], [1170.0, 2760.0, 6300.0, 3590.0],
                          [4560.0, 2960.0, 6900.0, 3940.0], [0.0, 3190.0, 7730.0, 4310.0]])  # fmt: skip
    depth, freqs = 3000.0, np.linspace(0.007, 0.017, 9)
    model = auto.SeafloorModel(reference)
    theta = model.reference_theta(sediment=120.0)
    eta = dram.forward(depth, freqs, model.layers(theta))
    cov_rel = default_covariance(freqs, eta, 0.0015 * eta)
    data = auto.compliance_data(freqs, eta, depth, cov_rel=cov_rel, tilt_rel=0.02)
    res = auto.invert(data, model, gain_sigma=0.05, processes=1, n_chains=2, n_iter=600,
                      n_burn=200, thin=5, max_rounds=1, n_prior=100, seed=3)  # fmt: skip
    fig = station_figure(res)
    axis = next(a for a in fig.axes if a.get_ylabel().startswith("Depth"))
    bottom = axis.get_ylim()[0]
    plt.close(fig)
    assert bottom >= model.moho_bounds[1] + model.sediment_max
