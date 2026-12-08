import warnings

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pytest
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.image import AxesImage

from compy.inversion.dram import VS_PERIDOTITE, serpentinization
from compy.plotting import inversion as inv

NF = 8


@pytest.fixture(autouse=True)
def _light_figures(monkeypatch):
    """Draw the legacy 300-dpi figures at low resolution and close them."""
    figure = plt.figure

    def small_figure(*args, **kwargs):
        if "dpi" in kwargs:
            kwargs["dpi"] = min(kwargs["dpi"], 20)
        return figure(*args, **kwargs)

    monkeypatch.setattr(plt, "figure", small_figure)
    monkeypatch.setattr(plt, "show", lambda *a, **k: None)
    plt.close("all")
    yield
    plt.close("all")


def _chain(iteration, misfit=0.5, seed=0):
    """Legacy Metropolis output: 3 layers, 2000-m profiles on a 1-m grid."""
    rng = np.random.default_rng(seed)
    starting_model = np.zeros((3, 4, iteration))
    starting_model[0, 0, :] = 500.0
    starting_model[1, 0, :] = 1500.0
    starting_model[:, 3, :] = 3000.0 + 100.0 * rng.standard_normal((3, iteration))
    vs = 3000.0 + 200.0 * rng.standard_normal((iteration, 1)) + np.zeros((1, 2000))
    mis_fit = np.full((1, iteration), misfit)
    freq = np.linspace(0.005, 0.03, NF)
    ncompl = 1e-11 * (1 + 0.1 * rng.standard_normal((iteration, NF)))
    likelihood = rng.uniform(0, 1, (1, iteration))
    data = np.full(NF, 1e-11)
    sigma = np.full(NF, 1e-12)
    return starting_model, vs, mis_fit, ncompl, data, likelihood, freq, sigma


def _run_summary(fn, iteration, burnin, misfit=0.5, with_start=False):
    sm, vs, mf, nc, data, lik, freq, s = _chain(iteration, misfit)
    args = [sm, vs]
    if with_start:
        args.append(np.full((1, 2000), 3000.0))
    args += [mf, nc, data, lik, freq, "RR00", iteration, s, 100, 50, 5, 0.25]
    return fn(*args, burnin=burnin, mis_fit_trsh=1)


def _images():
    return [
        im
        for n in plt.get_fignums()
        for ax in plt.figure(n).axes
        for im in ax.get_images()
    ]


def test_summary_figure_draws_vs_image_in_m_per_s():
    """The summary used to fill 1000-column rows with 5000-bin histograms and crash."""
    _run_summary(inv.plot_inversion_summary, 1500, 100)
    (im,) = [im for im in _images() if isinstance(im, AxesImage)]
    assert im.get_array().shape == (2000, 1000)
    assert tuple(im.get_extent()) == (0, 5000, 2000, 0)


@pytest.mark.parametrize("with_start", [False, True])
def test_profile_figures_run_with_fewer_than_1000_draws_after_burnin(with_start):
    """A chain with fewer than 1000 draws after burn-in gave a range step of 0."""
    fn = inv.plot_inversion_with_start if with_start else inv.plot_inversion
    _run_summary(fn, 1400, 1000, with_start=with_start)
    assert len(plt.get_fignums()) == 3


def test_no_model_below_threshold_raises_in_summary():
    """With no accepted model the summary crashed on an empty histogram."""
    with pytest.raises(ValueError, match="mis_fit_trsh"):
        _run_summary(inv.plot_inversion_summary, 1400, 100, misfit=5.0)


@pytest.mark.parametrize("with_start", [False, True])
def test_no_model_below_threshold_warns_and_keeps_trace_figures(with_start):
    """With no accepted model the mean profile was 0/0, drawn as a silent NaN line."""
    fn = inv.plot_inversion_with_start if with_start else inv.plot_inversion
    with pytest.warns(UserWarning, match="mis_fit_trsh"):
        _run_summary(fn, 1400, 100, misfit=5.0, with_start=with_start)
    assert len(plt.get_fignums()) == 3
    for n in plt.get_fignums():
        for ax in plt.figure(n).axes:
            for line in ax.get_lines():
                assert not np.all(np.isnan(np.asarray(line.get_xdata(), float)))


def _container(vs, misfit=0.5, threshold=1.0, station="RR00"):
    return [
        {
            "Shear Velocity": vs,
            "Misfit Fucntion": np.full((1, len(vs)), misfit),
            "Station": station,
            "mis_fit_trsh": threshold,
        }
    ]


def test_density_all_runs_on_current_matplotlib():
    """matplotlib.cm.get_cmap, removed in Matplotlib 3.9, stopped the figure."""
    rng = np.random.default_rng(1)
    vs = 3000.0 + 200.0 * rng.standard_normal((20, 1, 1)) + np.zeros((1, 10000, 1))
    inv.plot_inversion_density_all(_container(vs))
    assert len(_images()) == 1


def _serpentinization_container():
    """200 draws: Vs 3400 m/s with a per-draw offset of sd 150 m/s."""
    rng = np.random.default_rng(2)
    offset = 150.0 * rng.standard_normal((200, 1, 1))
    vs = 3400.0 + offset + np.zeros((1, 10000, 1))
    row_sd = np.std(vs[:, 5000:5100, 0].mean(axis=1))
    return _container(vs), row_sd


def _axes_with_xlabel(label):
    return [
        ax
        for n in plt.get_fignums()
        for ax in plt.figure(n).axes
        if ax.get_xlabel() == label
    ]


def _band_half_width(ax, row):
    (band,) = [c for c in ax.collections if isinstance(c, PolyCollection)]
    xy = band.get_paths()[0].vertices
    x = xy[np.isclose(xy[:, 1], row), 0]
    return (x.max() - x.min()) / 2


@pytest.mark.parametrize(
    "fn", ["plot_inversion_serpentinization", "plot_inversion_serpentinization_panels"]
)
def test_serpentinization_band_carries_the_vs_spread(fn):
    """The band added a Vs spread in 50-m/s columns to per cent: 2.5 times too narrow."""
    container, row_sd = _serpentinization_container()
    getattr(inv, fn)(container)
    (ax,) = _axes_with_xlabel("Serpentinization [%]")
    expected = row_sd * 100.0 / (VS_PERIDOTITE - 2200.0)
    assert _band_half_width(ax, 50) == pytest.approx(expected, rel=1e-6)
    assert serpentinization(3400.0 + row_sd) == pytest.approx(
        serpentinization(3400.0) - expected
    )


def test_serpentinization_axes_are_labelled_in_m_per_s_and_m():
    """Main axis showed columns (Vs/50) and rows (depth/100) as m/s and m."""
    container, _ = _serpentinization_container()
    inv.plot_inversion_serpentinization(container)
    (ax,) = [ax for ax in plt.gcf().axes if ax.get_xlabel() == "Shear Velocity [m/s]"]
    assert ax.xaxis.get_major_formatter()(70, 0) == "3500"
    labels = {
        t: lab.get_text() for t, lab in zip(ax.get_yticks(), ax.get_yticklabels())
    }
    assert labels[20] == "-2000"
    (inset,) = _axes_with_xlabel("Serpentinization [%]")
    assert list(inset.get_yticks())[:2] == [0, 20]


@pytest.mark.parametrize(
    "fn", ["plot_inversion_serpentinization", "plot_inversion_serpentinization_panels"]
)
def test_fresh_peridotite_line_at_zero_percent_end_member(fn):
    """The 'Fresh peridotite' line stayed at 4500 m/s after 0 % moved to 4200 m/s."""
    container, _ = _serpentinization_container()
    getattr(inv, fn)(container)
    xs = [
        seg[0, 0]
        for ax in plt.gcf().axes
        for c in ax.collections
        if isinstance(c, LineCollection)
        for seg in c.get_segments()
    ]
    assert xs and all(x == pytest.approx(VS_PERIDOTITE / 50) for x in xs)


def _vs_chains(columns):
    """[layer, parameter, iteration] array with the given Vs chains in column 3."""
    model = np.zeros((len(columns), 4, len(columns[0])))
    model[:, 0, :] = 500.0
    model[:, 3, :] = columns
    return model


def test_effective_sample_size_of_white_noise_is_close_to_n():
    """Lag 0 was summed and nothing truncated: Neff of white noise was about N/20."""
    n = 2000
    rng = np.random.default_rng(3)
    neff = inv.plot_autocorrelation(_vs_chains(rng.standard_normal((3, n))), n)
    assert neff.shape == (3,)
    assert np.all((neff > 0.7 * n) & (neff < 1.3 * n))


def test_effective_sample_size_of_ar1_chain_matches_theory():
    """For an AR(1) chain Neff was several times too small and the last layer was N."""
    n, rho = 2000, 0.9
    rng = np.random.default_rng(4)
    e = rng.standard_normal((3, n))
    x = np.zeros((3, n))
    for t in range(1, n):
        x[:, t] = rho * x[:, t - 1] + e[:, t]
    neff = inv.plot_autocorrelation(_vs_chains(x), n)
    theory = n * (1 - rho) / (1 + rho)
    assert np.all((neff > theory / 1.6) & (neff < theory * 1.6))


def test_effective_sample_size_of_fixed_half_space_is_nan_without_warning():
    """A Vs that never changes (fixed half-space) gave 0/0 in the autocorrelation."""
    n = 2000
    rng = np.random.default_rng(5)
    chains = rng.standard_normal((3, n))
    chains[-1] = 4500.0
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        neff = inv.plot_autocorrelation(_vs_chains(chains), n)
    assert np.isnan(neff[-1])
    assert np.all((neff[:-1] > 0.7 * n) & (neff[:-1] < 1.3 * n))


def _density_run(iteration=1100, burnin=100):
    """Burn-in draws at 1025 m/s, later draws at 3025 m/s; all above 5000 m/s in 0-100 m."""
    vs = np.full((iteration, 10000, 1), 3025.0, dtype=np.float32)
    vs[:burnin] = 1025.0
    vs[:, :100] = 6000.0
    mis_fit = np.full((1, iteration), 5.0)
    freq = np.linspace(0.005, 0.03, NF)
    ncompl = np.full((iteration, NF), 1e-11)
    inv.plot_inversion_density(
        vs,
        None,
        mis_fit,
        np.full(NF, 1e-11),
        np.full(NF, 1e-12),
        freq,
        "RR00",
        burnin,
        ncompl,
        iteration,
    )
    (im,) = _images()
    return im


def test_density_heatmap_leaves_out_burnin():
    """Burn-in draws below the misfit threshold entered the posterior heat map."""
    c = np.asarray(_density_run().get_array())
    assert c[50, 20] == 0.0  # 1025 m/s, burn-in only
    assert c[50, 60] == 1.0  # 3025 m/s


def test_density_row_outside_velocity_range_is_zero_not_nan():
    """A depth row with every Vs above 5000 m/s was 0/0, a NaN row."""
    c = np.asarray(_density_run().get_array())
    assert np.all(np.isfinite(c))
    assert np.all(c[0] == 0.0)


def test_density_colourbar_says_relative_per_depth():
    """Each row is scaled to its own maximum, but the colourbar said 'Probability'."""
    _density_run()
    labels = [ax.get_ylabel() for ax in plt.gcf().axes]
    assert "Probability" not in labels
    assert any("max 1 per depth" in lab for lab in labels)


def test_density_figure_runs_with_fewer_than_1000_draws_after_burnin():
    """A chain with fewer than 1000 draws after burn-in gave a range step of 0."""
    _density_run(iteration=600, burnin=100)


def test_density_figure_draws_nothing_into_the_callers_axes():
    """Binning with plt.hist drew 10 100 bars into the axes that was current."""
    fig, ax = plt.subplots()
    _density_run()
    assert len(ax.patches) == 0


def test_legacy_figures_leave_the_global_font_size_alone():
    """plt.rcParams.update inside the figure functions changed every later figure."""
    before = plt.rcParams["font.size"]
    sm, vs, mf, nc, data, lik, freq, s = _chain(400)
    inv.plot_hist(sm, 100, mf, 1)
    inv.plot_hist2d(sm, 100, mf, 1)
    _run_summary(inv.plot_inversion, 1400, 100)
    assert plt.rcParams["font.size"] == before
