import inspect
import warnings

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pytest
from matplotlib.backend_bases import MouseEvent
from obspy import Stream, Trace

from compy.plotting import spectra

FS = 1.0


def _stream(z, p=None, h1=None, h2=None, fs=FS):
    """Stream ordered BDH, BH1, BH2, BHZ like a sorted OBS record."""
    n = len(z)
    rng = np.random.default_rng(99)
    chans = {
        "BDH": p if p is not None else rng.standard_normal(n),
        "BH1": h1 if h1 is not None else rng.standard_normal(n),
        "BH2": h2 if h2 is not None else rng.standard_normal(n),
        "BHZ": z,
    }
    header = {"network": "XX", "station": "TEST", "sampling_rate": fs}
    return Stream(
        [
            Trace(np.asarray(d, float), header=dict(header, channel=c))
            for c, d in chans.items()
        ]
    )


def _image_value(ax, im, x, y):
    """Value that the rendered image shows at data point (x, y)."""
    px, py = ax.transData.transform((x, y))
    event = MouseEvent("motion_notify_event", ax.figure.canvas, px, py)
    return float(im.get_cursor_data(event))


def _draw_small(fig):
    """Render once at low resolution so the layout is final and fast."""
    fig.set_dpi(20)
    fig.canvas.draw()


@pytest.fixture(autouse=True)
def _close_figures():
    plt.close("all")
    yield
    plt.close("all")


def test_psd_window_images_put_first_window_at_zero_hours():
    """The PSD-versus-time images drew window 0 at the top, labelled nd*tw hours."""
    rng = np.random.default_rng(0)
    nd, ws = 6, 3600
    z = rng.standard_normal(nd * ws)
    p = rng.standard_normal(nd * ws)
    z[:ws] *= 100
    p[:ws] *= 100
    spectra.plot_psd_windows(_stream(z, p), tw=1, nseg=2**11)
    fig = plt.gcf()
    _draw_small(fig)
    images = [(ax, im) for ax in fig.axes for im in ax.get_images()]
    assert len(images) == 2
    for ax, im in images:
        early = _image_value(ax, im, 0.1, 0.5)
        late = _image_value(ax, im, 0.1, nd - 0.5)
        assert early > late + 20


def test_coherence_window_image_puts_first_window_at_zero_hours():
    """The coherence-versus-time image drew window 0 at the top, labelled nd*tw hours."""
    rng = np.random.default_rng(1)
    nd, ws = 6, 4500  # one hour at 1.25 Hz
    zc = rng.standard_normal(nd * ws)
    pc = rng.standard_normal(nd * ws)
    pc[:ws] = zc[:ws]  # only window 0 is coherent
    spectra.plot_coherence_windows(_stream(zc, pc, fs=1.25 * FS), tw=1, nseg=2**10)
    fig = plt.gcf()
    _draw_small(fig)
    ax = fig.axes[0]
    im = ax.get_images()[0]
    probes = np.linspace(0.02, 0.09, 15)
    early = np.mean([_image_value(ax, im, x, 0.5) for x in probes])
    late = np.mean([_image_value(ax, im, x, nd - 0.5) for x in probes])
    assert early > 0.9
    assert late < 0.5


def test_psd_windows_levels_match_white_noise_psd():
    """The vertical PSD carried an extra Hann taper and sat about 4 dB below the pressure PSD."""
    rng = np.random.default_rng(2)
    n = 24 * 3600
    z = rng.standard_normal(n)
    p = rng.standard_normal(n)
    spectra.plot_psd_windows(_stream(z, p), tw=6, nseg=2**11)
    fig = plt.figure(plt.get_fignums()[0])
    truth = 10 * np.log10(2.0 / FS)  # one-sided PSD of unit-variance white noise
    z_lines = fig.axes[0].lines[:4]
    p_lines = fig.axes[1].lines[:4]
    f = z_lines[0].get_xdata()
    keep = f > 0.01
    z_db = [
        ln.get_ydata()[keep] - 10 * np.log10((2 * np.pi * f[keep]) ** 4)
        for ln in z_lines
    ]
    p_db = [ln.get_ydata()[keep] for ln in p_lines]
    assert np.median(z_db) == pytest.approx(truth, abs=0.5)
    assert np.median(p_db) == pytest.approx(truth, abs=0.5)


def test_coherogram_band_levels_are_untapered():
    """The band levels compared with the -170 dB and 25 dB gates were about 4 dB low."""
    rng = np.random.default_rng(3)
    n = 48 * 3600
    sigma_p, sigma_z = 15.83, 1e-4  # pressure near 27 dB re 1 Pa^2/Hz
    z = sigma_z * rng.standard_normal(n)
    p = sigma_p * rng.standard_normal(n)
    nseg = 2**10
    spectra.plot_coherogram(_stream(z, p), nseg=nseg, tw=1)
    fig = plt.figure(plt.get_fignums()[-1])
    p_band = fig.axes[0].lines[0].get_xdata()
    z_band = fig.axes[1].lines[0].get_xdata()
    assert len(p_band) == 48
    f = np.fft.rfftfreq(nseg, 1 / FS)
    f1, f2 = np.argmin(np.abs(f - 0.007)), np.argmin(np.abs(f - 0.018))
    p_truth = 10 * np.log10(2 * sigma_p**2 / FS)
    z_truth = 10 * np.log10(
        2 * sigma_z**2 / FS * np.median((2 * np.pi * f[f1:f2]) ** 4)
    )
    assert np.median(p_band) == pytest.approx(p_truth, abs=1.0)
    assert np.median(z_band) == pytest.approx(z_truth, abs=1.0)


def test_coherence_figures_say_squared_coherence():
    """Panels showed scipy's squared coherence but were labelled plain coherence."""
    rng = np.random.default_rng(4)
    n = 12 * 4500
    gamma = 0.92  # amplitude coherence of P with Z
    z = rng.standard_normal(n)
    p = z + np.sqrt(1 / gamma**2 - 1) * rng.standard_normal(n)
    st = _stream(z, p, fs=1.25 * FS)
    spectra.plot_coherence_windows(st, tw=1, nseg=2**10)
    curve_fig = plt.figure(plt.get_fignums()[0])
    ax = curve_fig.axes[0]
    assert "squared" in ax.get_ylabel().lower()
    f = ax.lines[0].get_xdata()
    band = (f > 0.007) & (f < 0.015)
    mean_line = [ln for ln in ax.lines if ln.get_label() == "Mean"][0]
    assert np.mean(mean_line.get_ydata()[band]) == pytest.approx(gamma**2, abs=0.05)
    image_fig = plt.gcf()
    assert "squared" in image_fig.axes[-1].get_ylabel().lower()  # colour bar

    plt.close("all")
    spectra.plot_coherogram(st, nseg=2**10, tw=1)
    labels = [
        text.lower()
        for num in plt.get_fignums()
        for a in plt.figure(num).axes
        for text in (a.get_xlabel(), a.get_ylabel())
    ]
    assert not any(t.strip() in ("coherence", "coherency") for t in labels)
    assert sum("squared coherence" in t for t in labels) >= 2


def _stage_streams(hours, sigma=2e-5, seed=5):
    rng = np.random.default_rng(seed)
    n = int(hours * 3600 * FS)
    return [_stream(sigma * rng.standard_normal(n)) for _ in range(4)]


def _stage_of(label):
    label = label.lower()
    return ("glitch" in label, "rotat" in label or "tilt" in label, "event" in label)


def test_processing_stage_labels_follow_pipeline_order():
    """The three stage figures gave st1 and st2 different, contradictory processing names."""
    deglitched = (True, False, False)
    rotated_events = (False, True, True)
    st, st1, st2, st3 = _stage_streams(60)

    spectra.plot_coherogram_processing_stages(st, st1, st2, st3, nseg=2**10, tw=1)
    titles = [a.get_title() for a in plt.gcf().axes if a.get_title()]
    assert _stage_of(titles[1]) == deglitched
    assert _stage_of(titles[2]) == rotated_events
    doc = spectra.plot_coherogram_processing_stages.__doc__
    assert doc.index("deglitched") < doc.index("tilt-rotated")

    plt.close("all")
    spectra.plot_psd_windows_processing_stages(st, st1, st2, st3, tw=1)
    summary = plt.gcf().axes[4]  # panel e), one median per stage
    labels = [ln.get_label() for ln in summary.lines[:4]]
    assert _stage_of(labels[1]) == deglitched
    assert _stage_of(labels[2]) == rotated_events

    plt.close("all")
    spectra.plot_psd_processing_stages(st, st1, st2, st3, nseg=2**11)
    lines = plt.gcf().axes[0].lines
    assert _stage_of(lines[1].get_label()) == deglitched
    assert _stage_of(lines[2].get_label()) == rotated_events


def test_psd_windows_stages_report_dropped_windows_and_short_records():
    """Windows were dropped without a count, and fewer than 51 windows raised IndexError."""
    st, st1, st2, st3 = _stage_streams(60, seed=6)
    for s in (st1, st2, st3):
        s.select(component="Z")[0].data[2 * 3600 : 3 * 3600] *= 1e3  # one loud window
    with pytest.warns(UserWarning, match="st1 59, st2 59, st3 59 of 60"):
        spectra.plot_psd_windows_processing_stages(st, st1, st2, st3, tw=1)
    doc = spectra.plot_psd_windows_processing_stages.__doc__
    assert "0.048" in doc and "treshhold_low" in doc

    plt.close("all")
    short = _stage_streams(8, seed=7)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        spectra.plot_psd_windows_processing_stages(*short, tw=1)
    assert not any("windows kept" in str(w.message) for w in caught)
    assert len(plt.gcf().axes[0].lines) > 8


def _plot_axes(fig):
    return [a for a in fig.axes if a.get_label() != "<colorbar>"]


def test_spectrogram_labels_and_layout():
    """The pressure panel was titled BHZ, time and PSD axes were labelled frequency, axes overlapped."""
    rng = np.random.default_rng(8)
    n = 2 * 24 * 3600
    st = _stream(rng.standard_normal(n), fs=1.25 * FS)
    spectra.plot_spectrogram(st, nseg=2**10)
    figs = [plt.figure(num) for num in plt.get_fignums()]
    first, second = [fig for fig in figs if fig.axes]
    assert [a.get_title() for a in _plot_axes(first)] == ["BH1", "BH2", "BHZ", "BDH"]
    cbars = [a for a in first.axes if a.get_label() == "<colorbar>"]
    assert all(c.get_ylabel() for c in cbars)
    axes = _plot_axes(second)
    assert len(axes) == 4
    for a in axes:
        assert "frequency" not in a.get_ylabel().lower()
    assert "time" in axes[0].get_ylabel().lower()
    assert "psd" in axes[2].get_ylabel().lower()
    boxes = [a.get_position() for a in axes]
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            w = min(boxes[i].x1, boxes[j].x1) - max(boxes[i].x0, boxes[j].x0)
            h = min(boxes[i].y1, boxes[j].y1) - max(boxes[i].y0, boxes[j].y0)
            assert min(w, h) <= 0
    assert len(figs) == 2  # no stray empty figure


def test_transfer_function_is_labelled_pressure_over_vertical():
    """The plot showed P/Z without saying so and called legend() with no labelled lines."""
    rng = np.random.default_rng(9)
    fs = 1.25 * FS
    z = rng.standard_normal(int(24 * 3600 * fs))
    st = _stream(z, 0.5 * z, fs=fs)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        spectra.plot_transfer_function(st, nseg=2**12)
    assert not any("No artists with labels" in str(w.message) for w in caught)
    mag, phase = _plot_axes(plt.gcf())
    assert "P/Z" in mag.get_title() and "P/Z" in phase.get_title()
    assert "P/Z" in spectra.plot_transfer_function.__doc__
    f = mag.lines[0].get_xdata()
    band = (f > 0.003) & (f < 0.05)
    gain = 10 ** (np.median(mag.lines[0].get_ydata()[band]) / 20)
    assert gain == pytest.approx(0.5, rel=0.01)


def test_coherence_windows_default_and_short_window_message():
    """The docstring gave a 6 h default for tw=1, and a window shorter than nseg failed inside SciPy."""
    default = inspect.signature(spectra.plot_coherence_windows).parameters["tw"].default
    assert default == 1
    assert "default is 1 hour" in spectra.plot_coherence_windows.__doc__
    rng = np.random.default_rng(10)
    n = 12 * 3600
    st = _stream(rng.standard_normal(n), rng.standard_normal(n), fs=1.0)
    with pytest.raises(ValueError, match="nseg"):
        spectra.plot_coherence_windows(st)


def test_legacy_figures_leave_session_style_alone():
    """Colormap and font size of the whole session were changed by the legacy figures."""
    rng = np.random.default_rng(11)
    fs = 1.25 * FS
    n = int(24 * 3600 * fs)
    st = _stream(rng.standard_normal(n), rng.standard_normal(n), fs=fs)
    before = (plt.rcParams["image.cmap"], plt.rcParams["font.size"])
    plt.figure()
    user_image = plt.imshow(np.eye(3))  # becomes the current image
    user_cmap = user_image.get_cmap().name

    spectra.plot_spectrogram(st, nseg=2**10)
    assert user_image.get_cmap().name == user_cmap
    spectra.plot_coherence(st, nseg=2**10)
    coherence_fig = plt.gcf()
    spectra.plot_coherogram(st, nseg=2**10, tw=1)
    spectra.plot_coherogram_daily(st, nseg=2**10, data_indetvarl=1)
    spectra.plot_psd_windows(st, tw=6, nseg=2**11)

    assert (plt.rcParams["image.cmap"], plt.rcParams["font.size"]) == before
    assert user_image.get_cmap().name == user_cmap
    # The legacy figure itself keeps its large text.
    assert coherence_fig.axes[0].yaxis.label.get_fontsize() == 25
    images = [
        m
        for num in plt.get_fignums()
        for a in plt.figure(num).axes
        for m in a.collections
    ]
    assert any(m.get_cmap().name == "jet" for m in images)
    assert any(m.get_cmap().name == "viridis_r" for m in images)
