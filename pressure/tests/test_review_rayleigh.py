"""Rayleigh calibration: tilt projection check, resonance guard, figure title."""

import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.figure  # noqa: E402
import numpy as np  # noqa: E402
import pytest  # noqa: E402
from obspy import Stream, Trace  # noqa: E402
from scipy.spatial.transform import Rotation  # noqa: E402

from compy_pressure import rayleigh_calibration as ray  # noqa: E402
from compy_pressure import water_layer  # noqa: E402

DISPERSION = (
    Path(ray.__file__).parent / "reference_data/rr52_historical_rayleigh_dispersion.csv"
)


def _tilted_stream(angle_deg, azimuth_deg):
    rng = np.random.default_rng(882)
    earth = rng.normal(size=(3, 7200))
    earth[2] *= 0.002
    a, b = np.radians(angle_deg), np.radians(azimuth_deg)
    rotation = Rotation.from_rotvec([a * np.cos(b), a * np.sin(b), 0]).as_matrix()
    instrument = rotation @ earth
    stream = Stream(
        [
            Trace(
                instrument[i].copy(),
                header=dict(
                    network="XX",
                    station="TEST",
                    location="00",
                    channel=code,
                    sampling_rate=1,
                ),
            )
            for i, code in enumerate(["BH1", "BH2", "BHZ"])
        ]
    )
    return stream, instrument


def test_clean_rotator_accepts_oblique_tilt_below_the_ten_degree_limit():
    """A 9 degree tilt at azimuth 45 was refused as an invalid projection."""
    pytest.importorskip("tiskitpy")
    from tiskitpy import CleanRotator

    stream, instrument = _tilted_stream(9.0, 45.0)
    direction, angle, ratio, info = ray.clean_rotator_axis(stream)
    assert angle == pytest.approx(9.0, abs=0.1)
    assert ratio < 0.01
    direct = CleanRotator(
        stream,
        remove_eqs=False,
        save_eq_file=False,
        plot=False,
        verbose=False,
        filt_band=(0.001, 0.01),
        H_over_Z=1,
        N_E_comps=("1", "2"),
    )
    applied = direct.apply(stream, horiz_too=False, rot_limit=10, set_dtype=False)
    np.testing.assert_allclose(
        direction @ instrument,
        applied.select(component="Z")[0].data,
        rtol=1e-12,
        atol=1e-12,
    )


def test_clean_rotator_still_refuses_tilt_beyond_the_limit():
    """The 10 degree limit stays the only angle rule."""
    pytest.importorskip("tiskitpy")
    stream, _ = _tilted_stream(10.5, 45.0)
    with pytest.raises(ValueError) as error:
        ray.clean_rotator_axis(stream)
    assert "Invalid CleanRotator projection" not in str(error.value)


def test_gain_bias_warns_where_the_calibration_refuses_the_band():
    """gain_bias silently dropped bins and gave a bias where the calibration refuses."""
    dispersion = np.loadtxt(DISPERSION, delimiter=",", skiprows=1)
    f = np.arange(0.03, 0.0701, 0.0025)
    c = np.interp(f, dispersion[:, 0], dispersion[:, 1])
    with pytest.raises(ValueError, match="resonance"):
        ray.water_ratio(f, c, 5300, 1028, 1500)
    with pytest.warns(UserWarning, match="no gain"):
        deep = water_layer.gain_bias(f, c, 5300, true_sound_speed=1515.0)
    keep = water_layer.usable(f, c, 5300)
    assert not keep.all()
    expected = water_layer.fit_gain(
        water_layer.ratio(f[keep], c[keep], 5300, sound_speed=1515.0),
        water_layer.ratio(f[keep], c[keep], 5300),
    )
    assert deep == pytest.approx(expected, rel=1e-12)  # value itself unchanged
    ray.water_ratio(f, c, 4000, 1028, 1500)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert water_layer.gain_bias(f, c, 4000, true_sound_speed=1515.0) > 1.0


def test_paper_figure_title_shows_the_station_gain(tmp_path, monkeypatch):
    """The title showed the median-ratio fit, not the station gain of the results."""
    dispersion = np.loadtxt(DISPERSION, delimiter=",", skiprows=1)
    depth, density, sound, band = 3000.0, 1028.0, 1500.0, [0.02, 0.06]
    f = np.arange(0.015, 0.0995, 0.0025)
    theory = ray.water_ratio(
        f, np.interp(f, dispersion[:, 0], dispersion[:, 1]), depth, density, sound
    )
    inband = (f >= band[0]) & (f <= band[1])
    events = []
    for i, (gain, tilt) in enumerate([(0.66, 0.10), (0.70, -0.10), (0.68, 0.25)]):
        observed = theory / gain * (1 + tilt * (f - 0.04) / 0.04)
        path = tmp_path / f"ev{i}_spectra.npz"
        np.savez(
            path,
            paper_frequency_hz=f,
            paper_coherence_squared=np.full_like(f, 0.99),
            paper_psd_ratio_pa=observed,
        )
        fit, _, _ = ray.fit_multiplier(observed[inband], theory[inband])
        events.append(
            dict(
                id=f"ev{i}",
                status="candidate",
                files=dict(spectra=str(path)),
                pressure_multiplier=fit["pressure_multiplier"],
            )
        )
    station_gain = float(np.median([e["pressure_multiplier"] for e in events]))
    summary = dict(
        station="XX.TEST",
        events=events,
        files={},
        settings=dict(
            depth_m=depth,
            density_kg_m3=density,
            band_hz=band,
            coherence_squared_threshold=0.95,
            sound_speed_m_s=sound,
            pressure_sign=-1,
            tilt_method="none",
        ),
        median_pressure_multiplier=station_gain,
    )
    titles = []
    original = matplotlib.figure.Figure.savefig

    def spy(self, *args, **kwargs):
        titles.extend(ax.get_title() for ax in self.axes)
        return original(self, *args, **kwargs)

    monkeypatch.setattr(matplotlib.figure.Figure, "savefig", spy)
    ray.plot_paper_comparison(summary, dispersion, tmp_path / "figure.png")
    median_ratio_gain = summary["paper_comparison"]["candidate_pressure_multiplier"]
    assert f"{median_ratio_gain:.2f}" != f"{station_gain:.2f}"
    assert titles[1] == f"Spectral Ratio [Gain factor of TEST is {station_gain:.2f}]"
