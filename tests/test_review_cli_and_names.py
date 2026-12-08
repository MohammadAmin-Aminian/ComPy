"""compy-invert: empty bins, output names and help; dotted stems of the literature MCMC."""

import json

import numpy as np
import pytest

from compy.inversion import cli, impedance, literature_mcmc
from compy.inversion.cli import read_compliance


def _stage_c_file(path, empty=None):
    """A stage C .npz of ComPy 1.3; the bin ``empty`` holds no window (NaN)."""
    freqs = np.linspace(0.004, 0.015, 12)
    eta = 1e-10 * (1 + 10 * freqs)
    if empty is not None:
        eta[empty] = np.nan
    cov_freqs = freqs[2:10]
    n = len(cov_freqs)
    cov_rel = np.diag(np.linspace(0.02, 0.05, n) ** 2) + 1e-4
    np.savez(path, freqs=freqs, compliance=eta, uncertainty=0.004 * eta,
             band=np.array([freqs[2], freqs[9]]), depth=3000.0, cov_freqs=cov_freqs,
             cov_rel=cov_rel, cov_usable=np.ones(n, bool))  # fmt: skip
    return freqs, cov_freqs, cov_rel


def test_empty_bin_of_a_stage_c_file_is_left_out(tmp_path, capsys):
    """A bin no window kept went to the inversion with a NaN compliance."""
    path = tmp_path / "STA_compliance_compy.npz"
    freqs, cov_freqs, cov_rel = _stage_c_file(path, empty=4)
    f, eta, cov, depth, source = read_compliance(path)
    keep = cov_freqs != freqs[4]
    assert source == "bootstrap of the windows"
    assert np.isfinite(eta).all()
    np.testing.assert_array_equal(f, cov_freqs[keep])
    np.testing.assert_array_equal(cov, cov_rel[np.ix_(keep, keep)])
    assert "1 bins that no window kept are left out" in capsys.readouterr().out


def _stub_inversion(monkeypatch):
    """Replace CRUST1.0, the sampler and the figure; record what is written."""
    import compy.plotting.auto as plotting

    written = {}

    class Result:
        def save(self, stem):
            written["stem"] = stem

        def quality(self):
            return dict(
                label="good", chi2=1.0, n_data=8, max_rhat=1.0, gain=1.0, reasons=[]
            )

        def profile(self):
            return dict(z=np.array([0.0]), resolved=np.array([False]))

    monkeypatch.setattr(cli.dram, "crust1_column", lambda lat, lon, folder: None)
    monkeypatch.setattr(cli.auto, "model_from_crust1", lambda column, **kw: None)

    def invert(data, model, **kw):
        written["data"] = data
        return Result()

    monkeypatch.setattr(cli.auto, "invert", invert)
    monkeypatch.setattr(
        plotting, "station_figure", lambda result, path: written.update(figure=path)
    )
    return written


def test_compy_invert_drops_an_empty_bin(tmp_path, monkeypatch, capsys):
    """compy-invert passed the NaN compliance of an empty bin to the inversion."""
    path = tmp_path / "STA_compliance_compy.npz"
    freqs, cov_freqs, _ = _stage_c_file(path, empty=5)
    written = _stub_inversion(monkeypatch)
    argv = [
        str(path),
        "--lat",
        "0",
        "--lon",
        "0",
        "--crust1",
        str(tmp_path),
        "--no-figure",
    ]
    assert cli.main(argv) == 0
    data = written["data"]
    assert np.isfinite(data.eta).all()
    np.testing.assert_array_equal(data.freqs, cov_freqs[cov_freqs != freqs[5]])
    assert "1 bins that no window kept are left out" in capsys.readouterr().out


def test_empty_bin_is_left_out_with_the_default_covariance(tmp_path):
    """With a band beyond the measured covariance, the empty bin kept its NaN."""
    path = tmp_path / "STA_compliance_compy.npz"
    freqs, _, _ = _stage_c_file(path, empty=1)
    with pytest.warns(UserWarning, match="default_covariance"):
        f, eta, cov, _, source = read_compliance(path, band=(freqs[0], freqs[6]))
    assert source == "default structure from uncertainties"
    np.testing.assert_array_equal(f, np.delete(freqs[:7], 1))
    assert np.isfinite(eta).all() and np.isfinite(cov).all()


def test_figure_keeps_a_dotted_station_name(tmp_path, monkeypatch):
    """The figure of XE.CC05_compliance_compy.npz was written as XE.png."""
    path = tmp_path / "XE.CC05_compliance_compy.npz"
    _stage_c_file(path)
    written = _stub_inversion(monkeypatch)
    argv = [str(path), "--lat", "0", "--lon", "0", "--crust1", str(tmp_path)]
    assert cli.main(argv) == 0
    assert written["stem"].name == "XE.CC05_auto"
    assert written["figure"] == tmp_path / "XE.CC05_auto.png"


def test_help_names_the_default_output_stem(capsys):
    """The help promised <input>_auto, but the stem is <station>_auto."""
    with pytest.raises(SystemExit):
        cli.main(["--help"])
    text = " ".join(capsys.readouterr().out.split())
    assert "<station>_auto" in text and "<input>_auto" not in text


def test_literature_result_keeps_a_dotted_stem(tmp_path):
    """save('site.v1') wrote site.npz and site.json, so 'site.v2' overwrote them."""
    model = literature_mcmc.Zheng2024Model(7000.0)
    freqs = np.array([0.0073, 0.01, 0.015])
    theta = model.initial(np.random.default_rng(0))
    while not model.is_valid(theta):
        theta = model.initial(np.random.default_rng(1))
    eta = impedance.ImpedanceForward(4000.0, freqs)(*model.layers(theta))
    result = literature_mcmc.sample_literature_model(
        model, 4000.0, freqs, eta, 0.05 * eta,
        n_chains=2, n_iter=200, n_burn=100, thin=10, seed=3, processes=1,
    )  # fmt: skip
    result.save(tmp_path / "site.v1")
    result.save(tmp_path / "site.v2")
    result.save(tmp_path / "plain.npz")
    names = sorted(p.name for p in tmp_path.iterdir())
    assert names == ["plain.json", "plain.npz", "site.v1.json", "site.v1.npz",
                     "site.v2.json", "site.v2.npz"]  # fmt: skip
    with np.load(tmp_path / "site.v1.npz") as d:
        np.testing.assert_array_equal(d["eta"], eta)
    assert "max_rhat" in json.loads((tmp_path / "site.v1.json").read_text())


def test_layer_model_import_error_names_a_real_install(tmp_path, monkeypatch):
    """The message asked for an extra '.[dispersion]' that ComPy does not define."""
    import sys

    from compy_pressure.rayleigh_dispersion import LAYER_COLUMNS, dispersion_from_layers

    path = tmp_path / "layers.csv"
    np.savetxt(path, [[1, 6, 3, 2.7], [0, 6, 3, 2.7]], delimiter=",", header=LAYER_COLUMNS,
               comments="")  # fmt: skip
    monkeypatch.setitem(sys.modules, "disba", None)
    with pytest.raises(ImportError, match="disba, a required dependency") as err:
        dispersion_from_layers(path, (0.04, 0.1))
    assert "[dispersion]" not in str(err.value)
