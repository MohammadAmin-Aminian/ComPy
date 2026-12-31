"""Data folder docs/independent_spectra_2026-12: tables and files agree, and the scripts find the shipped limits."""

import runpy
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
FOLDER = ROOT / "docs" / "independent_spectra_2026-12"
TEXT = {"dtype": {"net": str, "sta": str, "year": str}, "keep_default_na": False}
pytestmark = pytest.mark.skipif(not FOLDER.exists(), reason="needs the repository")


def test_every_station_has_its_curve_and_heat_map():
    stations = pd.read_csv(FOLDER / "earthscope.csv", **TEXT)
    assert len(stations) == 244
    assert (stations.use == "yes").sum() == 197
    end = pd.to_datetime(stations.end, errors="coerce").fillna(pd.Timestamp("2026-12-01"))  # fmt: skip
    days = (end - pd.to_datetime(stations.start)).dt.days
    pooled = (stations.use == "yes") & (stations.depth > 1000) & (days >= 60)
    assert pooled.sum() == 90
    for name, complete in zip(stations.file, pooled):
        curve = pd.read_csv(FOLDER / "digitized" / f"{name}.csv", keep_default_na=False)
        assert set(curve.statistic) == {"p05", "median", "p95"}
        with np.load(FOLDER / "grids" / f"{name}.npz") as z:
            assert z["prob"].shape == (len(z["db"]), len(z["period"]))
            total = z["prob"].sum(0)
            assert (total < 101).all()
            assert (
                not complete or (total > 99).all()
            )  # windows outside -100 to 120 dB are not counted


def test_column_in_archive_follows_the_shipped_holdings():
    status = runpy.run_path(str(FOLDER / "scripts" / "held_check.py"))["status"]
    held = pd.read_csv(
        ROOT / "compy_pressure/reference_data/archive_holdings_2026-12.csv",
        dtype={"net": str, "sta": str},
        keep_default_na=False,
        na_values=[""],
    )
    stations = pd.read_csv(FOLDER / "earthscope.csv", **TEXT)
    assert [status(r, held) for r in stations.itertuples()] == list(stations.in_archive)
    assert stations.in_archive.value_counts().to_dict() == {"no": 207, "yes": 22, "network": 15}  # fmt: skip


def test_models_are_the_shipped_limits_unless_a_file_is_named(tmp_path, monkeypatch):
    from compy_pressure.atlas.depth_limits_formulas import pressure_noise_limits

    path = str(FOLDER / "scripts" / "models.py")
    monkeypatch.delenv("PRESSURE_MODELS", raising=False)
    models = runpy.run_path(path)
    periods = np.array([1.0, 5.0, 25.0, 140.0])
    assert np.allclose(models["line"](models["DEEP_LO"], periods), pressure_noise_limits(periods, kind="low", set="deep"))  # fmt: skip
    other = tmp_path / "models_private.py"
    other.write_text(
        "DEEP_LO = DEEP_HI = SHAL_LO = SHAL_HI = [(1, 2, 3, 4)]\n"
        "line = lambda table, t: 'line'\nanydepth = lambda t, h, w: 'depth'\n"
    )
    monkeypatch.setenv("PRESSURE_MODELS", str(other))
    models = runpy.run_path(path)
    assert models["DEEP_LO"] == [(1, 2, 3, 4)] and models["anydepth"](1, 2, "lo") == "depth"  # fmt: skip
