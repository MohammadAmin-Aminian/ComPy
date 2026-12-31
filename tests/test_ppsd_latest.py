"""The common PPSD grid of docs/ppsd_latest: no level is moved, no station is lost."""

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

FOLDER = Path(__file__).parents[1] / "docs" / "ppsd_latest"


@pytest.fixture(scope="module")
def collect():
    spec = importlib.util.spec_from_file_location(
        "p01_collect", FOLDER / "p01_collect.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_half_db_centres_keep_the_mean_and_leave_no_stripes(collect):
    centres = np.arange(-20.5, 20.5)
    out = collect.on_grid(np.array([8.0]), centres, np.ones((len(centres), 1)))
    j = int(np.argmin(np.abs(collect.PERIOD - 8.0)))
    column = out[:, j]
    assert column.sum() == pytest.approx(1)
    assert (column * collect.LEVEL).sum() == pytest.approx(centres.mean(), abs=1e-4)
    inner = column[(collect.LEVEL > -20) & (collect.LEVEL < 19)]
    assert np.ptp(inner) < 1e-6
    assert np.isnan(out[:, j + 3]).all()


def test_levels_under_the_grid_stay_counted(collect):
    db = np.r_[np.full(30, -500.0), np.full(70, 10.0)][:, None]
    out = collect.of_levels(np.array([8.0]), db)
    j = int(np.argmin(np.abs(collect.PERIOD - 8.0)))
    assert out[:, j].sum() == pytest.approx(0.7)
    assert collect.LEVEL[np.argmax(out[:, j])] == 10


def test_stored_histograms_match_the_stations():
    t = pd.read_csv(FOLDER / "stations.csv")
    with np.load(FOLDER / "histograms.npz") as z:
        assert list(z["id"]) == list(t.id[t.ppsd])
        share = np.where(z["share"] == 65535, 0, z["share"] / 1e4)
    assert not t.id.duplicated().any()
    assert share.sum(axis=1).max() < 1.02
    assert (t.type == "Wave buoy").sum() == 293
    assert t.depth_m[t.ppsd].notna().all()
