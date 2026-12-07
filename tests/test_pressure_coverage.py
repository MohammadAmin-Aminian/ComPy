"""Tests of compy_pressure.atlas.coverage: rejected windows, depth distribution, seafloor hypsometry."""

import numpy as np
import pandas as pd
import pytest

from compy_pressure.atlas import coverage as C


def _screened():
    return pd.DataFrame(
        {
            "seed_id": ["A.1", "A.2", "B.1"],
            "n_total": [100, 50, 200],
            "n_kept": [90, 50, 150],
            "n_clipped": [5, 0, 40],
            "n_dead": [5, 0, 0],
            "n_edge": [0, 0, 10],
            "n_day_screen": [0, 0, 0],
        }
    )


def test_rejected_windows_per_network():
    g = pd.DataFrame({"seed_id": ["A.1", "A.2", "B.1"], "net": ["A", "A", "B"]})
    t = C.rejected_windows_per_network(_screened(), g)
    assert list(t.index) == ["B", "A"]
    assert t.loc["A", "rejected"] == 10 and t.loc["A", "gauges"] == 2
    assert t.loc["B", "rejected_pct"] == pytest.approx(25.0)
    assert t.loc["B", "n_clipped"] == 40


def test_rejected_windows_needs_a_reason():
    s = _screened()
    s.loc[0, "n_dead"] = 0
    with pytest.raises(ValueError):
        C.rejected_windows_per_network(
            s, pd.DataFrame({"seed_id": ["A.1"], "net": ["A"]})
        )


def test_windows_used_and_lost():
    ch = pd.DataFrame(
        {
            "seed_id": ["A.1", "A.2", "B.1", "B.9", "B.0"],
            "net": ["A", "A", "B", "B", "B"],
            "in_atlas": [True, True, True, False, False],
        }
    )
    w = pd.DataFrame(
        {"seed_id": ["A.1", "A.2", "B.1", "B.9"], "n_total": [100, 50, 200, 80]}
    )
    t = C.windows_used_and_lost(ch, w, _screened())
    assert (
        t.loc["B", "used"] == 150
        and t.loc["B", "screened"] == 50
        and t.loc["B", "removed"] == 80
    )
    assert t.loc["B", "no_file"] == 1 and t.loc["A", "total"] == 150


def test_depth_distribution_and_summary():
    dep = np.array([100, 200, 300, 2600, 3000, 4500])
    sen = np.array(["APG", "APG", "DPG", "DPG", "hydrophone", "hydrophone"])
    d = C.depth_distribution(dep, sen)
    assert d.gauges.sum() == 6 and d.all_pct.sum() == pytest.approx(100)
    assert d.APG_pct.sum() == pytest.approx(100) and d.loc[0, "APG_gauges"] == 2
    s = C.depth_summary(dep, sen)
    assert (
        s.loc["all", "n"] == 6
        and s.loc["APG", "shallower_pct"] == 100
        and s.loc["hydrophone", "deeper_pct"] == 100
    )
    assert s.loc["all", "median_m"] == pytest.approx(1450)


def test_seafloor_hypsometry_synthetic():
    lat = np.linspace(-89.5, 89.5, 180)
    z = np.full((180, 360), -1000.0)
    z[:90] = -3000.0  # southern half deeper
    z[:, :90] = 500.0  # a quarter of the longitudes is land
    h = C.seafloor_hypsometry((z, lat), step=1, bin_m=500)
    assert h.percent_of_seafloor.sum() == pytest.approx(100)
    assert h.attrs["sea_share_of_earth_pct"] == pytest.approx(75, abs=0.1)
    assert C.seafloor_share(h, 500, 1500) == pytest.approx(50, abs=0.1)
    assert C.seafloor_share(h, 2500, 3500) == pytest.approx(50, abs=0.1)
    c = C.compare_with_seafloor([1000, 1200, 3100], h, [0, 2000, 11000])
    assert list(c.gauges) == [2, 1]
    assert c.gauges_over_world.iloc[0] == pytest.approx((200 / 3) / 50, rel=1e-3)


def test_seafloor_hypsometry_too_deep():
    lat = np.array([0.0, 1.0])
    z = np.array([[-12000.0, -100.0], [-100.0, -100.0]])
    with pytest.raises(ValueError):
        C.seafloor_hypsometry((z, lat), step=1, max_depth_m=11050)
