"""Tests of compy_pressure.atlas.coverage: rejected windows, depth distribution, seafloor hypsometry."""

import sys
import types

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


# Bad input is refused or reported, not lost; expected values below are worked by hand.


def _channels():
    return pd.DataFrame(
        {
            "seed_id": ["A.1", "A.2", "B.1", "B.9", "B.0"],
            "net": ["A", "A", "B", "B", "B"],
            "in_atlas": [True, True, True, False, False],
        }
    )


def _windows():
    return pd.DataFrame(
        {"seed_id": ["A.1", "A.2", "B.1", "B.9"], "n_total": [100, 50, 200, 80]}
    )


def test_windows_used_and_lost_channels_used_channels_total_and_order():
    t = C.windows_used_and_lost(_channels(), _windows(), _screened())
    assert list(t.index) == ["B", "A"]
    assert list(t.channels) == [3, 2] and list(t.used_channels) == [1, 2]
    assert list(t.total) == [150 + 50 + 80, 150]


def test_windows_used_and_lost_refuses_used_channel_missing_from_screened():
    s = _screened().iloc[[0, 2]]  # A.2 is used but has no screened row
    with pytest.raises(ValueError, match="A.2"):
        C.windows_used_and_lost(_channels(), _windows(), s)


def test_windows_used_and_lost_refuses_used_channel_missing_from_windows():
    w = _windows().iloc[[0, 2, 3]]  # A.2 is used but has no windows row
    with pytest.raises(ValueError, match="A.2"):
        C.windows_used_and_lost(_channels(), w, _screened())


@pytest.mark.parametrize("value", [np.nan, None])
def test_windows_used_and_lost_refuses_used_column_with_missing_values(value):
    ch = _channels().astype({"in_atlas": object})
    ch.loc[1, "in_atlas"] = value
    with pytest.raises(ValueError, match="in_atlas"):
        C.windows_used_and_lost(ch, _windows(), _screened())


def test_windows_used_and_lost_refuses_used_column_that_is_not_boolean():
    ch = _channels()
    ch["in_atlas"] = [1, 1, 1, 0, 0]
    with pytest.raises(ValueError, match="in_atlas"):
        C.windows_used_and_lost(ch, _windows(), _screened())


def test_windows_used_and_lost_refuses_missing_network():
    ch = _channels()
    ch.loc[3, "net"] = np.nan
    with pytest.raises(ValueError, match="B.9"):
        C.windows_used_and_lost(ch, _windows(), _screened())


@pytest.mark.parametrize("table", ["channels", "windows", "screened"])
def test_windows_used_and_lost_refuses_repeated_seed_id(table):
    t = {"channels": _channels(), "windows": _windows(), "screened": _screened()}
    t[table] = pd.concat([t[table], t[table].iloc[[0]]], ignore_index=True)
    with pytest.raises(ValueError, match=f"repeated in {table}"):
        C.windows_used_and_lost(t["channels"], t["windows"], t["screened"])


def test_rejected_windows_refuses_gauge_missing_from_screened():
    g = pd.DataFrame({"seed_id": ["A.1", "A.3"], "net": ["A", "A"]})
    with pytest.raises(ValueError, match="A.3"):
        C.rejected_windows_per_network(_screened(), g)


def test_rejected_windows_refuses_missing_network():
    g = pd.DataFrame({"seed_id": ["A.1", "B.1"], "net": ["A", None]})
    with pytest.raises(ValueError, match="B.1"):
        C.rejected_windows_per_network(_screened(), g)


@pytest.mark.parametrize("table", ["screened", "gauges"])
def test_rejected_windows_refuses_repeated_seed_id(table):
    t = {
        "screened": _screened(),
        "gauges": pd.DataFrame({"seed_id": ["A.1", "B.1"], "net": ["A", "B"]}),
    }
    t[table] = pd.concat([t[table], t[table].iloc[[0]]], ignore_index=True)
    with pytest.raises(ValueError, match=f"repeated in {table}"):
        C.rejected_windows_per_network(t["screened"], t["gauges"])


def test_rejected_windows_counts_windows_without_a_level():
    s = pd.DataFrame(
        {
            "seed_id": ["A.1"],
            "n_total": [100],
            "n_kept": [90],
            "n_no_level": [4],
            "n_clipped": [6],
            "n_dead": [0],
            "n_edge": [0],
            "n_day_screen": [0],
        }
    )
    t = C.rejected_windows_per_network(
        s, pd.DataFrame({"seed_id": ["A.1"], "net": ["A"]})
    )
    assert t.loc["A", "rejected"] == 10 and t.loc["A", "n_no_level"] == 4
    assert list(C.REASONS)[0] == "n_no_level"


def test_rejected_windows_refuses_more_reasons_than_rejected_windows():
    s = _screened()
    s.loc[0, "n_edge"] = 6  # 16 reasons for 10 rejected windows
    with pytest.raises(ValueError, match="do not add up"):
        C.rejected_windows_per_network(
            s, pd.DataFrame({"seed_id": ["A.1"], "net": ["A"]})
        )


def test_depth_distribution_default_class_width_and_percentage_base():
    d = C.depth_distribution([100, 300, 600], ["A", "B", "B"])
    assert list(d.depth_from_m) == [0, 250, 500] and list(d.depth_to_m) == [
        250,
        500,
        750,
    ]
    assert list(d.all_pct) == pytest.approx([100 / 3] * 3)
    assert list(d.B_gauges) == [0, 1, 1] and list(d.B_pct) == [0, 50, 50]


def test_depth_distribution_warns_for_gauges_in_no_class():
    with pytest.warns(UserWarning, match="2 gauge"):
        d = C.depth_distribution([100, 600, np.nan, 1200], edges=[0, 500, 1000])
    assert list(d.gauges) == [1, 1] and list(d.all_pct) == [25, 25]


def test_depth_distribution_last_class_closed_on_the_right():
    d = C.depth_distribution([100, 3000])
    assert d.depth_to_m.iloc[-1] == 3000 and d.gauges.iloc[-1] == 1


def test_depth_distribution_default_edges_ignore_an_infinite_depth():
    with pytest.warns(UserWarning, match="1 gauge"):
        d = C.depth_distribution([100, np.inf])
    assert list(d.depth_from_m) == [0] and list(d.depth_to_m) == [250]
    assert list(d.all_pct) == [50]


def test_depth_distribution_needs_a_finite_depth():
    with pytest.raises(ValueError, match="finite depth"):
        C.depth_distribution([np.nan, np.nan])


def test_depth_distribution_missing_type_is_unknown():
    d = C.depth_distribution([100, 3000], ["APG", np.nan])
    assert d.unknown_gauges.sum() == 1 and d.unknown_pct.sum() == 100


def test_depth_summary_limits_shares_and_quartiles():
    s = C.depth_summary([349, 350, 2000, 2001]).loc["all"]
    assert s.n == 4 and s.shallower_pct == 25 and s.deeper_pct == 50
    assert (s.q25_m, s.median_m, s.q75_m) == pytest.approx((349.75, 1175, 2000.25))


def test_depth_summary_leaves_out_depths_that_are_not_finite():
    with pytest.warns(UserWarning, match="1 gauge"):
        s = C.depth_summary([100, 200, np.nan, 3000]).loc["all"]
    assert s.n == 3 and s.median_m == 200
    assert s.shallower_pct == pytest.approx(200 / 3) and s.deeper_pct == pytest.approx(
        100 / 3
    )


def test_depth_summary_missing_type_is_unknown():
    s = C.depth_summary([100, 3000], ["APG", np.nan])
    assert s.loc["unknown", "n"] == 1 and s.loc["unknown", "median_m"] == 3000


def test_seafloor_hypsometry_weights_rows_by_cos_latitude():
    lat = np.array([0.0, 60.0])  # weights 1 and 0.5
    z = np.array([[-1000.0, -1000.0, 500.0, 500.0], [-3000.0] * 4])
    h = C.seafloor_hypsometry((z, lat), step=1, bin_m=500)
    assert h.attrs["sea_share_of_earth_pct"] == pytest.approx(100 * 4 / 6)
    assert C.seafloor_share(h, 0, 2000) == pytest.approx(50)


def test_seafloor_hypsometry_reads_every_step_th_row_and_column():
    lat = np.array([0.0, 0.0, 0.0, 60.0])
    z = np.array(
        [
            [-5000.0] * 4,
            [-1000.0, 100.0, -1000.0, 100.0],
            [-5000.0] * 4,
            [100.0, -2000.0, 100.0, -2000.0],
        ]
    )
    # step 2 reads rows 1, 3 and columns 1, 3: land with weight 2, sea at 2000 m with weight 1
    h = C.seafloor_hypsometry((z, lat), step=2)
    assert h.attrs["sea_share_of_earth_pct"] == pytest.approx(100 / 3)
    assert C.seafloor_share(h, 2000, 2050) == pytest.approx(100)


def test_seafloor_hypsometry_sea_level_is_not_seafloor():
    h = C.seafloor_hypsometry((np.array([[0.0, 0.0, -100.0, -100.0]]), [0.0]), step=1)
    assert h.attrs["sea_share_of_earth_pct"] == pytest.approx(50)


def test_seafloor_hypsometry_refuses_cells_that_are_not_finite():
    z = np.array([[-4000.0, np.nan, np.nan, np.nan]])
    with pytest.raises(ValueError, match="not finite"):
        C.seafloor_hypsometry((z, [0.0]), step=1)


def test_seafloor_hypsometry_refuses_masked_cells_of_a_file(monkeypatch, tmp_path):
    class Grid:
        def __init__(self, path):
            z = np.ma.masked_array([[-4000.0, 0.0]], mask=[[False, True]])
            self.v = {"elevation": z, "lat": np.array([0.0])}

        def __enter__(self):
            return self.v

        def __exit__(self, *a):
            return False

    monkeypatch.setitem(sys.modules, "netCDF4", types.SimpleNamespace(Dataset=Grid))
    with pytest.raises(ValueError, match="not finite"):
        C.seafloor_hypsometry(tmp_path / "grid.nc", step=1)


def test_seafloor_hypsometry_without_netcdf4_says_what_to_pass(monkeypatch, tmp_path):
    monkeypatch.setitem(sys.modules, "netCDF4", None)
    with pytest.raises(ImportError, match=r"netCDF4.*\(elevation, latitude\) pair"):
        C.seafloor_hypsometry(tmp_path / "grid.nc")


def _hyp(percent, width=1000.0):
    e = width * np.arange(len(percent) + 1)
    return pd.DataFrame(
        {"depth_from_m": e[:-1], "depth_to_m": e[1:], "percent_of_seafloor": percent}
    )


def test_seafloor_median_m_inside_a_class():
    assert C.seafloor_median_m(_hyp([20.0, 60.0, 20.0])) == pytest.approx(1500)


def test_seafloor_median_m_flat_at_half_takes_the_first_depth():
    assert C.seafloor_median_m(_hyp([50.0, 0.0, 0.0, 50.0])) == pytest.approx(1000)


def test_seafloor_median_m_from_a_small_grid():
    # a quarter of the area above 3000 m, half in 3000-4000 m: 50 % is reached half way
    z = np.array([[-1000.0, -3000.0, -3000.0, -5000.0]])
    h = C.seafloor_hypsometry((z, [0.0]), step=1, bin_m=1000, max_depth_m=6000)
    assert C.seafloor_median_m(h) == pytest.approx(3500)


def test_compare_with_seafloor_edge_goes_to_the_class_above():
    c = C.compare_with_seafloor(
        [1999, 2000], _hyp([50.0, 50.0], 2000.0), [0, 2000, 4000]
    )
    assert list(c.gauges) == [1, 1]


def test_compare_with_seafloor_warns_for_gauges_in_no_class():
    with pytest.warns(UserWarning, match="2 gauge"):
        c = C.compare_with_seafloor(
            [100, 600, np.nan, 2000], _hyp([50.0, 50.0]), [0, 1000, 2000]
        )
    assert list(c.gauges) == [2, 0] and list(c.gauges_pct) == [50, 0]
