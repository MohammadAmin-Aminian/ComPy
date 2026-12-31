"""Tests of the limits per ocean (compy_pressure.atlas.ocean_limits)."""

import numpy as np
import pandas as pd
import pytest

from compy_pressure import pressure_noise_limits as limits
from compy_pressure.atlas import depth_limits_formulas as dlf
from compy_pressure.atlas import ocean_limits as ol


@pytest.mark.parametrize(
    "lat, lon, ocean",
    [
        (46.0, -125.0, "Pacific"),
        (46.0, 235.0, "Pacific"),
        (-19.4, -85.1, "Pacific"),
        (10.0, -86.5, "Pacific"),  # west of Costa Rica
        (30.7, -81.3, "Atlantic"),  # Georgia, not the Gulf
        (38.5, -70.4, "Atlantic"),
        (47.0, -10.0, "Atlantic"),
        (-23.0, -42.0, "Atlantic"),
        (26.0, -90.0, "Gulf-Caribbean"),
        (15.0, -75.0, "Gulf-Caribbean"),
        (-32.0, 115.0, "Indian"),
        (-21.0, 55.5, "Indian"),
        (36.0, 18.0, "none"),
        (75.0, 0.0, "none"),
        (-60.0, 0.0, "none"),
    ],
)
def test_ocean_of(lat, lon, ocean):
    assert ol.ocean_of(lat, lon) == ocean


def test_shipped_table_and_names_agree():
    table, periods, levels = ol.read_spectra()
    assert levels.shape == (len(table), len(periods)) and np.isfinite(levels).all()
    assert [ol.ocean_of(a, b) for a, b in zip(table.lat, table.lon)] == list(table.ocean)  # fmt: skip
    assert (table.open_deg >= 60).all() and (table.days >= 120).all()


@pytest.mark.parametrize("ocean", ol.OCEANS)
def test_shipped_limits_are_those_of_the_table(ocean):
    made, curves = ol.build(ocean)
    p = np.geomspace(1, 250, 120)
    for h in (20.0, 100.0, 1000.0, 4000.0):
        low, high = (limits(p, depth=h, kind=k, set="depth", ocean=ocean) for k in ("low", "high"))  # fmt: skip
        np.testing.assert_allclose(low, made.evaluate(p, h, "low", "depth"), atol=1e-6)
        ok = np.isfinite(low) & np.isfinite(high)
        assert ok.mean() > 0.95 and (low[ok] < high[ok]).all()
    fitted = made.surface_db(curves.period_s.to_numpy(), "high")
    ok = np.isfinite(fitted)
    assert np.abs(fitted - curves.high_db)[ok].max() <= 1.51


def test_only_the_swell_of_shallow_water_changes():
    p = np.array([1.0, 2.0, 5.0, 12.0, 60.0, 150.0])
    for ocean in ol.OCEANS:
        for kind in dlf.KINDS:
            deep = limits(p, depth=4000.0, kind=kind, set="depth", ocean=ocean)
            np.testing.assert_allclose(deep, limits(p, depth=4000.0, kind=kind, set="depth"), atol=2.0)  # fmt: skip
    for kind in (
        dlf.KINDS
    ):  # the buoys of the Pacific find the swell of the 50 Pacific gauges again
        x = limits(12.0, depth=50.0, kind=kind, set="depth", ocean="pacific") - limits(12.0, depth=50.0, kind=kind, set="depth")  # fmt: skip
        assert abs(x) < 4
    assert limits(12.0, depth=50.0, set="depth", ocean="Atlantic") < limits(12.0, depth=50.0, set="depth") - 10  # fmt: skip


def test_wrong_calls():
    with pytest.raises(ValueError, match="no limits for the ocean"):
        limits(12.0, depth=50.0, set="depth", ocean="Baltic")
    with pytest.raises(ValueError, match="needs set='depth'"):
        limits(12.0, set="deep", ocean="Pacific")


def test_values_under_the_resolution_count_as_low():
    n = 40
    table = pd.DataFrame(dict(lat=np.arange(n) + 0.5, lon=0.5, source=["NDBC"] * 20 + ["CDIP"] * 20))  # fmt: skip
    level = np.r_[np.full(10, ol.BELOW_RESOLUTION), np.linspace(-15, 0, 10), np.linspace(-40, 0, 20)][:, None]  # fmt: skip
    value, error, n = ol.swell(table, level, repeats=20)
    assert n == (40, 20)
    assert -41 < value[0, 0] < -35  # 5 %: the fine provider alone, not -99
    assert value[2, 0] > -5 and np.isfinite(error).all()


def test_gauges_of_the_ocean_replace_the_infragravity_part(tmp_path):
    p = np.geomspace(5, 250, 80)
    rng = np.random.default_rng(1)
    level = -20 + rng.normal(0, 1, (30, 1)) + 0 * p
    eta = 10 ** (level / 10)
    eta[:, p < 25] = np.nan
    np.savez(tmp_path / "s.npz", periods_s=p, elevation_psd_m2_hz=eta, gauge=np.array([f"g{i}" for i in range(30)]))  # fmt: skip
    # 20 gauges in the Atlantic, 10 in the Mediterranean
    pd.DataFrame(dict(gauge=[f"g{i}" for i in range(30)], lat=[40.0] * 20 + [38.0] * 10, lon=[-60.0] * 20 + [18.0] * 10)).to_csv(tmp_path / "g.csv", index=False)  # fmt: skip
    made, curves = ol.build("Atlantic", site_surface=tmp_path / "s.npz", gauges=tmp_path / "g.csv")  # fmt: skip
    long = curves.period_s.between(40, 200)
    assert curves.low_db[long].between(-24, -20).all()
    assert curves.high_db[long].between(-20, -16).all()
    assert "gauges of the ocean" in made.parameters["ocean"]["infragravity_from"]["low"]
    _, few, count = ol.gauges_infragravity(tmp_path / "s.npz", tmp_path / "g.csv", "Atlantic", excluded=["g0", "g1", "g25"])  # fmt: skip
    assert count.max() == 18 and np.isfinite(few["low"]).any()
    other, _ = ol.build("Indian", site_surface=tmp_path / "s.npz", gauges=tmp_path / "g.csv")  # fmt: skip
    assert "at 0 of" in other.parameters["ocean"]["infragravity_from"]["low"]
