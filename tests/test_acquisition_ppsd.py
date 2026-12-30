# SPDX-License-Identifier: GPL-3.0-only
"""PPSDs of short records and of buoys at depth, on made-up data (no network)."""

from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from compy_pressure.acquisition import wave_ppsd as ppsd
from compy_pressure.acquisition import waves


def noise(sd, fs=2.0, n=2048, bursts=60, seed=0):
    rng = np.random.default_rng(seed)
    return [
        waves.Segment(pd.Timestamp("2020-01-01"), fs, rng.normal(0, sd, n))
        for _ in range(bursts)
    ]


def test_levels_of_white_noise():
    db = ppsd.levels(noise(10.0))
    assert db.shape == (60, len(ppsd.FREQUENCY))
    good = (ppsd.FREQUENCY > 0.05) & (ppsd.FREQUENCY < 0.8)
    assert np.allclose(
        np.nanmean(10 ** (db[:, good] / 10), axis=0), 100.0, rtol=0.15
    )  # 100 Pa2 / 1 Hz
    assert np.isnan(db[:, ppsd.FREQUENCY > 0.9]).all()  # above 0.45 fs
    assert np.isnan(db[:, 0]).all()  # too few frequencies in a burst of 17 min


def test_provider_spectra_keep_zeros_and_holes_apart():
    f = np.linspace(0.02, 0.485, 47)
    p = np.ones((3, 47))
    p[1] = 0.0
    p[2] = np.nan
    db = ppsd.levels(waves.Spectra(pd.date_range("2024", periods=3, freq="h"), f, p))
    j = np.argmin(abs(ppsd.FREQUENCY - 0.1))
    assert db[0, j] == 0 and db[1, j] == ppsd.LOWEST and np.isnan(db[2, j])
    hist, _ = ppsd.histogram([db])
    assert hist[:, j].sum() == pytest.approx(
        50
    )  # the zero counts as a window below the scale


def test_every_place_has_the_same_weight():
    a, b = (
        np.full((1000, len(ppsd.FREQUENCY)), 10.2),
        np.full((10, len(ppsd.FREQUENCY)), 30.2),
    )
    hist, count = ppsd.histogram([a, b])
    assert (count == 2).all() and np.allclose(hist.max(axis=0), 50)
    low, middle, high = ppsd.percentiles(hist)
    assert np.allclose(low, 10.5) and np.allclose(high, 30.5)


def test_depth_follows_linear_theory():
    db = np.zeros((1, len(ppsd.FREQUENCY)))
    j = np.argmin(abs(ppsd.FREQUENCY - 1 / 16))
    omega, depth = 2 * np.pi * ppsd.FREQUENCY[j], 100.0
    k = omega**2 / 9.81
    for _ in range(200):
        k = 0.5 * (k + omega**2 / (9.81 * np.tanh(k * depth)))
    expected = 20 * np.log10(1025 * 9.81 / np.cosh(k * depth))
    assert ppsd.at_depth(db, depth)[0, j] == pytest.approx(expected, abs=0.05)
    assert ppsd.at_depth(db, 0.0)[0, j] == 0
    assert np.isnan(
        ppsd.at_depth(db, depth)[0, 0]
    )  # infragravity: the buoys do not measure it


def test_run_draws_everything_and_uses_its_cache(tmp_path, monkeypatch):
    calls = []

    def read(row, days, start=None):
        calls.append(row.id)
        if row.reader == "ndbc":
            f = np.linspace(0.02, 0.485, 47)
            return waves.Spectra(
                pd.date_range("2024", periods=30, freq="h"), f, np.ones((30, 47))
            )
        return noise(100.0 if row.source != "NDBC" else 1.0, bursts=25)

    lists = {k: waves.read_list(k) for k in waves.LISTS}
    small = {
        "seafloor": lists["seafloor"]
        .query("reader != ''")
        .sort_values("depth_m")
        .iloc[::12],
        "surface": lists["surface"][
            lists["surface"].id.isin(["CDIP_036p1", "CDIP_166p1", "NDBC_51001"])
        ],
    }
    monkeypatch.setattr(waves, "read_list", lambda kind: small[kind])
    monkeypatch.setattr(waves, "read", read)
    monkeypatch.setattr(ppsd, "CLASSES", ((0, 6000),))
    ppsd.run(tmp_path, log=lambda *a: None)
    names = {p.name for p in (tmp_path / "figures").iterdir()}
    assert names == {
        "ppsd_new_gauges.png",
        "ppsd_new_by_depth.png",
        "ppsd_buoys_at_depths.png",
        "ppsd_single_buoys.png",
    }
    t = pd.read_csv(tmp_path / "ppsd_percentiles.csv")
    assert set(t.kind) == {"gauges, measured", "buoys, predicted", "buoys, sea surface"}
    n = len(calls)
    ppsd.collect(
        [SimpleNamespace(**r._asdict()) for r in small["surface"].itertuples()],
        tmp_path / "ppsd",
    )
    assert len(calls) == n
