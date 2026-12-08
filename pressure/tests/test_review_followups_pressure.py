"""Follow-up checks of the pressure checks across files."""

from pathlib import Path

import pandas as pd
import pytest

from compy_pressure.infragravity_test import STATUS_COLUMN, run_infragravity_test
from compy_pressure.inventory import load_master_dataset, save_master_dataset


@pytest.mark.parametrize("defect", ["blank_depth", "unreadable_ppsd"])
def test_unusable_epoch_keeps_the_master_entry_of_the_others(
    saved_pressure, tmp_path, defect
):
    """One unusable epoch stopped the run before any master update."""
    master_dir, source, _ = saved_pressure
    master = load_master_dataset(master_dir)
    bad = master.iloc[0].copy()
    bad["channel_start_time"] = "2019-01-01T00:00:00.000000Z"
    if defect == "blank_depth":
        bad["Profondeur"] = ""
    else:
        broken = tmp_path / "broken" / "ppsd.npz"
        broken.parent.mkdir()
        broken.write_text("not a PPSD")
        bad["ppsd_npz_file"] = str(broken)
    # The unusable epoch comes first, so it is met before the good one.
    master = pd.concat([bad.to_frame().T, master], ignore_index=True)
    exports = tmp_path / "exports_two_epochs"
    save_master_dataset(master, exports)
    with pytest.raises(ValueError):
        run_infragravity_test(exports, network="XX", station="TEST", show=False)
    after = load_master_dataset(exports)
    assert "infragravity_result_file" in after, "no result reached the master"
    good = after.Seed_id.eq("XX.TEST.00.BDH") & after.channel_start_time.ne(
        bad["channel_start_time"]
    )
    row = after[good].iloc[0]
    assert Path(row["infragravity_result_file"]).is_file()
    assert row["infragravity_status"] == "comparison_only"
    assert row[STATUS_COLUMN] == "comparison_only"
    failed = after[after.channel_start_time.eq(bad["channel_start_time"])].iloc[0]
    assert not failed["infragravity_result_file"]
    assert not failed["infragravity_status"]


def _two_sensors(tmp_path, epochs_00, name):
    """Run the native worker on sensor 00 (days 0-1) and a 100 times louder sensor 10 (days 0-1, 4-5).

    ``epochs_00`` gives the (start day, end day or None) of each 00 epoch; ``name`` makes the
    file name from (location, day). Returns the result row and the day of each window kept.
    """
    import numpy as np
    from obspy import Trace, UTCDateTime
    from obspy.core.inventory import Channel, Inventory, Network, Site, Station
    from obspy.core.inventory.response import Response

    from compy_pressure.atlas import native
    from compy_pressure.atlas.cli import _native_one

    fs, t0 = 1.0, UTCDateTime(2020, 1, 1)
    response = Response.from_paz(
        [],
        [],
        1.0,
        input_units="PA",
        output_units="COUNTS",
        normalization_frequency=1.0,
    )
    spans = [("00", a, b) for a, b in epochs_00] + [("10", 0, None)]
    channels = [
        Channel(code="HDH", location_code=loc, latitude=1, longitude=2, elevation=-1000,
                depth=0, sample_rate=fs, start_date=t0 + a * 86400,
                end_date=None if b is None else t0 + b * 86400, response=response)
        for loc, a, b in spans
    ]  # fmt: skip
    station = Station("T", 1, 2, -1000, site=Site(name="Synthetic"), channels=channels)
    xml = tmp_path / "T.xml"
    Inventory([Network("XX", stations=[station])], source="Test").write(
        str(xml), format="STATIONXML"
    )
    cache, names = tmp_path / "cache", []
    cache.mkdir()
    for loc, sigma, days in (("00", 1.0, (0, 1)), ("10", 100.0, (0, 1, 4, 5))):
        for day in days:
            x = np.random.default_rng(len(names)).normal(0, sigma, int(86400 * fs))
            trace = Trace(x, header=dict(network="XX", station="T", location=loc,
                                         channel="HDH", sampling_rate=fs,
                                         starttime=t0 + day * 86400))  # fmt: skip
            names.append(name(loc, day))
            trace.write(
                str(cache / f"{len(names) - 1:06d}_{names[-1]}"), format="MSEED"
            )
    out = tmp_path / "XX.T.00.HDH.npz"
    res = _native_one(dict(seed_id="XX.T.00.HDH", fs=fs, xml=str(xml), files=names,
                           out=str(out), cache_dir=str(cache)))  # fmt: skip
    assert res["status"] == "ok", res.get("error")
    return res, (native.load(out)["starts"] - t0.timestamp) // 86400


def test_native_result_row_counts_windows_of_another_location(tmp_path):
    """Windows left out for another location code were missing from the result row."""
    # Names without the SDS fields: the code is decided from the data headers.
    res, day = _two_sensors(
        tmp_path, [(0, None)], lambda loc, d: f"XX_T_{loc}_HDH.2020.{d + 1:03d}"
    )
    assert res.get("windows_other_location", 0) > 0, "count missing from the row"
    assert len(day) and day.max() < 2


def test_native_location_code_is_decided_across_epochs(tmp_path):
    """A 00 epoch whose days hold only sensor 10's files was read as channel 00."""
    res, day = _two_sensors(
        tmp_path,
        [(0, 2), (4, None)],
        lambda loc, d: f"XX.T.{loc}.HDH.D.2020.{d + 1:03d}",
    )
    assert len(day) and day.max() < 2, "windows of sensor 10 stored as 00"
