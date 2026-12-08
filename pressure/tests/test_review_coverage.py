"""Coverage planning: per-epoch rates, supplement windows, product coverage."""

import copy
import csv
import os
import threading

import numpy as np
import test_coverage
from obspy import Trace, UTCDateTime, read_inventory
from obspy.signal import PPSD
from test_coverage import DAY, PARAMS, START, build_env, channel_of, plan_for

from compy_pressure import coverage, coverage_run
from compy_pressure.archive import index_waveform_files
from compy_pressure.ppsd import process_epoch

SEED = "XX.A.00.BDH"


def write_trace(path, seed, start, samples, rate=1.0, seed_value=0):
    net, sta, loc, cha = seed.split(".")
    data = np.random.default_rng(seed_value).integers(-1000, 1000, samples)
    trace = Trace(data.astype(np.int32))
    trace.stats.update(
        dict(
            network=net,
            station=sta,
            location=loc,
            channel=cha,
            sampling_rate=rate,
            starttime=start,
        )
    )
    path.parent.mkdir(parents=True, exist_ok=True)
    trace.write(str(path), format="MSEED")


def test_rate_change_at_epoch_boundary_blocks_neither_epoch(tmp_path):
    """Both epochs were blocked because all files of the stream were compared."""
    env = build_env(tmp_path)
    inventory = read_inventory(str(env.inventory))
    (station,) = [s for s in inventory[0] if s.code == "B"]
    first = station.channels[0]
    second = copy.deepcopy(first)
    first.end_date = second.start_date = START + 2 * DAY
    second.sample_rate = 2.0
    station.channels = [first, second]
    inventory.write(str(env.inventory), format="STATIONXML")
    folder = env.root / "Data/XX/B/BDH.D"
    for day in (2, 3):
        start = START + day * DAY
        name = f"XX.B.00.BDH.D.{start.year}.{start.julday:03d}"
        write_trace(folder / name, "XX.B.00.BDH", start, 2 * DAY, 2.0, day)
    plan = plan_for(env)
    rows = [c for c in plan["channels"] if c["Seed_id"] == "XX.B.00.BDH"]
    assert len(rows) == 2
    for row in rows:
        assert not any(
            "header_sample_rate_differs" in issue
            for issue in row["prerequisite_issues"]
        ), row["prerequisite_issues"]
        assert row["header_sample_rates_hz"] == [float(row["sample_rate_hz"])]
        assert row["ppsd_decision"] == "compute", row["ppsd_reason"]


def test_interrupted_product_without_completed_chunk_is_not_covered(tmp_path):
    """An empty interrupted product was counted as covering its whole interval."""
    env = build_env(tmp_path)
    cancel = threading.Event()
    cancel.set()
    files = sorted((env.root / "Data/XX/A/BDH.D").iterdir())
    summary = process_epoch(
        test_coverage.master_row(SEED, env.inventory),
        index_waveform_files(files),
        env.root / "results/NETWORKS/HIST",
        end=str(START + 2 * DAY),
        rebuild=True,
        cancel_event=cancel,
        **PARAMS,
    )
    assert summary["ppsd_status"] == "partial"
    assert summary["ppsd_segments"] == 0
    plan = plan_for(env)
    (product,) = [p for p in plan["products"] if p["npz"] == str(env.product)]
    assert product["interrupted"] and not product["completed_chunks"]
    assert coverage.product_coverage(product, env.config["ppsd_parameters"]) == []
    a = channel_of(plan, SEED)
    assert a["ppsd_decision"] != "reuse_existing"
    (related,) = [p for p in a["products"] if p["npz"] == str(env.product)]
    assert abs(related["uncovered_seconds"] - 4 * DAY) < PARAMS["ppsd_length"]


def test_relative_registry_cells_resolve_against_source_root(tmp_path, monkeypatch):
    """Relative registry cells were resolved against the working directory."""
    env = build_env(tmp_path, product_days=6)
    with env.registry.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    fields = list(rows[0])
    for row in rows:
        for name in ("ppsd_npz_file", "pressure_expected_result_file"):
            if row.get(name):
                row[name] = os.path.relpath(row[name], env.root)
    assert not os.path.isabs(rows[0]["ppsd_npz_file"])
    test_coverage.write_csv(env.registry, rows, fields)
    monkeypatch.chdir(tmp_path)
    plan = plan_for(env)
    a = channel_of(plan, SEED)
    assert a["ppsd_decision"] == "reuse_existing", a["ppsd_reason"]
    (related,) = [p for p in a["products"] if p["npz"] == str(env.product)]
    assert related["registered"]
    expected = a["checks"]["expected_pressure"]
    assert expected["decision"] == "reuse_existing"
    assert expected["result"]["binding"] == "registry_row_and_npz_hash"


def test_supplement_and_merge_equal_one_full_computation(tmp_path):
    """Windows straddling the saved product's end were in neither product."""
    env = build_env(tmp_path)
    plan = plan_for(env)
    (supplement,) = [
        t for t in plan["tasks"] if t["kind"] == "ppsd" and t["seed_id"] == SEED
    ]
    last = PPSD.load_npz(str(env.product)).times_processed[-1]
    step = PARAMS["ppsd_length"] * (1 - PARAMS["overlap"])
    assert abs(UTCDateTime(supplement["interval"][0]) - (last + step)) < 1e-3
    result = coverage_run.run_campaign(
        env.config,
        env.campaign,
        execute=True,
        workers=1,
        only_kinds=["ppsd", "ppsd_merge"],
        only_seeds=[SEED],
    )
    assert result["ok"], result
    (merge,) = [t for t in plan["tasks"] if t["kind"] == "ppsd_merge"]
    merged = PPSD.load_npz(coverage_run.task_output_npz(env.campaign, merge["task_id"]))
    files = sorted((env.root / "Data/XX/A/BDH.D").iterdir())
    full = process_epoch(
        test_coverage.master_row(SEED, env.inventory),
        index_waveform_files(files),
        env.campaign.parent / "full",
        **PARAMS,
    )
    whole = PPSD.load_npz(full["ppsd_npz_file"])
    assert [t.timestamp for t in merged.times_processed] == [
        t.timestamp for t in whole.times_processed
    ]


def short_last_day(monkeypatch, *, offset, skip_day_two):
    """Make XX.A.00.BDH day 3 a 600 s record starting ``offset`` s into the day."""
    original = test_coverage.write_day

    def write(folder, seed, day, **kwargs):
        if seed == SEED and day == 2 and skip_day_two:
            return None
        path = original(folder, seed, day, **kwargs)
        if seed == SEED and day == 3:
            write_trace(path, SEED, START + 3 * DAY + offset, 600, seed_value=9)
        return path

    monkeypatch.setattr(test_coverage, "write_day", write)


def test_interval_without_a_grid_window_is_not_supplemented(tmp_path, monkeypatch):
    """A 600 s interval off the window grid was planned and ended insufficient."""
    short_last_day(monkeypatch, offset=1, skip_day_two=True)
    env = build_env(tmp_path)
    a = channel_of(plan_for(env), SEED)
    (related,) = [p for p in a["products"] if p["npz"] == str(env.product)]
    assert a["ppsd_decision"] == "reuse_existing", a["ppsd_reason"]
    assert related["uncovered_seconds"] == 0
    assert related["sub_window_remainder_seconds"] == 600


def test_short_tail_after_saved_product_does_not_block_channel(tmp_path, monkeypatch):
    """A short tail's supplement held no window and blocked the merge forever."""
    short_last_day(monkeypatch, offset=0, skip_day_two=False)
    env = build_env(tmp_path, product_days=3)
    for _ in range(2):
        result = coverage_run.run_campaign(
            env.config,
            env.campaign,
            execute=True,
            workers=1,
            only_kinds=["ppsd", "ppsd_merge"],
            only_seeds=[SEED],
        )
        assert result["ok"], result
        assert "blocked_by_dependency" not in result["counts"]
