"""Coverage report, six-check review, table audit and audit figures."""

import csv
import json
import os
import subprocess
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pytest  # noqa: E402
from obspy import read_inventory  # noqa: E402
from obspy.core.inventory import Site, Station  # noqa: E402
from test_coverage import build_env, channel, plan_for, write_day  # noqa: E402
from test_quality_review import create_review_case, run_review, save_csv  # noqa: E402

from compy_pressure import audit_plots, coverage_report, table_audit  # noqa: E402

REPO = Path(__file__).resolve().parents[2]


def audit_table(tmp_path, rows):
    cols = sorted({k for r in rows for k in r} | {"Seed_id", "channel_start_time"})
    path = tmp_path / "table.csv"
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=cols)
        writer.writeheader()
        for row in rows:
            writer.writerow({c: row.get(c, "") for c in cols})
    return table_audit.load_table(path)


def test_channel_table_keeps_check_columns_when_a_seismometer_sorts_first(tmp_path):
    """The CSV header came from the first row, so check_* columns were lost."""
    env = build_env(tmp_path)
    inventory = read_inventory(str(env.inventory))
    inventory[0].stations.append(
        Station(code="0", latitude=1, longitude=2, elevation=-1000,
                site=Site(name="0"), channels=[channel("BHZ", "M/S")])
    )  # fmt: skip
    inventory.write(str(env.inventory), format="STATIONXML")
    for day in range(4):
        write_day(env.root / "Data/XX/0", "XX.0.00.BHZ", day)
    plan = plan_for(env)
    assert plan["channels"][0]["channel_class"] != "pressure"
    checks = {
        name
        for c in plan["channels"]
        if c["channel_class"] == "pressure"
        for name in c.get("checks", {})
    }
    assert checks
    output = coverage_report.write_report(plan, env.campaign)
    with (output / "coverage_channels.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    assert {f"check_{name}" for name in checks} <= set(rows[0])
    by_seed = {r["Seed_id"]: r for r in rows}
    assert by_seed["XX.A.00.BDH"]["check_nearby"]
    assert by_seed["XX.0.00.BHZ"]["check_nearby"] == ""


def test_review_issue_order_does_not_follow_the_hash_seed():
    """Conflicting fields came out in set order, so fingerprints changed per run."""
    code = (
        "import json\n"
        "from compy_pressure import quality_review as r\n"
        "key = ('YV.RR52.00.BDH', '2020-01-01', '2021-01-01', 'inventory.xml')\n"
        "fields = ['ppsd_npz_file'] + [p + '_result_file' for p in r.PREFIXES]\n"
        "item = r.base_review(key, {'conflicts': fields + fields[:1]})\n"
        "print(json.dumps([item['issues'], r.json_hash(item)]))\n"
    )
    outputs = set()
    for seed in range(8):
        env = dict(os.environ, PYTHONHASHSEED=str(seed))
        # Run from the repository so its own package is imported.
        done = subprocess.run(
            [sys.executable, "-c", code],
            cwd=REPO,
            env=env,
            capture_output=True,
            text=True,
            check=True,
        )
        outputs.add(done.stdout.strip())
    assert len(outputs) == 1
    issues, _ = json.loads(outputs.pop())
    assert issues == sorted(issues) and len(issues) == 4


def test_review_counts_master_epochs_left_out(tmp_path):
    """A master pressure epoch without PPSD or evidence vanished uncounted."""
    root, row, _ = create_review_case(tmp_path)
    extra = row | {"Seed_id": "YV.RR53.00.BDH", "ppsd_npz_file": ""}
    for prefix in ("pressure_expected", "nearby", "infragravity"):
        extra[prefix + "_result_file"] = ""
    save_csv(root / "master.csv", [row, extra])
    report = run_review((root, row, None))
    summary = report["summary"]
    assert [r["Seed_id"] for r in report["rows"]] == ["YV.RR52.00.BDH"]
    assert summary["full_source_epochs"] == 1
    assert summary.get("master_epochs_without_ppsd_or_evidence") == 1


def depth_rows(shallow_g, deep_g):
    rows = []
    for net, depth, g in (("AA", 1000, shallow_g), ("BB", 4000, deep_g)):
        for i in range(8):
            rows.append(dict(Seed_id=f"{net}.S{i}..BDH", type="DPG", Profondeur=depth + 50 * (i % 3),
                             microseism_g=g * (1 + 0.02 * (i % 2)), microseism_coherence_squared=0.9))  # fmt: skip
    return rows


@pytest.mark.parametrize(
    "shallow_g, deep_g, said, not_said", [(0.7, 1.4, "rise", "fall"), (1.4, 0.7, "fall", "rise")]
)  # fmt: skip
def test_depth_structure_text_follows_the_sign(
    tmp_path, shallow_g, deep_g, said, not_said
):
    """Gains rising with depth were reported as falling with depth."""
    t = audit_table(tmp_path, depth_rows(shallow_g, deep_g))
    found, _ = table_audit.depth_structure(t, table_audit.gains(t))
    (anomaly,) = [a for a in found if a.kind == "network_gain_structure"]
    assert f"gains {said} with depth" in anomaly.summary
    assert f"gains {not_said} with depth" not in anomaly.summary


def test_method_disagreement_compares_local_p_with_peer_offset(tmp_path):
    """Local-P and peer-offset gains were never compared with each other."""
    t = audit_table(tmp_path, [dict(Seed_id="AA.S1..BDH", type="DPG", local_p_g=0.25),
                               dict(Seed_id="AA.S2..BDH", type="DPG", local_p_g=0.8)])  # fmt: skip
    t["offset_db"][:] = 0.0
    t["peer_multiplier"][:] = 1.0
    found = table_audit.method_disagreement(t, table_audit.gains(t))
    assert [(a.station, a.evidence["pair"]) for a in found] == [
        ("AA.S1..BDH", "local_p/peer_offset")
    ]
    assert "-12.0 dB" in found[0].summary


def test_infragravity_figure_draws_every_basin(tmp_path):
    """Basins outside a fixed list of four were dropped, and none of them crashed."""
    rows = [dict(Seed_id=f"AA.S{i}..BDH", type="DPG", basin=basin, Profondeur=1000 + 100 * i,
                 infragravity_median_residual_db=float(i))
            for i, basin in enumerate(["Pacific", "Pacific", "Arctic", "Southern", "Arctic"])]  # fmt: skip
    fig = audit_plots.plot_infragravity_residuals(audit_table(tmp_path, rows))
    titles = [ax.get_title() for ax in fig.axes]
    assert titles == ["Pacific", "Arctic", "Southern"]
    points = sum(
        len(line.get_xdata())
        for ax in fig.axes
        for line in ax.get_lines()
        if line.get_marker() == "o"
    )
    assert points == len(rows)
    plt.close(fig)
    only = audit_table(tmp_path, [r for r in rows if r["basin"] == "Southern"])
    fig = audit_plots.plot_infragravity_residuals(only)
    assert [ax.get_title() for ax in fig.axes] == ["Southern"]
    plt.close(fig)
