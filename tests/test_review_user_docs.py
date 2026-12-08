# SPDX-License-Identifier: GPL-3.0-only
"""The user documentation and the small pipeline scripts do what they say."""

import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[1]


def readme_block(heading):
    """First python code block after a README heading."""
    text = (REPO / "README.md").read_text(encoding="utf-8")
    section = text.split(heading, 1)[1]
    return re.search(r"```python\n(.*?)```", section, re.S).group(1)


def test_fetch_catalog_help_prints_without_download(tmp_path):
    """--help used to start the USGS download and write the catalogue file."""
    closed = "http://127.0.0.1:9"  # nothing listens there: any request fails at once
    env = dict(os.environ, COMPY_RUN_DIR=str(tmp_path), NO_PROXY="", no_proxy="")
    for name in ("HTTP_PROXY", "HTTPS_PROXY", "ALL_PROXY"):
        env[name] = env[name.lower()] = closed
    run = subprocess.run(
        [sys.executable, str(REPO / "pipeline" / "fetch_catalog.py"), "--help"],
        cwd=tmp_path,
        env=env,
        capture_output=True,
        text=True,
        timeout=60,
    )
    assert run.returncode == 0, run.stderr
    assert "usage" in run.stdout
    assert "USGS earthquake catalogue" in run.stdout
    assert list(tmp_path.rglob("*")) == []


def test_readme_step3_block_avoids_local_event_spans(monkeypatch):
    """The README block found local events but left them out of the avoided spans."""
    tiskitpy = pytest.importorskip("tiskitpy")
    from obspy import Stream, Trace, UTCDateTime

    import compy

    t0, fs = UTCDateTime(2019, 1, 1), 1.25
    n = int(26 * 3600 * fs)
    rng = np.random.default_rng(0)
    h1, h2 = rng.standard_normal(n), rng.standard_normal(n)
    z = 0.3 * h1 + 0.1 * h2 + 0.05 * rng.standard_normal(n)
    event = t0 + 10 * 3600
    i = int(10 * 3600 * fs)
    z[i : i + 200] += 40 * rng.standard_normal(200)  # a local event
    st = Stream()
    for channel, data in (("BHZ", z), ("BH1", h1), ("BH2", h2), ("BDH", h1 * 0 + 1)):
        header = dict(station="S", channel=channel, sampling_rate=fs, starttime=t0)
        st += Trace(np.array(data), header=header)
    names = dict(
        st=st,
        hour_centres=[t0 + 1800 + 3600 * k for k in range(26)],
        angles=[0.5] * 26,
        azimuths=[30.0] * 26,
        spans=tiskitpy.TimeSpans(start_times=[t0 + 3600], end_times=[t0 + 3 * 3600]),
    )
    seen = []
    remove = compy.remove_coherent_noise

    def record(stream, *args, **kwargs):
        seen.append(kwargs.get("avoid_spans"))
        return remove(stream, *args, **kwargs)

    monkeypatch.setattr(compy, "remove_coherent_noise", record)
    exec(readme_block("### 3. Tilt and coherent noise"), names)
    assert names["local"], "the synthetic local event was not detected"
    avoid = seen[0]
    pairs = list(zip(avoid.start_times, avoid.end_times))
    assert any(s <= t0 + 3600 and e >= t0 + 3 * 3600 for s, e in pairs)
    assert any(s <= event <= e for s, e in pairs)
    assert len(names["cleaned"].select(channel="BHZ")) == 1
