"""Recorder quantum of every converted record (dart_noise.pressure_quantum), next to the old 'most frequent
difference' step of the conversion report. 11 Dec 2026. Usage: python q01_quantum.py <converted> <out.csv>"""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from obspy import read

from compy_pressure.dart_noise import pressure_quantum

conv, out = Path(sys.argv[1]), Path(sys.argv[2])
rows = []
for f in sorted(conv.glob("*.UDH.json")):
    j = json.loads(f.read_text())
    sid = j["seed_id"]
    st = read(str(conv / f"{sid}__*.mseed"))
    r = dict(
        seed_id=sid,
        deployment=j["meta"]["deployment_id"],
        start=j["meta"]["start"][:10],
        step_mode_pa=j["qc"]["resolution"]["step_pa"],
        zero_diff_fraction=round(j["qc"]["resolution"]["zero_step_fraction"], 3),
    )
    # per trace (each has its own grid offset after a gap? no: same recorder, but drift-free comparison is safest)
    longest = max(st, key=lambda t: t.stats.npts)
    q = pressure_quantum(longest.data.astype(float) / 10.0)  # counts are 0.1 Pa
    r.update(q, npts_used=longest.stats.npts)
    rows.append(r)
    print(sid, r["start"], r["step_mode_pa"], q, flush=True)
pd.DataFrame(rows).to_csv(out, index=False)
