"""Validate the converted DART files: StationXML schema, codes, response, remove_sensitivity vs the CSV values."""

import glob, gzip, json, sys
from pathlib import Path
import numpy as np
from obspy import read, read_inventory, UTCDateTime
from obspy.io.stationxml.core import validate_stationxml

D = Path(sys.argv[1])
rows = []
for x in sorted(glob.glob(str(D / "converted/*.xml"))):
    ok, errors = validate_stationxml(x)
    inv = read_inventory(x)
    sid = Path(x).stem + ".UDH"
    rep = json.loads(Path(x.replace(".xml", ".UDH.json")).read_text())
    st = read(str(D / f"converted/{sid}__*.mseed"))
    tr = st[0].copy()
    tr.remove_sensitivity(inv)
    dep = rep["meta"]["deployment_id"] if "meta" in rep else rep.get("deployment_id")
    csv = D / f"raw/{dep}.csv.gz"
    # compare 1000 samples from the middle of the first trace with the CSV
    t0 = tr.stats.starttime + (tr.stats.npts // 2) * 15
    want = {}
    for line in gzip.open(csv, "rt"):
        if line.startswith("//"):
            continue
        t, p = line.split("\t")[:2]
        tt = UTCDateTime(t)
        if t0 <= tt < t0 + 1000 * 15:
            want[tt.ns] = float(p)
        elif tt >= t0 + 1000 * 15:
            break
    got = {
        (tr.stats.starttime + i * 15).ns: tr.data[i] / 1e4
        for i in range(tr.stats.npts // 2, tr.stats.npts // 2 + 1000)
    }
    diff = max(abs(got[k] - v) for k, v in want.items())
    resp = inv.get_response(sid, tr.stats.starttime)
    f = np.array([1e-3, 1e-2, 3e-2])
    amp = np.abs(resp.get_evalresp_response_for_frequencies(f, output="DEF"))
    cha = inv[0][0][0]
    rows.append(
        dict(
            seed_id=sid,
            deployment=dep,
            schema_valid=ok,
            traces=len(st),
            npts=sum(t.stats.npts for t in st),
            start=str(st[0].stats.starttime)[:19],
            end=str(st[-1].stats.endtime)[:19],
            depth_m=-cha.elevation,
            resp_counts_per_pa=[round(float(a), 6) for a in amp],
            max_diff_dbar_vs_csv=float(diff),
            compared=len(want),
            step_pa=rep.get("qc", {}).get("resolution", {}).get("step_pa"),
            sensor=cha.sensor.description,
        )
    )
for r in rows:
    print(r)
Path(D / "validation.json").write_text(json.dumps(rows, indent=1, default=str))
