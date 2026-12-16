#!/usr/bin/env bash
# All recovered 15-s DART deployments of the frozen inventory: download, convert, (later) spectra.
# PREPARED 10 Dec 2026, NOT RUN. Read the estimate first. Resumable: a file already downloaded is skipped
# (download without --overwrite), each deployment is its own command, failures are listed and the loop goes on.
#
# Estimate (from the 5 test deployments of 10 Dec 2026, 8.6 record-years, 175 MB of raw files):
#   deployments: 375 (Pacific 311, Atlantic 64; Indian Ocean has none online: real-time only, excluded)
#   record length: at most 602 record-years (deployment time; the data can stop earlier, e.g. 46404 2012-2015)
#   raw download (csv.gz + nc): ~20 MB per record-year -> at most ~12 GB  (csv.gz only: ~6.5 GB)
#   converted miniSEED + StationXML: ~2.7 MB per record-year -> ~1.6 GB
#   time: download ~2-4 h at 1-2 MB/s (NOAA server); conversion ~2 s per record-year -> ~25 min, one process,
#         < 1 GB of memory; spectra (b04 part 1) ~1 s per record-year -> ~10 min
#   free disk on the Mac on 10 Dec 2026: 2.9 TB
#
# Usage (env with h5py, e.g. compy-analysis; PYTHONPATH=<this checkout> if the branch is not installed):
#   bash docs/dart/batch_all_recovered.sh /path/to/dart_work [--dry-run]
set -u
WORK=${1:?give a work folder}
DRY=${2:-}
INV="$(cd "$(dirname "$0")" && pwd)/dart_inventory_2026-12-09.csv"
mkdir -p "$WORK/raw" "$WORK/converted"
python - "$INV" > "$WORK/deployments.txt" <<'EOF'
import sys, pandas as pd
d = pd.read_csv(sys.argv[1])
r = d[(~d.lo_res) & (d.ncei_class == "report_15sec") & (d.basin != "Indian")]
print("\n".join(r.deployment_id))
EOF
echo "$(wc -l < "$WORK/deployments.txt") deployments listed in $WORK/deployments.txt"
: > "$WORK/failed.txt"
while read -r dep; do
  python -m compy_pressure.dart_inventory download "$dep" --out "$WORK/raw" --products raw_csv raw_nc $DRY || echo "download $dep" >> "$WORK/failed.txt"
done < "$WORK/deployments.txt"
[ -n "$DRY" ] && { echo "dry run: nothing downloaded or converted"; exit 0; }
for f in "$WORK"/raw/*.csv.gz; do
  python -m compy_pressure.dart_inventory convert "$f" --out "$WORK/converted" --inventory "$INV" >> "$WORK/convert.log" 2>&1 \
    || echo "convert $(basename "$f")" >> "$WORK/failed.txt"
done
echo "done; failures: $(wc -l < "$WORK/failed.txt") (see $WORK/failed.txt and convert.log)"
