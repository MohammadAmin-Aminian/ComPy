#!/usr/bin/env bash
# Whole acquisition, resumable: run it again after any stop. Nothing of the existing archive is changed.
#   WORK=/data/new_gauges SDS=/path/to/SDS GAUGES=/path/to/gauges.csv bash docs/acquisition/run_ipgp.sh
# Settings: DAYS (14), PRIORITY (1 = broadband DPG/APG first, 4 = everything), MAX_GB (per run), MIN_FREE_GB, LIMIT, RATE.
set -euo pipefail
: "${WORK:?set WORK to a new folder on a disk with enough space}"
DAYS=${DAYS:-14} PRIORITY=${PRIORITY:-1} MAX_GB=${MAX_GB:-250} MIN_FREE_GB=${MIN_FREE_GB:-50} RATE=${RATE:-native}
have=()
[ -n "${SDS:-}" ] && have+=(--sds "$SDS")
[ -n "${GAUGES:-}" ] && have+=(--gauges "$GAUGES")
mkdir -p "$WORK"
[ -s "$WORK/catalogue.csv" ] || compy-pressure-acquire search --out "$WORK" --rate "$RATE" "${have[@]}"
[ -e "$WORK/probed" ] || { compy-pressure-acquire probe --out "$WORK" && touch "$WORK/probed"; }
compy-pressure-acquire plan --out "$WORK" --days "$DAYS"
compy-pressure-acquire maps --out "$WORK" --plan "$WORK/plan.csv" "${have[@]}"
if [ "${GO:-0}" != 1 ]; then
  compy-pressure-acquire download --out "$WORK" --days "$DAYS" --priority "$PRIORITY" --dry-run
  echo "Nothing downloaded. Look at $WORK/plan.csv and $WORK/figures, then run again with GO=1."
  exit 0
fi
compy-pressure-acquire download --out "$WORK" --days "$DAYS" --priority "$PRIORITY" --max-gb "$MAX_GB" \
  --min-free-gb "$MIN_FREE_GB" --rate "$RATE" ${LIMIT:+--limit "$LIMIT"}
echo "Spectra: compy-pressure-atlas native $WORK/native_plan.csv --out $WORK/native --cache $WORK/cache"
echo "Coastal gauges and wave buoys outside the FDSN centres: see 'compy-pressure-acquire fetch --help' and docs/ACQUISITION.md"
