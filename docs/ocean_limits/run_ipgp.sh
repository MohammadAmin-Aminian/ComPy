#!/usr/bin/env bash
# Limits per ocean with the infragravity waves of the gauges of each ocean.
#   INPUTS=/path/to/inputs OUT=/path/to/output bash docs/ocean_limits/run_ipgp.sh
# INPUTS  folder of 'compy-pressure-depth-limits inputs' (gauges.csv, spectra.npz, ...), e.g. .../runs/depth_limits_DART_2026-12-10/inputs
# RUN     (optional) an existing output of docs/limit_formulas/run_real.sh; made in OUT/global if not given
# INSTALL=1  also write the tables in ComPy, where pressure_noise_limits(..., ocean=) reads them
set -euo pipefail
: "${INPUTS:?set INPUTS}" "${OUT:?set OUT}"
HERE=$(cd "$(dirname "$0")/../.." && pwd)
PYTHON=${PYTHON:-python} RUN=${RUN:-$OUT/global}
export PYTHONPATH="$HERE${PYTHONPATH:+:$PYTHONPATH}" PYTHON
mkdir -p "$OUT"
[ -s "$RUN/run/site_surface.npz" ] || bash "$HERE/docs/limit_formulas/run_real.sh" "$INPUTS" "$RUN"
extra=()
[ "${INSTALL:-0}" = 1 ] && extra+=(--install)
"$PYTHON" -m compy_pressure.atlas.ocean_limits --out "$OUT/oceans" --base "$RUN" \
  --site-surface "$RUN/run/site_surface.npz" --gauges "$INPUTS/gauges.csv" ${extra[@]+"${extra[@]}"}
