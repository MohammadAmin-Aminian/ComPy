#!/usr/bin/env bash
# Peterson-style noise-limit formulas from the real per-gauge spectra (one command).
#
#   bash docs/limit_formulas/run_real.sh INPUTS_DIR OUT_DIR [--install-defaults] [--rebuild ATLAS_TABLES NATIVE_DIR]
#
# INPUTS_DIR  folder written by 'compy-pressure-depth-limits inputs' (gauges.csv, spectra.npz, floors_notch.csv,
#             static_limits.csv, static_limits_all_columns.csv)
# OUT_DIR     everything goes here: config.json, coefficient tables (CSV, LaTeX, Markdown, JSON), fit report,
#             wavenumber check, floor regression, max-vs-sum table, figures, summary.json
# --install-defaults  also copy the coefficients to compy_pressure/reference_data, read by pressure_noise_limits()
# --rebuild ATLAS_TABLES NATIVE_DIR  first rebuild INPUTS_DIR from the atlas with the 500/1000 m static sets
#             (needed only if static_limits_all_columns.csv lacks the 'shallow <500 m' / 'deep >1000 m' columns)
#
# Runs the code of this checkout (PYTHONPATH), with $PYTHON (default: python) of an environment that has numpy,
# scipy, pandas and matplotlib.
# Settings: examples/configs/depth_formulas.example.json (copied with the paths filled in). Edit OUT_DIR/config.json
# and run 'compy-pressure-depth-limits formulas --config OUT_DIR/config.json --out OUT_DIR' to change a choice.
set -euo pipefail
if [ $# -lt 2 ]; then sed -n '2,17p' "$0"; exit 2; fi
INPUTS=$(cd "$1" && pwd); OUT=$2; shift 2
HERE=$(cd "$(dirname "$0")/../.." && pwd)
PYTHON=${PYTHON:-python}
export PYTHONPATH="$HERE${PYTHONPATH:+:$PYTHONPATH}"
CLI=("$PYTHON" -m compy_pressure.atlas.depth_limits_cli)
EXTRA=()
while [ $# -gt 0 ]; do
  case $1 in
    --install-defaults) EXTRA+=(--install-defaults); shift ;;
    --rebuild) "${CLI[@]}" inputs --atlas-tables "$2" --native "$3" --out "$INPUTS" \
                 --shallow-max-m 500 --deep-min-m 1000; shift 3 ;;
    *) echo "unknown option $1" >&2; exit 2 ;;
  esac
done
mkdir -p "$OUT"
"$PYTHON" - "$HERE/examples/configs/depth_formulas.example.json" "$INPUTS" "$OUT" <<'PY'
import json, sys
from pathlib import Path
example, inputs, out = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3]).resolve()
cfg = json.loads(Path(example).read_text())
names = {"gauges_csv": "gauges.csv", "spectra_npz": "spectra.npz", "floors_csv": "floors_notch.csv",
         "static_limits_csv": "static_limits.csv", "static_all_columns_csv": "static_limits_all_columns.csv"}
for key, name in names.items():
    path = inputs / name
    if not path.exists():
        sys.exit(f"missing {path}")
    cfg["inputs"][key] = str(path)
cfg["output_dir"] = str(out)
cfg["_comment"] = f"written by run_real.sh from {example}"
(out / "config.json").write_text(json.dumps(cfg, indent=2))
PY
echo "settings: $OUT/config.json"
"${CLI[@]}" formulas --config "$OUT/config.json" --out "$OUT" ${EXTRA[@]+"${EXTRA[@]}"}
