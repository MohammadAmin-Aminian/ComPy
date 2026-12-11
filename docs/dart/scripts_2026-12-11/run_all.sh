#!/usr/bin/env bash
# All recovered 15-s DART deployments (11 Dec 2026): download + convert (batch script of PR #41), validate, spectra,
# then one copy of raw and converted data on the Desktop. Resumable: rerun this script, downloads already done are skipped.
set -u
R=~/Desktop/ComPy/runs/dart_all_2026-12-11
W=~/Desktop/ComPy/code/ComPy-depth-limits
export PYTHONPATH=$W
source /opt/homebrew/Caskroom/miniforge/base/etc/profile.d/conda.sh
conda activate compy-analysis
cd $W
echo "start $(date)"
bash docs/dart/batch_all_recovered.sh $R
echo "batch done $(date)"
python -m compy_pressure.dart_inventory validate $R/converted --raw $R/raw --out $R/validation.json > $R/logs/validate.log 2>&1
echo "validate exit $? $(date)"
python -m compy_pressure.dart_inventory spectra $R/converted --out $R/spectra > $R/logs/spectra.log 2>&1
echo "spectra exit $? $(date)"
mkdir -p ~/Desktop/DART_data
rsync -a $R/raw/ ~/Desktop/DART_data/raw_before_conversion/
rsync -a $R/converted/ ~/Desktop/DART_data/converted_miniSEED_StationXML/
echo "desktop copy done $(date)"
date > $R/DONE
