# Retry of 11 Dec 2026 (22:30): the 5 downloads that got HTTP 503, then convert those 5 and the 13 DART I
# deployments (d125/d128/d130/d157/d165, now accepted with the WMO from the inventory), then spectra of all.
set -u
R=~/Desktop/ComPy/runs/dart_all_2026-12-11
W=~/Desktop/ComPy/code/ComPy-depth-limits
INV=$W/docs/dart/dart_inventory_2026-12-09.csv
export PYTHONPATH=$W
source /opt/homebrew/Caskroom/miniforge/base/etc/profile.d/conda.sh
conda activate compy-analysis
cd $W
echo "start $(date)"
: > $R/failed_retry.txt
for dep in $(grep '^download ' $R/failed.txt | cut -d' ' -f2); do
  python -m compy_pressure.dart_inventory download "$dep" --out "$R/raw" --products raw_csv raw_nc || echo "download $dep" >> $R/failed_retry.txt
done
for dep in $(grep '^download ' $R/failed.txt | cut -d' ' -f2) $(grep '^convert d1' $R/failed.txt | cut -d' ' -f2 | sed 's/.csv.gz//'); do
  f=$R/raw/$dep.csv.gz
  [ -f "$f" ] || continue
  python -m compy_pressure.dart_inventory convert "$f" --out "$R/converted" --inventory "$INV" >> "$R/convert_retry.log" 2>&1 \
    || echo "convert $dep" >> $R/failed_retry.txt
done
echo "converted $(date)"
python -m compy_pressure.dart_inventory spectra $R/converted --out $R/spectra > $R/logs/spectra.log 2>&1
echo "spectra exit $? $(date)"
rsync -a $R/raw/ ~/Desktop/DART_data/raw_before_conversion/
rsync -a $R/converted/ ~/Desktop/DART_data/converted_miniSEED_StationXML/
echo "desktop copy done $(date)"
date > $R/DONE_retry
