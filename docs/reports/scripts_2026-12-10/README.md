# Scripts of the real-data run of 10 Dec 2026 (record; they read local data that is not in the repository)

Superseded by the package commands of the same day: `compy-pressure-depth-limits inputs` / `checks` replace `s01`-`s05`,
`compy-pressure-dart validate` / `spectra` / `alias` replace `b03`-`b05` (`compy_pressure.dart_noise`). The commands
reproduce these scripts' outputs exactly (METHODS.md section 8). Kept as a record of what was run first.

Run folder on the Mac: `~/Desktop/ComPy/runs/depth_limits_DART_2026-12-10/`. Order:

| script | env | what |
|---|---|---|
| `s01_inputs.py` | compy | adapter: rule-V atlas + native window spectra -> gauges.csv, spectra.npz, floors, static limits (< 500 / > 1000 m, and the 350 m check) |
| `compy-pressure-depth-limits run --config run_final.json` | compy, PYTHONPATH = this checkout | the run (paths in the JSON are those of the Mac) |
| `s03_roundtrip.py`, `s04_hydrophone_check.py` | compy | Figure 1, roll-off check, IG-shape and outlier checks |
| `s05_stats_limits.py` | compy | coverage table, Hs check, Figures 2-3, limits vs static |
| `b03_validate.py` | compy-analysis | DART StationXML / data validation |
| `b04_dart_spectra.py` | compy-analysis (h5py) | DART spectra, alias check against XO.LA23 (raw APG on /Volumes/DATA_bruitfm) |
| `b05_fig4_fig5.py` | compy-analysis | Figures 4-5 |
