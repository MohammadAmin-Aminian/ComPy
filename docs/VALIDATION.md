# ComPy 1.3.5.1 validation record

This record says what has been checked in this release, how, and what has not
been checked. Tests give evidence for the properties they check; they are not a
guarantee that there are no defects. The record of ComPy 1.2.1 is kept as
history in [history/VALIDATION_1.2.1.md](history/VALIDATION_1.2.1.md).

## Automated tests

`MPLBACKEND=Agg python -m pytest -q`, from a clone installed with
`.[dev,pressure,groups]`: 1337 tests passed on 8 December 2026
(Python 3.12, macOS).
With the wheel installed in an empty environment and the package sources removed
from the clone, 1317 of them pass; the other 20 need files that only the clone
holds (the policy and source lists of `pressure/docs/`, or the source files
themselves).
The tests use synthetic or small stored data; no test needs a waveform archive.
CI runs the suite on Linux (Python 3.10 to 3.13) and on macOS (Python 3.12),
checks lint and format with the pinned ruff, builds the wheel, uses it outside
the checkout and runs five of the offline examples. Windows is not tested.

## Checked against an independent answer

| Part | Check | Result | Where |
|---|---|---|---|
| Elastic forward model (`compy.inversion.dram`, `impedance`) | Global-matrix solution in 50-digit arithmetic, 60 random models, 150 to 5000 m of water (run of 12 November 2026) | Agree to 3.6e-7 and 2.8e-8 | [report, 3.2](inversion_overhaul_2026-11/REPORT.md), `scripts/e01_forward_checks.py` |
| Forward models | Exact half-space formula, matrix exponential, a second propagator, the two codes against each other | Pass within the tolerances of the tests | `tests/test_alternative_inversions.py`, `tests/test_inversion.py` |
| Water-wave wavenumber | Residual of the dispersion relation | Pass | `tests/test_alternative_inversions.py` |
| Stacked compliance | Known transfer function: bias at low coherence, Bendat & Piersol error, gravity terms and their sign, gain | Pass | `tests/test_compliance_corrections.py` |
| Covariance from the windows | Scatter of independent stacks | Pass | `tests/test_inversion_auto.py` |
| Inversion (`compy.inversion.auto`) | Calibration of the credible intervals over synthetic stations, with truths drawn from the prior (run of 12 November 2026, ComPy 1.3.0) | Coverage as stated for every parameter type on four station types; 5 of 67 parameter rows just outside | [report, 5](inversion_overhaul_2026-11/REPORT.md), `scripts/e03_sbc.py` |
| Native-rate spectra of the atlas | White noise of known level, a large tide, `scipy.signal.welch` | Level within 1.5 dB; Welch equal to 1e-9 | [PRESSURE_ATLAS.md](PRESSURE_ATLAS.md), `tests/test_pressure_atlas.py` |
| Rayleigh-wave gain | Synthetic event of known scale | Pass | `tests/test_scientific_correctness.py` |
| The whole chain | `examples/6_End_to_end_synthetic.py`: known crust, tilt, noise and 48 transients; the gates refuse all 48 windows | Compliance within 1.1 % of the truth (median 0.6 %); true Vs inside the 5 to 95 % band at the resolved depths | `tests/test_audit_2026_11.py` (record, gates, compliance); the example prints the Vs comparison |

Example 6 makes its data with the forward model and the gravity term that it
later uses. It tests the processing chain, not the physics of either.

The numbers dated 12 November 2026 come from the runs named, not from the test
suite, and were not repeated for this release.

## Compared with other estimates on real data

These show agreement between methods, not accuracy against a standard.

* Rayleigh-wave gains of `compy_pressure` against those of ComPy 1.2.4 at four
  gauges: 1.4 to 1.9 % higher; the microseism gains of three of them are given
  beside them ([PRESSURE.md](PRESSURE.md)).
* Thickness of the soft-sediment unit against the GlobSed v3 map at 92 stations
  on thin sediment (run of 12 November 2026): rank correlation 0.66, median ratio
  1.09, 79 % within a factor of 3 ([report, 7.3](inversion_overhaul_2026-11/REPORT.md)).
* The native-rate pressure spectra against the 1.25 Hz product of stage A at
  YV.RR01: within 0.2 dB at 3 to 200 s ([PRESSURE_ATLAS.md](PRESSURE_ATLAS.md)).

## Compared with published studies (December 2026)

Limits for agreement were fixed before the runs. Not all were met.

* Cascadia, 15 stations, against the sediment model of Ruan et al. (2014), from
  Rayleigh waves: the compliance that ComPy measures agrees in level with that
  predicted from their model (geometric mean ratio 1.19 for 12 calibrated
  gauges), but the station-by-station rank correlation, 0.54, is below the
  limit of 0.7. The shear travel times through the sediment agree (median ratio
  0.90), no better than those of the CRUST1.0 prior, so this is no evidence for
  the inversion.
* Alaska, 21 stations, against the models of Zheng et al. (2024), from
  compliance and converted waves. The default inversion runs at 18 of them. The
  other three are shelf stations with 1 km of slow sediment in CRUST1.0, where no
  model satisfies the rule that Vs never decreases with depth, so the run stops
  (`--allow-vs-decrease`, `monotonic=False`). Over the 18, the median travel time
  to 1 km agrees (ratio 1.00) and the data move the profiles from the prior toward
  theirs, but only 11 of the 21 agree within 30 % (limit 14). With the three run
  without the rule, the median ratio is 0.95 and the count stays 11. The rank
  correlation of the travel times, 0.57, misses its limit of 0.6, and the
  velocities at 100, 300 and 500 m differ by median factors of 1.6, 1.6 and 2.0
  (limit 1.3, met only at 1 km).
* Seven of the ten Alaska stations outside 30 % are shelf sites at 83 to 262 m.
  There the published models predict a compliance 2 to 8 times larger than ComPy
  computes, and where the value was saved (six stations) the median stacked
  coherence over the inverted frequencies is only 0.18 to 0.43: these are not
  reliable compliance measurements. In the archive run the inversion still
  labelled five such stations good, because the quality label does not test the
  data.
* Depth by depth the two often differ by more than ComPy's 95 % intervals: where
  ComPy flags a depth as resolved, the published value is inside them at 14 of 33
  station-depth pairs for Zheng et al. and 11 of 20 for Ruan et al.
* At the deep differential gauges of Alaska the published models predict a
  compliance 1.4 to 2.7 times smaller than ComPy measures; both studies
  calibrate these gauges with teleseismic Rayleigh waves but obtain different
  gains, and the cause is not settled.

The compliance curves and gains of these two comparisons come from an earlier
archive run (wider window gates, a pressure-response correction at the
differential gauges); only the inversions were run with this release's code.

## Not verified

* No absolute reference for a pressure-gauge gain, and no comparison of the Vs
  profiles with drilling or refraction at the same sites; no independent check
  of crustal Vs at 1 to 5 km.
* The gravity and wave-attraction terms are checked as formulae, not against a
  measurement.
* The response of many differential pressure gauges below about 0.01 Hz is not
  the one in their StationXML. `compy.response_check` tests it, and stage E can
  repeat the inversion on a corrected curve; neither proves which is right.
* A slope error of the compliance curve twice the allowance biases Vs below
  3 km by 2 to 7 % (report, section 5). Vs of 4.1 to 4.6 km/s at 2 to 5 km at
  four RHUM-RUM stations is faster than gabbro and not explained.
* Rule V of the atlas takes two columns that ComPy does not compute
  (`f_hi_data_hz`, `dpg_validated`); see [PRESSURE_ATLAS.md](PRESSURE_ATLAS.md).
* The results on real data cannot be repeated from the repository alone: the
  waveforms are not distributed and not all of them are open.
* The campaign scripts under `pressure/scripts/` are records of past runs and
  are not tested as programs for new data.
* The deployment-specific publication layouts in `compy.plotting` are not
  covered by the scientific tests.

## Sources of the method

Aminian et al. (2025), *GJI*, [10.1093/gji/ggaf253](https://doi.org/10.1093/gji/ggaf253);
the other papers behind each choice are cited in [INVERSION.md](INVERSION.md),
[COMPLIANCE_BAND.md](COMPLIANCE_BAND.md), [PRESSURE.md](PRESSURE.md) and
[PRESSURE_DEPENDENCE.md](PRESSURE_DEPENDENCE.md).
