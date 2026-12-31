# Changelog

## Unreleased

### New pressure gauges: search and partial download

- `compy_pressure.acquisition` and the command `compy-pressure-acquire` (`search`, `probe`, `plan`, `download`, `maps`): seafloor
  hydrophones, DPG, APG and DART at 23 FDSN centres and GeoNet, compared with the archive; samples prove that data exist;
  a few days spread over each record are downloaded, tested and kept if they pass; resumable, with disk limits.
- `compy_pressure/reference_data`: catalogue of 3,392 gauges (2,497 new ones with data) and the stations of the archive.
  Corrected on 31 December: 113 archive stations of the whole-archive audit were missing (2,604 new gauges became 2,497).
- **Depth limits per ocean** (Pacific, Atlantic, Gulf of Mexico and Caribbean, Indian): `pressure_noise_limits(..., set="depth", ocean="Atlantic")`,
  `compy_pressure.atlas.ocean_limits`. The swell comes from 293 wave buoys; the global set is unchanged and stays the default.
  [docs/OCEAN_LIMITS.md](docs/OCEAN_LIMITS.md). Tests: `tests/test_ocean_limits.py`.
- **Latest PPSDs and maps**, [docs/ppsd_latest](docs/ppsd_latest/README.md): one PPSD on a common grid for 326 gauges (with those of the branch
  `feature/independent-spectra`) and 215 wave buoys at their own water depth; all 293 buoys at 30-500 m; maps now and later. Tests: `tests/test_ppsd_latest.py`.
- Guide for the work at IPGP (what, why, what to run): [docs/IPGP.md](docs/IPGP.md).
- Report of all this with the models and limits: [docs/reports](docs/reports/seafloor_pressure_2026-12-31.pdf).
- [docs/ACQUISITION.md](docs/ACQUISITION.md): numbers, sizes, maps now and after, number of days; `docs/acquisition`: brief,
  one-command script, networks, other sources. Tests: `tests/test_acquisition.py`.
- Sources outside the FDSN centres (`others`, `fetch`, `examples`; `acquisition.waves`, `acquisition.wave_figures`): 139 places
  with seafloor pressure and, in a separate list, 442 places with sea-surface records (USGS, OOI, FRF, CDIP, NDBC, AODN, EMSO,
  Zenodo). Readers without netCDF4, SDS and StationXML output, percentile spectra for records in short bursts, figures of the
  sea surface and of what it predicts at the seafloor. `ppsd`: PPSDs of these gauges and of 141 buoys at eight depths. Tests: `tests/test_acquisition_waves.py`.

### Noise limits as coefficient tables (Peterson form)

- `compy_pressure.atlas.depth_limits_formulas` and `compy-pressure-depth-limits formulas`: coefficient tables
  (`P = A + B log10(T)` per period band) of three limit sets. The deep and shallow sets are static; their thresholds
  are settings (default 1000 m and 500 m). The depth set is `max` (or `sum`) of a wave term and a floor term. The wave
  term is the 5 %/95 % sea-surface table sent down with the explicit wavenumber of Guo (2002) or Eckart (1952), checked
  against Newton: at most 0.79 % / 0.12 dB for Guo. The floor term carries a depth law in 2-10 s when the regression on
  depth is significant (+2.26 / +1.53 dB/km on the real gauges).
  - Fit: continuous breakpoints chosen automatically within a tolerance (1.5 dB), knots refined at the worst point,
    NaN gaps not bridged.
  - Outputs: CSV/LaTeX/Markdown/JSON tables, fit report, wavenumber check, floor regression, max-vs-sum table and five
    figures.
  - Settings: the `formulas` section (`FORMULA_DEFAULTS`), including `surface_exclude_gauges` (gauges left out of the
    sea-surface statistics only).
- `compy_pressure.pressure_noise_limits(period, depth=None, kind, set, rule=None)` reads the tables shipped in
  `compy_pressure/reference_data` (real run of 15 Dec 2026, 418 gauges).
- `compy-pressure-depth-limits inputs --shallow-max-m --deep-min-m --percentiles`: extra static sets and percentiles,
  added to `static_limits_all_columns.csv`. The default output is unchanged.
- `docs/limit_formulas`: tables, figures, the comparison without the YR hydrophones in the sea-surface statistics, and
  `run_real.sh` (one command on the real inputs). Method in `METHODS.md` section 9. Tests:
  `tests/test_depth_limits_formulas.py`.

### Depth-dependent noise limits and DART bottom-pressure data (BRUIT-FM)

- `compy_pressure.atlas.depth_limits` and the command `compy-pressure-depth-limits` (`run`, `synthetic`): seafloor
  pressure spectra to surface elevation and back by linear free-wave theory (reuses `swell.wavenumber`), validity masks
  (SNR above a floor per sensor type or per gauge, cosh(kh) cap, usable band of the sensor, IG band, swell band only
  where detected), surface percentiles by basin, latitude, hemisphere and season and sensor type with site counts,
  record days and short records, limits at target depths combined with the floor (`max` default, `sum`).
  `METHODS.md`; tests `tests/test_depth_limits.py`; figures `docs/figures/`.
- `compy_pressure.dart`, `compy_pressure.dart_inventory` and the command `compy-pressure-dart` (`inventory`,
  `download`, `convert`): NCEI recovered BPR CSV, NDBC real-time files and netCDF metadata; miniSEED + StationXML
  `DA.<WMO>.<deployment>.UDH`; LO-RES records refused. `FORMAT_ASSUMPTIONS.md`; tests `tests/test_dart.py`; inventory
  of 9 Dec 2026 in `docs/dart/`.
- `h5py>=3` added to the `pressure` and `dev` extras (DART netCDF metadata).
- Verification pass (10 Dec 2026): bias bound of the surface estimate corrected in the documents (0.46 dB at 10 dB
  SNR, not 0.41); `depth_class` stratum in the surface statistics; NCEI files without header lines accepted (position
  from the netCDF or the inventory); `dart.pressure_resolution` reports the recorder step and its white floor
  (DART spectra are a flat resolution floor below about 60-100 s, `FORMAT_ASSUMPTIONS.md` section 7).
- Real data (10 Dec 2026): `compy_pressure.atlas.depth_limits_inputs` and `compy-pressure-depth-limits inputs` (gauges,
  spectra, station-balanced static limits and floors from a rule-V atlas build and the native window spectra; notch-held
  floor); `compy_pressure.atlas.depth_limits_checks` and `compy-pressure-depth-limits checks` (response roll-off in the
  bins used, 7D DPG against APG, outlier screen, coverage per bin, Hs of the percentile curves, limits next to the
  static limits, report figures); `depth_limits.target_surface` (depth-matched or pooled statistics),
  `depth_limits.taper_long_edge` (smooth end of the IG band, `limits.taper_decades`, default a quarter decade; 0 keeps
  the hard edge), `statistics.exclude_gauges` (gauges left out of the statistics, with a reason each).
  `compy_pressure.dart_noise` and `compy-pressure-dart validate`, `spectra`, `alias` (DART noise spectra, recorder
  floor and usable band; DART-like versions of a high-rate APG for the aliasing check). `dart.convert` cuts the rows
  after recovery before gridding (a repeated hour in 52406). Tests `tests/test_depth_limits_real.py`,
  `tests/test_dart_noise.py`; the clean commands reproduce the ad-hoc run of the same day exactly.
- All recovered DART records (11 Dec 2026): `dart.convert(wmo=...)` reads DART I files (`dNNN_...`, WMO station
  from the inventory); `dart_noise.spectra_of_converted` lists a record without any full window (0 windows) instead of
  stopping; new `dart_noise.pressure_quantum` (grid spacing of the recorder values: 10.29 Pa up to 2014-15, finer than
  1 Pa after). Report `docs/reports/dart_all_2026-12-11.pdf`, figures and tables `docs/figures/dart_all/`.
- Additions only: no existing function, default or result changes.

### Pressure atlas: coverage of the gauges

- `compy_pressure.atlas.coverage`: `rejected_windows_per_network`, `windows_used_and_lost` (windows rejected by the
  window screens per network and reason, and windows lost with removed channels); `depth_distribution` and
  `depth_summary` (depth classes of all gauges and of each sensor type); `seafloor_hypsometry`, `seafloor_share`,
  `seafloor_median_m` and `compare_with_seafloor` (the depth of the gauges against the area of the world's seafloor
  from a global grid such as GEBCO). Additions only; tests in `tests/test_pressure_coverage.py`; docs in
  `docs/PRESSURE_DEPENDENCE.md`. Reasons for a rejected window: no level, clipped, dead sensor, edge days, day screen.
- They refuse a gauge or used channel missing from a table, a missing network, a repeated `seed_id`, a used column
  that is not boolean or has gaps, reasons that do not add up, grid cells that are not finite. They warn about gauges
  in no depth class (percentages stay over all gauges); `depth_summary` leaves depths that are not finite out.

### Corrections to the entry of 1.3.5.1

- The entry of 1.3.5.1 said that the whole code had been read line by line, and that the YV run was the only stored
  run cleaned with `DEGLITCH`. Both statements are corrected in the entry below: the reading covered the two packages,
  the pipeline, the examples and the tests, and the whole-archive run also removed glitches at part of its stations.
  The file inside the tag `v1.3.5.1` keeps the earlier wording. No code changes.

## 1.3.5.1 — 2026-12-08

Corrections and documentation. The code of the two packages, the pipeline, the examples and the tests was read line by
line before this release (not the stored scripts of past runs under `pressure/scripts` and `docs/`); the defects found
are corrected, each code defect with a test. "Check before upgrading" lists every change after which the same command on
the same data can give another result. No stored result of an earlier release was recomputed.

### Check before upgrading

- `compy_pressure` has no default data folders. Give `--data-dir` and `--inventory-dir` (or the function arguments), or set
  `COMPY_PRESSURE_DATA_DIR` and `COMPY_PRESSURE_INVENTORY_DIR`; without them the commands stop with a message. The microseism
  campaign takes the data folder from its argument, the manifest row or the variable.
  `reference_data/microseism_baseline_stations.csv` no longer holds folders of the author's computer (8 rows keep relative
  campaign folders). Because the file changed, microseism diagnostics saved with the earlier packaged file fail the hash check
  of the comparison: compare them with the earlier release, or run them again.
- Atlas band rule: a response with no value inside the tolerance now gives an empty band (`response_band_hz` returns
  `(inf, 0.0)`; before, `(nan, nan)`, read as "no limit"). A response node that is NaN or minus infinity beside the pass
  band no longer makes the upper limit NaN. An unknown band-rule name is an error.
- `atlas.groups.remove_level_offset` returns all NaN for a gauge without a value at every reference period (before, the offset
  came from whatever periods were finite). `reference` chooses the periods.
- `atlas.swell.fit_wave_plus_floor`: a floor that no gauge constrains is NaN in `floor_db` and does not enter
  `threshold_loss_db`; the fitted values are in `floor_fit_db`, used for prediction as before. Gauges without a floor label are
  left out. A floor label that the fit has not seen gets the mean of the constrained floors only, and
  `atlas.swell.depth_of_loss_m` returns NaN for a NaN loss (before, an error).
- `pipeline/b_clean.py` ends with an error, after writing its outputs, when the tilt estimate failed in every hour it tried.
- Stage B: the earthquake mask is the union of the spans of all events (`compy.cleaning.earthquake_spans`,
  `merge_spans`). Before, an event whose span ended inside the span of an earlier, larger event ended that span early,
  so windows inside a large earthquake's span were kept; local-event spans inside an earthquake span did the same in
  `compy.preprocessing.remove_coherent_noise`. Stage B and C outputs change for a record with overlapping spans.
- Stage B deglitching: a tail shorter than 3 d is treated with the block before it (before, the last days of a segment
  were not treated); a segment shorter than 3 d is reported as not tested (`deglitch_untested` in `summary.json`, and
  `deglitch_blocks` counts tested blocks only). The periodic-glitch template is no longer shifted by half a sample.
- Stage B stops when the earthquake catalogue is missing and cannot be requested from the USGS, or when it does not
  reach within 30 d of both ends of the data (before, it went on with whatever spans it got). `summary.json` records the
  catalogue.
- `compy.inversion.dram` and `compy.inversion.propagator`: no overflow for a deep layer stack in shallow water. Before,
  in water shallower than a few hundred metres, models whose half-space lay deeper than about 350/k (26 km at 300 m of
  water, 9 km at 100 m) gave a compliance of 0 or an error and were silently dropped by the samplers. Finite results are
  bit-identical, so deep-water stations do not change; shelf stations of an archive inversion change if rerun (not
  recomputed here). A compliance that is not positive is refused.
- `compy.cleaning.periodic_template` builds the template from the unclipped data (the 6-MAD clip is kept for the period
  search only), so a glitch larger than about 6 MAD is removed whole instead of being cut. Only stage B with
  `DEGLITCH=True` and example 1 change, in blocks with such glitches: the stored YV run and the stored whole-archive
  run (glitches were removed at part of its stations) were not recomputed; their cleaned traces, `template_rms` and
  all compliance and inversion results downstream would change where glitches exceed 6 MAD.
- Exclusive gate: a bin that no accepted window kept has compliance NaN (before, the gravity term alone);
  `ComplianceResult.to_csv` leaves such bins out with a warning. Stages E and G leave out a monthly stack with a NaN
  bin; the stage C summary (`median_relative_uncertainty`, median coherence and phase) and its leak-factor fit use only
  measured bins; `compy-invert` leaves such bins of a stage C `.npz` out and prints their number (before, it stopped
  with "eta must be finite and positive"). The default inclusive gate is unchanged.
- `estimate_compliance` and `calculate_compliance`: `uncertainty_theory` is the error of the measured part only, as in
  `stacked_compliance`; it is smaller by eta/measured (about 1.1 above 15 mHz, 1.2 to 2.5 at 5-7 mHz, more below).
- Stage C `run_gain`: when the 0.9 stack is valid with fewer than 500 windows and the 0.8 attempt fails, the 0.9 stack
  is returned (before, no result), so such stations get a compliance file for that gain.
- Stage C `--end`: the epoch `compy` gain needs at least three calibration events before the end (`EPOCH_MIN_EVENTS`);
  with fewer the epoch falls back to the PressureQC or nominal gain and a line is printed. New summary key `epoch_gain`.
  A rerun of a stable-epoch result that had one or two events writes no `compy` epoch file.
- `pipeline/f_figures.py`: `gain_sampled` of `stations.json` and `table1.csv` uses the gain of the inverted stage C
  result (before, the Rayleigh gain or 1), which changes stations inverted on the PressureQC gain. `n_windows` and the
  500-window minimum use the inverted result, so a station whose `compy` result has fewer than 500 windows is now
  rejected.
- `compy-invert --band` on a stage C `.npz` keeps the measured bootstrap covariance whenever the selected bins lie
  inside the measured frequencies (before, a band typed with fewer digits lost it); a band beyond them falls back to the
  default covariance with a warning.
- `minimum_structure.crawford_thin_layers` moves the nearest growth edge onto each interface of the reference, so each
  thin layer takes the Vp and density of the one layer it lies in (edges now hold the interfaces, e.g. 500 m instead of
  474.4 m). The minimum-structure results of the YV table in `docs/ALTERNATIVE_INVERSIONS.md` change if rerun (not
  rerun).
- `invert_occam` bounds Vs by Vp/sqrt(2) (before, 0.98 Vp, which allowed a negative bulk modulus); new keys
  `target_chi2`, `reached_target`. The Occam cross-check of `examples/deep_crust_inversion.py` changes (chi2 13.64/16 to
  12.13/16, largest Vs change 418 m/s), and so does its curve in `examples/plot_deep_posterior.py`.
- `rayleigh_calibration` with `tilt_method='tiskitpy'`: quiet intervals at about 6-10 degrees of oblique tilt are no
  longer refused as "Invalid CleanRotator projection" (norm tolerance 1e-3). Accepted events are unchanged, but a
  station median can change, or a gain appear, at stations with such tilts.
- Atlas day screen: a band's same-day peer median uses only peers whose usable band covers that band, and only they
  count towards `min_peers`; with too few, a deep gauge falls back to the 30 dB self test and a shallow gauge is not
  tested. A rebuilt atlas differs in `screen_days.csv`, `screen_days_summary.csv` and the screened products of gauges
  with blind peers.
- `atlas.native.process_channel` decides the location code over all chunks of a call: windows of chunks that hold only
  another code are left out (`windows_other_location`), and several codes without the seed id's raise the `ValueError`
  even across chunks. The 1-Hz branch divides out the high-pass correctly: levels rise by 1.2e-4 dB at 1260 s, under
  1e-5 dB below 1000 s.
- Atlas: a blank or text `pa_units` cell no longer passes the unit check (channel removed, "StationXML input units not
  pressure"). In `atlas.classify` short sensor and brand keys must not follow a letter ("precision" no longer matches
  "sio"). The stored builds give the same result.
- `atlas.thresholds.best_split_groups` and `split_by_period` leave out gauges without a group, with a warning (before,
  they entered the threshold but not its interval). `atlas.groups.order_groups_by_depth` leaves gauges without a depth
  out of the medians (before, their group was numbered deepest); a group with no depth is an error.
- `atlas.swell.fit_wave_plus_floor(free_slope=True)`: `threshold_loss_db` is (surface - mean floor) / slope, and NaN for
  a slope that is not positive; it grows by 1/slope against 1.3.5.0. The fixed-slope default is unchanged.
- `compy_pressure.tilt`: a 1 Hz trace off the whole-second grid by more than 1 ms is interpolated onto it (before,
  dropped silently), so tilt PPSDs can gain days. `tilt/summary.json` carries a fingerprint; summaries without one are
  recomputed once on the next `compy-pressure-tilt` run.
- `archive.discover_waveforms(seed_ids=...)` also finds a file named with location 00 whose header has a blank location,
  when the blank id is asked. The `ppsd` module command and calls without records gain such channels (before, skipped or
  `FileNotFoundError`).
- Nearby test: a day is common to two stations only if both cover at least `minimum_daily_coverage_hours` (12 h) at the
  same time. Common days, the daily, frequency and pair tables, `nearby_median_difference_db` and possibly the status
  change for gauges with partial days at different hours.
- `compy-pressure-approved-noise-model` leaves out windows of constant data (a bin below the PPSD floor) with a warning;
  a range of only such windows stops with the existing error (before, a model at about -3077 dB).
- `compy.anomaly`: the common-mode permutation test shuffles stations in sorted order (an unsorted caller can see p move
  by Monte Carlo noise); the `monthly_drift` slope is fitted on calendar months (with a gap the rate was inflated, 1.58
  %/month for a true 1 %); `Changepoint.index` points into the caller's arrays when NaN samples precede the step
  (before, off by one per NaN).
- `local_p_check`: an event is not screened out by its own entry in `--screening-catalog`. A band's polarity is 0 when
  the onset difference turns the phase by more than `polarity_tolerance_deg` (`polarity_timing_limited`) or when the
  phase resultant is below 0.5 (`phase_resultant`). Stored polarity counts and majorities change on rerun; gains and
  outcomes do not.
- `local_p_check` without `--water-depth` uses the depth and position of the vertical epoch that covers the event; an
  event whose epoch has no depth is rejected (`no_water_depth_for_epoch`). Identical when all epochs share one position
  and depth.
- Microseism diagnostic: a UTC day with fewer than 12 windows cannot pass the Saikia daily reference (it stays in the
  daily table). `selected_days`, the selected stack and station-day totals can change for stations without about 24
  windows a day.
- Coverage plans: the sample rate is compared per epoch (a rate change at an epoch boundary no longer blocks every
  epoch); an interrupted product with no finished chunk covers nothing; relative registry cells resolve against the
  source root; an interval that holds no PSD window is a sub-window remainder (before, a supplement that failed, and
  `ok=False` on every rerun).
- Coverage supplements that start at a product's end start at its last window + step, so a merged PPSD has the windows
  of one computation over all data (1-2 more windows per boundary). Supplement task ids change, so a campaign recomputes
  them once.
- `coverage_channels.csv` has the `check_*` columns whenever any channel has checks (before, missing when the first
  channel was a seismometer). `quality_review` sorts conflict issues, so rows with two or more conflicts get a new,
  stable `evidence_fingerprint`; a decisions file made against such a row must be remade.
- `table_audit.method_disagreement` also compares the local-P and peer-offset multipliers: on the shipped table the
  count rises from 61 to 74.
- Legacy `plot_psd_windows`, `plot_psd_windows_processing_stages`, `plot_coherogram`, `plot_coherogram_thresholds` no
  longer taper each window before Welch: vertical PSDs rise by about 3.3 to 4.3 dB (now level with pressure and the
  Peterson models), the coherogram shading against -170 dB and 25 dB moves with them, and coherence changes slightly.
- Legacy `plot_autocorrelation` returns Neff with Gelman's truncation for every layer (white noise of 2000 draws: about
  1800-1930, before about 100). Legacy `plot_inversion_density` builds its heat map only from draws after burn-in.
- `Posterior.save` and `InversionResult.save` keep the whole stem: `site.v1` writes `site.v1.npz` and `site.v1.json`
  (before, `site.npz`, overwritten by the next dotted run); `run.npz` gives `run_profile.csv`. The same holds for
  `LiteratureMCMCResult.save` and for the figure of `compy-invert` (`XE.CC05_auto.png`; before, `XE.png`). Earlier
  dotted outputs are not renamed.
- `examples/1_Transients_EQ.py --interactive` uses `--days-per-magnitude` (default 1.5, as stage B) instead of 0.5 d, so
  its earthquake spans are three times longer; `--no-eqs` skips the USGS query there too.
- New keys only, existing values unchanged: `complete` in stage A QC files; `windows_other_location` in native product
  meta and in `compy-pressure-atlas native` status rows; `common_day` and `partial_reference_set_days` in nearby
  `comparison.json`; coherence noise levels in paired `comparison.json`; `catalogue_excluded_counts` and
  `vertical_epoch_water_depths_m` in local-P `summary.json` (`events_file` is null when no event row was written);
  `master_epochs_without_ppsd_or_evidence` in `review.json`.

### New

- `examples/8_Young_ORCA_real_data.py`: from open FDSN data (XE.CC05, 39 days) to a Vs profile.
- `examples/notebooks/ComPy_raw_to_profile.ipynb`: the same run step by step, with a figure and a check at each step,
  then the comparison with published studies, the bias test, the effect of settings, the use across an archive and the
  screening of pressure gauges. Its outputs are stored.
- `ComplianceResult.to_csv` writes the curve of the gate band as the CSV that `compy-invert` reads.
- `compy-invert --allow-vs-decrease` drops the rule that Vs never decreases with depth.

### Warnings and errors where there was silence (no computed value changes)

- Stage A: samples that are not finite are treated as gaps (before, the whole segment became NaN); a warning names channels
  for which nothing was written and response input units that do not fit the channel (both also in the QC file).
- `calculate_compliance` and `calculate_compliance_gated` warn when no gain is given (0.66 is still used).
- A warning when a window holds a single Welch segment, which disables the coherence gate.
- `auto.compliance_data` refuses repeated frequencies and a sigma of zero, and warns about a depth below 20 m.
- The "no valid prior draw" error says that the ordering rule may admit no model and how to drop it.
- Documented: the resolution bias of the stacked estimate (docs/INVERSION.md) and the comparison with two published
  studies (docs/VALIDATION.md). The comment on the gain prior no longer calls its two estimates independent.
- `invert_compliance` and `invert_compliance_broad_bounds` with explicit `vs_bounds` and no `initial_state` raise
  `ValueError` when the starting model lies outside the bounds (before, a chain frozen at the start with acceptance 0).
- `water_layer.gain_bias` warns when a model bin is past the resonance guard that `rayleigh_calibration` refuses.
- `compy_pressure.tilt`: a vertical epoch that overlaps more than one horizontal epoch gives a warning and is listed
  under `unused_horizontal_epochs` in `_workflow/tilt.json`.
- `ppsd.response_handling` warns, naming the channel and the ratio, when the response at the sensitivity frequency
  differs from the declared sensitivity by more than 5 %.
- `network.run_stage`: pressure channels in multiples of the pascal (hPa, kPa, mbar, dbar, psi ...) are printed and
  listed under `unsupported_pressure_units`; they are still not processed.
- `anomaly`: a phase residual with unknown `n_averages` says that 1e4 was assumed and that the significance may be too
  high (`n_averages_assumed`), with a warning.
- `microseism_campaign.run_station` warns when `start`, `days`, `master_dir` or `data_dir` are given but a saved paired
  run is reused, and points to `--fresh-pair`.
- `diagnostics.error_budget` warns with fewer than 3 monthly stacks and returns `months_available`; the confidence and
  multistation figures then say "no monthly term".
- `examples/0_Download_data.py` stops with an error naming the channels and first gaps when the interval has a gap or
  overlap (before, traces entirely NaN). `examples/2_Rotation.py` prints the span left out when the input is not a whole
  number of windows.

### Fixes

- `examples/6_End_to_end_synthetic.py`: the injected transients are now large enough and placed so that the gates refuse all 48
  windows that carry one (before, none of the 48 was refused). The example reports which windows were hit and which were
  refused. Its numbers change: 503 of 576 windows accepted, compliance within 1.1 % of the known curve (median 0.6 %). Its
  docstring says that the record is made with ComPy's own forward model and gravity term.
- Stage B and `compy.preprocessing.remove_coherent_noise` report what they could not do: failed tilt hours, an unrotated segment,
  windows cleaned without the avoided spans or not cleaned at all (warnings, new keys of `summary.json`, `fallbacks` argument).
- `compy-pressure-tilt` and the `ppsd` module command also take the waveform folder from `COMPY_PRESSURE_DATA_DIR`.
- Atlas band rule: an empty cell of `dpg_validated` no longer counts as verified; settings given in part keep the other defaults;
  `add_limits` can be applied twice; `compy-pressure-atlas band-rule` applies the rule of the configuration. Under rule V a
  warning lists the DPGs without `f_hi_data_hz` or `dpg_validated` (the band applied to them is unchanged).
- Dependence analysis: missing labels and non-finite values are left out with a warning instead of emptying a table; a NaN score
  is no longer an improvement in `forward_selection`; the permutation test counts ties; `plot_skill_by_period` leaves untested
  periods blank and works with one period. `find_swell_peak` has an optional `reach_s`.
- `pipeline/run_inversions.py`: the station lock is an `flock` released by the system, so a leftover lock file no longer
  blocks a station; stations held by another queue and failed inversions are listed and retried by the next call, and a
  station that another queue just finished is not redone; `ready()` waits for a stage C rerun instead of inverting the
  old summary. Reruns after an interrupted queue can therefore invert more stations.
- Stage A: a chunk that stopped part-way is marked `"complete": false`; `a_fast.py` and `a_download.py` redo its days on
  a rerun (before, the station was marked done with days missing), and `run_bdc.py` does not start later stages for it.
- `pipeline/f_figures.py`: Fig. 3 shades the stored band of the reference station's result; the Fig. 8 frequency axis
  and the Fig. 7 compliance axis grow to show every inverted bin (shallow stations).
- `station_starting_model` fills the deepest row for RR28, RR29, RR34, RR36 and RR38 with the deepest Vs (before, 0
  m/s).
- `rayleigh_calibration`: the title of panel b of the comparison figure shows the station gain (median of event gains)
  or "unresolved"; the dashed curve's legend gives the gain it uses.
- `nearby_test.run_nearby_test` and `infragravity_test.run_infragravity_test`: a target or epoch that fails is skipped
  with a printed line, the others are saved, and the first error is then raised. A single-target call raises as before.
- `anomaly.to_markdown` escapes `|` in the text, so rows with `|Z/P|` keep their columns. `compy-pressure-tilt` reads
  daily `NET.STA.LOC.CHA.YYYYMMDD.mseed` files (before, every triplet failed).
- `group_noise_model`: heat maps with no group of 3 stations are drawn empty instead of raising; depth labels not in
  `DEPTH_ORDER` form their own groups instead of being dropped (a table of only such labels no longer divides by zero).
- `microseism_compare.markdown_report` builds its sentences from the rows: without RR52 or a C07W difference those
  clauses are left out (before, `StopIteration`), the RR52 sentence gives the network median, and a single phase family
  is not called a split.
- `table_audit`: the network gain summary says "rise with depth" for a positive coefficient.
  `audit_plots.plot_infragravity_residuals` draws every basin with data and no longer raises when the four main ones are
  absent.
- Legacy spectra figures: the PSD and coherence images run forward in time; axes say "Squared coherence"; stage labels
  follow the order of stage B; the pressure panel of `plot_spectrogram` is "BDH", its colour bars carry units, each
  channel uses its own sampling rate; `plot_transfer_function` says P/Z.
- Legacy spectra figures: `plot_psd_processing_stages` runs with current SciPy/ObsPy;
  `plot_psd_windows_processing_stages` works with fewer than 51 windows and warns when windows are dropped;
  `plot_coherence_windows` gives a clear error when a window is shorter than `nseg`.
- Legacy figures in `compy.plotting.spectra` and `compy.plotting.inversion` no longer change the session: colour maps
  are set per image and font sizes inside `rc_context`; `plot_inversion_density` no longer draws bars into the caller's
  axes.
- `diagnostics.plot_window_levels` shows the exact percent change (+30 % instead of +26.2 %); `plot_periodicity` plots
  the quantity named by `value` or raises; `plot_tilt`'s colour bar says "Windows".
- `diagnostics.plot_phase_diagnostic` names the stations it leaves out and widens the bias axis to show every range;
  `plot_compliance_stability` keeps a month with one NaN bin and its legend says what the bar measures.
- `auto.station_figure`: the default depth range reaches the deepest allowed Moho below the seafloor (`moho_bounds[1]` +
  `sediment_max` + 500 m; before, 2000 m shallower with the default).
- Legacy `plot_inversion_summary` draws instead of always crashing; `plot_inversion`, `plot_inversion_with_start` and
  `plot_inversion_density` work with fewer than 1000 draws and raise a clear error when no model is below the threshold;
  `plot_inversion_density_all` works on Matplotlib 3.9 and later.
- Legacy serpentinization figures: the band is the plotted Vs band mapped through `serpentinization()` (2.5 times wider
  than before), axes are labelled in m/s and m, and the fresh-peridotite line is at 4200 m/s (before, 4500 m/s, also in
  `plot_publication_figure`). Empty depth rows of the density figures are 0 and the colour bar says "Relative
  probability".
- `examples/5_Pressure_QC.py` takes `COMPY_PRESSURE_INVENTORY_DIR` and stops with a usage message when no inventory
  folder is given (before, a traceback). `examples/plot_deep_posterior.py` no longer uses the deprecated shim.
- `pipeline/fetch_catalog.py --help` prints the help and exits (before, it started the download). The message of
  `compy_pressure.rayleigh_dispersion` for a missing `disba` no longer names an extra that does not exist; the install
  lines of four pages of `pressure/docs` no longer name such extras either.

### Documentation, packaging and tests

- New validation record, `docs/VALIDATION.md` (the 1.2.1 record is in `docs/history/`). README: why ComPy, support, what the
  full network run needs, the XE calibration command, the earthquake-mask and gain values of the snippets, the CC11 table, how
  the archive count splits. The module tables are complete and the examples page names the extras and the legacy examples.
- The frequency limits and the dependence results are described as the code computes them (limits per channel, 3 h of context at least,
  which gauges each skill was computed on).
- `THIRD_PARTY_NOTICES.md`; provenance of the reference files reworded; links to a private repository removed; `Licence.txt` and
  an SPDX line in every module of the packages and the pipeline.
- CI also runs on macOS and runs the end-to-end example. The development status is "Beta". The source distribution no longer
  holds `docs/images`, `docs/results` and the figures of `pressure/`.
- New tests in `tests/test_fixes_1_3_5_1.py` and `tests/test_new_user_1_3_5_1.py`.
- Docstrings say what the code does: the free-air constant of releases before 1.2.0 in
  `legacy_wave_attraction_correction` (also in the user guide), the lowest-pole default of `response_check`, the model
  cut at `max_depth` in `dram`, the bounds of `metropolis`, class edges in `atlas.dependence`, skipped networks in
  `atlas.groups`.
- `pipeline/README.md` and stage E give the gain prior of the default inversion (Gaussian 5 %, 20 % for the nominal
  response); the ±15 % and 0.6-1.4 bounds belong to the 1.2.x variants. `docs/INVERSION.md` gives the block length of
  the slow terms.
- `docs/PRESSURE.md`: station gains include accepted Mw 6-7 events. The tilt module says that tilt PPSDs of non-L bands
  read 1 to 6 dB low between 2.5 and 4 s. The local-P method page states how many band gains rest on less than one
  resolution cell.
- `docs/ALTERNATIVE_INVERSIONS.md` says that its minimum-structure column and the Occam comparison were computed with an
  earlier release; `pressure/docs/rayleigh_paper_figure.md` that its stored figures show the older title. The anomaly
  module states the null of its synchronous-step significance; `examples/README.md` gives the run time of example 4.
- Tests that could not fail now can: relative tolerances in place of absolute ones that passed a wrong answer, expected
  values not taken from the function under test, inputs that reach the branch the test is named after (atlas band rule,
  leak-corner correction, gravity limits, pressure tests); a missing `disba` is an error, not a skip; one test no longer
  needs numpy 2.
- Eight public functions that no test ran have a test with an independent answer
  (`tests/test_review_untested_public.py`). New tests for the stage B spans, the shallow-water forward model and each
  corrected module.
- README, user guide and method pages state what the code does: the clipping rule of stage A, the README block of step 3
  (earthquake and local-event spans merged, as in stage B), the coherence thresholds of stage C, the bootstrap
  covariance of the default inversion, `compy-invert` under `compy.inversion.cli`, the station-service request made
  when no water depth is given, the tilt term and the chain starts in `docs/INVERSION.md`, the gauge counts behind the
  group models in `docs/PRESSURE_ATLAS.md`, and which atlas build each kH value of `docs/COMPLIANCE_BAND.md` comes from.
- `welch_averages` says that it uses the large-number limit of Welch's formula: the count is 1.3 % low for the four
  segments of a default window, so the Bendat and Piersol error is 0.7 % too large (the safe side). The value is
  unchanged.

## 1.3.5.0 — 2026-12-04

### Pressure atlas: dependence analysis

What controls the noise of the gauges of an atlas, as tested software. The analysis was developed in the pressure-noise
project on 3 December 2026 (the dependence matrix asked for by W. Crawford, then the tests by period and by physics).
Additions only: no existing function, default or result changes; no new required dependency.

- `compy_pressure.atlas.dependence`: classes from numbers (`classes_from_edges`, `classes_from_quantiles`,
  `merge_small_classes`); `dependence_matrix`, where cell (Y, X) is the percentage of the gauges of class Y that are also in
  class X, with the number of networks behind each cell, and `difference_test`; bias-corrected Cramér's V (`cramers_v`,
  `association_table`), Theil's U (`theils_u`, `fixed_by_group`) and the link left inside the networks
  (`within_group_link`: conditional mutual information against labels shuffled inside each network).
- `compy_pressure.atlas.network_skill`: tests that leave one whole network out. `level_skill` (ridge regression on class
  columns or on a broken line, `hinge_columns`), `class_skill` (logistic regression), `flexible_level_skill` (random forest,
  as a ceiling), `wave_plus_floor_skill`, `skill_by_period` (every period of the spectra, alone or added to a reference
  model), `forward_selection`, `between_group_share` and `within_group_contrast` (two classes compared only inside the same
  network and stratum).
- `compy_pressure.atlas.thresholds`: `best_split`, `best_split_groups` and `split_by_period` find the limit of a variable
  that the data choose, the two gauges it lies between and its spread when networks are resampled; `tree_rules` and
  `tree_skill` for small decision trees scored on networks left out.
- `compy_pressure.atlas.swell`: linear wave theory on arrays (`wavenumber`, `relative_depth`,
  `bottom_pressure_loss_table_db`, `depth_of_loss_m` in closed form, `surface_equivalent_db`) and the two-curve model
  `wave_plus_floor_db` with `fit_wave_plus_floor` and `predict_wave_plus_floor`: surface waves reduced by the theoretical
  loss, added in power to a floor (one per sensor type when asked).
- `compy_pressure.atlas.dependence_figures`: `plot_dependence_matrix`, `plot_skill_by_period`, `plot_level_against_loss`,
  `plot_depth_limit_by_period`, `set_period_axis`, `add_frequency_axis`.
- scikit-learn stays optional (extra `groups`); it is imported only by the class tests, the trees and the random forest.
- Tests in `tests/test_pressure_dependence.py` (38, synthetic data with known answers); example
  `examples/7_Dependence_analysis.py` (offline, a few seconds, run by CI from the installed wheel).
- Verification against the project: from the saved class labels and band levels the new functions give back the tables of
  the run of 3 December 2026: the matrix of 27 classes (percentages, counts and networks, exactly), Cramér's V of 37
  classifications, Theil's U, the share fixed by the network, the skill of 30 classifications on left-out networks and the
  forward selection (differences only at the rounding of the saved tables; 5259 values compared).

### Documentation

- New page `docs/PRESSURE_DEPENDENCE.md`: methods, equations, examples, results on the archive of November 2026 and limits;
  links from `docs/PRESSURE_ATLAS.md`, `docs/README.md`, the README feature list and `examples/README.md`.

## 1.3.4.0 — 2026-12-02

### Pressure atlas: swell bump, spectrum groups and wave climate

Three new modules in `compy_pressure.atlas`, ported from the analysis of the pressure-noise project (November and
December 2026). Additions only: no existing function, default or result changes.

- `swell`: `find_swell_peak`, `swell_bump_table`, `bump_counts_by_depth` detect the swell bump of a median spectrum (the
  most prominent local maximum between 8 and 30 s; a bump has a prominence of at least 3 dB and a level of at least 20 dB).
  `bottom_pressure_loss_db` gives the fall of the pressure of a linear surface gravity wave with depth,
  `20 log10(cosh(k h))` with `omega**2 = g k tanh(k h)`, evaluated without overflow.
- `groups`: grouping of gauges from two level differences between three period bands (`level_difference_features`,
  `standardise`, `kmeans_groups`), with the checks used in the project: bootstrap and leave-one-network-out stability,
  a second method without features (`quantiles_from_histogram`, `remove_level_offset`, `wasserstein_distance_matrix`,
  `kmedoids`), `select_number_of_groups`, `alternative_partitions` (Ward, Gaussian mixture, HDBSCAN) and
  `predict_group_from_variable` (location study, one network left out at a time).
- `waves`: wave climate of a gauge from a wave hindcast given as arrays: `nearest_sea_cell`, `record_mean` (mean over the
  record of the gauge, at least 80 steps) and `wave_period_classes` (terciles).
- New optional extra `groups` (scikit-learn 1.3 or later, pandas); scikit-learn is also in `dev`. It is imported only when a
  function that needs it is called.
- Tests in `tests/test_pressure_swell_groups_waves.py`: analytical limits of the bottom-pressure loss (deep and shallow
  water, an independent solution of the dispersion relation), synthetic spectra with a known bump, synthetic groups
  recovered exactly, invariance of the features to a gain offset, determinism, input checks, time-window edges and
  terciles.
- Verification against the project: run on the saved inputs of the project the new code reproduces the saved swell-bump
  table (52 bumps among 323 gauges with data), the groups of 306 gauges (50, 133, 123), the agreement of the two methods
  (275 of 306), the table of the number of groups, the prediction shares, the mean wave periods of 382 gauges and the
  nearest sea cells of 788 stations (differences only at the float32 precision of the saved tables).

### Documentation

- `docs/PRESSURE_ATLAS.md`: section "Swell bump, spectrum groups and wave climate" with the methods, equations, defaults,
  examples and limits; README feature list.

## 1.3.3.0 — 2026-11-25

### Pressure atlas: rule V, validated limits

- `population.band_rule = "V"`: rule W changed by what a review of the evidence supports (four independent reviewers, 24 Nov 2026).
  DPG responses are fitted by first-order high-pass poles (`dpg_poles_s`) and divided out within a stated tolerance
  (`tolerance_period_s`) only for the response family verified against absolute gauges (table column `dpg_validated`: the
  Cascadia SIO type, 468 s instead of 30 s); other DPGs keep rule W. The DPG high limit is the level 6 dB above the gauge's own
  noise floor (column `f_hi_data_hz`), not a type-wide cap (13 Hz was wrong). Hydrophone cut-offs validated on the phase are
  never taken beyond 10 dB of response correction. Each limit carries its evidence class (`band_rule_lo_evidence`,
  `band_rule_hi_evidence`). The estimator limit stays 468 s (a 900 s option for deep absolute gauges, `apg_deep_depth_m`, is off:
  bias +1 to +2 dB on steep spectra). The first-bin minimum record is `population.min_windows`; 28 windows (42 h) is the advised value.
  Tests in `tests/test_pressure_atlas_band_rule.py`.

### Documentation

- README: the atlas figures are the map of the 381 gauges and the global noise model with the published reference curves.
- Citation: title of the toolbox and the Zenodo DOI of the archive (see CITATION.cff).

## 1.3.2.1 — 2026-11-25

Corrections from the audit of 20 and 21 November 2026 (the audit report is with the software paper;
the tests are in `tests/test_audit_2026_11.py`). No formula changes, and no result of the runs kept in
`docs/results` changes: none of their stations has a response that changes between two touching
StationXML epochs, and their archives hold no day file at another rate apart from XE.EE02, which was
already excluded.

### Stage A (`pipeline/a_preprocess.py`)

- **Response epochs.** A continuous segment that crossed a StationXML epoch of its channel was corrected
  with the response valid at its start, for its whole length (obspy chooses the response from the start
  time of the trace). On a synthetic archive whose pressure gain doubles at the boundary, the pressure after
  it was twice too large. The segment is now split where the response changes (`epoch_boundaries`,
  `split_at`), each part gets its own response, and the times are listed under `response_epochs` in the QC
  file. Epochs that repeat the same response do not split the data. The stretch after the last epoch of a
  channel, which used to be corrected with that last response, is now dropped and listed under `no_response`.
- **Sampling rate.** A day file at another sampling rate than its neighbours was appended to them sample by
  sample (`join_day_files` compared start times only) and decimated with the same factors, which put the
  data on a wrong time axis without any message. Traces at different rates are no longer joined, and a trace
  whose rate is not `OUT_RATE` times the product of `FACTORS` is left out, reported on stderr and listed under
  `wrong_rate` (`decimate_segment` raises `WrongRate`; a driver that replaces `decimate_segment` to handle
  several rates is not affected).
- **No data.** A station without any day file (wrong archive path, network, year or code) printed
  "0 days, 0 to do" and the stage ended with exit status 0; the failure appeared one stage later as
  "no usable segments". Stage A now stops with a message that names the folder it searched.

### Configuration and runners

- `pipeline/config.py`: the default archive was a drive of the author's machine. It is now `<run folder>/SDS`
  (`COMPY_SDS` and the configuration file override it as before). **Runs that relied on the old default must
  set `COMPY_SDS` or `SDS`.**
- `a_fast.py`, `a_download.py`, `run_inversions.py` create `logs/` in the run folder; without it they stopped
  with `FileNotFoundError`, `a_fast.py` after having copied a whole station.

### Commands

- The nine `compy-pressure*` commands go through `compy_pressure._commands`. Started without the `pressure`
  extra (pandas, openpyxl) or the `maps` extra (cartopy), a command now ends with one line that names the
  extra to install; in 1.3.2.0 eight of the ten commands of a plain `pip install` ended with an import
  traceback.
- `compy-invert`: a CSV without the columns `freq_hz`, `compliance`, `uncertainty`, with a non-numeric or
  non-positive value, or with fewer than three frequencies gets a message that says so (it was
  `StopIteration` or a `ValueError` about vectors). `--gain-sigma 0` is refused; it was taken as "not given"
  and replaced by the default prior without a word.

### New example

- `examples/6_End_to_end_synthetic.py`: fourteen days of synthetic pressure and vertical displacement of a
  known crust go through the window selection, the band choice, the stacked compliance, the covariance from
  the windows and the Vs inversion, and the result is compared with the known model. It needs no data and
  runs with the public interface of 3.2.0. Its compliance part is a test
  (`test_end_to_end_example_recovers_the_known_compliance`). It shows one property of the estimator that was
  not documented: with 1024-sample Welch segments (1.22 mHz) the stacked compliance is high by about 0.6 %
  (median over the band; 1.4 % at most) because the pressure spectrum falls steeply inside each frequency
  bin; the difference is 3 % with 512 samples and 0.15 % with 2048. The default is unchanged.

### Documentation and messages

- The deprecation warning of the ComPy 1.2.x names and the user guide said they "will be removed in ComPy
  1.3.0"; they are still present, and the message now says "a later major version".
- README and user guide: Numba is installed with disba, so it is not optional in practice; the speed-up of the
  compiled forward model, measured again, is about 75 times for the default 20-layer model (4 µs against
  330 µs), not 140 times. Installation from the wheel of a release, what the wheel contains (not the
  pipeline, not the examples) and which commands need an extra are now stated.
- `fetch_catalog.py` said stage D uses the M ≥ 7 events; it uses Mw ≥ 6 teleseisms.
- `docs/README.md` and the README tree list the pressure-atlas results folder.
- Paths of the author's machines (home folders, the data drive) removed from the pressure-gauge history notes
  and from the archived run scripts under `docs/results`; the scripts of the October runs now show
  `/Volumes/DATA` where the drive was named.

### Pressure atlas: rule W, two limits per window

- New `compy_pressure.atlas.band_rule` and option `population.band_rule = "W"` (default `"atlas"`: the band of the
  channel table, so the November 2026 atlas is unchanged). Every window gets a low and a high frequency from the
  instrument and from the window: sampling rate, StationXML response (3 dB), a self-noise cap by sensor type taken from
  the gauges (APG 0.745 Hz, DPG 13 Hz), the Welch resolution of the estimator (468 s), the context of the window
  (300 s), the pressure-vertical phase cut-off of the hydrophones and the DPG time constant (300 s).
  `compy-pressure-atlas band-rule` writes a channel table with the limits and what set each of them
  ([docs/PRESSURE_ATLAS.md](docs/PRESSURE_ATLAS.md)). Tests in `tests/test_pressure_atlas_band_rule.py`.

## 1.3.2.0 — 2026-11-20

### Pressure atlas in the package

The global pressure-noise atlas, until now analysis scripts on the local branch `analysis/pressure-atlas`, is a
tested package: `compy_pressure.atlas` and the command `compy-pressure-atlas` ([docs/PRESSURE_ATLAS.md](docs/PRESSURE_ATLAS.md)).

- `native`: one estimator for native-rate pressure spectra from SDS day files, 0.02 to 1260 s (3-h windows,
  2700-s Welch segments, 1/4-octave power means; long periods from a 1-Hz copy high-passed at 0.2 mHz so that the
  tide cannot leak). Replaces the join of the ObsPy 1-octave PPSDs and the 1.25 Hz product.
- `geography`: distance to the coastline and to the shelf break (200 m isobath) and the 1000 m isobath, Natural
  Earth 1:10 m (the 1:50 m coastline used before misses small islands: IM.H11 950 km -> 53 km).
- `cube`, `screens`, `models`, `figures`, `pipeline`: window screens, channel cascade with reasons, P-Z
  calibration, day and band screens, station-balanced models with Peterson-style fits, standard figures.
- `cli`: `native` (one sequential reader and a pool of workers, resumable; stops when the archive disappears),
  `distances`, `build`.
- Fixed in the line fits carried over from the atlas: a breakpoint between two samples was always placed on the
  first; it is now placed on the better of the two, so the models need fewer segments.

Corrected after the review of 19 November 2026, before the release:

- `native`: a window keeps the response of the epoch that contains its start (the windows of up to two days
  after an epoch change carried the response of the earlier epoch); traces at another sampling rate than the plan
  are left out and counted instead of being cut and scaled wrongly; two location codes under one channel code are
  no longer mixed.
- `native` memory: a worker holds about 3.7 GB on a 250 Hz channel. The default of `--workers` is 4 (it was 8) and
  the documentation no longer suggests 12; thirteen workers exhausted a 48 GB machine.
- `geography`: the cut of the Natural Earth bathymetry polygons along the antimeridian and the poles counted as
  shelf break (a gauge at 0 N, 179.5 E was 0.1 km from it).
- Screens: the deployment-edge screen is searched over at most a third of the record from each end (one loud day
  in the middle of a 30-day record removed all of it); a channel without a gauge id is its own gauge (it was
  removed as a second channel); a missing or zero lower band limit means no limit (the models stopped at 891 s
  without the column, and a gauge with a limit of 0 dropped out of every model).
- Models: when the line fit cannot reach its misfit target it keeps the best fit found (it could fall back to one
  straight line).
- New option `population.level_gate_usable_band_only` (default off: the selection of the November atlas is
  unchanged), for not judging a channel in a level-gate band outside its usable band.

### Compliance band ends at kH = 4

Stage C searches the band up to 0.8 f_c (kH = 4.0) instead of f_c, the limit the inversion has applied since
1.3.0 ([docs/COMPLIANCE_BAND.md](docs/COMPLIANCE_BAND.md)): the papers place the limit between 0.7 and 1.4 f_c, the
pressure of the archive leaves its infragravity plateau at kH = 4.27, and above 0.8 f_c the coherence falls from
0.95 to 0.76 and 0.45. **Compliance changes** only at the 77 of 287 archive stations whose band ended above
0.8 f_c: the band now ends at 0.78 f_c (median), 0.8 % more windows, and the compliance of the kept bins moves by
-0.01 % (median). Vs does not change. `BAND_MAX_FRACTION_FC = 1.0` restores the old search.

### Documentation and figures

- README: the worked example and the results use the latest Young ORCA run (stages A-D of 13 November with
  1.3.0, inversion of 16 November with 1.3.1) in [docs/results/xe_young_orca_2026-11](docs/results/xe_young_orca_2026-11/README.md);
  a map of the whole-archive inversion; the pressure atlas, with the figures of the native-rate build of 20
  November 2026 (381 gauges of 21 networks) in the README and in [docs/PRESSURE_ATLAS.md](docs/PRESSURE_ATLAS.md).
- Atlas figures: the groups of a model figure are drawn in physical order (depth classes from shallow to deep,
  not alphabetical), and the title of the density figure gives the number of gauges of the models.
- `pipeline/f_figures.py` (figure 6): the side panels shared one level axis with the coherence panel, so the
  pressure and acceleration band levels fell outside it and the panels were empty; each has its own axis now, and
  the window times are shown as dates.

## 1.3.1.0 — 2026-11-18

First release since 1.2.9.0; it also carries the changes of 1.3.0.0, which was merged on
13 November 2026 but not released on its own.

### The old project name is gone

The pressure package came from a separate repository under another name (see
`pressure/HISTORY_README.md`); that name is now removed from the code, the data
labels and the documentation. Its GitHub links stay, because the archived
repository keeps its name.

- The gain label of the pressure-package calibration is now `pressure`
  (`GAIN_SIGMA`, `results.GAIN_LABELS`, stage C and E). Stage C writes
  `<STA>_compliance_pressure.*`; results saved earlier under the old label must
  be renamed to be read.
- `config.PRESSURE_GAINS` replaces the old gain-table setting;
  `compy_pressure.SOURCE_VERSION` and `SOURCE_COMMIT` replace the old version
  constants; the coverage cache schema is `compy-pressure-coverage-sources-v1`
  (old caches are rebuilt).
- Default data folders point to `~/Desktop/ComPy/data`; scripts use the conda
  environment `compy`.
- `pressure/HISTORY_README.md` and `pressure/HISTORY_CHANGELOG.md` replace the
  old project's README and changelog; the old name in prose is now `PressureQC`.

Correction of the default inversion after the Young ORCA run of 13 November 2026.
**Vs results change** where the earlier result had a velocity decrease with depth.
Compliance estimates do not change.

- **Moho rule on the whole crust.** `require_moho_jump` now rejects a model whose
  mantle Vs is not above the Vs of every layer above it; before, only the layer
  directly above the Moho was compared (`dram.breaks_order`). Applies to
  `auto.SeafloorModel` and `dram.CrustalModel`.
- **Monotonic rule**, new and on by default in `auto.SeafloorModel`
  (`monotonic=True`): Vs does not decrease with depth between the seafloor and
  the mantle. Set `monotonic=False` for ridge axes and melt bodies. Why and with
  what effect: [docs/INVERSION.md](docs/INVERSION.md), section 4.
- Both rules apply to the whole layer grid (`SeafloorModel.ordered_vs`), so the
  prior of the Moho depth stays as stated.
- `station_figure`: depth on a linear scale (was logarithmic); twelve sampled
  models drawn with the median; legend moved off the profile.
- `auto.load_result` reads results saved by 1.3.0.0 as `monotonic=False`.

Effect on Young ORCA (26 stations, 19 interpreted): the median profiles have no
spike near 1.5 km and no velocity drop near 6.3 km. Vs at 2-5 km changes by less
than 2 % (median 3.76 km/s before and after). The unresolved top 300 m of
basement follow the ordered prior and are 15-28 % slower; Vs at 0.7-1.5 km falls
by 8 % (3.36 to 3.10 km/s). Chi-square changes by less than 1 at 24 stations and
rises by 3.3 at WC04 and by 10.3 at CC02 (337 windows, not interpreted), where
the earlier result had a slow lower crust.

## 1.3.0.0 — merged 2026-11-13, released as part of 1.3.1.0

Result of the inversion overhaul of November 2026
([docs/inversion_overhaul_2026-11/REPORT.md](docs/inversion_overhaul_2026-11/REPORT.md)).
**Vs results change.** Compliance estimates do not change.

### New default inversion

- `compy.inversion.auto`: `invert`, `SeafloorModel`, `compliance_data`,
  `model_from_crust1`, `InversionResult` (profile with a resolved flag,
  per-parameter resolution, quality label), `load_result`.
- `compy.inversion.errors`: `stack_covariance` (bootstrap covariance of a stacked
  compliance curve from its windows, with slow level and tilt terms),
  `default_covariance`, `usable_bins`.
- `compy-invert`: the inversion from the command line, on a stage C result or a CSV.
- `compy.plotting.auto.station_figure`: data and fit, residuals, Vs with prior and
  reference, and what the data constrain.
- [docs/INVERSION.md](docs/INVERSION.md) rewritten; the 1.2.x note is
  [docs/INVERSION_1_2x.md](docs/INVERSION_1_2x.md).

### Changes of defaults, each with its effect

| Change | Why | Effect |
|---|---|---|
| Stage E runs `auto` instead of `final`, `main`, `final_h2` | see the rows below | new files `<STA>_auto.*`; the 1.2.x variants run only when named |
| Errors: bootstrap covariance + tilt + smooth term; no 1 % independent floor | measured scatter is 0.2-0.4 %, correlated between bins; level and slope are what is uncertain | median chi-square/N rises from about 0.4 to about 1; deep Vs intervals reflect the slope allowance |
| Prior: ln Vs Gaussian about the reference (CRUST1.0), not flat with second-difference smoothing | the smoothing extrapolated the shallow gradient to the bounds in unresolved layers | unresolved depths return to the reference with the prior width |
| Moho depth is sampled (30 % prior) instead of fixed at CRUST1.0 | a 1-degree Moho is a weak constraint for oceanic crust | crustal thickness carries its uncertainty |
| Vp from the mafic line with a 7 % sampled factor, per upper and lower crust; density from Carlson & Raskin (1984) with a 3 % factor; no single free Vp/Vs | compliance measures stiffness; one Vp/Vs of 2.1 for all layers gave lower-crust Vp above 8.5 km/s | Vs at 2-5 km about 10 % higher than in 1.2.8 at the YV stations |
| Sediment density from the Nafe-Drake curve instead of 2000 kg/m3; sediment P modulus sampled (15 %); thickness up to 2000 m | thin sediment acts through rho Vp^2 | sediment thickness changes; shelf and slope stations fit |
| CRUST1.0 sediment of 500 m or more joins the reference, prior sigma 0.5 | igneous reference cannot stand for kilometres of sediment | 7D.J09B (shelf) and 7K.AN3 (slope) fit and converge |
| Gain: Gaussian prior, 5 % (calibrated) or 20 % (nominal), instead of uniform bounds | two independent calibrations agree to 2-3 % with tails | no pile-up at the gain bounds; a pulled gain is reported |
| Band: bins above 0.8 f_c and bins with inflated bootstrap scatter are dropped | the estimate collapses where the pressure signal no longer reaches the seafloor | 7D.J09B loses its bins above 34 mHz |
| Convergence: sampling repeats until R-hat <= 1.05 and ESS >= 400 | no manual tuning | run time 1.5 to 10 minutes per station |

### Fixed

- `pipeline/a_preprocess.py`: when the clipped or dead spans of two channels lay less than
  one sample apart, cutting them raised `ValueError('startime is larger than endtime')` and the
  whole chunk (up to six days, all channels) was lost. Found on XE.CC10 and XE.EC05; the same
  chunk of EC05 was lost in the run of October 2026. Other chunks are unchanged.

- `pipeline/c_compliance.py`: the saved curve stopped at 40 mHz (`OUTPUT_BAND`) while
  the band and the monthly curves went on at shelf stations, so stage E lost its
  month-to-month covariance there (7D.J09B). The saved range now reaches the band edge.

- `compy.response_check.scale_leak_poles` replaced ObsPy's pole objects by plain complex
  numbers, so the scaled channel could not be written to StationXML. It keeps the type now.

### Checked against the papers (November 2026)

[docs/paper_check_2026-11/REPORT.md](docs/paper_check_2026-11/REPORT.md): the pipeline
compared stage by stage with Bell et al. (2015), An et al. (2017), Doran & Laske (2021),
Mosher et al. (2021) and the originals of Crawford et al. (1991, 1998), Zha & Webb (2016),
Ruan et al. (2014), Deng et al. (2022) and Webb et al. (2026). No formula had to change.
**Default results are unchanged by this check.**

- `pipeline/c_compliance.py` writes `response_check` to the station summary: the leak
  corner of the pressure gauge that fits the Z/P phase, and the compliance bias it implies.
  Nothing is applied.
- `pipeline/e_invert.py`: variant `auto_phase`, the default inversion on the curve corrected
  for that leak corner. A check, not the default.
- `compy.inversion.dram.ruan_vs`: the sediment Vs profile of Ruan et al. (2014), an
  alternative for `SeafloorModel(sediment_vs=...)`.
- The gravity terms of `compy.compliance.gravity_corrected_compliance` are documented
  against the original of Crawford et al. (1998).

### Added to existing modules (defaults unchanged)

- The `dev` extra installs Numba, so the test suite runs the compiled forward model
  (the inversion tests take 1.5 minutes with it and 8 without).

- `pipeline/c_compliance.py` saves `cov_rel`, `cov_freqs`, `cov_usable`, `slow_level`,
  `slow_tilt` with each result (new keys only).
- `dram.ComplianceData.build`: `random_cov`, `tilt_rel`, `smooth_rel`, `smooth_length`.
- `dram.sample`: `gain_sigma` (Gaussian gain prior); a model may define `log_prior`.
- `pipeline/f_figures.py`, `g_report.py` use the `auto` result when it exists and the
  `final` result otherwise, so earlier run folders still build.

## 1.2.9.0 — 2026-11-09

Merges PRs #21 (ComPy 1.3 audit), #22 (pressure-gauge audit) and #23 (whole-archive audit and
research). **Default results are unchanged**; the only default behaviour change is a new
stage C output file (`<STA>_window_levels.npy`).

### Research on the whole-archive results (PR #23, second part)

[docs/audit_2026-11-data/RESEARCH.md](docs/audit_2026-11-data/RESEARCH.md): the tide as a
pressure-only reference, the DPG leak corner from the tide, the search for unusual
coherence and events, stress tests, and the decision record.

- `pipeline/c_compliance.py` saves `<STA>_window_levels.npy` for the accepted windows
  (`SAVE_WINDOW_LEVELS`, default on). This adds a file only; all numbers are unchanged.
- `pipeline/d_calibrate.py`: opt-in `PRESSURE_SIGN` (`-1`, `+1` or `"phase"`, from the
  stage C Z/P phase). Default unchanged.
- `compy.response_check.correct_compliance` and `scale_leak_poles`: apply a fitted
  pressure-response correction, to the compliance or to a StationXML channel.
- Scripts `r01–r08` and the per-station leak-factor table
  `docs/audit_2026-11-data/data/dpg_leak_factors.csv`.
- **Fixed:** the K1 tidal ratio of `s03_dpg_tide.py` used the response at the M2
  frequency.

### ComPy 1.3 audit (PR #21)

Audit for ComPy 1.3: [docs/audit_2026-11/REPORT.md](docs/audit_2026-11/REPORT.md).
**Published results are unchanged:** the default estimator is bit-identical to 1.2.8.0, and
all 61 archived compliance files are recomputed from their stacks to 2e-16.

### Added

- `compy.anomaly`: automatic detection and ranking of anomalies and correlations:
  - changepoints, tidal and solar periodicity of series and of accepted windows,
    pressure-level dependence and regimes;
  - network common mode, synchronous steps and PSD-level outliers;
  - epoch mixing and inversion gain pull;
  - instrument-response models fitted to the residual Z/P phase, with the compliance bias
    they imply;
  - a Monte Carlo of the coherence-gate selection bias.
- `compy.timefreq`: per-window spectra, coherence, admittance and tilt direction from
  plain arrays.
- `compy.results`: a loader for archived stage C and E products.
- `compy.noise_models`: Peterson NLNM/NHNM and Webb pressure bounds, without ObsPy.
- `compy.plotting.diagnostics`: 13 diagnostic figures (coherograms, error budget, monthly
  stability, phase diagnostic, tidal maps, common mode, anomaly ranking and more).
- `stacked_compliance(..., gate="exclusive")`: a per-bin coherence gate without the
  upward selection bias of the default gate. It is opt-in, and `pipeline/c_compliance.py`
  reads `COMPLIANCE_GATE` from the run configuration.
- `stacked_compliance_from_spectra`: the same estimator on precomputed spectra.
- Example scripts:
  - `examples/audit_diagnostics.py`, for archived results;
  - `examples/audit_waveform_diagnostics.py`, for cleaned MiniSEED.

### Pressure-gauge audit (branch `pressure-audit`)

[pressure/docs/audit_2026-11/REPORT.md](pressure/docs/audit_2026-11/REPORT.md). No gain,
response, score or class changes.

- `compy_pressure.water_layer` (ObsPy-free):
  - the water-layer P/a ratio and its analytic sensitivities to sound speed, phase
    velocity and depth;
  - the calibration bias when the water column or crust is wrong;
  - a log-ratio multiplier fit;
  - the depth-mean in-situ density.
- `compy_pressure.table_audit`: anomaly scan of the QC/calibration master table:
  - gain outliers and method disagreement;
  - polarity;
  - depth confounding;
  - Godin outliers;
  - channels hidden from Test 1;
  - invalid peer offsets.
- `compy_pressure.audit_plots`: five figures.
- `pressure/scripts/pressure_audit_2026_11.py`, with a copy of the PressureQC v1.2.0 master
  table (local paths removed).

### Whole-archive audit (branch `audit-archive-data`)

[docs/audit_2026-11-data/REPORT.md](docs/audit_2026-11-data/REPORT.md): the tests of the
two audits above, run on the whole-archive data (287 inverted stations, 17 networks).
**No default changes:** every archived stage C result (657 files) is reproduced
bit-for-bit through `stacked_compliance_from_spectra`.

- `compy.response_check` (NumPy only, tested):
  - fits the pressure-response corner factor to the residual Z/P phase;
  - predicts the tidal amplitude ratio and the compliance bias it implies;
  - fits tides in hourly counts, with gaps and a spline drift;
  - derives the pressure sign from the compliance phase.
- `docs/audit_2026-11-data/scripts/` (s01-s07): stage C restack (inclusive and exclusive
  gates), phase vs instrument metadata, DPG tide test, which sensor stepped, anomaly scan
  with stage D cross-checks, tilt vs tides, figures.
- `examples/audit_waveform_diagnostics.py`: the docstring says to read tilt from stage A
  data (on cleaned data the azimuth splits into two bands).

### Fixed

- `stacked_compliance` no longer mixes windows with different frequency axes silently,
  and counts rejection reasons of custom criteria instead of raising `KeyError`.
- `compy.streams` imports ObsPy lazily, so `compy.compliance` works without ObsPy.

## 1.2.8.0 — 2026-11-05

**Stage E results change:** every variant of `pipeline/e_invert.py` now requires Vs to
increase across the Moho. Without this rule, the last crustal layer was faster than the
mantle in 7 to 81 % of the draws at eight YV stations. The library default is unchanged,
so published scripts repeat.

### Added

- `compy.inversion.literature_mcmc`: Monte Carlo inversion with the parameterizations of
  Zha & Webb (2016) (`ZhaWebb2016Model`) and Zheng et al. (2024) (`Zheng2024Model`), run by
  `sample_literature_model`.
- `compy.inversion.minimum_structure`: `invert_minimum_structure`, the minimum-structure
  inversion of Crawford (2004), which smooths Vs itself, with `crawford_thin_layers`.
- `compy.inversion.impedance`: a forward model by surface-impedance recursion, written
  independently of `propagator` and tested against the exact half-space and a
  matrix-exponential solution.
- `pipeline/e_alternative_inversions.py` runs these on one station's stage C result.
- Stage E variants `final_brocher` (Vp from Vs by Brocher 2005) and `final_crust1` (Vp and
  density fixed from CRUST1.0), to compare with the free Vp/Vs of `final`.
- `CrustalModel(require_moho_jump=True)` and `invert_occam(moho_jump=True)`, both off by
  default.
- `docs/ALTERNATIVE_INVERSIONS.md`, with these methods compared on eight YV stations.

### Fixed

Fixes from running every OBS network of the archive. Results of stations that
already worked are unchanged, sample for sample.

- Stage A: a piece ending before the next 0.8 s grid point no longer fails its
  chunk ("startime is larger than endtime"); invalid day files such as day 366
  of a non-leap year are skipped; sampling rates within 1e-5 of a nominal value
  are snapped to it so segments can merge; channels exceeding 2^23 counts in over
  half of their blocks (32-bit digitizers, absolute gauges) use a 32-bit clip
  level; data outside every StationXML epoch loses only its segment, listed under
  `no_response` in the QC file.
- Stage B: non-finite samples become gaps; gaps left between cleaning windows
  can be written to MiniSEED.
- Version-tagged names replaced, old names still work with a DeprecationWarning:
  `invert_compliance_beta` -> `invert_compliance_broad_bounds`,
  `plot_inversion_v2` -> `plot_inversion_summary`,
  `plot_inversion_beta` -> `plot_inversion_with_start`,
  `plot_inversion_serpentinization1` -> `plot_inversion_serpentinization_panels`.
- Unused variables and imports removed; mutable default argument removed.
- Every public function and class has a docstring. `compy_pressure` checkpoints that compare
  the package's code checksum will see new code once.

## 1.2.7.0 — 2026-11-02

A correctness pass before full-data reprocessing: a code review of the
package, a test of every real-data example, and a pipeline run from raw data.
Results of the existing workflows are unchanged.

### Fixed

- **`correct_tilt`, `remove_coherent_noise` and `estimate_tilt_angles`
  failed on float32 traces.** TiSKitPy needs complex128 cross-spectra. Float32
  traces are what stage A writes, and what FLOAT32 MiniSEED holds. Inputs are now
  copied to float64; float64 input gives bit-identical results.
- **`correct_tilt` per-hour cleaning (`clean_horizontals=True`, the default)
  failed at 1.25 Hz:** TiSKitPy's default spectral segment does not fit a 1-h
  window. When it does not fit, the segment falls back to one sixth of the
  window (with a warning), and `spectral_window_s=` sets it explicitly.
- **Pipeline stage F:**
  - it crashed on a reference station without stage B/C output (`fig04_tilt`);
  - it crashed on a short record without a monthly stack (`fig06`, IndexError) or without clean windows (NameError);
  - Fig. 3 now states the gain and its source, and says "uncalibrated" for the nominal response.
- **One rule for the gain source** (`e_invert.result_label`: Rayleigh,
  PressureQC, nominal) is now shared by stages E, F and G, which each had a copy.
- `plot_coherogram_daily` took every channel's sampling rate from `st[3]`.
- `compy.compliance` no longer imports Matplotlib or the FDSN client at load
  time. They are imported only where used.
- Stale provenance string `compy.Rotate` in `compy_pressure/tilt.py` summaries.

### Added

- `correct_tilt(..., skip_failed=True)` keeps windows that TiSKitPy cannot
  rotate (e.g. tilt above its 20° limit, as on XE CC11 before it clipped). They
  stay uncorrected, with NaN angles and a warning, instead of aborting the
  record. The default still raises.
- Example 1 runs unattended with the method of stage B (periodic template with
  a fold-strength test, outside earthquake spans) on every channel.
  `--interactive` keeps TiSKitPy's PeriodicTransient, which prompts for clip
  levels.
- Example 2 follows the paper: hourly rotation without per-hour cleaning, then
  `remove_coherent_noise` in windows of up to 24 h.

### Verified

- 830 tests pass on Python 3.10 and 3.13; ruff 0.16.9 clean.
- Examples run with a fresh wheel install:
  - synthetic, reproducible and Vs inversions;
  - pressure QC;
  - FDSN download (RESIF YV.RR52);
  - transients (RR52);
  - rotation (XE CC11);
  - Vs inversion of CC11;
  - calibration (CC11; correctly unresolved with one usable event).
- `run_pipeline.py --fetch` was run from raw SDS (CC11) through stages 0–G.

## 1.2.6.0 — 2026-11-02

One `compy` package with consistent names, inversions started from CRUST1.0,
a reorganised repository, and an end-to-end check of the pipeline from raw
data. Every ComPy 1.2.x import keeps working, with a deprecation warning, and
numerical results are unchanged.

### Verified for this release

- The PR #16 restructure gives bit-identical results to 1.2.5 on XE CC11. Compared were:
  - stacked compliance and its errors;
  - the data covariance and forward model;
  - a seeded DRAM run;
  - the legacy solver;
  - serpentinization.
- 824 tests pass on Python 3.10 and 3.13.
- `pipeline/run_pipeline.py --fetch` was run from one month of raw CC11 SDS data
  through stages 0, A, B, D, C, E, F and G in a new run folder. The figure
  stage was also run on the full XE results.

### Fixed

- **Pipeline stage F** crashed when the reference station had no Rayleigh-wave
  calibration (`KeyError: 'compy'`), for example when its record contains no
  M ≥ 7 event. It now uses the same gain as stages C and E (`compy`, then
  `compy_pressure`, then `nominal`; `f_figures.result_label`). It skips the window
  figures when the station has no compliance at all. Regression test:
  `tests/test_pipeline_figures.py`.

### Documentation

- The README no longer opens with the all-station Vs heat map.


### One `compy` package with consistent names

- The nine top-level modules are now one package, one module per processing
  step: `compy.streams`, `compy.cleaning`, `compy.preprocessing`,
  `compy.compliance`, `compy.inversion` (`dram`, `metropolis`, `occam`,
  `propagator`, `models`), `compy.diagnostics`, `compy.plotting` (`style`,
  `spectra`, `inversion`, `qc`) and `compy.numerics`. `compy_pressure` is
  unchanged.
- Misspelled, non-PEP 8 and misleading names are renamed, e.g.
  `Calculate_Compliance` → `compliance.calculate_compliance`,
  `Rotate` → `preprocessing.correct_tilt`, `calc_norm_compliance` →
  `inversion.propagator.normalized_compliance`, `liklihood` →
  `inversion.metropolis.likelihood`, `final_plot` →
  `plotting.inversion.plot_publication_figure`, `ffplot.psd` →
  `plotting.spectra.plot_psd`. Names that come from Crawford's MATLAB code
  (`raydep`, `argdtray`, `gravd`, `dtanh`) keep their names. Full table in
  `docs/USER_GUIDE.md`.
- Duplicates are merged: one `rms`, one `compliance_uncertainty`, one plot
  style (`set_plot_style`, `set_plot_style_large`, which set the same
  `rcParams` as the two former `plt_params`), and the `ffplot` wrappers of
  inversion functions now point to the originals.
- Commented-out code, empty `# %%` cells and loop-progress `print` calls are
  removed. No equation, default or order of operations changed: a seeded run
  of the Metropolis and DRAM samplers, the propagator and the kernels gives
  bit-identical arrays before and after.
- Compatibility: every ComPy 1.2.x import keeps working (`import inv_compy`,
  `from compy_processing import estimate`, `compy.Calculate_Compliance`, ...)
  and warns with the new location. `compy_numerics` and the other one-to-one
  modules are the new module objects, so private names and monkeypatching
  still work. The aliases will be removed in 1.3.0.
- `save_run` records the SHA-256 of every file in the package, keyed by path
  (`compy/diagnostics.py`, ...).

### Inversion starts from CRUST1.0 at the station

- `compy_inversion.crust1_start(model, column)` maps the CRUST1.0 cell of the
  station (`crust1_column`) onto a `CrustalModel`: sediment thickness,
  thickness-weighted Vs of each crustal layer, mantle Vs and, with free
  Vp/Vs, the crystalline-crust Vp/Vs, clipped to the prior.
- `sample(..., start=, start_spread=0.1)`: the first chain starts at that
  model and the others are dispersed around it by 10 % of each prior width
  (`dispersed_starts`), so R-hat still detects unmixed chains; sampled gains
  start at 1. The start is recorded in `settings["start"]`. Without `start`,
  chains still start from prior draws.
- Pipeline stage E and `examples/4_Vs_inversion.py --crust1` start every run,
  including the prior-only run, from CRUST1.0. The results in `docs/results/`
  were computed before this change, with prior-draw starts.
- Legacy sampler: `inv_compy.crust1_starting_model(column, sublayers=1)`
  builds the `[thickness, rho, Vp, Vs]` starting model from CRUST1.0, and the
  `invert_compliance*` functions accept a `crust1_column` as `starting_model`.
- `inv_compy.Model_V2` is deprecated. Its hard-coded templates differ from the
  CRUST1.0 cell of their station:

  | Station | Template versus the station's CRUST1.0 cell |
  |---|---|
  | RR28 | crust of RR38 (700/1540/4750 m) instead of 660/1460/4510 m; mantle Vs 4190 instead of 4510 m/s |
  | RR29 | sediment 10 m instead of 80 m; crust of RR38; mantle Vs 4190 instead of 4510 m/s |
  | RR34 | sediment 10 m instead of 410 m; crust of RR38; mantle Vs 4190 instead of 4500 m/s |
  | RR36 | crust of RR38 (700/1540/4750 m) instead of 690/1530/4710 m |
  | RR38 | half-space Vs 4370 m/s (RR36's mantle) instead of 4190 m/s |
  | RR40 | crust of RR38 instead of 680/1510/4640 m; mantle Vs 4190 instead of 4360 m/s |
  | RR50 | crust of RR38 (Vs 2700/3700/4050 m/s) instead of 1180/1180/4570 m with Vs 2540/3590/3940 m/s; half-space Vs 4370 instead of 4190 m/s |
  | RR52 | crust matches; half-space Vs 4370 instead of 4310 m/s |

  In the legacy sampler the starting model also sets the Vs prior, so
  inversions run with these templates used these priors.

### Repository organisation

No code or numerical changes. Update local paths as follows:

| Before | After |
|---|---|
| `_Example/` | `examples/` (new index: `examples/README.md`) |
| `_Images/` | `docs/images/` |
| `docs/yv_compliance_2026-10-28/` | `docs/results/yv_compliance_2026-10-28/` |
| `docs/yv_inversion_2026-10-29/` | `docs/results/yv_inversion_2026-10-29/` |
| `docs/xe_young_orca_2026-10-29/` | `docs/results/xe_young_orca_2026-10-29/` |

- README rewritten as a step-by-step workflow that follows station XE.CC11;
  the API reference moved to `docs/USER_GUIDE.md`; new `docs/README.md` index.
- `environment.yml` for conda; keywords, classifiers and project URLs in
  `pyproject.toml`; DOI, ORCID, abstract and keywords in `CITATION.cff`.
- GitHub issue and pull-request templates; Dependabot for workflow actions.
- Ruff pinned to 0.16.9: newer releases also format Python code blocks in
  Markdown, and the lint result should not change with each ruff release.
- The session handoff note `docs/HANDOFF_2026-10-29.md` is removed.

## 1.2.5.0 — 2026-10-30

ComPy becomes the complete package for seafloor pressure gauges: all of
PressureQC moves in, and its calibration replaces `Pressure_calibration.py`.
This release stays in the 1.2.x series at the owner's request. It includes the
breaking calibration API change below; existing scripts must use the migration
guide or pin ComPy 1.2.4.0.

### Breaking changes

- **`Pressure_calibration.py` is removed.** Use the Rayleigh-wave calibration
  of `compy_pressure` instead (README, "Pressure calibration", has a
  migration table). Scripts that import the old module need ComPy 1.2.4.0
  (commit `7ad79c2`), the last version that has it:
  - `docs/yv_compliance_2026-10-28/scripts/d_calibrate.py`;
  - `docs/xe_young_orca_2026-10-29/scripts/d_calibrate.py`.
- **Pipeline stage D (`pipeline/d_calibrate.py`) now uses `compy_pressure`.**
  New runs can give gains that differ from 1.2.4 runs: on XE CC11, WC03 and
  EE04 and YV RR52 they are 1.4–1.9 % higher (`docs/PRESSURE.md`). Its outputs keep their
  names and keys (`compy_gain.json`, `<STA>_compy_calibration.npz` and
  `.png`), so stages C and G are unchanged. Stage F's calibration figure no
  longer assumes M ≥ 7 events or a 0 Hz first bin. New `config.py` settings:
  `CALIBRATION_BAND`, `CALIBRATION_TILT` and `CALIBRATION_DISPERSION`.

### New: `compy_pressure` and `pressure/`, all of PressureQC

PressureQC 1.3.0 (its last release; the repository is kept as a backup with
its dated reports), moved by its `integration/export_to_compy.py`:

- `compy_pressure/`, the package, holds all 40 modules and their reference
  data:
  - inventory and master table;
  - response-corrected PPSDs and plots;
  - QC tests against the Webb/Brown limits, nearby gauges and the Godin
    et al. (2013) infragravity model;
  - Rayleigh-wave, microseism and local-P calibrations;
  - tilt-corrected vertical PPSDs;
  - percentile noise models;
  - maps and network figures;
  - whole-drive coverage runs and quality review.
- `pressure/` is PressureQC's project folder:
  - `tests/` (503 tests);
  - `scripts/` (59 run and review scripts);
  - `docs/` (methods, validation notes, reviews and policies; the dated
    reports are linked);
  - PressureQC's README and changelog.

  It is laid out like PressureQC's checkout, so its relative paths still hold.
- Commands: `compy-pressure` (stages `inventory` … `rayleigh`, `all`, `view`),
  `compy-pressure-inventory`, `-tilt`, `-local-p`, `-microseism`, `-paired`,
  `-noise-model` (group noise model) and `-approved-noise-model`.
- New extras: `pressure` (pandas, openpyxl) and `maps` (Cartopy). `dev` now
  includes pandas and openpyxl.
- `compy_pressure.rayleigh_network.calibration_master`: a calibration without
  PPSDs, with each channel's StationXML as its response snapshot. It is used
  by example 3 and stage D.
- The Rayleigh network lock and the master-table lock also work on Windows.
- `_Example/3_DPG_Calibration.py` is rewritten for `compy_pressure`.
- New `_Example/5_Pressure_QC.py`: inventory, PPSDs, plots and QC tests 1 and
  3 on a synthetic gauge (offline, seconds) or on real data.
- Guide: `docs/PRESSURE.md`.

### Fixed (in `compy_pressure`, since the move)

- Calibration masters validate the station, channel selection and complete
  StationXML source set before reusing a saved table.
- `pipeline/run_pipeline.py` runs A → B → D → C → E → figures/report in one
  command, saves a run manifest and stops on failed stages. Stage A now exits
  unsuccessfully if any preprocessing chunk fails.
- Source distributions now include the pipeline and PressureQC's scripts,
  methods and tests, so the complete workflow is available from the release
  source archive as well as a Git checkout.

- The tilt-cleaned Rayleigh calibration read the channel responses from the
  PPSD folder (`<PPSD folder>/inventory.xml`) instead of the response
  snapshot. It therefore failed for a calibration without PPSDs (explicit
  snapshots, as with `calibration_master` and stage D) once tilt cleaning was
  on. This was inherited from PressureQC 1.3.0; it is now fixed, with a test.

### Tests

- `pressure/tests/`: 503 tests on synthetic StationXML and waveforms. They
  pass on Python 3.10 and 3.13; pytest finds them through `testpaths` and
  `pythonpath` in `pyproject.toml`.
- Removed with the old module:
  - `tests/test_calibration.py`;
  - the Mackenzie sound-speed and plotting-helper tests.
- The gain-without-quantization test now checks `compy_pressure`'s fit.
- New `tests/test_pressure_calibration.py` covers:
  - `calibration_master` (snapshots, channel filter, reuse, changed
    StationXML);
  - the band check;
  - tilt training from explicit snapshots;
  - stage D's catalogue conversion and figure arrays.
- The wheel check also runs `compy_pressure` outside the checkout: packaged
  reference data, console scripts and `5_Pressure_QC.py`.
- Reproduction check against PressureQC (90 gain-corrected epochs, the
  gain-corrected noise model): every output file is identical. Details are in
  PressureQC's `integration/README.md`.

## 1.2.4.0 — 2026-10-30

Integration release: every open pull request and branch is merged, the
inversion is carried through to serpentinization, and an end-to-end pipeline
is validated on a second network.

### Merged

- PR #6 (1.2.2, compliance-chain audit and YV compliance) and PR #7 (1.2.3,
  Bayesian Vs inversion), including the `inversion-improvements` branch.
- PR #5 (W. Crawford, `Pressure_calibration.py` and README). It was written
  against the pre-1.2.0 code; its conventions are ported onto the 1.2.x function:
  - explicit `zchan`/`pchan` channel codes;
  - `filt_freq1`/`filt_freq2` pre-filter arguments checked against the band;
  - Google-style docstrings;
  - no network/station constants at module level;
  - disba/Numba installation notes and a corrected README example.
- `refactor/professionalize-compy` (PR #4, closed on 2026-10-07 as superseded)
  was re-checked and is not merged. Its packaging metadata is older than main
  (version 0.2.0, Python ≥ 3.9), and its tests target the legacy
  `Roughness`/`liklihood` behaviour found defective in the 1.2.3 audit (V1, V2).

### Added

- `compy_inversion.serpentinization` and
  `Posterior.serpentinization_quantiles`. The degree of serpentinization of a
  peridotite crust is computed from Vs, linear between 4.2 km/s (0 %) and
  2.2 km/s (100 %) as in Aminian et al. (2025, Fig. 10c; Miller & Christensen
  1997), per posterior draw so that its credible interval follows.
- `pipeline/`: config-driven end-to-end scripts.
  - Stage 0: inventory and catalogue.
  - Stage A: decimation, responses, and removal of clipped or dead spans.
  - Stage B: cleaning, with optional glitch removal.
  - Stage D: Rayleigh-wave DPG calibration.
  - Stage C: compliance.
  - Stage E: inversion.
  - Schedulers that chain the stages per station. `a_fast.py` stages a slow USB archive through local disk.
- `calculate_spectral_ratio(..., zchan=, pchan=, filt_freq1=, filt_freq2=)`.
- From the XE validation run (`docs/xe_young_orca_2026-10-29`):
  - `pipeline/f_figures.py`: the figures of Aminian et al. (2025) for any network;
  - `pipeline/g_report.py`: report numbers;
  - `pipeline/a_download.py`: FDSN staging;
  - inversion queues with lock files;
  - a nominal-gain fallback for stations without calibration, with a 0.6–1.4 gain prior;
  - the paper's 500-window minimum applied when the results are collected.

### Fixed

- **F2.** The legacy serpentinization plots used (9000 − 2 Vs)/30, i.e. 0 % at 4.5 km/s and 100 % at 3.0 km/s. They now use the published caption relation: Vs = 3.5 km/s gives 35 %, not 67 %.
- **F1.** The legacy heat-map depth ticks assumed 167-m rows for profiles averaged into 100-m rows, which labelled depths 5/3 too deep. The ticks now come from `LEGACY_HEATMAP_ROW_M`, and the CRUST1.0 reference arrays keep their own row depth.
- CI was failing on the 1.2.3 branch:
  - the YV report script used Python 3.12 f-string syntax;
  - files added since 1.2.2 were not `ruff format`-ed.
- `compy.__version__` was 1.2.2.0 while the package said 1.2.3.0.
- Docstrings:
  - `remove_coherent_noise`: the sequential, conditioned removal does not depend on the channel order;
  - `legacy_wave_attraction_correction`: it gives the 1.2.0 estimator, not 1.2.2.

## 1.2.3.0 — 2026-10-29

Shear-velocity inversion, audited and rebuilt on top of the 1.2.2 compliance
chain and the `inversion-improvements` branch. Details, audit table and
validation: `docs/INVERSION.md`.

### Audit of the earlier inversion code (documented, legacy kept)

- v1 roughness `sqrt(sum(np.gradient(vs, 2)))` equals √((V_bottom − V_top)/2)
  and applied no smoothing to the published models.
- The v1 likelihood used the residual norm, not its square.
- v1 coupled Vp (Poisson 0.25) and density (Gardner) to Vs, while the paper's text says
  they were fixed.
- v1 proposals near the bounds and thickness moves were asymmetric, and the thickness
  moves did not conserve total depth.
- Pre-1.2.0 compliance also used a free-air constant of `3.07 * 10e-6` (3.07e-5).
- In 1.2, the default `alpha=0.25` is a 4 m/s Vs-jump prior, far stiffer than the data. This is now
  documented in the README.

### New module `compy_inversion`

- `ComplianceData`: a full data covariance assembled from the random error, the covariance of
  monthly (or other) sub-record estimates, a pressure-gain error common to all
  frequencies with the exact gain sensitivity of the gravity-corrected
  estimator, and a relative floor.
- `CrustalModel`: the Zha & Webb (2016) parameterization:
  - a sediment of free thickness with Hamilton (1976, 1979) Vs and Vp profiles and an optional Vs scale;
  - crustal layers doubling from 100 m to a CRUST1.0 Moho, with an optional Moho shift;
  - a mantle half-space;
  - Vp/Vs 1.85 with Christensen & Shaw density, Brocher (2005), or Vp and density fixed from a reference;
  - a hierarchical second-difference roughness prior.
- `sample` / `dram_chain`: a delayed-rejection adaptive Metropolis sampler.
  - The covariance is learned from the recent half of the chain, with a global scale tuned to 23 % acceptance; both are frozen after burn-in.
  - Delayed rejection uses the Tierney & Mira acceptance.
  - The smoothing weight is Gibbs-sampled.
  - Parallel tempering is optional; chains run in parallel processes.
- `Posterior`: rank-normalized R-hat and bulk ESS, χ², Vs-depth quantiles, and save to npz/json.
- `vs_kernels`, `sensitivity_depth` and `slice_model`: Vs sensitivity at constant
  Vp/Vs and the depth holding a fraction of it.
- `crust1_column` / `crust1_model`: read CRUST1.0 at a station.
- `Forward`: the `raydep` propagator evaluated at the seafloor only, compiled with
  Numba when installed (optional extra `fast`), about 140 times faster.

### Gain, epochs, figures (same release)

- `sample(gain_bounds=...)`: pressure-gain factor(s) sampled with a uniform prior.
- `ComplianceData.join`: several epochs of one station with their own gains.
- `ComplianceData.from_result`: build directly from a `ComplianceResult`.
- `CrustalModel(vp_vs_range=...)`: one free crustal Vp/Vs.
- `Posterior.trace_chi2`: the misfit at every iteration, including burn-in.
- Documented two errors in the publication figure code:
  - heat-map depths are 5/3 too deep relative to their labels;
  - the serpentinization formula does not match the Fig. 10 caption.

### Tests

New tests: the forward model against `raydep` and the static half-space,
the gain sensitivity, the covariance, DRAM on a truncated Gaussian, the
hierarchical marginal, tempering on a bimodal target, kernels, CRUST1.0
parsing, the fixed-Vp option and synthetic recovery.

## Inversion work (branch inversion-improvements, 2026-10-25/26)

- Sampler tuning (opt-in; defaults reproduce 1.2.1 chains draw for draw):
  per-layer `sigma_v`/`sigma_h`, Robbins-Monro step-size adaptation frozen after
  `adapt_until`, `initial_state` for over-dispersed chain starts that keep the
  prior of `starting_model`, and a `diagnostics` dict with tuned steps and
  per-move acceptance.
- Add a converged four-chain synthetic example and a Vs-depth posterior heat map.
- Explicit uniform Vs prior (`vs_bounds`) independent of the starting model, and
  `vary_thickness=False` for the fixed-geometry minimum-structure parameterization
  of Crawford et al. (1991).
- `invert_occam`: Occam's inversion (Constable et al. 1987) in ln Vs / ln compliance
  with a damped, monotone second phase; an independent cross-check of the sampler.
- `compliance_kernels` and `resample_model`: numerical Vs sensitivity kernels on an
  interface-exact slicing of the model.
- Tests: the forward model is checked against an independent Aki & Richards
  propagator (agreement ~1e-6), plus kernels, Occam and the new sampler options.
- Deep-crust synthetic example (14 layers to 13 km, 3.5-18.5 mHz, 4200 m water)
  with prior-versus-posterior resolution analysis.
- `alpha_bounds`: the smoothing weight is Gibbs-sampled from its Gamma conditional
  (hierarchical Bayes) instead of being fixed.
- `data_covariance`: full data covariance (e.g. a pressure-gain error common to all
  frequency bins) through a Cholesky-whitened likelihood.
- `interface_move="adjacent"`: move one interface at a time in free-interface runs.
- `compy_diagnostics.rank_rhat_ess`: rank-normalized split R-hat and bulk ESS on
  NumPy/SciPy alone; the examples no longer need ArviZ for diagnostics.
- `brocher_elastic` and `elastic_from_vs`: optionally tie Vp and density to Vs
  (Brocher 2005), as in Zheng et al. (2024); Zha & Webb (2016) used a regional relation.
- `legacy_wave_attraction_correction`: converts compliance estimated with ComPy before
  1.2.0 to the 1.2.0 estimator. The legacy code added the wave-attraction term
  (acceleration/pressure) to displacement/pressure before the free-air factor, so the
  term was effectively dropped; published values are low by up to ~25-30 % near 7 mHz
  at 2.9 km water depth (RR52) and ~11 % at 4.1 km (RR50), decreasing with frequency.
- `invert_tempered`: parallel tempering (replica exchange) around the sampler, with
  independent ensembles for R-hat. For posteriors where single chains do not mix between
  equally good shallow layerings when the top kilometre is below resolution.

## 1.2.2.0 — 2026-10-28

Audit of the chain up to the compliance function. The full list is in
`docs/AUDIT_2026-10.md`.

### Numerical and scientific corrections

- The wave-attraction (gravity) term is no longer multiplied by coherence in
  `estimate`. Before this fix, compliance was biased low by (1-γ)·a_w/p, most
  strongly at the lowest frequencies.
- The theoretical (Bendat & Piersol) uncertainty now uses all selected
  windows. The number of averages counts distinct samples only, so overlapping
  windows are not double counted, and includes the Hann 50 % overlap factor.
  It previously used only the first window.
- `remove_coherent_noise` cleans the vertical alone, in 12–24 h windows,
  with transfer functions estimated outside event spans. The legacy hourly
  cleaning inside `Rotate` also altered the pressure channel.
  `Rotate(clean_horizontals=False)` now disables it.
- Example 0 removes responses with `water_level=None` and an explicit
  pre-filter. The default 60 dB water level gave errors of 22 dB in the
  compliance band when applied at the original sampling rate.
- Physical constants are now shared (`GRAVITY`, `GRAVITATIONAL_CONSTANT`,
  `FREE_AIR_GRADIENT`), and the gravity ratio uses the same g as the
  dispersion solver.

### New

- `stacked_compliance` stacks cross-spectra over windows and returns the
  compliance, its phase, the Bendat & Piersol error, and per-window
  statistics.
- `SelectionCriteria` with the `GJI2025` preset applies the published gates:
  coherence, pressure PSD 10–50 dB and acceleration PSD -170 to -150 dB.
- `coherent_band` gives the band where the mean coherence reaches the
  threshold.
- New module `compy_cleaning`:
  - unattended detection and subtraction of periodic transients;
  - smoothed per-sample tilt rotation using TiSKitPy angles;
  - STA/LTA spans for local events.
- `calculate_spectral_ratio(return_details=True)` returns per-event gains and
  their spread. The water density is a named parameter.

### Tests

- The always-passing gravity-ratio check (absolute tolerance 1e-8 on
  4e-11 values) is replaced by strict tests of the formula and its sign, and
  of the bias of the legacy and stacked estimators at low coherence.
- New tests check:
  - the stacked error against window scatter;
  - phase, gain scaling and gate reasons;
  - coherent-noise removal;
  - the rotation coefficients against TiSKitPy;
  - glitch recovery and STA/LTA detection.

### Migration

Legacy function signatures and default gates are unchanged. With the gravity
term no longer multiplied by coherence, and with the error computed over all
windows, the legacy outputs change slightly.

## 1.2.1.0

- Add optional ArviZ multiple-chain diagnostics: rank-normalized folded split-Rhat,
  bulk/tail ESS, retained-sample quantiles and explicit warnings.
- Save portable numeric run records with settings, seeds, dependency versions,
  source hashes and artifact checksums; refuse existing destinations.
- Add an offline four-chain noisy synthetic inversion example with a biased
  starting model and diagnostic plots. Existing sampler return tuples are unchanged.


## 1.2.0.1

Fixed short-record date labels and pressure PSD dB scaling; the download example now updates and attaches decimation response stages.

## 1.2.0.0 — 2026-10-07

### Numerical and scientific corrections

- Solve finite-depth gravity-wave dispersion without assuming the first bin is
  DC, and without unbounded secant iterations; share one validated solver.
- Stabilize the wave-attraction correction and convert acceleration/pressure
  into displacement/pressure before combining terms.
- Use consistent mean-Welch auto/cross spectra and amplitude coherence in the
  compliance estimators; retain explicit squared coherence for calibration gates.
- Unify amplitude-coherence uncertainty and handle zero coherence explicitly.
- Correct signs in the Mackenzie seawater sound-speed polynomial.
- Fit pressure gain analytically; preserve the sign and units of the gain.
- Honor the supplied calibration dispersion model and handle the removable
  zero vertical-wavenumber singularity.
- Rebuild event processing to include the final/single event, avoid hardcoded
  2501-sample requirements, and reject empty/invalid calibration sets.
- Initialize the inversion likelihood/prediction at iteration zero; honor custom
  models, require uncertainties and use log-domain Metropolis acceptance.
- Keep Vp/density fixed, evaluate roughness on a fixed metre grid and preserve
  all saved outputs after rejected proposals. Hold the half-space fixed and
  conserve total finite-layer thickness.
- Reject out-of-bound proposals rather than redraw or reflect them; use a local
  seedable RNG and count acceptance over actual proposals.
- Correct generic model construction and prevent hidden layer-count fallbacks.

### Reliability and maintenance

- Use copied sample-aligned windows with no duplicated boundaries, no skipped
  subsecond samples and no infinite overlap loop. Validate sampling grids/gaps.
- Raise contextual rotation failures; remove outlier edits that changed returned
  angles independently of the actual rotation. Report after/before variance.
- Update TiSKitPy imports, constructor arguments and time-bound tuples.
- Remove import-time network access and NumPy-incompatible warning suppression.
- Remove machine-specific automatic plot exports; make bathymetry inputs explicit.
- Restore the overwritten daily coherogram under a distinct name.
- Add installable packaging, version metadata, regression tests, formatting,
  CI, a standalone synthetic example, contributor guidance and scientific notes.

### Migration

Expect changed numerical results. V2 uses mean rather than mixed mean/median
spectral estimates, revised gravity terms and a corrected sampler. Reassess
selection thresholds, priors and regularization. Existing station results
have not been rerun. Public legacy imports and inversion return-tuple lengths
are preserved, but uncertainties are mandatory, `final_plot` requires an
image directory, and empty selection now raises instead of returning NaNs.
