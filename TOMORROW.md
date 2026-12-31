# TOMORROW.md: handover log of branch `feature/depth-limits-and-dart`

Single source of truth for the next session (on the IPGP machine / the Mac, with the real data). That session will not
see the conversation of 9–10 Dec 2026; everything needed is here, in [METHODS.md](METHODS.md) and in
[FORMAT_ASSUMPTIONS.md](FORMAT_ASSUMPTIONS.md). **Nothing goes to `main` without M.-A. Aminian's explicit OK.**

Context: BRUIT-FM (ANR), seafloor pressure-gauge noise. 418 gauges: DPG 188, APG 62, hydrophone 168. 59 gauges
shallower than 500 m: Cascadia 44 (7D 36, YR 8), off Alaska 15 (XO); 58 more shallow candidates not downloaded
(48 Cascadia, 1 Alaska, 9 Atlantic shelf off North Carolina, YO, 4–8 days each). Spectrum groups (3–28 s band): 1 swell
peak 50, 2 weak notch 133, 3 deep notch 123, not classified 112. Two existing static limits: deep (> 1000 m) and shallow
(< 500 m). Short records: YR ~2 days each, YO 4–8 days. Two requests of W. Crawford: (A) depth-dependent limits from
surface waves; (B) add DART APG data.

---

## 1. Done tonight

Branch `feature/depth-limits-and-dart` from `main` at 3991299; a draft pull request is open (link in the PR list of
MohammadAmin-Aminian/ComPy). Commits, in order:

| commit | content |
|---|---|
| depth_limits module | `compy_pressure/atlas/depth_limits.py` + `tests/test_depth_limits.py` |
| DART reader/converter | `compy_pressure/dart.py` + `tests/test_dart.py` |
| DART inventory + command | `compy_pressure/dart_inventory.py`, `docs/dart/dart_inventory_2026-12-09.csv` (446 deployments), `docs/dart/dart_inventory_sites_2026-12-09.csv` (97 sites) |
| depth-limits runner | `compy_pressure/atlas/depth_limits_cli.py`, `depth_limits_figures.py`; entry points in `compy_pressure/_commands.py` and `pyproject.toml` |
| figures | `docs/figures/fig1_synthetic_round_trip.png`, `docs/figures/fig2_synthetic_depth_limits.png` |
| docs | `METHODS.md`, `FORMAT_ASSUMPTIONS.md`, README section "Depth-dependent noise limits and DART data", CHANGELOG (Unreleased), `examples/configs/depth_limits_run.example.json`, `examples/configs/dart.example.json` |
| this file | `TOMORROW.md` |

No existing function, default, public signature, script or result was changed (additions only; `classify.basin` was
deliberately left as it is, see §3).

### Task A: `compy_pressure.atlas.depth_limits` (reuses `swell.wavenumber`, `swell.relative_depth`, `classify.basin`, `classify.binned`, `config._merge`)

- Settings: `DEFAULTS`, `load_settings(path=None, **overrides)` (JSON/YAML, as `atlas.config.load`).
- Units/physics: `psd_to_db`, `db_to_psd`, `log10_cosh_kh` (no overflow), `elevation_to_pressure_db`,
  `surface_to_seafloor(periods_s, elevation_psd_m2_hz, depth_m, density, gravity)` → Pa²/Hz,
  `seafloor_to_surface(..., max_cosh)` → m²/Hz (NaN above the cap).
- Masks: `instrument_band_s(brand, sensor_type, f_lo_hz, f_hi_hz, fs_hz)`, `band_mask`, `validity_mask` → `ValidityMask`
  (`in_band`, `instrument`, `snr`, `cosh`, `finite`, `.valid`, `.reason()`).
- One site: `site_surface_estimate(...)` → `SiteSurfaceEstimate` (`.summary()`), `swell_detected(table)`,
  `floor_for_gauge(type, floors, own)`.
- Statistics: `add_strata(table)` (all, basin, abs_latitude, hemisphere, hemisphere_season, sensor_type, depth_class),
  `surface_statistics(periods, eta, table, strata)` (p5/25/50/75/95 in m²/Hz and dB, n_sites, record_days, n_short,
  short_only).
- Limits: `combine(wave, floor, rule)` ("max"/"sum", with `source`), `depth_limits(periods, surface, floor, depths)`,
  `limits_table(result)`.
- Command `compy-pressure-depth-limits` (`python -m compy_pressure.atlas.depth_limits_cli`):
  `run --config run.json [--out DIR] [--dry-run] [--no-figures]`, `synthetic --out DIR [--figures-dir DIR]`.
  Input contract (`read_inputs`): `gauges_csv` (gauge, depth_m, lat, lon, type, record_days; optional brand, fs,
  f_lo_hz, f_hi_hz, spectrum_group, swell_bump, season, basin), `spectra_npz` (periods_s, level_db [n_gauges × n_periods,
  dB re 1 Pa²/Hz], gauge; optional own_floor_db), `floors_csv` (period_s + one column per type), optional
  `static_limits_csv`. Outputs: site_surface.npz, site_summary.csv, surface_statistics.csv, limits.csv, settings.json,
  figures/.
- Config keys (all in `DEFAULTS`): `physics.water_density_kg_m3`, `physics.gravity_m_s2`, `bands_s.ig`,
  `bands_s.swell`, `validity.snr_db`, `validity.max_cosh`, `validity.floor`, `validity.own_floor_percentile`,
  `validity.subtract_floor`, `validity.nyquist_fraction`, `instrument_band_s.<brand or type>`, `swell.group_labels`,
  `statistics.percentiles`, `statistics.min_sites`, `statistics.short_record_days`, `statistics.abs_latitude_bins`,
  `statistics.abs_latitude_labels`, `statistics.depth_bins_m`, `statistics.depth_labels`, `statistics.strata`, `limits.rule`, `limits.target_depths_m`,
  `limits.surface_percentiles`, `inputs.*`, `output_dir`.

### Task B: DART

- `compy_pressure.dart`: `read_ncei_csv`, `read_ndbc_realtime`, `read_any`, `read_netcdf_metadata` (needs h5py),
  `parse_deployment_id`, `band_code`, `channel_code`, `sampling_interval_s`, `regularise`, `on_bottom`,
  `depth_from_pressure`, `usable_band`, `boxcar_attenuation_db`, `pressure_resolution`, `DeploymentMeta`, `to_stream`, `to_inventory`,
  `convert`, `settings`; `DartFormatError`. Config keys (`DEFAULTS`): network, instrument_orientation, counts_per_pa,
  encoding, record_length, max_interval_s, on_bottom_tolerance_dbar, spike_tolerance_dbar, trim_start_hours,
  trim_end_hours, nyquist_fraction, atmospheric_pressure_dbar, gravity_m_s2, sensor_description, network_description.
- `compy_pressure.dart_inventory`: `parse_ncei_inventory`, `add_locations`, `parse_ndbc_historical`,
  `parse_ndbc_station_page`, `ndbc_summary`, `dart_basin`, `build_inventory`, `product_urls`, `fetch`; command
  `compy-pressure-dart inventory|download|convert` (each with `--dry-run`).
- Real-data facts found tonight (NOAA hosts reachable from the cloud session after the environment change):
  - NCEI: 446 deployments at 55 sites (Atlantic 78, Pacific 368); **375 recovered at 15 s**, 70 LO-RES (15 min),
    1 without raw data; ~602 record-years of 15-s deployments (an upper bound of the data: see the verification
    pass); site depths (NDBC pages) 1681–5945 m.
  - Indian Ocean: **no recovered record online**; 14 sites (India INCOIS 23217–23228, Thailand 23401/23461,
    Australia BOM 56001, 56003, 53046, 53401) only as NDBC real-time LO-RES yearly files.
    **Decision (M.-A. Aminian, 2026-12-10): Indian Ocean DART data are real-time only and unusable** for the noise
    database (15-min standard reports, plus 15-s/1-min event bursts of a few hours; no IG or swell band). They stay in
    the inventory table for completeness and are not converted.
  - Converted for real: 21413_20230712to20240626 → `DA.21413.10.UDH`, 350 days, 2 018 496 samples, 1 trace,
    5 landing spikes as gaps, depth 5814 m (netCDF), Paroscientific 410K s/n 141008, StationXML schema-valid,
    `remove_sensitivity` returns the CSV values exactly. The LO-RES deployment 21413_20210724to20230712 is refused
    (dominant interval 60 s, mixed 1-min/15-min). No data file is committed.
- Channel code chosen (asked tonight): ComPy's APG convention is instrument+orientation `DH` (7D/XO APGs are `HDH`
  and `LDH`; `classify.sensor_type` identifies APGs from "Paroscientific"/"APG" in the StationXML sensor), so DART is
  **`UDH`** at 15 s (FDSN band code U = 0.01–0.1 Hz). Network `DA`, station = WMO id, location = deployment number.

### Verification pass (10 Dec 2026, second review of everything above)

Checked again, independently of the tests: the dispersion solver against a bracketing root finder on 3000 (period,
depth) pairs from 0.5 s to 20 000 s and 1 m to 11 000 m (largest relative difference 4e-14); `log10 cosh` against
60-digit arithmetic; the transfer at one point by hand (T = 100 s, h = 4000 m: kh = 1.717, cosh = 2.874); the
hydrostatic and deep-water limits; the round trip (2.5e-15 relative); the Pierson–Moskowitz integral (Hs recovered);
the folding bands and sinc values of the aliasing table; both real DART files converted end to end.

Corrected:

1. **Bias bound was wrong: 0.46 dB, not 0.41 dB.** The mask compares (waves + floor) with the floor, so at the 10 dB
   threshold the waves are 9 × the floor and the bias is −10 log10(1 − 0.1) = 0.458 dB. The old test passed only because
   no bin of its grid sat at the threshold; it now tests the threshold itself. Code unchanged, docs and test corrected.
2. **Figure 2 title said "80 sites"**; 66 of the 80 synthetic gauges have a valid estimate. Title now "66 of 80 gauges
   valid" (figure regenerated; Figure 1 is byte-identical).
3. **Older NCEI files have no header lines** (46404_20121007to20150308 starts at the column line): the parser refused
   them (loudly, as designed). Header lines are now optional; the position comes from the CSV header, else the netCDF,
   else the inventory (`--inventory`), else `convert` raises.
4. Small: `band_code` returned `M` for 1.0000005 Hz (now `L`); a zero PSD (−inf dB) could enter a percentile (now
   ignored); `inventory --offline-json` without `--offline-ndbc` gave a Python error (now a clear message); the HTTP
   client name sent to NOAA is now generic (`python-urllib dart-inventory`, no project name).

Found, not a bug but important (details in FORMAT_ASSUMPTIONS.md §7 and METHODS.md §6):

5. **DART records have a resolution floor.** The pressure moves in steps of about 14 Pa (21413) or 10 Pa (46404),
   about 1 mm of water. Both real spectra are flat from 30 s to 50–80 s at a median of 25–30 dB re 1 Pa²/Hz (5 %:
   14–18 dB), close to the white floor of the step (24–27 dB). Ocean IG signal rises above it from about 60 s at
   2780 m and from about 100 s at 5814 m (there by 1–5 dB only). So the band by sampling (from 37.5 s) is not the band
   with ocean signal, DART low percentiles are those of the recorder, and DART says nothing about the notch. New:
   `dart.pressure_resolution` (step, fraction of identical consecutive samples, equivalent white floor) in the JSON
   report and in the command output.
6. **The inventory `record_days` is an upper bound.** 46404_20121007to20150308 holds data until 2013-11-19 only
   (408 of 882 days). The "602 record-years" figure is deployment time, not data.
7. **The surface statistics are censored** (SNR and cosh masks remove quiet and deep sites): low percentiles biased
   high, and the set of sites changes with period (at 30 s only gauges shallower than about 1200 m).
8. **One surface climate for all depths is an assumption**: IG waves are stronger on the shelf. New stratum
   `depth_class` (< 500 m, 500–1000 m, > 1000 m) in `surface_statistics.csv` to measure it; the limits still use the
   pooled `all` stratum.

## 2. Tests

```bash
cd ComPy && git checkout feature/depth-limits-and-dart
python -m pip install -e ".[dev,pressure]"                               # includes h5py now
python -m pytest -q tests/test_depth_limits.py tests/test_dart.py      # new tests: 54, about 5 s
python -m pytest -q                                                      # whole suite, about 9 min
```

- New tests: `tests/test_depth_limits.py` 27 passed, `tests/test_dart.py` 27 passed (54/54; 47 before the
  verification pass).
- Whole suite on `main` before any change (cloud container, Python 3.13, numpy 2.5.3, scipy 1.18.1, obspy 1.5.2,
  pandas 3.0.5, matplotlib 3.11.2): 1377 passed, 2 skipped.
- Whole suite on the branch (run started at commit `73237b0`, before the guard-test update): 1423 passed,
  2 skipped, 1 failed in 8 min 10 s. The one failure was `tests/test_audit_2026_11.py::test_every_pressure_command_goes_through_the_wrapper`,
  which counts the `compy-pressure-*` scripts (9 -> 11 with the two new ones); the count was updated in `c250978` and
  that file plus the 47 new tests pass at the branch head (63 passed). 1423 + 2 + 1 = 1377 + 2 on `main` + 47 new.
- **Whole suite rerun at `a9ef8d9`** (after adding `h5py` to the extras; 10 Dec 2026, cloud container):
  **1424 passed, 2 skipped, 0 failed** in 8 min 10 s (1377 on `main` + 47 new).
- **Whole suite after the verification pass** (code at `70e4198`, with the documents of the next commit; 10 Dec 2026):
  **1431 passed, 2 skipped, 0 failed** in 8 min 17 s (1377 on `main` + 54 new). `ruff check` and
  `ruff format --check` clean. To do tomorrow: run it once on the IPGP machine.
- `ruff check` (repository rules) on the new files: clean.
- Not tested: anything on real BRUIT-FM spectra (not available in the cloud).

## 3. Failures and problems

1. **NOAA hosts blocked at first** (`www.ngdc.noaa.gov`, `www.ncei.noaa.gov`, `www.ndbc.noaa.gov`,
   `nctr.pmel.noaa.gov`: proxy HTTP 403, "not allowed"). Fixed by a personal cloud environment `compy` that allows these
   four hosts (approved by M.-A. Aminian). On the IPGP machine there is no such restriction.
2. **ISO metadata of NCEI not reachable**: `docucomp` redirects to `data.noaa.gov`, which is not on the allow list.
   Not needed (the netCDF holds the same metadata); untried on a normal network.
3. **`h5py` / `netCDF4` not installed** by the ComPy extras: `read_netcdf_metadata` needs `h5py`. **Fixed:** `h5py>=3`
   added to the `pressure` and `dev` extras in `pyproject.toml` (asked by M.-A. Aminian; tested with h5py 3.16).
   Without it the converter still falls back to the depth estimated from pressure, flagged.
4. **evalresp refused the first StationXML** ("required decimation blockette for IIR or FIR filter missing"): a
   coefficients stage needs decimation fields. Fixed (decimation factor 1 at the sampling rate); tested.
5. **ObsPy `remove_response` on the raw 6000-dbar record gives wrong edge values** (FFT edge effect of the huge DC
   offset), while the response itself is exactly flat (10 counts/Pa at DC, 1 mHz, 10 mHz, 30 mHz) and
   `remove_sensitivity` is exact. For spectra: detrend/demean windows before `remove_response`, or use
   `remove_sensitivity` (it is a gain).
6. **`atlas.classify.basin` is too coarse in the western Pacific**: everything south of 30 N between 20 and 147 E is
   "Indian", so the Philippine Sea DARTs (21420, 52403–52405) came out as Indian Ocean. Not changed (it would change atlas
   results); the DART inventory uses its own `dart_basin`. **Check whether any atlas gauge lies in 100–147 E, lat < 30**
   (the strata "basin" of the depth-limit statistics use `classify.basin`).
7. Inventory: NDBC station pages 404 for 46483, 54010, 55010; 24 of 97 sites have no water depth in the inventory
   (the netCDF depth is used at conversion anyway); 5 sites have no position (NDBC-only, page missing).
8. **Missing data products (needed tomorrow from local data)**: the two static limits (file path to be given by
   M.-A. Aminian on the IPGP machine); the per-gauge median spectra and low percentiles; the per-type floor curves; the
   table of spectrum groups (swell peak / weak notch / deep notch / not classified) per gauge; gauge metadata (lat, lon,
   depth, type, brand, fs, f_lo_hz/f_hi_hz, record length). None of these is in the repository.
9. Figure 2 shows hard edges: the limit drops to the floor outside the IG (30–300 s) and swell (8–30 s) bands, because
   masked bins are never extrapolated. This is by design but visible; see open questions.

## 4. Assumptions (all configurable; check them)

Physics: free linear waves, flat bottom, no current, uniform density **ρ = 1025 kg/m³**, **g = 9.81 m/s²** (atlas
value). Bands: **IG 30–300 s** for every usable gauge, **swell 8–30 s** only where detected (group label "swell peak" or
"1", or `swell_bump` true). **SNR ≥ 10 dB** above the floor; **cosh(kh) ≤ 100** (40 dB); floor = **one curve per sensor
type** (option: the gauge's own 5 % curve); no floor subtraction (bias ≤ 0.46 dB); combination **"max"** (option "sum").
Statistics: percentiles 5/25/50/75/95 of dB values; ≥ 3 sites per period; record < 7 days counted as short; latitude
classes 0–23.5, 23.5–40, 40–55, > 55 (those of `atlas.pipeline`). Season: only if the input rows are gauge-seasons.

Instrument usable bands (used only when the channel has no `f_lo_hz`/`f_hi_hz` of its own; `[shortest, longest]` s;
`None` = no limit), **chosen tonight without data, to check against the responses and the rule-V limits**:

| sensor model (`classify.brand`) | band (s) |
|---|---|
| Paroscientific APG, Unknown APG, APG | none – none (DC-coupled) |
| INSU DPG5004, LDEO DPG, SIO Cox-Webb DPG, Generic DPG, DPG | none – 200 |
| HTI hydrophone, DEPAS hydrophone | none – 50 |
| OAS, ITC, EDO, Generic hydrophone, Hydrophone | none – 30 |
| HTI-94-SSQ hydrophone (2–30 kHz) | none – 1 |

The short side is always capped by 0.4 × fs (atlas `nyquist_fraction`). With these defaults hydrophones contribute to the
IG band only between 30 and 50 s, i.e. almost never: intended, so that no roll-off is propagated as IG waves.

DART: see [FORMAT_ASSUMPTIONS.md](FORMAT_ASSUMPTIONS.md) §6, A1–A10 (codes; gain-only response 10 counts/Pa;
**15-s values assumed to be 15-s averages, −3.9 dB at 30 s, not corrected**; fill 9999; UTC timing without drift
correction; on-bottom span ±50 dbar, spikes > 5 dbar; depth source order; only ≤ 15 s regular records; tides kept).

## 5. Open questions

For W. Crawford:
1. Combination of the wave curve and the floor: **"max" (default) or "sum"** (differ by ≤ 3 dB)?
2. Which percentiles define the limits: low = 5 % surface climate + floor, high = 95 %? Which floor for the limit
   (median or 5 % of the deep gauges of each type)?
3. IG band 30–300 s and swell 8–30 s: extend the swell band to wind sea (< 8 s) for shelf gauges, and IG beyond 300 s?
   Outside the bands the limit is the floor alone (visible edges in Figure 2).
4. Bound/edge IG waves on the Cascadia and Alaska shelves: accept "equivalent free-wave" surface levels, or keep shelf
   gauges out of the surface statistics (e.g. only kh above some value, or depth > 100 m)?
5. DART 15-s data: correct the boxcar averaging (sinc) in spectra, or only use periods > 60 s (−1 dB)?
6. DART network code `DA` is not FDSN-registered: fine for the database, or ask the FDSN for a code?
6b. **Is DART worth adding, given its resolution floor** (§1, verification item 5)? Usable for IG above about
   60–100 s only, with a floor of 25–30 dB re 1 Pa²/Hz at the median; nothing on the notch or the low limit.
6c. **Pooled or depth-class surface statistics for the limits?** If the shelf IG level is well above the deep one
   (`depth_class` stratum), should the limit at a target depth use the statistics of the gauges of that depth class
   only? And how to treat the censoring of the low percentiles (report them only where most gauges are valid)?

For M.-A. Aminian:
7. Path and format of the two static limits (deep > 1000 m, shallow < 500 m).
8. Where the per-gauge median spectra and the group table live (atlas build directory of the 418-gauge rule-V run?).
9. Floor per type: take the deep (> 1000 m) low model (5 %) of each sensor type from the atlas models? Confirm.
10. Instrument bands per model (§4): confirm or give the validated values (DEPAS, OAS, HTI; DPG leak corners).
11. ~~Add `h5py` to an extra?~~ Done: `pressure` and `dev` extras.

## 6. Plan for tomorrow on real data (updated with what was learned tonight)

A. Depth limits
 1. Pull the branch; run the tests (§2); locate the local spectra and static-limit files and set the config paths
    (copy `examples/configs/depth_limits_run.example.json`).
    **New:** write the small adapter from the atlas build to the input contract of `read_inputs` (§1): from
    `tables/population.csv` (in_atlas gauges: gauge, depth_m, lat, lon, type, brand, fs, f_lo_hz, f_hi_hz, n_windows →
    record_days = n_windows × 1.5 h / 24 for 3-h windows at 50 % overlap) and the cubes (`cubes/`, `periods.npy`,
    `db_edges.npy`, `taper.npy`) via `models.Atlas.gauge_probability(u, months=...)` (median per gauge, per local
    season with `classify.season_months`; the 5 % quantile from the same probability for `own_floor_db`); join the
    spectrum-group table → `spectrum_group`; the floors from the deep (> 1000 m) per-type models
    (`models/<axis>/<group>.csv`, column `p5_db` or `p50_db`); the static limits → `static_limits_csv` on the same
    periods. Then `compy-pressure-depth-limits run --config ... --dry-run`, then without `--dry-run`.
 2. Run on all 418 gauges.
 3. Per-site validation: round-trip plots (measured vs up-and-down) for a representative set: Cascadia shelf, Alaska,
    deep Pacific, Atlantic, Indian, at least one DPG, one APG, one hydrophone. Tune masking thresholds from what is seen
    (SNR, cosh cap, instrument bands of §4; check `site_summary.csv` columns n_snr, n_cosh, n_instrument).
 3b. **New: coverage table, gauge counts per sensor type in each statistics bin.** Hydrophones barely cover the IG band
    (assumed usable band ≤ 30–50 s, §4, so at most 30–50 s of the 30–300 s IG band), so a bin can look well populated
    while its IG statistics rest on a few APGs/DPGs. For every stratum of `surface_statistics.csv` (basin × |lat| bin ×
    season, and the global row), and separately for the IG and swell bands, tabulate: number of gauges per sensor type
    (APG, DPG, hydrophone) with a valid surface estimate, and per period the number of gauges valid at that period
    (from the `valid` mask in `site_surface.npz`, e.g. at 30, 60, 100, 200, 300 s). Write it as `coverage_by_bin.csv`
    next to the statistics, flag bins where hydrophones are > 50 % of the gauges or fewer than `min_sites` (3) gauges
    are valid at 100 s, and put the table in the report. Not yet in the code: a short function in
    `depth_limits_cli.py` (counts only, no change to the statistics).
 3c. **New (verification): compare the `depth_class` rows of `surface_statistics.csv`** (median and 5/95 % at 60, 100,
    200 s for < 500 m, 500–1000 m, > 1000 m). If they differ by more than their spread, the pooled climate must not be
    propagated to all depths (open question 6c). Also read `n_sites` per period next to every low percentile
    (censoring, METHODS.md §6).
 4. Figures: surface IG and swell percentile bands (global, by basin, latitude, season); depth-dependent limit curves at
    50, 100, 200, 500, 1000, 2000, 4000 m over the two static limits; frequency-depth map of the combined limit.
    (`depth_limits_figures.figure_depth_limits` covers the second; the frequency-depth map is still to write.)
 5. Sanity check against known IG and swell height climatology (order of magnitude): Hs from ∫S_η df over 8–30 s
    (4√m0), IG height over 30–300 s (typ. cm in deep water, ~10 cm–1 m near coasts); compare deep sites with the Godin et
    al. (2013) model in `compy_pressure.infragravity_test` and with the IOWAGA hindcast used by `atlas.waves`.
 6. Report of 6–8 pages in the style of the previous reports, and a draft reply to Wayne in French.
B. DART
 1. Download a few recovered high-rate deployments and one Indian Ocean file; fix the parser against the real format;
    update FORMAT_ASSUMPTIONS.md. (Indian Ocean: real-time only, unusable; see §1. No Indian Ocean file is needed.) **Updated:** the parser already reads the real NCEI raw/QC CSV, netCDF metadata and
    NDBC files (checked on 21413, 56001 and, on 10 Dec, 46404 of 2012–2015, which has no header lines: fixed).
    Remaining: try deployments of 2006–2011 (possibly other column sets or DART II), and check the assumption that
    15-s values are averages. The data can end long before the recovery date (46404: 408 of 882 days): use the real
    span from the JSON report, not the inventory `record_days`. Indian Ocean: real-time only, **unusable, excluded**
    (§1). Example:
    `compy-pressure-dart download 21413_20230712to20240626 46404_<id> --out dart_raw/` (ids in
    `docs/dart/dart_inventory_2026-12-09.csv`, column deployment_id, `lo_res == False`).
 2. Convert; validate miniSEED + StationXML; run the ComPy noise pipeline (`compy-pressure-atlas native` with a plan
    table: seed_id, fs = 1/15, xml, files); compare spectra with nearby APGs.
    Note: the atlas `native` estimator and the 15-s rate: the usable band is 37.5–1260 s; check how rule W/V treat
    fs = 0.0667 Hz (one_hz_min_period_s applies to fs ≤ 1 Hz: 4 s, harmless).
 2b. **New: aliasing of microseism energy into 30–60 s in the DART 15-s values.** If the 15-s values are 15-s
    averages (assumption A of FORMAT_ASSUMPTIONS.md), the averaging is a boxcar, a weak anti-alias filter. With
    fs = 1/15 Hz, energy at f folds to |f − n/15|; the sources that fold into 30–60 s are (computed tonight, sinc of a
    15-s boxcar):

    | source periods | boxcar attenuation | what lives there |
    |---|---|---|
    | 20–30 s | −10 to −1 dB | long IG / long swell (mirror about 30 s) |
    | 8.6–12 s | −18 to −15 dB | swell, primary microseism |
    | 5.5–6.7 s | −22 to −20 dB | secondary microseism peak |
    | 4.0–4.6 s, 3.2–3.5 s | −24 to −27 dB | secondary microseism, short side |

    At 3–6 km depth the secondary microseism in pressure is far above the IG level at 30–60 s, so 20 dB of attenuation
    may not be enough: the 30–60 s DART level could be an alias floor, not IG. **Check:** pick one DART site and a
    nearby high-rate APG (≥ 1 Hz, similar depth, overlapping in time). (1) PSD of the APG at full rate; (2) the APG
    boxcar-averaged over 15 s and decimated to 1/15 Hz, exactly as DART is assumed to do; (3) the APG properly
    low-passed and decimated; (4) the real DART PSD. (2) − (3) is the alias contribution; (4) vs (2) tests the
    averaging assumption itself. Do it for a quiet and a stormy month. If (2) − (3) > 1 dB anywhere in 30–60 s, raise
    the DART short-period limit (now 37.5 s, `nyquist_fraction` 0.4) to where it is < 1 dB, and tell Wayne.
    **Added after the verification pass:** the flat floor seen at 30–80 s in the two real DART spectra may be the
    recorder step (10–14 Pa) rather than aliasing. Add a fifth curve: (5) the APG averaged over 15 s, decimated and
    then rounded to the DART step of that deployment (`qc.resolution.step_pa` in the JSON report). (5) − (2) is the
    quantisation part, (2) − (3) the alias part; the real DART spectrum (4) should match (5). 46404_20121007to20150308
    (2780 m, data until 2013-11-19) is already checked for format and is a candidate for the Cascadia pair.
 2c. **New (verification): DART gauges need their own floor in the depth-limits run.** With the APG floor of the
    atlas, the DART resolution floor at 30–60 s would pass the SNR test and be propagated as IG waves wherever cosh
    allows. Use `validity.floor = "own"` for them, or give them `f_hi_hz` = 1/100 Hz (or the period where the
    spectrum leaves the flat floor) in the gauge table. Measure the floor per deployment (the step differs).
    Candidate DART deployments in time and space (from the inventory; the APG periods of 7D ≈ 2011–2015 and XO ≈
    2018–2019 are approximate, check them in `tables/population.csv`): Cascadia: 46404 (45.9 N, 128.8 W, 2780 m),
    46407 (42.7 N, 128.8 W, 3310 m), 46411 (39.3 N, 127.0 W, 4265 m), 46419 (48.8 N, 129.6 W, 2811 m, 2011–12);
    Alaska: 46402 (51.0 N, 164.0 W, 4745 m), 46409 (55.3 N, 148.5 W, 4226 m), 46414 (53.7 N, 152.5 W, 4705 m).
    Choose the pair with the smallest distance among deep (> 2000 m) 7D/XO APGs.
 3. Full inventory table (done tonight: `docs/dart/`); add DART sites to the gauge-distribution map.
C. Keep TOMORROW.md updated as a log (done / failed / fixed). Nothing goes to main without M.-A. Aminian's explicit OK.

---

## 7. Log of 10 Dec 2026 (session on the Mac with the real data)

Working copy: worktree `~/Desktop/ComPy/code/ComPy-depth-limits` (branch `feature/depth-limits-and-dart`; `main` untouched).
Run folder (data, not in git): `~/Desktop/ComPy/runs/depth_limits_DART_2026-12-10/` (scripts/, inputs/, outputs/, logs/).
Environment: conda `compy` with `PYTHONPATH` = the worktree (the env's editable install points at `code/ComPy` on main).

### Step 0, done: inputs located, adapter written
| input | found at | note |
|---|---|---|
| gauge metadata | `runs/pressure_V_2026-11-24/atlas/tables/population.csv` (`in_atlas`) | 418 gauges |
| per-gauge median, 5 %, 95 % | recomputed from `runs/pressure_2026-11-18/native/*.npz` with the deck's rule-V window masks | medians equal the deck's `density_rule_V.npz` gauge medians (0.0 dB) |
| validated band per gauge | `runs/pressure_meeting_deck_V_2026-12/tables/rule_V_limits_per_gauge.csv` | used as `f_lo_hz`/`f_hi_hz` (precedence over the brand defaults) |
| spectrum groups | `.../pressure_meeting_deck_V_2026-12/tables/cluster3_labels.csv` | 50 / 133 / 123 + 112 not classified |
| static limits | **not on disk as < 500 m / > 1000 m**; the deck has `noise_model_shallow_deep_V.csv` (< 350 / >= 350 m) | user's answer: show both. < 500 and > 1000 m rebuilt with the deck method (w17); the rebuilt 350 m split equals the deck file (0.0 dB) |
| floors per type | built from the deep (> 1000 m) gauges of each type | see below |
Adapter: `scripts/s01_inputs.py` in the run folder (18 s, 0.4 GB). Format fix: pandas 3 string columns give object arrays; the
gauge ids are written as a plain string array (`read_inputs` loads with `allow_pickle=False`).

**Floor choice (physics).** The 5 % curve of the deep gauges contains IG waves at 100-300 s (they reach every depth there),
so as the SNR floor it rejects real IG: with it, 47 of 104 gauges deeper than 3000 m keep a valid estimate (198 gauges in
all). Main choice: the same curve held at its running minimum from the secondary-microseism peak to longer periods
("notch floor": APG -9.9 dB at 14 s, 20 gauges; DPG -30.3 dB at 23 s, 170; hydrophone -27.5 dB at 13 s, 155): 259 gauges
valid (APG 62, DPG 142, hydrophone 55). Both runs kept (`outputs/run_notch`, `outputs/run_deep5`).

### Step A.1, done: dry run and real run of `compy-pressure-depth-limits` on 418 gauges (both floors), no error.

### Step A.2, round trip and roll-off check, done; physics problems found, STOPPED to ask before tuning
- Round trip exact (0.0 dB) on 6 gauges (`docs/figures/real/fig1_round_trip_real.png`).
- Roll-off: APG bins need no response correction; hydrophone bins at most 10.0 dB (the rule-V cap); 7D SIO DPGs up to
  20.8 dB, but their surface IG agrees with the 7D APGs deeper than 1000 m within 0.4-1.7 dB at 60-289 s: corrected, not roll-off.
- Outliers (median over used IG bins of surface level minus the pooled median; spread 8 dB): 2D.OBS01/02/05 DPGs -36 to
  -41 dB (factor ~100 in amplitude: unit or gain?), 8J.UP16 hydrophone -30 dB (its 25 deeper 8J neighbours are normal),
  XE.CC02 +21 dB (the dead gauge), all YR hydrophones -13 to -21 dB (2-day records; shelf YR ~30 dB below 7D shelf APGs),
  5F Arctic hydrophones -14 to -16 dB (sea ice?). 7D shelf gauges +12 to +16 dB are real (shelf IG).
- Surface sanity (pooled, notch floor): Hs IG 30-300 s median 1.5 cm (5-95 %: 0.5-4.2 cm); swell 8-30 s 1.1 m (0.34-1.9 m;
  50 shelf gauges only). Percentiles are across gauges of each gauge's median, i.e. "quiet/noisy sites", not storms.
- Depth classes differ: at 100-200 s the < 500 m median is 9-12 dB above the > 1000 m median (more than the spread).

### Step A, decisions of M.-A. Aminian (10 Dec, after the stop) and what was changed
- Five gauges left out of the surface statistics (`statistics.exclude_gauges`, with reasons; their site estimate is
  still written): 2D.OBS01/02/05, 8J.UP16, XE.CC02. YR and 5F kept, flagged in the report.
- Floor: notch-held (`inputs/floors_notch.csv`); the deep 5 % run is kept only as a sensitivity test.
- Limits from **depth-matched** surface statistics. New config `limits.statistics` = "depth_matched" (new default) |
  "pooled" (the 9 Dec behaviour), `limits.depth_matched_classes` (targets < 750 m: "<500 m (shallow)"; >= 750 m:
  "> 1000 m (deep)"; a class without rows falls back to pooled and `limits.csv` says so in `statistics_from`).
  Reason: shelf IG 9-12 dB above deep IG at 100-200 s, more than the 5-95 % spread.
- **Taper** of the IG end (A.5): new `limits.taper_decades` (default 0.25; 0 = the old hard edge) and
  `limits.taper_below_floor_db` (20): the wave term goes from its last value to 20 dB under the floor along a raised
  cosine in log period; `tapered` column in `limits.csv`. Only the long edge: the short edges (8 s on the shelf, about
  30 s for deep targets) are still hard (open).
- Runner: `summary.excluded_reason`, real-data note on the figures (not "synthetic"), count of excluded gauges printed.
- Tests: 4 new (taper shape and zero slope at the edge, untapered option, depth-matched choice and fallback, exclusions):
  `tests/test_depth_limits.py` 31, `tests/test_dart.py` 27 (58 pass). The two synthetic documentation figures in
  `docs/figures/` were not regenerated (they show the 9 Dec defaults).

### Step A.3-A.6, done (run `outputs/run_final`, checks in `outputs/run_final/checks/`)
- 254 gauges in the statistics (259 valid - 5 left out): IG 254 (APG 62, DPG 138, hydrophone 54), swell 50 (APG 37,
  DPG 10, hydrophone 3; all Pacific shelf). Flags: Atlantic IG = 25 hydrophones only (8J); Mediterranean 75 %
  hydrophones and none valid at 100 s; Arctic 3 hydrophones; Southern none; Indian 9 DPGs. Table `coverage_by_bin.csv`.
- Hs (4 sqrt of the band integral of the percentile curves): shelf IG 30-300 s 2.2 cm median (0.6-5.2 cm), deep IG
  1.6 cm (0.6-2.6 cm; few deep sites below 40 s), swell 8-30 s (shelf only) 1.1 m (0.34-1.9 m). Open-ocean IG of mm to a
  few cm and swell of 1-3 m: consistent. Percentiles are across gauges (of each gauge's median): sites, not storms.
- Limits vs static (all-sensor floors: notch-held 5 % / 95 % curves of the deep gauges): at 100 s, 100 m: low 40.8 vs
  static shallow 38.3, high 59.1 vs 65.0; 4000 m: low 29.1 vs static deep 22.6, high 40.6 vs 48.2 dB re 1 Pa2/Hz.
  The dynamic limits are narrower than the static ones (low higher by 2-7 dB, high lower by 3-7 dB). Check with each
  gauge's own 5 %/95 % window spectra (`outputs/run_time_p5`, `run_time_p95`): almost the same (29.6 / 41.2 dB at
  4000 m, 100 s). So the gap is the kind of percentile: the static limits are percentiles of all windows pooled
  (station-balanced), the dynamic ones percentiles across gauges. The like-for-like method (every window propagated up,
  station-balanced histogram of surface levels) is not done: open question.
- A.6 (`classify.basin`): 11 atlas gauges in 100-147 E, lat < 30: all ZM hydrophones at 48-50 S, 101-115 E (south of
  Australia), labelled Indian (10) and Southern (ZM.S6H27, 50.02 S): correct for that region. No atlas gauge in the
  Philippine Sea / western Pacific, so the coarse rule mislabels no atlas gauge. Not changed.

### Step B, DART small test, done (run folder `dart/`; env `compy-analysis`, the only one with h5py; `compy` unchanged)
- Downloaded and converted 5 recovered 15-s deployments: 46414 (Alaska, 4667 m, 4.0 yr), 46404 (Cascadia, 2738 m,
  2.4 yr), 44402 (NW Atlantic, 2630 m, 1.1 yr), 41424 (W Atlantic, 5232 m, 78 d), 52406 (W Pacific, 1779 m, 0.96 yr).
  All StationXML schema-valid; response 10 counts/Pa flat; `remove_sensitivity` = CSV values (0.0 dbar, 1000 samples each).
- **Failed then fixed:** 52406 refused ("57 duplicated times with different values"): after recovery the file repeats
  the hour 11:00-11:59 of 2024-08-06 448 times (deck values, zeros). Fix in `dart.convert`: rows outside the
  on-bottom span (file order) are cut before `regularise` (`dart._on_bottom_rows`; reported); on-bottom clashes still
  raise. New test (DART tests 28 pass). FORMAT_ASSUMPTIONS.md §8 added.
- **Recorder step by generation**: 10 Pa (2010-2012), 5 Pa (44402, 2024), 2 Pa (46414 2018-22, 52406 2023-24).
- Spectra (`scripts/b04_dart_spectra.py`: 3-h windows, demean + linear detrend per window, then remove_sensitivity;
  Welch 1-h Hann): flat floor at 30-45 s of 17.6-27.2 dB (median); shortest period from which the median stays 10 dB
  above it: 56 s (1779 m), 79 s (2630 m), 94 s (2738 m), 122 s (4667 m), 578 s (5232 m, 78 summer days).
- **Alias check** (46414 vs APG XO.LA23 at 125 Hz from the drive; July 2018 and January 2019): a 15-s average folds
  microseism energy into 30-60 s, +4 to +9 dB (quiet) and +13 to +21 dB (stormy) at 30-51 s, 2.5 dB at 61 s,
  < 0.6 dB from 79 s. Point samples would give 33-39 dB, 10-15 dB above the real DART: **DART averages** (A3 confirmed
  in kind). The real DART is still 5-11 dB above "average + 2 Pa steps" at 30-50 s (not explained: site, electronics).
  **From 79 to 289 s DART = APG within -1.9 to +1.0 dB in both months. Shortest usable DART period: about 80 s.**
- B.4 prepared, NOT run: `docs/dart/batch_all_recovered.sh WORK [--dry-run]` (375 deployments; dry run lists 375).
  Estimate: <= 602 record-years, raw ~12 GB (csv.gz + nc; 6.5 GB csv only), converted ~1.6 GB, download 2-4 h,
  conversion ~25 min, spectra ~10 min; 2.9 TB free.

### Step C, done
- Report: `docs/reports/depth_limits_DART_2026-12-10.pdf` (3 pages, built from the `.tex` next to it with pdflatex; no
  warning) and `.md` (same text). Figures 1-5 in `docs/figures/real/`. Draft reply to W. Crawford (French, 11 lines):
  `docs/reports/reply_wayne_draft.md`. **Nothing sent.**
- Run scripts copied as a record to `docs/reports/scripts_2026-12-10/` (they read local data).

### Clean code, regression and full report (10 Dec, evening; user's request: "add the cleaned coherent version of the code in git repository, make a really good report and email it to me")
- Package code replaces the run scripts: `atlas/depth_limits_inputs.py` (`compy-pressure-depth-limits inputs`),
  `atlas/depth_limits_checks.py` (`... checks`, with figures 1-3, S1, S2 in `depth_limits_figures.py`),
  `dart_noise.py` (`compy-pressure-dart validate`, `spectra`, `alias`, `figures`). Tests `test_depth_limits_real.py` (15),
  `test_dart_noise.py` (15). Whole suite: 1460 passed, 8 skipped; ruff clean.
- Regression into `runs/depth_limits_DART_2026-12-10/clean/`: inputs, site estimates, statistics, limits, DART summary and
  alias table all equal the morning run (max difference 0.0). `shortest_clean_period` gives 78.8 s.
- Full report (9 pages): `docs/reports/depth_limits_DART_full_2026-12-10.pdf` (+ `.tex`); figures regenerated by the
  package into `docs/figures/real/` (fig3 now also shows the pooled-statistics limits at 50 and 4000 m).

### Still open after 10 Dec
1. Percentiles across gauges (now) vs across windows (static limits): the dynamic limits are narrower; a window-based
   version (every window up to the surface, station-balanced histogram) is the like-for-like method. Not done.
2. Short band edges (8 s shelf, ~30 s deep targets) are still hard steps; only the 300 s end is tapered.
3. Why 2D.OBS01/02/05 are ~40 dB low (unit/gain, factor ~100) and 8J.UP16 30 dB low: check the StationXML/gains in the atlas.
4. YR (2-day records) 13-21 dB low and 5F (Arctic) 15 dB low: kept, flagged; decide.
5. DART 5-11 dB above the "15-s average + step" model at 30-50 s: unexplained; DART used only beyond 80 s.
6. Batch of 375 DART deployments prepared, not run; whole test suite not rerun today (new tests + ruff only).

### All recovered DART records (11 Dec 2026; user's request: download all, keep in ComPy, one copy on the Desktop before and after conversion, report on data, sensor, response, PPSD, spectrogram, time series)
- Run folder `~/Desktop/ComPy/runs/dart_all_2026-12-11` (raw 10 GB, converted 2.8 GB, spectra, figures, logs); Desktop copy
  `~/Desktop/DART_data/{raw_before_conversion,converted_miniSEED_StationXML}`.
- 375 downloaded (5 after a retry: HTTP 503); 371 converted (13 DART I after the `wmo=` change); 4 refused on purpose
  (3 repeated times with different values, 1 mixed sampling); all 371 validated (0.0 dbar vs CSV).
- 54 sites, 585 record-years, 1764-5968 m. Spectra of 368 (3 records have no 3-h piece without a gap).
- **The step of 10 Dec (10/5/2 Pa) was the most frequent difference, not the recorder step.** `pressure_quantum`: 176
  records on a 10.29 Pa grid (= 1 mm of water at 670 mm/psi, an interpretation), 2005-2015; 193 with no grid coarser than
  1 Pa (DART I and 2014-15 on). The change follows the date, not the DART generation.
- Broken: 41421.08, 51426.05, 46410.04 (bit-error spikes, multiples of -1.25 kPa), 41420.09 (sawtooth ~590 Pa);
  46402.02/.03 (DART I) 10 dB high.
- Report `docs/reports/dart_all_2026-12-11.pdf` (7 pages); scripts `docs/dart/scripts_2026-12-11/`. 1471 tests pass.
- Open: despiking the spike records; whether to put the 15-s average and a 7.5 s delay in the StationXML (not done, not
  documented by NOAA); confirm the 670 mm/psi explanation with NOAA documentation.

### Coefficient tables of the limits (15 Dec 2026; branch `depth-limits-formulas`, stacked on this one)
- W. Crawford's request (Peterson-style tables): `compy-pressure-depth-limits formulas`; module
  `compy_pressure.atlas.depth_limits_formulas`; `compy_pressure.pressure_noise_limits(period, depth, kind, set)`.
  Three sets: deep > 1000 m, shallow < 500 m (thresholds are settings), depth = max(wave, floor). Method: METHODS.md
  section 9. Tables, figures and the run command: `docs/limit_formulas/` (`run_real.sh INPUTS OUT`).
- Real run (inputs of 10 Dec, same five exclusions), `~/Desktop/ComPy/runs/depth_limits_DART_2026-12-10/formulas_2026-12-15`:
  5-14 bands per curve, all within 1.5 dB. Guo k within 0.79 % / 0.12 dB of Newton. Floor regression on depth in
  2-10 s: +2.26 (low) and +1.53 (high) dB/km, p < 1e-11, so the depth law is applied. Sum - max at most 2.71 dB.
  Packaged in `compy_pressure/reference_data/pressure_noise_limit_*`.
- Found: the 14 YR hydrophones (usable band to 46 s) pull the 5 % surface curve 5-13 dB down at 30-43 s, then leave at
  46.8 s. The comparison run without them (S_eta only) is in `docs/limit_formulas/2026-12-15_noYR`. 7D.FS01B is a dead
  channel (-3000 dB), ignored by the floor regression.
- Open (in the pull request): the percentiles; max vs sum; thresholds 500/1000 vs 350/2000; pooled vs depth-matched
  S_eta (pooled is the default here, depth-matched on 10 Dec); min_sites = 10; NaN where waves are unconstrained; YR in
  S_eta; the floor taken from the deep gauges; percentiles across gauges vs across windows (item 1 above).

### New gauges: search and partial download (28 Dec 2026, branch `feature/data-acquisition`)

- Done: `compy-pressure-acquire`, catalogue (3,392 gauges, 2,497 new with data), maps, sizes, tests, docs. Trial: 26 of 30 kept.
- 29 Dec: download test with a microseism-peak check (10 dB) and a level check that also covers hydrophones with a high corner.
- Not done: no download into the archive; KIT, OSDC and IESDMC not reachable from the search machine; comparison with the real SDS
  and the table of the 418 gauges (`--sds`, `--gauges`).
- 31 Dec: 113 stations of the whole-archive audit were missing from the list of the archive: added (2,604 new gauges became 2,497).
- 31 Dec: report `docs/reports/seafloor_pressure_2026-12-31.pdf`. **To decide:** the swell of the depth limits comes from 50 Pacific gauges
  and its low limit is too high for the Atlantic side (61 of 73 buoys, 26 of 32 coastal gauges below it at 12 s): one wider set, or one set
  per ocean?
- 29 Dec: 139 seafloor and 442 sea-surface places outside the FDSN centres (lists, `others`, `fetch`, `examples`). Listed, not
  downloaded. Open: 30 places by hand; whether coastal bursts and buoy spectra go into the depth set; more buoy-gauge pairs than
  the one tested; the 6 deep Ionian gauges (EMSO, SMART cable) lie below the deep low limit at 95-230 s: sea or sensor?
- Next, at IPGP: `docs/acquisition/PROMPT.md`, then `docs/acquisition/run_ipgp.sh`. Not on `main`.

### Independent spectra (31 Dec 2026, branch `feature/independent-spectra`, from `feature/data-acquisition`)

- Done: `docs/independent_spectra_2026-12` (curves, heat maps, atlas, scripts, results, what and why). Start with its README.
- Against the shipped limits (418 gauges). For other models: `PRESSURE_MODELS=/path/to/models_private.py`; never commit that file.
- **To decide:** keep the 197 sound stations as a separate test, or add them to the limits. **To do:** repeat the deep limits at 0.25-4 s with a
  level gate wider than 20 dB; check the gain of Taiwan and São Jorge. Not on `main`.
