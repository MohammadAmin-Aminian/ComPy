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
