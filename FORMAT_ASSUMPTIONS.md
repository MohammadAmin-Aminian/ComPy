# DART data: formats, access paths and assumptions

Code: `compy_pressure/dart.py` (readers, converter), `compy_pressure/dart_inventory.py` (inventory, command
`compy-pressure-dart`). Tests: `tests/test_dart.py` (synthetic files in the formats below).

**Checked against real files on 9 Dec 2026.** The NOAA hosts were reachable from the cloud session, so the formats below
were read from real files, not only from documentation: the NCEI inventory JSON, deployment 21413_20230712to20240626
(raw CSV 7.4 MB, raw netCDF, QC CSV, tide JSON) and 21413_20210724to20230712 (LO-RES), and the NDBC file
56001t2019.txt.gz. The converter was run on 21413_20230712to20240626 (result in §6). No data file is in the repository;
only the inventory tables (`docs/dart/`).

## 1. Where the data are

| what | URL pattern | notes |
|---|---|---|
| NCEI DART inventory (page) | https://www.ngdc.noaa.gov/hazard/dart/ | JavaScript timeline; data from the JSON below |
| NCEI DART inventory (JSON) | https://www.ngdc.noaa.gov/hazard/json/dart_inventory.json | `regions` → `Atlantic`, `Pacific` → `wmoCodes` (id, lat, lon, `deployed` Y/R, `provider` NDBC/BOM), `deployments` (id, start, end, lat, lon, `className`, caveat) |
| deployment page | https://www.ngdc.noaa.gov/hazard/dart/deployments/<WMO>/?deployment=<id> | links to the files below |
| raw data | https://www.ngdc.noaa.gov/thredds/fileServer/dart_bpr/rawdata/<WMO>/<id>.csv.gz and `.nc` | "unassessed raw" |
| QC data | …/dart_bpr/processed/<WMO>/<id>_qc.csv.gz, `_qc.nc`, `_qc.png` | quality-controlled + tide model + residual |
| tide constituents | …/dart_bpr/processed/<WMO>/<id>_tcon.json | harmonic constants (dbar, degrees, deg/h) |
| ISO metadata | https://www.ngdc.noaa.gov/docucomp/page?xml=… | redirects to data.noaa.gov (**not reachable**: host not allowed in the session) |
| other BPR (PMEL, ODP) | https://www.ngdc.noaa.gov/hazard/bpr/ → /hazard/json/bpr_inventory.json | not used yet |
| NDBC real-time archive | https://www.ndbc.noaa.gov/data/historical/dart/<WMO>t<YYYY>.txt.gz | yearly, LO-RES |
| NDBC station page | https://www.ndbc.noaa.gov/station_page.php?station=<WMO> | position, "Water depth: N m" of the current deployment, owner |

Deployment id: `<WMO 5 digits>_<YYYYMMDD>to<YYYYMMDD>` (`dart.parse_deployment_id`; anything else raises).

`className` of a deployment (anything else raises in `parse_ncei_inventory`):
`report_15sec` = recovered BPR, 15-s data; `report_15min` = **LO-RES** ("only low-resolution data are available if the
bottom pressure recorder was not recovered"); `no_raw` = no raw data.

## 2. NCEI CSV (raw and QC) — as observed

```
// Location Name: DART Bottom Pressure Recorder (BPR) Deployment 21413_20230712to20240626
// Latitude: 30.5139
// Longitude: 152.1314
// Horizontal Datum: WGS-84
// Operator: DOC>NOAA>NWS>NDBC
// datetime [ISO8601], seafloor_pressure_abs_raw [dbar], temperature [K]
2023-07-12T07:00:00Z	0.0	273.15
…
2024-06-26T22:59:45Z	7.622	288.7874
```

QC file columns: `seafloor_pressure_abs_quality_controlled [dbar]`, `seafloor_pressure_abs_modelled [dbar]`,
`seafloor_pressure_residual [dbar]`, `temperature [K]`. Older raw files may have no temperature column (seen in the
LO-RES file). **Older files have no `// key: value` header lines at all** (seen on 10 Dec 2026 in
46404_20121007to20150308: the file starts at the column line, so no `Latitude` / `Longitude`); the position then comes
from the netCDF file or from the inventory (`convert(latitude=, longitude=)`, done by the command with `--inventory`),
and `convert` raises if there is none. Parser rules (each violation raises `DartFormatError` with file and line):

1. header lines `// key: value` before the column line (optional);
2. column line `// datetime [ISO8601], name [unit], …`; known columns must have the units above;
3. rows: tab-separated, one field per column; time `YYYY-MM-DDThh:mm:ss[.f]Z` (UTC); numeric values;
4. a raw (`seafloor_pressure_abs_raw`) or QC (`seafloor_pressure_abs_quality_controlled`) pressure column must exist.

Observed content of raw files and how it is handled:

| observed | handling |
|---|---|
| 0.0 dbar / 273.15 K before deployment (141 samples in 21413) | outside the on-bottom span (dropped) |
| on-deck values (~7.6 dbar) after recovery | outside the on-bottom span |
| fill value 9999 (netCDF `_FillValue`; assumed the same in CSV) | NaN → gap |
| a few spikes at landing (5 samples) | > 5 dbar from a 1-h running median → gap |
| 15-s raw files: perfectly regular (2 019 840 samples, one interval) | grid check passes |
| LO-RES files: 60-s (event / 1-min) and 900-s samples, 30-s and multi-hour jumps, 9 non-increasing times | dominant interval 60 s > 15 s → **refused** |

## 3. NCEI netCDF (metadata only)

NetCDF-4 (CF-1.6, ACDD-1.3), read with `h5py` (in the `pressure` and `dev` extras). Used: variable `depth`
(m, "Depth as determined at time of initial deployment", e.g. 5814 m for 21413), `lat`, `lon`,
`pressure_sensor_info` attributes `make` ("Paroscientific, Inc."), `model` ("410K Digiquartz Pressure Sensor"),
`serial_number`, `precision` 0.006 dbar, `accuracy` 0.6 dbar, `valid_max` 6894 dbar; `bottom_pressure_recorder_info`
(`type` "DART 4G", `wmo_code`, RFO clock-drift fields, often empty); global `time_coverage_resolution` "PT15S"; the
`comment` of the pressure variable (clock checks, buoy adrift, …) is copied into the StationXML comments.

## 4. NDBC real-time archive (LO-RES)

```
#YY  MM DD hh mm ss T   HEIGHT
#yr  mo dy hr mn  s -        m
2019 04 01 00 00 00 1 9999.000
```

`T`: 1 = 15-min, 2 = 1-min, 3 = 15-s (event mode); `HEIGHT` = water-column height in m, converted by NDBC from psia with
a constant 670 mm/psia (stated on the station page); 9999 = missing. `read_ndbc_realtime` converts back to dbar
(height / 0.670 × 6894.757 Pa / 10⁴). 56001t2019: 11 712 15-min, 292 1-min, 16 15-s samples. Never for noise spectra.

## 5. Indian Ocean

The NCEI inventory has no Indian Ocean deployment (its two BOM sites, 55012 and 55015, are in the Pacific/Tasman Sea).
The NDBC real-time archive has 14 Indian Ocean sites (`docs/dart/dart_inventory_sites_2026-12-09.csv`):
India / INCOIS 23217, 23218, 23219, 23220, 23223, 23226, 23227, 23228; Thailand / NDWC 23401, 23461; Australia / BOM
56001 (14.05 S 110.03 E, 5633 m), 56003 (15.02 S 118.07 E), 53046, 53401. **All LO-RES (real-time transmissions)**:
the recovered high-rate BPR records must be requested from the owners (BOM, INCOIS, NDWC); not found online.

## 6. Converter output (`dart.convert`) and the assumptions it rests on

Real test, 21413_20230712to20240626: `DA.21413.10.UDH`, 2023-07-12T09:21:45Z – 2024-06-26T19:45:30Z, 2 018 496 samples
at 15 s in one trace, 5 gaps (landing spikes), depth 5814 m from netCDF (the pressure estimate gives 5848 m, +0.6 %),
StationXML validates (ObsPy schema) and `remove_sensitivity` returns the CSV values exactly; band by sampling
37.5–1260 s (but see §7: below about 100 s this record is a flat resolution floor). Second real test (10 Dec 2026),
46404_20121007to20150308, a file without header lines: `DA.46404.09.UDH`, 2012-10-08T02:54:15Z – 2013-11-19T20:59:45Z,
one trace, position from the inventory, depth 2769 m estimated from pressure (NDBC page: 2780 m, −0.4 %).

| # | assumption | why / how to check |
|---|---|---|
| A1 | Codes: network `DA` (not FDSN-registered), station = WMO id, location = deployment number at the site counted over **all** NCEI deployments by start date (LO-RES included; a new, later deployment keeps the earlier numbers, but an older deployment added to the NCEI inventory afterwards would shift them: freeze the inventory table used, `docs/dart/dart_inventory_2026-12-09.csv`), channel = band code + `DH` (`UDH` at 15 s, 1-min also `U`, 15-min `W`) | agreed 9 Dec 2026; `DH` = ComPy APG convention (7D/XO APGs are HDH/LDH); FDSN band codes U 0.01–0.1 Hz, W 0.001–0.01 Hz |
| A2 | Response = one gain, 10 counts/Pa (1 count = 0.1 Pa), Pa → COUNTS, flat from DC; integer STEIM2 | the file is printed to 1e-4 dbar = 1 Pa (the recorder's own step is 10–14 Pa, A11); float32 would lose 4 Pa at 60 MPa |
| A3 | The 15-s values are averages over the 15 s (Paroscientific period counting); **not** in the response | boxcar sinc: −3.9 dB at 30 s, −2.4 dB at 37.5 s, −0.3 dB at 100 s (`boxcar_attenuation_db`). Verify in NOAA/PMEL DART II/4G documentation; if confirmed, correct spectra or add an FIR stage |
| A4 | Fill value 9999 in CSV as in netCDF | none seen in the 21413 CSV |
| A5 | Times are UTC and exact (BPR clock); no drift correction | RFO and GPS clock-check fields are empty for 21413 ("not recorded") |
| A6 | On-bottom span: within 50 dbar of the median pressure; spikes > 5 dbar from a 1-h running median → gaps; no settling trim (`trim_start_hours` = 0) | QC file of NCEI starts 45 s later than ours (09:22:00 vs 09:21:15 at 21413); a settling drift of the APG during the first days is not removed |
| A7 | Depth: netCDF `depth` > given > NDBC station page (inventory only, current deployment) > estimate from pressure (`depth_from_pressure`, ~1 %) | `depth_source` is in the StationXML comments and the JSON report |
| A8 | Only records with a dominant interval ≤ 15 s and ≥ 99 % regular intervals go into the database | LO-RES refused unless `--allow-low-rate` |
| A9 | Tides are not removed; QC files (with NCEI's despiking and tide model) are readable but the raw file is the default input | the residual column of QC files could serve as a check |
| A10 | Water depth of the inventory = NDBC station page (current deployment); per deployment the netCDF value is used at conversion | 24 sites have no depth in the inventory (pages without "Water depth" or 404) |
| A11 | The recorder resolution (about 1 mm of water) sets the noise floor of a DART record below about 60–100 s; the band by sampling (from 37.5 s) is **not** the band with ocean signal | §7; `pressure_resolution` writes the step and the equivalent white floor into the JSON report of each conversion |
| A12 | `record_days` of the inventory is the deployment length (dates of the id), an upper bound of the data length | 46404_20121007to20150308 holds data until 2013-11-19 only (408 of 882 days): the recorder stopped on the bottom. The "602 record-years" of 15-s data is therefore an upper bound |

## 7. Resolution floor of DART records (measured on two real files, 10 Dec 2026)

The CSV values are printed to 1e-4 dbar (1 Pa), but consecutive values move in steps: about 14 Pa in
21413_20230712to20240626 (DART 4G; 38 % of consecutive samples identical) and about 10 Pa, with multiples, in
46404_20121007to20150308 (20 % identical). This is the known resolution of the system, about 1 mm of water. A step
$q$ with an uncorrelated error is a white floor $q^2 \Delta t / 6$: 490 Pa²/Hz (26.9 dB re 1 Pa²/Hz) for 14 Pa and
250 Pa²/Hz (24.0 dB) for 10 Pa.

Spectra of the two records (6-h Hann windows, 50 % overlap, linear detrend, percentiles over the windows;
dB re 1 Pa²/Hz; tides not removed; script not in the repository):

| period | 21413, 5814 m: 5 % / median / 95 % | 46404, 2780 m: 5 % / median / 95 % |
|---|---|---|
| 30.5 s | 18.3 / 29.8 / 36.5 | 13.6 / 25.1 / 32.2 |
| 40 s | 18.3 / 29.7 / 36.4 | 13.8 / 25.1 / 32.2 |
| 50 s | 18.4 / 29.7 / 36.1 | 14.0 / 25.4 / 32.3 |
| 60 s | 18.3 / 29.4 / 36.0 | 15.9 / 27.6 / 35.5 |
| 80 s | 18.2 / 29.6 / 36.1 | 21.5 / 33.6 / 44.0 |
| 100 s | 19.7 / 30.9 / 37.8 | 23.8 / 36.4 / 47.7 |
| 150 s | 21.8 / 33.4 / 41.3 | 25.5 / 38.1 / 50.6 |
| 300 s | 22.6 / 34.4 / 42.5 | 25.9 / 38.0 / 50.3 |
| 1000 s | 28.2 / 39.5 / 47.0 | 30.1 / 41.7 / 48.5 |

What this shows:

- Both spectra are **flat** from 30 s to 80 s (21413) or 50 s (46404), within 0.4 dB, with no sign of the −3.9 dB sinc
  roll-off at 30 s: a floor added after the averaging, not ocean signal. Its median (29.7 and 25.1 dB) is within
  3 dB of the white floor of the step (26.9 and 24.0 dB).
- The floor moves by 18 dB between the 5 % and 95 % windows. A fixed step does not explain that by itself: the
  quantisation error of a slowly varying signal is not white, and aliased microseism energy (TOMORROW.md §6 B.2b) may
  add to it. The two cannot be separated with these records alone.
- Ocean IG signal stands above the floor from about 60 s at 2780 m (11–13 dB above it at 100–300 s, median) but only
  from about 100 s at 5814 m, and there by 1–5 dB only, up to 500 s.

Consequences: (1) DART records say nothing about the noise notch or the low noise limit below 60–100 s; (2) their low
percentiles are those of the recorder, not of the ocean; (3) with the SNR ≥ 10 dB rule of the depth-limits method, the
deep record (21413) would give almost no valid surface estimate, the 2780-m record would in 100–300 s; (4) a DART floor
curve must be measured per deployment (the step differs between generations). Two deployments only: to be repeated on
more sites and on DART II records before any general statement.

## 8. Five more deployments checked on 10 Dec 2026 (real files, on the Mac)

Downloaded and converted (`compy-pressure-dart download|convert`, raw CSV + netCDF): 46414_20180606to20220608
(Gulf of Alaska, 4667 m), 46404_20100430to20120927 (Cascadia, 2738 m), 44402_20240417to20250508 (NW Atlantic,
2630 m), 41424_20120519to20120805 (W Atlantic, 5232 m), 52406_20230821to20240806 (W Pacific, 1779 m). All five:
StationXML valid (ObsPy schema), response 10 counts/Pa at 1, 10 and 30 mHz, `remove_sensitivity` equal to the CSV
values (0.0 dbar on 1000 samples each), depth from the netCDF.

| finding | handling |
|---|---|
| 41424 (2012) and 46404 (2010) have no `// key: value` header lines (as 46404 of 2012, §2) | position from the netCDF / inventory (unchanged rule) |
| **52406: after recovery the file repeats the hour 11:00-11:59 of 2024-08-06 448 times** (107 760 rows, on-deck 10.8 dbar / 27 C and zeros), so its times clash and `regularise` refused the file | **fixed**: rows before the first and after the last on-bottom sample (file order) are cut before the grid check (`dart._on_bottom_rows`, reported as `timing.rows_off_bottom_cut_before_grid`); clashes on the bottom still raise; test `test_convert_ignores_a_repeated_hour_after_recovery` |
| 46404 of 2010-2012: 54 traces (gaps 1.25 %) | as designed (gaps split traces) |
| **resolution step differs by generation**: 10 Pa (41424 of 2012, 46404 of 2010), 5 Pa (44402 of 2024), **2 Pa (46414 of 2018-22, 52406 of 2023-24)** | white floor q^2 dt / 6: 24, 18 and 10 dB re 1 Pa^2/Hz. The 14 Pa of 21413 (§7) is not the rule: the floor must be measured per deployment (A11) |

Spectra and the alias check: TOMORROW.md §7 (Step B), `docs/reports/depth_limits_DART_2026-12-10.md` and `docs/reports/scripts_2026-12-10/b04_dart_spectra.py`.
