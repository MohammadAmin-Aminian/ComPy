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
LO-RES file). Parser rules (each violation raises `DartFormatError` with file and line):

1. header lines `// key: value` before the column line; `Latitude` and `Longitude` required;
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

NetCDF-4 (CF-1.6, ACDD-1.3), read with `h5py` (optional dependency, `pip install h5py`). Used: variable `depth`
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
StationXML validates (ObsPy schema) and `remove_sensitivity` returns the CSV values exactly; usable band 37.5–1260 s.

| # | assumption | why / how to check |
|---|---|---|
| A1 | Codes: network `DA` (not FDSN-registered), station = WMO id, location = deployment number at the site counted over **all** NCEI deployments by start date (LO-RES included; a new, later deployment keeps the earlier numbers, but an older deployment added to the NCEI inventory afterwards would shift them: freeze the inventory table used, `docs/dart/dart_inventory_2026-12-09.csv`), channel = band code + `DH` (`UDH` at 15 s, 1-min also `U`, 15-min `W`) | agreed 9 Dec 2026; `DH` = ComPy APG convention (7D/XO APGs are HDH/LDH); FDSN band codes U 0.01–0.1 Hz, W 0.001–0.01 Hz |
| A2 | Response = one gain, 10 counts/Pa (1 count = 0.1 Pa), Pa → COUNTS, flat from DC; integer STEIM2 | file resolution is 1e-4 dbar = 1 Pa; float32 would lose 4 Pa at 60 MPa |
| A3 | The 15-s values are averages over the 15 s (Paroscientific period counting); **not** in the response | boxcar sinc: −3.9 dB at 30 s, −2.4 dB at 37.5 s, −0.3 dB at 100 s (`boxcar_attenuation_db`). Verify in NOAA/PMEL DART II/4G documentation; if confirmed, correct spectra or add an FIR stage |
| A4 | Fill value 9999 in CSV as in netCDF | none seen in the 21413 CSV |
| A5 | Times are UTC and exact (BPR clock); no drift correction | RFO and GPS clock-check fields are empty for 21413 ("not recorded") |
| A6 | On-bottom span: within 50 dbar of the median pressure; spikes > 5 dbar from a 1-h running median → gaps; no settling trim (`trim_start_hours` = 0) | QC file of NCEI starts 45 s later than ours (09:22:00 vs 09:21:15 at 21413); a settling drift of the APG during the first days is not removed |
| A7 | Depth: netCDF `depth` > given > NDBC station page (inventory only, current deployment) > estimate from pressure (`depth_from_pressure`, ~1 %) | `depth_source` is in the StationXML comments and the JSON report |
| A8 | Only records with a dominant interval ≤ 15 s and ≥ 99 % regular intervals go into the database | LO-RES refused unless `--allow-low-rate` |
| A9 | Tides are not removed; QC files (with NCEI's despiking and tide model) are readable but the raw file is the default input | the residual column of QC files could serve as a check |
| A10 | Water depth of the inventory = NDBC station page (current deployment); per deployment the netCDF value is used at conversion | 24 sites have no depth in the inventory (pages without "Water depth" or 404) |
