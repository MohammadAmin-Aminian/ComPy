# New seafloor pressure gauges: search, partial download, maps

Command `compy-pressure-acquire` (`compy_pressure.acquisition`). Search of 28 December 2026; nothing has been downloaded into
the archive yet. The brief to start from at IPGP is [acquisition/PROMPT.md](acquisition/PROMPT.md); all steps: [IPGP.md](IPGP.md).

## Run it

```bash
git fetch && git switch feature/data-acquisition && pip install -e ".[pressure,maps]"
export WORK=/data/new_gauges SDS=/path/to/archive/SDS GAUGES=/path/to/gauges.csv   # SDS and GAUGES: what we have
bash docs/acquisition/run_ipgp.sh                      # search, probe, plan, maps; downloads nothing
GO=1 LIMIT=20 bash docs/acquisition/run_ipgp.sh        # trial on 20 gauges
GO=1 bash docs/acquisition/run_ipgp.sh                 # priority 1, 14 days per gauge, 250 GB at most per run
```

Stop and start again at any time: finished gauges are skipped. `PRIORITY=4` takes everything, `DAYS=7` the minimum.
Step by step: `search`, `probe`, `plan`, `download`, `maps` (`compy-pressure-acquire <step> --help`).
Without `search`, `plan` and `maps` use the catalogue shipped with ComPy.

Little disk: run with `MAX_GB`, make the spectra (`compy-pressure-atlas native $WORK/native_plan.csv ...`), delete
`$WORK/SDS`, run again. The folder `$WORK/state` remembers what was done.

## What was found

| step | channels | stations |
|---|---|---|
| pressure-type channels at 14 data centres that have some | 17,932 | 6,931 |
| on the seafloor of an ocean or sea | 5,184 | 3,319 |

One gauge = one sensor of one station (its best channel); 12 DART sites of GeoNet (New Zealand) are added.

| gauges | number |
|---|---|
| found | 3,392 |
| already in the archive | 695 |
| not in the archive | 2,697 |
| ... samples show living data: **can be downloaded** | **2,497** (2,471 stations, 76 networks, 60 of them in areas or years where we have nothing) |
| ... metadata but no data (Tonga-Lau 3J, Chain 2P, Axial 2F, Mendocino 7S, ...) | 133 |
| ... restricted (3F Macquarie; 3S, 8J, 4V, 2V at GFZ) | 47 |
| ... constant signal | 20 |

The 2,497: hydrophone 1,702, DPG 666, APG 89, DART 12, unverified 28. Pacific 1,673, Atlantic 649, Mediterranean 92,
Arctic 36, Southern Ocean 31, Indian Ocean 16. Shallower than 500 m: 316. Usable days: 7 or more at 1,930 gauges,
14 or more at 1,567, 30 or more at 1,198, a year or more at 589.

![Before and after](acquisition/map_before_after.png)

More: [now](acquisition/map_now.png), [after](acquisition/map_after.png), [only the new ones](acquisition/map_additions.png),
[networks](acquisition/networks_new.csv), [full catalogue](../compy_pressure/reference_data/acquisition_catalogue_2026-12.csv).
"Unverified": the metadata name a microbarometer or no model. In the trial two of them showed a peak 100 dB too low (wrong response).

"Now" is 862 gauges at 859 stations (805 of FDSN networks, 54 DART sites): every pressure record listed in the repository. The map
shows 841 of them; 21 have no position in our lists. The atlas uses 418 after its quality tests.

**Correction of 31 December 2026.** The first count (749 gauges now, 2,604 new) missed 113 stations of the archive: the
whole-archive audit has the pressure of XO (44), 9H (23), 1T (20), 6A (12) and 14 others, but the two lists used here did not. They
are now in the list of the archive ([script](reports/scripts_2026-12-31/r00_holdings.py)). Still give `--sds` or `--gauges` at IPGP:
the disk itself is the only full proof.

## How much data

Priority 1: DPG and APG with 7 days or more. 2: hydrophones with 30 days or more. 3: other records of 7 days or more.
4: shorter than 7 days (below the minimum of the atlas). Sizes in GB at the native rate, from the packed size of the samples:

| priority | gauges | 7 days | 14 days | 30 days | 90 days | whole record |
|---|---|---|---|---|---|---|
| 1 | 758 | 103 | **205** | 440 | 1,304 | 5,256 |
| 2 | 441 | 111 | 222 | 475 | 1,022 | 2,933 |
| 3 | 731 | 254 | 437 | 547 | 547 | 547 |
| 4 | 567 | 115 | 115 | 115 | 115 | 115 |
| all | 2,497 | 582 | **978** | 1,576 | 2,988 | 8,851 |

Hours of transfer at 10 MB/s for all gauges: 16, 27, 44, 83, 246. The trial below reached about 11 MB/s.
`search --rate light` takes the 1-Hz channel where the centre has one (1,126 gauges; useful from 4 s only): about 360 GB for
14 days. Those channels were not sampled one by one: run `probe` after it.

## How many days: 14, in seven pieces of two days

Fourteen one-year 1-Hz records of 7 networks, 3-h windows of the atlas, 60 random draws. Median over the gauges of the RMS
difference between the median spectrum of the sample and that of the whole year, in dB
([script](acquisition/sampling_error.py), [table](acquisition/sampling_error.csv)):

| days | pieces | 4-10 s | 10-50 s | 50-300 s |
|---|---|---|---|---|
| 7 | 1 | 6.7 | 3.3 | 2.9 |
| 7 | 7 | 2.4 | 1.3 | 1.2 |
| **14** | **7** | **2.2** | **1.1** | **1.1** |
| 30 | 1 | 6.2 | 2.5 | 2.6 |
| 30 | 7 | 1.8 | 0.9 | 0.9 |
| 60 | 1 | 5.3 | 1.9 | 2.2 |

![Sampling error](acquisition/sampling_error.png)

- Seasons matter more than the number of days: 14 days spread over the record are closer to the year than 60 days in a row.
- 30 days cost 1.6 times more than 14 and gain 0.2-0.4 dB.
- Pieces of 2 days, not 1, keep windows across midnight and longer windows for the infragravity band.
- Limits of this test: few gauges, 1-Hz channels, one year each. The 95 % level is less well sampled (3.8 dB at 4-10 s).

## Tests before a piece is kept

1. **Windows** of 3 h with 50 % overlap: at least 60 % free of gaps, not dead, not clipped (24-bit full scale).
2. **Level** within 20 dB of the low and high limits of ComPy for that depth: in 2.5-8 s where the response is within 40 dB of its
   maximum (so hydrophones with a high corner are tested too), in 60-150 s within 10 dB (not for hydrophones), and in 0.4-1.2 s
   if neither can be judged.
3. **Shape**: the microseism (or swell) peak in 2-20 s must stand at least 10 dB above the noise curve under it (lower convex
   envelope of the median spectrum, 0.5-54 s). Instrument noise alone gives about 0 dB. Not applied to 1-Hz channels: without
   periods below 1.5 s two good gauges off the American east coast (YO) would be refused.

A refused piece is deleted and replaced by a nearby one (3 tries). After 3 refused pieces and none accepted the gauge is left; with
3 refused per accepted piece (plus 3) it is "mostly refused" and stays out of `native_plan.csv`. `download_log.csv` gives the
reason, the height of the peak (`bump_db`) and the level above the low limit (`level_db`). **"peak present: wrong response?"**
marks a good spectrum at an impossible level: the response in the metadata is the suspect, and a calibration may save the gauge.
These tests save disk; the quality tests of the atlas still decide.

How the 10 dB were chosen: 94 random gauges, one or two days each; 66 spectra, with all the low values, looked at by eye. Below
10 dB: 8 gauges, 7 without a peak and YL.B06, which works on some dates only. From 11 dB: a peak in all those looked at except
YY.OBS49, whose level is impossible. Four good gauges on 27
dates through the year at the full rate: 17.7 dB or more. A broken one (7D.J28D): 1-6 dB on 7 of 8 dates.

Trial of 29 December 2026: 30 random gauges, 2 days each, 1.2 GB: 26 kept, 4 refused: ZV.OBS03 (noise only) and three with a
peak at a wrong level (XT.MHTO and XT.PINA, 100 dB too low; 9P.ATL at 70 m, low at long periods). The first version of the test
(28 December) kept ZV.OBS03. `compy-pressure-atlas native` ran on all the kept FDSN gauges. The trial data are not in the archive.

## Outside the FDSN centres: coastal gauges and the sea surface

Search of 29 December 2026 ([brief](acquisition/PROMPT_WAVES.md)). Two lists that are never mixed:
[seafloor pressure](../compy_pressure/reference_data/seafloor_pressure_other_2026-12.csv) and
[sea surface](../compy_pressure/reference_data/sea_surface_2026-12.csv). Nothing has been downloaded into the archive.

```bash
compy-pressure-acquire others --out $WORK                                   # lists, sizes, map; downloads nothing
compy-pressure-acquire fetch --out $WORK/others --one-per-station --dry-run # seafloor, latest record of each place, 14 days
compy-pressure-acquire fetch --out $WORK/others --one-per-station --max-gb 20
compy-pressure-acquire fetch --out $WORK/others --kind surface --sources CDIP NDBC
compy-pressure-acquire examples --out $WORK                                 # the four figures of the sea surface below
```

`fetch` can be stopped and started again. It opens at most two connections per server.

| seafloor pressure | places | sensors | depth (m) | sampling | whole (GB) | by program |
|---|---|---|---|---|---|---|
| USGS moorings | 87 | 87 | 0.2-65 | 1-32 Hz, 18 places continuous, others in bursts | 17 | yes |
| OOI coastal moorings | 7 | 7 | 22-552 | 1-2 Hz, bursts of 17 min | 1 | yes |
| Duck pier (FRF) | 5 | 5 | 1-3.5 | spectra only | 55 | yes |
| OOI cable, Axial Seamount (BOTPT) | 4 | 4 | 1519-1543 | 20 Hz, kept at 2 Hz | 1,593 (text) | yes |
| USGS reefs and coasts | 17 | 143 | shallow, see each release | 1-4 Hz, some not checked | 51 | by hand |
| Zenodo and SEANOE | 13 | 45 or more | 1-2505 | 2-16 Hz; Marmara 0.2 Hz | 18 | by hand |
| EMSO Western Ionian Sea (3 on the SMART cable) | 6 | 6 | 1917-2072 | continuous: 4 at 15 s, 2 at 2 s | 1 (text) | yes |
| **all** | **139** | **297** | | | | **109 places** |

| sea surface | places | what | whole (GB) | by program |
|---|---|---|---|---|
| CDIP (USA, Pacific islands), without the Great Lakes | 187 | displacement, 1.28 or 2.56 Hz | 443 | yes |
| NDBC (NOAA), without the Great Lakes | 141 | hourly spectra, 0.02-0.485 Hz | 1.6 | yes |
| Australian buoys (AODN) | 81 | displacement, 1.28 or 2.5 Hz | 214 | yes |
| Duck pier (FRF) | 22 | spectra | 120 | yes |
| OOI moorings | 11 | displacement | ? | by hand |
| **all** | **442** | | | **431 places** |

![Places outside the FDSN centres](acquisition/map_other_sources.png)

Every record marked "by program" was opened and a short window of it read. What to know before use:

- **These are mostly coastal gauges**: of the 109 places read by program, 64 are shallower than 10 m, 32 between 10 and 100 m,
  13 deeper. They fill the shallow end; the deep set gains the 6 Ionian gauges and ASHES on Axial Seamount.
- **Most are bursts of 3 to 137 minutes (often 17). The atlas needs 3-h windows without gaps, so `compy-pressure-atlas native` skips them.**
  `fetch` therefore writes `spectra/<id>.csv` for each record: 5, 50 and 95 % over windows as long as the bursts. Column `lines` is
  the number of frequencies averaged: with one or two, the spread is chance.
- Seafloor files go to `SDS/` and `StationXML/` under network `XX` (no registered code: do not publish them so). The station codes
  `P0001`... are those of the list: keep the code of a place when the list changes.
- Pressure is absolute at some gauges and relative to the atmosphere at others. This changes the mean, not the spectrum.
- Lagoons, estuaries and the surf zone (column `setting`) do not see the open-ocean swell: choose with `--settings shelf slope deep`.
- The BOTPT gauges are also at EarthScope (OO.AXCC1, AXEC2, AXID1), where our samples were flat. The text files of OOI are
  alive, but heavy: 102 MB per gauge and day. The two PREST gauges are in the catalogue above and are not repeated here.
- Ionian Sea, one test of 4 to 14 days per gauge: between 95 and 230 s all six go below the deep low limit of ComPy, by 3 dB (SMART
  cable repeaters 2 and 3) to 13 dB (Dione). A quiet, half-closed sea or the sensors: not decided. At 20-35 s they are flat at
  12-20 dB, which looks like instrument noise. Calipso has gaps of days to weeks, and the same position as Dione in the files.
- USGS files whose pressure is missing or in a wrong unit (`10109advb`, `8474advb`) are left out.

### What the sea surface is good for

![Waves at three buoys](acquisition/surface_waveforms.png)
![Spectra of five buoys](acquisition/surface_spectra.png)

A buoy is not a pressure gauge, but linear theory carries its spectrum down to any depth: `S_p = (rho g / cosh kh)^2 S_eta`.
Test on the Washington shelf, 1-7 June 2016: buoy CDIP 036 against the OOI gauge CE06ISSM at 30 m, 31 km apart. Between 7 and 20 s
the median difference is 0.0 dB; single periods differ by up to about 2 dB. One week, one pair: more pairs are needed.

![Buoy against seafloor gauge](acquisition/surface_against_seafloor.png)
![The same spectra at four depths](acquisition/surface_to_seafloor.png)

- Usable: the wind-wave and swell band, about 2.5-25 s, and only where the waves reach the seafloor (at 300 m: longer than about 10 s).
- Not usable: infragravity waves (longer than about 25 s) and microseisms (second order). The buoys do not measure them.
- At 30 m both the gauge and the buoy pass the shallow high limit of ComPy at 5-10 s. That limit comes from gauges down to 500 m and
  is too low for the coast; the depth-dependent set is the one to use there.
- Not yet used in the limits. It could give the wave term of the depth set (`S_eta` percentiles) many more sites.

### PPSDs of the new places, and of the buoys at depth

`compy-pressure-acquire ppsd --out $WORK` reads a short piece of every place (7 days; 30 for the OOI moorings, 14 for the Ionian
Sea, 2 for Axial Seamount), keeps only the spectra, and draws the figures ([percentiles](acquisition/ppsd_percentiles.csv)). Every
place has the same weight. Averages are over a quarter of an octave, not one octave: the wave band is too steep for that.

![New places by depth](acquisition/ppsd_new_by_depth.png)
![Single new gauges](acquisition/ppsd_new_gauges.png)

- 108 of the 109 places (FRF_xp150m has one spectrum only). A week is not a climate: seasons are missing.
- Lagoons and estuaries are apart: no swell gets there, and they lie far below the limits.
- Below about 5 s in 15-100 m, and below 20 s at 450-541 m, the flat curves are instrument noise, not the sea.
- Each curve ends where fewer than half of its places have bursts long enough. The dashed limits have a hole
  where the wave term of the depth set is not defined.
- The Axial gauges emit single pulses of 32 kPa and 0.4 s, all of one shape. The reader removes them.

![141 buoys at eight depths](acquisition/ppsd_buoys_at_depths.png)
![Three buoys at five depths](acquisition/ppsd_single_buoys.png)

- 141 NDBC buoys, one year of hourly spectra each, sent down with linear theory (2.5-25 s only). No refraction, shoaling or breaking:
  "30 m" means the open-sea waves above a flat bottom at 30 m.
- NDBC writes 0.00 below 0.005 m2/Hz. These hours count, but have no level: the 5 % line stops where they are more than 5 %.
- The limits and the 5-95 % range are not the same thing: the limits come from the gauges of the atlas, the range from the hours of
  the buoys. Between 10 and 20 s the 95 % line of the buoys is 2-9 dB above the high
  limit at 30-200 m. This is not proof of an error, but it is worth a test with more gauges.
- **The swell limits describe the Pacific.** At 12 s and 30 m the median of 61 of the 73 buoys on the Atlantic side of America is below
  the low limit, against 6 of 68 in the Pacific; of the open-coast gauges at 5-100 m, 26 of 32 against 1 of 9. The swell of the depth
  set comes from 50 Pacific gauges. There is now [one set per ocean](OCEAN_LIMITS.md). See the [report of 31 December](reports/seafloor_pressure_2026-12-31.pdf).

### Found, but not in the lists

Recorders slower than one sample per minute, sites that publish only wave heights, login or commercial archives:
[other_sources.csv](acquisition/other_sources.csv).

## Sources

- Asked: RESIF, GFZ, UiB, AusPass, INGV, IPGP (GEOSCOPE), BGR, ETH, ORFEUS, NOA, KOERI, NIEP, LMU, ICGC, BGS, IGN, NRCan, GeoNet,
  USP, EarthScope (IRIS). SCEDC and NCEDC have pressure on land only. GEOSCOPE has no seafloor pressure channel of its own.
- Not reachable from the search machine (plain HTTP): KIT, OSDC, IESDMC. `search` asks them again.
- NOAA DART: 371 of the 375 recovered records are already converted (`compy-pressure-dart`).
- By registration or by hand (S-net, DONET, N-net, Ocean Networks Canada, DAS): [other_sources.csv](acquisition/other_sources.csv).
- DAS measures strain, not pressure. It is listed, not used in the pressure model.
- Left out: land barometers, lakes, sensors inside housings, IMS hydrophones moored in the SOFAR channel, floats, Mars.
- EarthScope closed its availability service in July 2026, so `probe` proves the data with one-minute samples.
