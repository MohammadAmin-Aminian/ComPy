# New seafloor pressure gauges: search, partial download, maps

Command `compy-pressure-acquire` (`compy_pressure.acquisition`). Search of 28 December 2026; nothing has been downloaded into
the archive yet. The brief to start from at IPGP is [acquisition/PROMPT.md](acquisition/PROMPT.md).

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
| already in the archive | 582 |
| not in the archive | 2,810 |
| ... samples show living data: **can be downloaded** | **2,604** (2,563 stations, 81 networks, 63 of them in areas or years where we have nothing) |
| ... metadata but no data (Tonga-Lau 3J, Chain 2P, Axial 2F, Mendocino 7S, ...) | 136 |
| ... restricted (3F Macquarie; 3S, 8J, 4V, 2V at GFZ) | 47 |
| ... constant signal | 23 |

The 2,604: hydrophone 1,757, DPG 699, APG 108, DART 12, unverified 28. Pacific 1,744, Atlantic 683, Mediterranean 93,
Arctic 36, Southern Ocean 32, Indian Ocean 16. Shallower than 500 m: 340. Usable days: 7 or more at 2,037 gauges,
14 or more at 1,674, 30 or more at 1,305, a year or more at 659.

![Before and after](acquisition/map_before_after.png)

More: [now](acquisition/map_now.png), [after](acquisition/map_after.png), [only the new ones](acquisition/map_additions.png),
[networks](acquisition/networks_new.csv), [full catalogue](../compy_pressure/reference_data/acquisition_catalogue_2026-12.csv).
"Unverified": the metadata name a microbarometer or no model. In the trial two of them showed a peak 100 dB too low (wrong response).

"Now" is 749 gauges at 746 stations (692 of FDSN networks, 54 DART sites): every pressure record listed in the repository. The
atlas uses 418 of them after its quality tests. **The archive has 788 stations without DART, so about 96 are not in these lists,
and up to that many "new" gauges may already be there.** Give `--sds` or `--gauges` at IPGP to remove them before the download.

## How much data

Priority 1: DPG and APG with 7 days or more. 2: hydrophones with 30 days or more. 3: other records of 7 days or more.
4: shorter than 7 days (below the minimum of the atlas). Sizes in GB at the native rate, from the packed size of the samples:

| priority | gauges | 7 days | 14 days | 30 days | 90 days | whole record |
|---|---|---|---|---|---|---|
| 1 | 810 | 111 | **221** | 474 | 1,406 | 5,741 |
| 2 | 496 | 118 | 235 | 504 | 1,110 | 3,449 |
| 3 | 731 | 254 | 437 | 547 | 547 | 547 |
| 4 | 567 | 115 | 115 | 115 | 115 | 115 |
| all | 2,604 | 597 | **1,008** | 1,639 | 3,177 | 9,851 |

Hours of transfer at 10 MB/s for all gauges: 17, 28, 46, 88, 274. The trial below reached about 11 MB/s.
`search --rate light` takes the 1-Hz channel where the centre has one (1,157 gauges; useful from 4 s only): about 403 GB for
14 days, 92 GB for priority 1. Those channels were not sampled one by one: run `probe` after it.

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

## Sources

- Asked: RESIF, GFZ, UiB, AusPass, INGV, IPGP (GEOSCOPE), BGR, ETH, ORFEUS, NOA, KOERI, NIEP, LMU, ICGC, BGS, IGN, NRCan, GeoNet,
  USP, EarthScope (IRIS). SCEDC and NCEDC have pressure on land only. GEOSCOPE has no seafloor pressure channel of its own.
- Not reachable from the search machine (plain HTTP): KIT, OSDC, IESDMC. `search` asks them again.
- NOAA DART: 371 of the 375 recovered records are already converted (`compy-pressure-dart`).
- By registration or by hand (S-net, DONET, N-net, Ocean Networks Canada, DAS): [other_sources.csv](acquisition/other_sources.csv).
- DAS measures strain, not pressure. It is listed, not used in the pressure model.
- Left out: land barometers, lakes, sensors inside housings, IMS hydrophones moored in the SOFAR channel, floats, Mars.
- EarthScope closed its availability service in July 2026, so `probe` proves the data with one-minute samples.
