# To use at IPGP: what was done in December 2026, why, and what to run

Branch `feature/data-acquisition` (nothing is on `main`). Start here. The whole story with figures:
[report of 31 December 2026](reports/seafloor_pressure_2026-12-31.pdf).

## What was done and why

| Work | Why | Where |
|---|---|---|
| Search of all open data centres: 3,392 seafloor pressure gauges, 2,497 of them new | more stations for the noise models | [ACQUISITION.md](ACQUISITION.md), `compy_pressure/reference_data/acquisition_catalogue_2026-12.csv` |
| Download program with a test of the data; 14 days in 7 pieces | little disk and time: 14 spread days are as good as 60 in a row | `compy-pressure-acquire` |
| 139 coastal and deep places outside the seismological centres | shallow water was only Pacific | `seafloor_pressure_other_2026-12.csv` |
| 442 places at the sea surface (wave buoys) | they give the swell at any depth | `sea_surface_2026-12.csv` |
| **Limits per ocean** | the swell of the global limits is that of the Pacific | [OCEAN_LIMITS.md](OCEAN_LIMITS.md), `pressure_noise_limits(..., ocean=)` |

## Stations

| | Now | New | Possible total |
|---|---|---|---|
| Gauges of the data centres | 862 | 2,497 | 3,359 |
| Stations | 859 | 2,471 | 3,330 |
| Places outside the data centres | 0 | 139 | 139 |
| Gauges in the noise models | 418 | after download and tests | at most 2,336, plus 12 DART |

New means **found and listed**: nothing is downloaded into the archive yet.

## What to run

1. **Install**
   ```bash
   git fetch && git switch feature/data-acquisition && pip install -e ".[pressure,maps]"
   ```
2. **Plan with the real archive.** Downloads nothing. Stations that are already on the disk leave the list.
   ```bash
   export WORK=/data/new_gauges SDS=/path/to/SDS GAUGES=/path/to/gauges.csv
   bash docs/acquisition/run_ipgp.sh
   ```
3. **Trial, then the first download** (DPG and APG, 14 days: 205 GB, about 6 hours at 10 MB/s; can be stopped and started again)
   ```bash
   GO=1 LIMIT=20 bash docs/acquisition/run_ipgp.sh
   GO=1 bash docs/acquisition/run_ipgp.sh
   ```
4. **Spectra of the new gauges**, then the atlas as before ([PRESSURE_ATLAS.md](PRESSURE_ATLAS.md))
   ```bash
   compy-pressure-atlas native $WORK/native_plan.csv --out $WORK/native --cache $WORK/cache
   ```
5. **Limits again, global and per ocean** (works today with the inputs of the 418 gauges)
   ```bash
   INPUTS=/path/to/inputs OUT=$WORK/limits bash docs/ocean_limits/run_ipgp.sh
   ```

Or give Claude Code there this sentence: *Read docs/IPGP.md and docs/acquisition/PROMPT.md, then do step 2 and show me the plan
before you download anything.*

## Sizes

| | 7 days | 14 days | 30 days | Whole records |
|---|---|---|---|---|
| DPG and APG (758 gauges) | 103 GB | **205 GB** | 440 GB | 5.3 TB |
| All new gauges (2,497) | 582 GB | 978 GB | 1.6 TB | 8.9 TB |

## Still open

- Are more of the new stations already on the disk? Step 2 tells.
- Infragravity waves per ocean: step 5.
- Buoys and gauges were compared directly at one pair of places only; no buoys off Europe, Africa or in the Mediterranean.
- Not in the lists: Japan (S-net, N-net, DONET) and Ocean Networks Canada, which need a registration.
