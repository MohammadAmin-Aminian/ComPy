# Latest PPSDs, maps and numbers (31 December 2026)

## Maps and numbers

| | Now | Added by the download | Later |
|---|---|---|---|
| Hydrophone | 460 | 1,702 | 2,162 |
| DPG | 279 | 666 | 945 |
| APG | 69 | 89 | 158 |
| DART | 54 | 12 | 66 |
| Sensor type not verified | 0 | 28 | 28 |
| Coast and other places (not in the data centres) | 0 | 139 | 139 |
| **Gauges and places** | **862** | **2,636** | **3,498** |
| Published PPSDs (papers) | 38 | 0 | 38 |
| Wave buoys, turned into pressure | 293 | 0 | 293 |

- 21 gauges of the archive have no position and are not on the maps.
- The published PPSDs and the buoys are counted apart: they are not gauges of the archive. ALOHA is 13 km from a gauge of the catalogue.

![Now](map_1_now.png)
![Later](map_2_later.png)
![By depth](numbers_by_depth.png)

By depth, type and ocean: `numbers_by_depth.csv`, `numbers_by_type.csv`, `numbers_by_ocean.csv`.

## PPSDs

326 gauges and 215 buoys, same weight for each station.

| Source | Stations | Record used |
|---|---|---|
| Data centres, branch `feature/independent-spectra` (only the sound ones) | 197 (10 of them on the archive disk) | 3-h windows, median 50 per station |
| Papers, same branch | 38 | months to a year |
| Coast and other places | 68 | bursts, days to months |
| Trial download | 23 (1 on the archive disk) | 2 days |
| Wave buoys at their own water depth, 5-500 m | 215 | one year |

![Map of the PPSDs](map_3_ppsds.png)
![By depth](ppsd_1_by_depth.png)
![By sensor, deep water](ppsd_2_by_type.png)

**The gauges behind the limits are not in these figures.** Their windows are on the disk at IPGP; their last figure (November) is
[global_density.png](../results/pressure_atlas_2026-11/global_density.png). To add them, see below.

### All, shallow, deep

![All](ppsd_all.png)
![Shallow](ppsd_shallow.png)
![Deep](ppsd_deep.png)

- Shallow: less than 500 m, 80 gauges and 215 buoys. Deep: more than 1000 m, 227 gauges. All: also the 19 gauges between them.
- A buoy counts only where its waves reach the seafloor with a loss of at most 20 dB, and up to 25 s.
- The 5 % line has gaps near 12-25 s: too many buoy spectra are rounded to zero there.
- The lower panel gives the stations at each period: a step in the median (25, 50, 110, 300 s) is a change of stations, not of the sea.
- Dashed: static limits of ComPy, made from the gauges of the archive. Numbers: `ppsd_all_shallow_deep.csv`.

### Wave buoys as pressure at depth

Linear waves take each surface spectrum down to the seafloor. Two versions:

- at the water depth of each buoy (215 buoys; the other 78 are deeper than 500 m, 67, or have no published depth, 11);
- all 293 buoys at the same depth: 30, 50, 100, 200, 300, 500 m.

![Buoys and gauges at the same depths](ppsd_3_buoys_and_gauges.png)
![Buoys by ocean](ppsd_4_buoys_by_ocean.png)
![Buoys at chosen depths](ppsd_5_buoys_at_chosen_depths.png)

Median at 12 s, dB re 1 Pa²/Hz: gauges against buoys 65 / 68 (5-30 m), 64 / 66 (30-100 m), 41 / 31 (100-500 m; only 11 gauges, other depths).

## How to read them

- The buoys give only the pressure of the waves between 2.5 and 25 s. Below that, and in deep water, real gauges are louder: microseisms and
  the noise of the instrument are not in a buoy.
- The 5 % line of the buoys stops where more than 5 % of the spectra are zero: NDBC rounds to 0.01 m²/Hz.
- Flat lines below 2 s in shallow water are the resolution of the coastal gauges, not the sea.
- Hydrophones stop at 50 s; the step near 50 s in the figure by depth is where they leave.
- 30-1000 m: few gauges, many of them short records of air-gun surveys, so the 95 % line is too high there.

## Files and commands

`histograms.npz`: `id`, `period_s`, `level_db`, `share` (station x dB x period, 1/10000, 65535 = none), `buoy_depth_m`, `buoy_mean`, `buoy_count`.
`stations.csv`: source, type, position, depth, windows.

```bash
git worktree add ../independent origin/feature/independent-spectra
compy-pressure-acquire ppsd --out places                             # coast and other places
python docs/ocean_limits/o01_buoy_spectra.py buoys buoys/buoy_spectra.csv   # one year of each buoy
python docs/ppsd_latest/p01_collect.py docs/ppsd_latest --independent ../independent/docs/independent_spectra_2026-12 \
    --places places --buoys buoys --native /path/to/native --gauges gauges.csv --log download_log.csv
python docs/ppsd_latest/p02_figures.py docs/ppsd_latest
python docs/ppsd_latest/p03_all_shallow_deep.py docs/ppsd_latest
```

At IPGP, give the folder of the archive windows to `--native` (without `--log`) and a table with `seed_id, type, lat, lon, depth_m` to `--gauges`:
the 418 gauges then join the same figures.
