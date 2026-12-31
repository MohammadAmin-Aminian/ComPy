# Depth limits per ocean

One set of depth-dependent pressure limits for each of: **Pacific**, **Atlantic**, **Gulf of Mexico and Caribbean**, **Indian**.
Made on 31 December 2026 at the request of M.-A. Aminian. The global set is unchanged and stays the default.

```python
from compy_pressure import pressure_noise_limits
from compy_pressure.atlas.ocean_limits import ocean_of

ocean = ocean_of(38.5, -70.4)  # "Atlantic"; "none" where there is no set
pressure_noise_limits([8, 12, 16], depth=100, kind="low", set="depth", ocean=ocean)
```

## Why

The swell of the global depth set comes from 50 gauges, all on the Pacific shelf. On the Atlantic side its low limit is too high: 61
of 73 buoys and 26 of 32 new coastal gauges were below it at 12 s.

## How

| Period | Sea-surface spectrum of the ocean |
|---|---|
| 3-18 s | 5 and 95 % across the wave buoys of the ocean, of the median spectrum of each buoy (last year of its record) |
| 18-25 s | a straight line between the two: **not measured** |
| above 25 s | the global set (infragravity waves; buoys do not see them), or the gauges of the ocean at IPGP, see below |

- The same steps as in the global set follow: sent down with linear waves, then the larger of the wave term and the floor.
- The floor and its law with depth are those of the global set. So **only water shallower than about 1000 m changes** (at 12 s down to
  about 450 m; above 25 s the new fit moves the lines by 1.5 dB at most).
- 409 buoys read, 293 used (NDBC 103, CDIP 153, Australia 37). Left out: 69 with less than 120 days, 34 sheltered (less than 60 degrees
  of open sea up to 300 km), 13 from New South Wales whose files have wrong units (wave heights of 65-96 m).
- One value per 1-degree cell, so that California does not decide for the Pacific.
- NDBC rounds to 0.01 m2/Hz. Under -20 dB only the other buoys count.

## Result

![Limits](ocean_limits/O2_limits_by_ocean.png)

Low / high limit at 12 s, dB re 1 Pa2/Hz (all periods: [limits_by_ocean.csv](ocean_limits/limits_by_ocean.csv)):

| Depth | Global | Pacific | Atlantic | Gulf, Caribbean | Indian |
|---|---|---|---|---|---|
| 30 m | 67 / 83 | 69 / 80 | 49 / 74 | 41 / 64 | 58 / 83 |
| 100 m | 53 / 69 | 55 / 65 | 35 / 59 | 27 / 49 | 44 / 69 |
| 250 m | 17 / 33 | 19 / 29 | -1 / 23 | -10 / 13 | 8 / 33 |

## Checks

- **Pacific buoys against the 50 Pacific gauges** (two independent measurements): 2 dB apart for the low limit at 12 s, 4 dB for the high.
- **New seafloor gauges, not used to make the limits** (open coast, 5-150 m, 7 days, median level):

| Inside the limits | Global set | Set of the ocean |
|---|---|---|
| Atlantic, 12 s | 7 of 31 | **29 of 31** |
| Atlantic, 16 s | 7 of 31 | 22 of 31 (7 above) |
| Atlantic, 8 s | no limit there | 30 of 32 |
| Pacific, 12 and 16 s | 8 of 9 | 8 of 9 |
| Gulf, 12 s | 0 of 2 | 0 of 2 (one place, 10 to 12 dB below) |

![Test](ocean_limits/O3_test.png)

## Limits of these limits

- **The Atlantic is its western side**: 72 buoys off North America and the Antilles, one off Brazil. No buoy off Europe or Africa.
- **The Indian Ocean is Australia only**, and no new seafloor gauge tests it.
- The low limit of the Atlantic is known to about 4 dB (one standard error), that of the Pacific to 3.5 dB, the high limit of the
  Gulf to 4 dB; the other high limits to about 1 dB. Few, partly sheltered buoys decide a 5 % level.
- Six of the seven gauges above the Atlantic high limit at 16 s are 1-7 dB above it, one 13 dB. They have 7 days only: one week with
  swell is enough.
- Above 25 s nothing is specific to an ocean yet.
- No set for the Mediterranean, the Arctic and the Southern Ocean (no open buoy spectra found): use the global set.
- Linear waves: less good in a few metres of water.

## At IPGP: infragravity waves per ocean

The spectra of the 418 gauges are not in the repository. With them, one command replaces the part above 25 s where an ocean has 10
gauges or more at a period (in December: Pacific about 200, Atlantic 25 hydrophones, Indian 9: too few):

```bash
INPUTS=/path/to/inputs OUT=/path/to/output bash docs/ocean_limits/run_ipgp.sh      # add INSTALL=1 to put them in ComPy
```

## Make it again

```bash
python docs/ocean_limits/o01_buoy_spectra.py $WORK compy_pressure/reference_data/buoy_spectra_2026-12.csv   # 0.6 GB, 5 minutes
python -m compy_pressure.atlas.ocean_limits --out $WORK/ocean_limits --install
compy-pressure-acquire ppsd --out $WORK/ppsd_run                                    # new gauges for the test
python docs/ocean_limits/o02_figures.py $WORK/ocean_limits $WORK/ppsd_run docs/ocean_limits
```

Coefficients `P = A + B log10(T)`: `docs/ocean_limits/<ocean>/pressure_noise_limit_tables.md`; read by the program from
`compy_pressure/reference_data/ocean_limits`. Buoys used: `compy_pressure/reference_data/buoy_spectra_2026-12.csv`
([map](ocean_limits/O4_buoys.png), [spectra](ocean_limits/O1_sea_surface.png)).
