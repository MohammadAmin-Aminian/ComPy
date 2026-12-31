# Independent spectra of seafloor pressure (December 2026)

Pressure spectra from sites that were **not** used to make the ComPy noise limits: 20 papers or data sets, and 244 stations
computed from open data. They answer one question: do the limits hold somewhere else?

Start here: [figures/PPSD_atlas.pdf](figures/PPSD_atlas.pdf) (32 pages: maps, every spectrum, sources, stations, rejected data).

## Main numbers

| | Number |
|---|---|
| Papers and data sets (No. 1–20) | 20, with 81 usable curves |
| Archive stations with a spectrum (No. 21–70) | 244 in 50 areas (282 tried) |
| ... that look sound | 197 (27 have a wrong gain, 12 are doubtful, 8 are too low) |
| ... sound, deeper than 1000 m, 60 days or more | 90; these make the test below |

**Were they already on the disk at IPGP?** Checked against `compy_pressure/reference_data/archive_holdings_2026-12.csv`
(862 gauges), column `in_archive` of `earthscope.csv`:

| `in_archive` | Meaning | Stations | Sound |
|---|---|---|---|
| `yes` | this station is on the disk, but not among the gauges of the limits | 22 | 10 |
| `network` | other stations of the same deployment are on the disk | 15 | 13 |
| `no` | nothing of this deployment is on the disk | 207 | 174 |

- On the disk: GLIMPSE (2A) 7, Iquique (XW) 5, Tyrrhenian and Ionian (YD) 4, Lau (YL) 2, CASIE21 (YR) 2, Rainbow (X3) 1, Ross Sea (KP) 1.
- All 222 others are in the download catalogue of [ACQUISITION.md](../ACQUISITION.md). **Their raw data were not kept here**, only the
  spectra: up to 5 stations per deployment, a median of 54 windows of 3 h at long periods.
- Of the papers, only IMS H08S (No. 14, Diego Garcia) is on the disk (IM.H08S1–3). The other sites are more than 20 km from any gauge of the
  list. No. 16 has no published position and was not checked.

## Result

![Limits of the archive stations alone, against the ComPy limits](figures/limits_against_archive.png)

Deep water, static limits, dB re 1 Pa²/Hz. "79" leaves out Taiwan and São Jorge.

| Period | Low: ComPy | 90 stations | 79 | High: ComPy | 90 stations | 79 |
|---|---|---|---|---|---|---|
| 1 s | −16 | −27 | −27 | 5 | 12 | 9 |
| 5 s | 3 | −3 | −1 | 42 | 52 | 45 |
| 25 s | −30 | −31 | −31 | 11 | 24 | 17 |
| 140 s | 25 | 16 | 26 | 50 | 57 | 52 |

- **100–300 s: the limits hold** within about 2 dB once Taiwan (low) and São Jorge (high) are set aside.
- **0.25–2 s: they are too narrow.** The low limit of the new stations is about 10 dB lower, the high limit about 7 dB higher. No single
  area explains it. One possible reason, not tested: the 20 dB level gate of the atlas removes quiet and loud gauges.
- **20–45 s:** low −1 dB, high +6 dB.
- **Share of windows outside** the depth limits (5 % below and 5 % above are expected): 13.6 and 9.9 % for the 90 stations, 9.3 and 7.1 % for the
  54 differential gauges without Taiwan.
- **Shallow water is not tested.** All 19 sound stations shallower than 500 m are short records.

These numbers use the limits shipped with ComPy (15 December 2026, 418 gauges).

## What was done, and why

| Step | What | Why |
|---|---|---|
| 1 | Listed the networks behind the limits and left them out | a test needs data that the limits have not seen |
| 2 | Searched papers and archives ([search_log.csv](search_log.csv)) | many sites are published only as figures |
| 3 | Read the curves: numbers of the authors if they exist, else vector lines, else the colours of the figure | each step down is less exact; `sources.csv` says which was used |
| 4 | Drew each reading over the original figure | to catch errors of axis or colour |
| 5 | Turned everything into dB re 1 Pa²/Hz against period | µPa²: −120 dB; m² of water: +80.05 dB |
| 6 | Computed spectra from raw EarthScope data, up to 5 stations per deployment, spread over depth | papers alone give few long records |
| 7 | Marked bad stations by the microseism peak, **without** using the limits | marking with the limits would make the test circular |
| 8 | Pooled the sound deep stations, same weight for each, and took 5 and 95 % | the same rule as the limits |
| 9 | Left out one area at a time | to see if one area decides the result: Taiwan and São Jorge do, at long periods |

**How the archive spectra are made** (`scripts/iris_ppsd.py`): Welch, Hann, half overlap, full response removed. Long periods: 8 blocks of
5 days (1 day if there is only a fast channel) spread over the record, 3 h windows. Short periods (below 4 s): 8 blocks of 3 h, 1 h windows.

## Files

| Path | Content |
|---|---|
| `digitized/*.csv` | curves: `period_s`, `level_db`, `statistic`, `flag`. **An empty `flag` means usable** |
| `digitized/ES_<net>_<year>_<station>.csv` | the same for the archive stations |
| `digitized/summary.csv`, `earthscope_vs_models.csv` | each curve against the limits at its depth |
| `grids/*.npz` | heat maps: `period`, `db`, `prob` (% of windows per dB), `windows` (0: not known) |
| `earthscope.csv` | archive stations: position, depth, sensor, windows, `use`, `in_archive` |
| `sources.csv`, `stations.csv` | papers: source, statistic, caution; positions of their sites |
| `not_used.csv`, `earthscope_failed.csv` | what was rejected or could not be opened, and why |
| `results/` | limits of the archive stations, sensitivity, windows outside the limits |

```python
import pandas as pd

c = pd.read_csv("digitized/ES_ZF_2011_319.csv", keep_default_na=False)
c = c[(c.statistic == "median") & (c.flag == "")]  # period_s, level_db
```

## Use it at IPGP

```bash
git fetch && git switch feature/independent-spectra && pip install -e ".[pressure,maps]" pyshp
cd docs/independent_spectra_2026-12
python scripts/held_check.py . ../../compy_pressure/reference_data/archive_holdings_2026-12.csv
python scripts/compare2.py . && python scripts/earthscope_vs_models.py .
python scripts/report_numbers.py . && python scripts/report_sensitivity.py . && python scripts/figure_limits.py .
python scripts/atlas.py . <folder with 110m.zip, 50m.zip, 10m.zip: Natural Earth land>
```

- **Other limits** (for example those of the manuscript): `export PRESSURE_MODELS=/path/to/models_private.py`, then run the same
  commands. The file needs `DEEP_LO`, `DEEP_HI`, `SHAL_LO`, `SHAL_HI`, `line()` and `anydepth()`; see `scripts/models.py`. Do not commit that file.
- **Better spectra:** the raw data are in the catalogue of `compy-pressure-acquire`. Download them, then run `compy-pressure-atlas native`,
  so the new stations go through the same estimator and the same screens as the others.
- **Not needed again:** the scripts that read figures (`digitize*.py`, `ppsd_colours.py`, `mermaid_maps.py`, `webb91.py`, `antarctic.py`, ...) are kept
  as a record. They need the figures of the papers, which are not here because of copyright; `sources.csv` gives paper and figure number.

### To do next
1. Repeat the deep limits at 0.25–4 s with a level gate wider than 20 dB.
2. Check the gain of Taiwan (YM 2007–2008) and São Jorge (4U) with the vertical seismometer.
3. Look at the raw data of the 22 stations already on the disk. GLIMPSE and YD have a wrong response there: all 11 fail here too.
4. Decide: keep the new stations as a separate test, or add them to the limits. Not both.
5. Shallow water outside the Pacific is still missing.

## Cautions

- 3 h windows are few: 85 of the 244 stations have fewer than 20. The 5 and 95 % lines of one station are rough; the pooled limits are better.
- Hydrophones are flagged beyond 50 s: they rise steeply there, probably sensor noise. Differential gauges stop at 300 s in the pooled limits.
- Records shorter than 60 days are mostly air-gun surveys.
- The archive heat maps go from −100 to 120 dB. Windows outside are not counted, so some columns of 56 stations sum to less than 100 %.
  The 90 stations of the test are not affected; the curves in `digitized/` are made from all windows.
- **No. 6 and 7** print "Amplitude [dB]" without a unit; taken as dB re 1 Pa²/Hz because the levels agree with their neighbours.
- **No. 12:** the caption says Pa²/Hz but the numbers only fit m²/Hz, so 80 dB were added. To confirm with the authors.
- **No. 2, 13, 14, 15, 20** are floats, moorings or sound-channel sensors, not on the seafloor. **No. 18** is aliased: upper limit only.
- **No. 17** (Marmara) is almost enclosed; low infragravity levels are expected there.
- Readings were made once. No second person has repeated them.

## Checks

| Check | Result |
|---|---|
| ALOHA, figure read here against the numbers of the authors | median difference 0.7 dB |
| MERMAID heat maps against the lines of the authors | bias about −0.6 dB, 95 % within 2.2 dB |
| Archive code against ObsPy PPSD (YS.PL36, 20 days) | within 3.5 dB, 4.7 dB at 60 s |
| Archive code against the PPSD of the archive (7D.J23A) | within 2 dB at 5, 15, 60, 100, 150 s; 8 and 11 dB on the steep slopes at 8 and 30 s |
| Southeast Indian Ridge, two sensors | same within 0.1 dB |

## Credits

Curves and heat maps come from the papers and data sets in `sources.csv`: cite them, not this folder. Tristan da Cunha: Zhang et al. 2023,
Zenodo 7239034 (CC BY). ALOHA: Duennebier and Howe, SEANOE 10.17882/92104 (CC0). Archive stations: EarthScope Data Services; cite the
DOI of each network. Maps: Natural Earth.
