<p align="center"><img src="docs/images/ComPy.png" width="200" alt="ComPy logo"></p>

<h1 align="center">ComPy</h1>

<p align="center"><b>Toolbox for ocean-bottom seismic and pressure data: seafloor compliance, pressure-gauge calibration and noise, Bayesian shear-velocity inversion.</b></p>

<p align="center">
<a href="https://github.com/MohammadAmin-Aminian/ComPy/actions/workflows/tests.yml"><img src="https://github.com/MohammadAmin-Aminian/ComPy/actions/workflows/tests.yml/badge.svg" alt="Tests"></a>
<a href="https://zenodo.org/doi/10.5281/zenodo.13380107"><img src="https://zenodo.org/badge/665032053.svg" alt="DOI"></a>
<a href="https://doi.org/10.1093/gji/ggaf253"><img src="https://img.shields.io/badge/GJI-2025-4B6B8A" alt="GJI 2025"></a>
<img src="https://img.shields.io/badge/python-3.10%E2%80%933.13-3776AB?logo=python&logoColor=white" alt="Python 3.10–3.13">
<a href="LICENSE"><img src="https://img.shields.io/badge/license-GPL--3.0-blue" alt="License GPL-3.0"></a>
<a href="https://orcid.org/0009-0001-9192-2734"><img src="https://img.shields.io/badge/ORCID-0009--0001--9192--2734-A6CE39?logo=orcid&logoColor=white" alt="ORCID"></a>
</p>

ComPy turns raw ocean-bottom seismometer (OBS) and differential pressure gauge
(DPG) records into crustal shear-velocity models. It covers the full chain:
data cleaning, tilt and coherent-noise removal, Rayleigh-wave pressure
calibration, stacked compliance estimation and Bayesian inversion for Vs and
serpentinization. It was developed for the RHUM-RUM experiment in the Indian
Ocean ([Aminian et al. 2025, *GJI*](https://doi.org/10.1093/gji/ggaf253)) and
runs unattended on any broadband OBS network stored as an SDS archive.

## Contents

- [Highlights](#highlights)
- [Why ComPy](#why-compy)
- [Method](#method)
- [Installation](#installation)
- [Quick start](#quick-start)
- [Workflow, step by step](#workflow-step-by-step)
- [Results](#results)
- [Repository structure](#repository-structure)
- [Documentation](#documentation)
- [Support](#support)
- [Citation](#citation)
- [License and acknowledgments](#license-and-acknowledgments)

## Highlights

- **End-to-end pipeline.** One command takes an SDS archive and StationXML to
  compliance, Vs models, figures and a report (`pipeline/run_pipeline.py`).
- **Stacked compliance with full error budget.** Cross-spectra stacked over
  non-overlapping windows, gravity and wave-attraction corrections, Bendat &
  Piersol errors, a covariance bootstrapped over the station's own windows, and
  monthly stacks.
- **Rayleigh-wave DPG calibration.** Per-event gains from teleseismic Rayleigh
  waves, cross-checked against microseism and local-P estimates
  (`compy_pressure`).
- **Vs inversion that says what it resolves.** One command (`compy-invert`) from a
  compliance curve to Vs with credible intervals: errors measured from the
  station's own windows, a prior about a reference model, Vp, density, Moho depth
  and pressure gain uncertain, sampling repeated until it converges, and each
  depth marked as resolved by the data or not ([docs/INVERSION.md](docs/INVERSION.md)).
- **Processed at scale.** RHUM-RUM (YV, Indian Ocean), Pacific Array Young ORCA
  (XE, 30 stations) and a whole archive of 287 stations in 17 networks.
- **Global pressure-noise atlas.** `compy-pressure-atlas` turns an SDS archive of
  seafloor pressure gauges (DPG, APG, hydrophone) into native-rate spectra from
  0.02 to 1260 s, screens failing instruments and builds station-balanced noise
  models by depth, distance to the coast and to the shelf break, sensor and season
  ([docs/PRESSURE_ATLAS.md](docs/PRESSURE_ATLAS.md)).
- **Gauge analysis tools.** Swell-bump detection with the fall of wave pressure with
  depth, spectrum groups of gauges (two level-difference features, k-means, checks with
  a second method and a location study) and wave climate from a wave hindcast
  ([docs/PRESSURE_ATLAS.md](docs/PRESSURE_ATLAS.md#swell-bump-spectrum-groups-and-wave-climate-since-1340)).
- **Dependence analysis.** Which properties of the gauges come together (dependence
  matrix, Cramér's V, links inside networks), what each says about the noise of a
  network that was left out, period by period, the depth limit the data choose, and
  linear wave theory as a model: surface waves seen through the water column plus a
  floor ([docs/PRESSURE_DEPENDENCE.md](docs/PRESSURE_DEPENDENCE.md)).
- **Tested.** CI on Linux (Python 3.10–3.13) and macOS (3.12) with lint, format,
  wheel build and five of the offline examples; Windows is not tested. What is checked and
  what is not: [docs/VALIDATION.md](docs/VALIDATION.md).

## Why ComPy

Going from a broadband OBS record to a shear-velocity profile takes several
steps: removing tilt and horizontal-coherent noise, checking the gain of the
pressure gauge, estimating compliance with its errors, and inverting it in a way
that says what the data resolve. ComPy is for people who want to run this chain,
unattended and with the same choices, on one station or on many networks.

Related tools cover parts of it. [TiSKitPy](https://github.com/WayneCrawford/tiskitpy)
decimates, rotates and cleans OBS data and computes transfer functions and
compliance; ComPy uses it for the decimation, rotation and cleaning steps.
[OBStools](https://github.com/nfsi-canada/OBStools) removes tilt and compliance
noise from vertical records (its port of the MATLAB toolbox ATaCR) and computes
compliance (`comply`). We know of no option in either that calibrates the pressure
gauge from Rayleigh waves or takes the result on to a shear-velocity profile. If
you need only cleaned records or a compliance curve, they may be all you need.

## Method

Long-period seafloor pressure from infragravity waves deforms the crust. The
normalized compliance is the vertical displacement per unit pressure, scaled by
the water-wave wavenumber:

$$
\eta(\omega) = k(\omega)\,\frac{\left|S_{pz}(\omega)\right|}{S_{pp}(\omega)},
\qquad \omega^2 = g\,k\,\tanh(kH),
$$

where $S_{pz}$ and $S_{pp}$ are the pressure–displacement cross-spectrum and the
pressure auto-spectrum stacked over the selected windows, and $H$ is the water
depth. Low frequencies sense deeper structure, down to about one sixth of the
longest water wavelength. ComPy inverts η(ω) for a layered Vs model with a
propagator-matrix forward solver.

## Installation

Python 3.10 or later. With conda (recommended, for Numba):

```bash
git clone https://github.com/MohammadAmin-Aminian/ComPy.git
cd ComPy
conda env create -n compy-env -f environment.yml   # a new name: conda replaces an environment of the same name
conda activate compy-env
```

or with pip:

```bash
python -m venv .venv && source .venv/bin/activate
python -m pip install -e '.[dev,pressure,fast]'
python -m pytest -q
```

The distribution is `seafloor-compy`; it installs the `compy` package and
the `compy_pressure` package. The ComPy 1.2.x module names (`inv_compy`,
`ffplot`, `compy_processing`, ...) still import, with a deprecation warning
that names the new location. Dependencies: NumPy, SciPy, Matplotlib, ObsPy,
TiSKitPy 2.3 or 2.4 and disba. Numba comes with disba and compiles the forward
model, which is then about 75 times faster for the default model (the code
also runs without it). Eight of the ten commands (`compy-pressure ...`) need the
`pressure` extra, the maps need `maps` and the spectrum groups `groups`; a command
started without its extra says which one to install.

To install a release without cloning, take the wheel of the
[release page](https://github.com/MohammadAmin-Aminian/ComPy/releases):

```bash
python -m pip install "seafloor-compy[pressure,groups] @ https://github.com/MohammadAmin-Aminian/ComPy/releases/download/v1.3.5.1/seafloor_compy-1.3.5.1-py3-none-any.whl"
```

The wheel holds the packages and the commands. The network pipeline
(`pipeline/`) and the examples are scripts of the repository and need the clone.
So do four review tools of `compy_pressure`, which read their policy and source
lists from `pressure/docs/` by default: the quality review, the coverage plan,
the microseism campaign and the approved noise model.

## Quick start

Offline, from two synthetic time series of a known crust to compliance and a Vs
profile with its uncertainty (about one minute, no data needed):

```bash
MPLBACKEND=Agg python examples/6_End_to_end_synthetic.py --output worked_example
```

The inversion alone, on a synthetic compliance curve of a known crust (under a
minute on 8 cores):

```bash
MPLBACKEND=Agg python examples/4_Vs_inversion.py
```

A full network run needs `.[pressure,maps]` and two inputs that no command of
the pipeline downloads:

- the waveforms as an SDS archive, in `$COMPY_RUN_DIR/SDS` or in the folder that
  `COMPY_SDS` names;
- the CRUST1.0 tables (`crust1.bnds`, `.vp`, `.vs`, `.rho`) in
  `$COMPY_RUN_DIR/metadata/crust1`, for the inversion stage.

`--fetch` downloads the station metadata and the earthquake catalogue. The
network, stations and catalogue dates of the defaults are those of XE.

```bash
export COMPY_RUN_DIR=~/runs/xe          # SDS/, metadata/, work/, results/, logs/
python -c "import os; from compy.inversion.cli import fetch_crust1; fetch_crust1(os.environ['COMPY_RUN_DIR'] + '/metadata/crust1')"
python pipeline/run_pipeline.py CC11 CC05 --workers 8 --processes 8 --fetch
```

The pipeline runs stages A → G (preprocessing, cleaning, calibration,
compliance, inversion, figures, report) with checkpoints and a JSON run
manifest. All network-specific values live in `pipeline/config.py`; see the
[pipeline guide](pipeline/README.md).

## Workflow, step by step

The figures follow one station through the whole pipeline: **XE.CC11**
(Pacific Array Young ORCA, 7.54°S 133.42°W, 4636 m water depth, April 2018 –
May 2019), from the latest run (stages A–D of 13 November 2026 with ComPy 1.3.0,
inversion of 16 November 2026 with ComPy 1.3.1;
[docs/results/xe_young_orca_2026-11](docs/results/xe_young_orca_2026-11/README.md)).
Steps 1 and 8 place it within the XE network.

| Step | Stage | What it does |
|---|---|---|
| [1. Network and data](#1-network-and-data) | A | Read waveforms and StationXML responses |
| [2. Response removal and cleaning](#2-response-removal-and-cleaning) | A, B | Decimate, remove responses, drop clipped data, mask earthquakes |
| [3. Tilt and coherent noise](#3-tilt-and-coherent-noise) | B | Remove tilt and horizontal-coherent noise from Z |
| [4. Pressure-gauge calibration](#4-pressure-gauge-calibration) | D | Rayleigh-wave gain of the DPG |
| [5. Coherence and window selection](#5-coherence-and-window-selection) | C | Select windows with high Z–P coherence |
| [6. Compliance](#6-compliance) | C | Stacked compliance with errors and monthly stacks |
| [7. Vs inversion](#7-vs-inversion) | E | Multi-chain inversion for Vs, Vp, density, Moho and gain |
| [8. Vs profiles of the network](#8-vs-profiles-of-the-network) | F | Station values and network profiles |

### 1. Network and data

Waveforms are read from an SDS archive with their full StationXML responses;
response epochs, units, timing and gaps are checked per station. XE has 30
Scripps broadband OBS (Trillium 240 + DPG, 50 Hz) at 4386–4824 m water depth on
~40 Ma Pacific seafloor. CC11 is in the central (CC) line.

```bash
python pipeline/fetch_inventory.py && python pipeline/fetch_catalog.py
python pipeline/a_preprocess.py CC11 --workers 8
```

<p align="center"><a href="docs/results/xe_young_orca_2026-11/figures/fig01_map.png"><img src="docs/results/xe_young_orca_2026-11/figures/fig01_map.png" width="600" alt="XE broadband OBS network map with compliance status"></a></p>
<p align="center"><sub><b>XE network.</b> Red: inverted; orange: compliance only; grey: not processed.</sub></p>

### 2. Response removal and cleaning

Each channel is decimated with an anti-alias filter and the instrument response
is removed with an explicit pre-filter: acceleration or displacement for the
seismometer, pascals for the DPG. Ten-minute blocks with a sample at 99 % of
digitizer full scale, or with almost no variance (standard deviation below 5
counts, a dead channel), are removed from all channels with a 5-minute margin
on each side. Earthquakes are masked from the
global catalogue with TiSKitPy, and STA/LTA picks local events. No hourly
glitches were found on XE (fold strength below 2.0), so glitch removal is off
for this network.

```python
import tiskitpy

spans = tiskitpy.TimeSpans.from_eqs(
    (z.stats.starttime, z.stats.endtime),
    minmag=5.85,
    days_per_magnitude=1.5,
    save_eq_file=False,
)
```

<p align="center"><a href="docs/results/xe_young_orca_2026-11/figures/fig03_psd_stages.png"><img src="docs/results/xe_young_orca_2026-11/figures/fig03_psd_stages.png" width="850" alt="CC11 vertical and pressure PSDs before and after cleaning"></a></p>
<p align="center"><sub><b>XE.CC11 spectra.</b> (a) Vertical acceleration after response removal (blue) and after cleaning (orange), median and 10–90 %, with the Peterson noise models. (b) Calibrated pressure. Green: compliance band.</sub></p>

### 3. Tilt and coherent noise

Hourly tilt angles from TiSKitPy's `CleanRotator` are median-smoothed and
interpolated per sample. Horizontal-coherent noise is then removed from the
vertical only, in 24-h windows that avoid the earthquake and local-event spans.

```python
import compy
import tiskitpy
from compy import cleaning

rotated = cleaning.rotate_smoothly(st, hour_centres, angles, azimuths)
local = cleaning.sta_lta_spans(rotated.select(component="Z")[0])
union = cleaning.merge_spans(list(zip(spans.start_times, spans.end_times)) + local)
avoid = tiskitpy.TimeSpans(
    start_times=[s for s, _ in union], end_times=[e for _, e in union]
)
cleaned = compy.remove_coherent_noise(rotated, 24, avoid_spans=avoid, cover_all=True)
```

<p align="center"><a href="docs/results/xe_young_orca_2026-11/figures/fig04_tilt.png"><img src="docs/results/xe_young_orca_2026-11/figures/fig04_tilt.png" width="800" alt="CC11 hourly tilt azimuth and incidence angle"></a></p>
<p align="center"><sub><b>XE.CC11 tilt.</b> Hourly azimuth and incidence angle that minimize vertical variance, coloured by variance reduction.</sub></p>

### 4. Pressure-gauge calibration

The DPG gain is fitted per teleseism by comparing the measured
pressure-to-acceleration ratio of the Rayleigh wave with the water-layer
prediction, in bins of high coherence. The station gain is the median of the
accepted events. For CC11 it is 0.711 ± 0.011 from 14 events, against 0.702
from the independent PressureQC microseism method.

```bash
# --tilt none: pressure and vertical only (the XE horizontals have no valid orientation)
python examples/3_DPG_Calibration.py SDS/ stationxml/ XE CC11 events.geojson --tilt none
```

<p align="center"><a href="docs/results/xe_young_orca_2026-11/figures/fig05_calibration.png"><img src="docs/results/xe_young_orca_2026-11/figures/fig05_calibration.png" width="850" alt="CC11 Rayleigh-wave DPG calibration"></a></p>
<p align="center"><sub><b>XE.CC11 calibration.</b> P–Z coherence of the teleseisms and measured, theoretical and corrected spectral ratios; gain g = 0.711 ± 0.011 from 14 events.</sub></p>

### 5. Coherence and window selection

The cleaned record is cut into non-overlapping 35-min windows. A window is kept
when its median Z–P coherence in the compliance band is at least 0.9 (0.8 when
fewer than 500 windows would remain; the `GJI2025` preset of step 6 uses 0.8)
and its pressure and acceleration levels lie inside the selection gates. CC11 keeps
7314 windows over 14 months. The band is the widest run of coherent bins below
0.8 f_c (kH = 4), where the pressure of the infragravity waves still reaches the
seafloor ([docs/COMPLIANCE_BAND.md](docs/COMPLIANCE_BAND.md)).

<p align="center"><a href="docs/results/xe_young_orca_2026-11/figures/fig06_coherogram.png"><img src="docs/results/xe_young_orca_2026-11/figures/fig06_coherogram.png" width="800" alt="CC11 pressure and vertical spectrograms and Z–P coherogram"></a></p>
<p align="center"><sub><b>XE.CC11, February 2019.</b> Pressure and vertical spectrograms and the Z–P coherogram of 35-min windows, with the band mean (or median) of each window on the right; dashed lines bound the compliance band, red the coherence threshold.</sub></p>

### 6. Compliance

Compliance comes from cross-spectra stacked over all selected windows, with
the gravity and wave-attraction corrections and the Bendat & Piersol error.
The data covariance of the default inversion is a bootstrap over the selected
windows (saved as `cov_rel`); monthly stacks track changes in time and give the
covariance of the 1.2.x inversion. For CC11
the band is 4.9–14.6 mHz, the mean coherence 0.97, and the monthly stacks stay
within −0.9 % and +1.2 % of the full stack.

```python
from compy.compliance import GJI2025, stacked_compliance

pair = cleaned.select(channel="BHZ") + cleaned.select(channel="BDH")
windows = compy.split_stream(pair, 2100)  # 35-min windows
result = stacked_compliance(
    windows, 4636, 0.711, band=(0.0049, 0.0146), criteria=GJI2025, nseg=1024
)
result.compliance, result.uncertainty, result.n_windows
```

<p align="center"><a href="docs/results/xe_young_orca_2026-11/figures/fig07_windows.png"><img src="docs/results/xe_young_orca_2026-11/figures/fig07_windows.png" width="800" alt="CC11 selected windows: spectra, coherence and compliance"></a></p>
<p align="center"><sub><b>XE.CC11 selected windows</b> (150 of 7314 shown): corrected vertical acceleration, calibrated pressure, coherence and per-window compliance with the stacked estimate (red).</sub></p>

### 7. Vs inversion

Since ComPy 1.3 the default is `compy.inversion.auto` ([docs/INVERSION.md](docs/INVERSION.md);
tests in [docs/inversion_overhaul_2026-11/REPORT.md](docs/inversion_overhaul_2026-11/REPORT.md)).
Compliance measures stiffness, so Vs follows only with Vp and density: both are
tied to Vs by rock relations with sampled factors. A soft-sediment unit, crustal
layers that double in thickness, a free Moho depth and a mantle half-space are
sampled with a prior about the CRUST1.0 model of the station (or a model you
give). Errors come from the bootstrap of the station's own windows plus terms for
the slope and level of the curve. Eight chains with parallel tempering run until
they converge.

```bash
compy-invert CC11_compliance_compy.npz --lat -7.5368 --lon -133.4166 --crust1 ~/crust1 --fetch-crust1
```

```python
from compy.inversion import auto, dram

model = auto.model_from_crust1(dram.crust1_column(-7.5368, -133.4166, "crust1"))
result = auto.invert(data, model, gain_sigma=0.05)  # data: auto.compliance_data(...)
result.quality(), result.profile()  # label with reasons; Vs, prior, resolved depths
```

<p align="center"><a href="docs/results/xe_young_orca_2026-11/figures/CC11_inversion.png"><img src="docs/results/xe_young_orca_2026-11/figures/CC11_inversion.png" width="900" alt="CC11: data and fit, residuals, Vs with prior and reference, and what the data constrain"></a></p>
<p align="center"><sub><b>XE.CC11, final model.</b> Data and fit (chi-square 9.2 for 9 data), Vs with its prior and the CRUST1.0 reference, and how much the data narrowed each parameter. The black bar marks the depths the data resolve. The Moho prior comes from the complete Bouguer anomaly and the sediment prior from DSDP Sites 73–75.</sub></p>

### 8. Vs profiles of the network

Each station is inverted alone; the profiles are then compared along the
lines of the array. XE.CC11, from the network table
([XE_final_model.csv](docs/results/xe_young_orca_2026-11/tables/XE_final_model.csv)):

| Depth below seafloor | Median Vs [m/s] |
|---|---|
| 0.5 km | 2487 |
| 1 km | 3090 |
| 2 km | 3520 |
| 4 km | 3985 |

Sediment 86 m (39–137), Vs at 2–5 km 3.81 km/s (3.57–4.05), Moho 8.0 km below
the seafloor (12.7 km below sea level); medians with 5–95 % ranges. The range of
Vs at each depth is drawn in the figure of step 7.

<p align="center"><a href="docs/results/xe_young_orca_2026-11/figures/section.png"><img src="docs/results/xe_young_orca_2026-11/figures/section.png" width="900" alt="Median Vs of the interpreted XE stations from west to east"></a></p>
<p align="center"><sub><b>XE network.</b> Median Vs of the 20 interpreted stations by line, west to east and north to south, with the Moho (white) and its gravity prior (dashed); hatched where the posterior is not narrower than the prior.</sub></p>

For slow and ultraslow ridges, where mantle rock reaches the seafloor, posterior
draws can be converted to a serpentinization upper bound with the Miller &
Christensen (1997) relation of Aminian et al. (2025, Fig. 10c): 0 % at 4.2 km/s
and 100 % at 2.2 km/s (`post.serpentinization_quantiles(z)`). It is not used on
the magmatic crust of XE.

## Results

### Pacific Array Young ORCA (XE), Pacific Ocean

30 stations on about 40 Ma seafloor at 4.4–4.8 km depth; 26 with compliance, 20 interpreted
(run of 13 and 16 November 2026).

- Compliance in a band of each station within 4.9–14.6 mHz (narrowest
  8.5–13.4 mHz at EE01) with Z–P coherence up to 0.97, and 501 to 8572 windows
  per interpreted station; month-to-month variation of 1–3 %. CC07 changes after its
  seismometer dropped from the release arm (Eilon et al. 2021) and uses its stable period.
- Median of the interpreted stations: **Vs 3.75 km/s at 2–5 km** below the
  seafloor, 3.10 km/s at 0.7–1.5 km below the basement, 87 m of sediment, Moho
  7.4 km below the seafloor (12.0 km below sea level).
- Rayleigh-wave gains at 15 stations agree with the independent PressureQC
  microseism gains.

<p align="center"><a href="docs/results/xe_young_orca_2026-11/figures/map_results.png"><img src="docs/results/xe_young_orca_2026-11/figures/map_results.png" width="900" alt="Maps of Vs, sediment thickness and Moho depth of the XE stations"></a></p>
<p align="center"><sub><b>XE results.</b> Vs at 0.7–1.5 km below the basement and at 2–5 km below the seafloor, sediment thickness, and Moho depth below the seafloor with the gravity prior.</sub></p>

<p align="center"><a href="docs/results/xe_young_orca_2026-11/figures/fig08_compliance.png"><img src="docs/results/xe_young_orca_2026-11/figures/fig08_compliance.png" width="900" alt="Normalized compliance of the XE stations by line"></a></p>
<p align="center"><sub><b>XE compliance</b> by line, ±1σ of the full covariance.</sub></p>

Figures, numbers and the table of every station:
[docs/results/xe_young_orca_2026-11](docs/results/xe_young_orca_2026-11/README.md). The run of
29 October 2026 (ComPy 1.2.4–1.2.8) stays in
[docs/results/xe_young_orca_2026-10-29](docs/results/xe_young_orca_2026-10-29/README.md).

### The whole archive, 287 stations

Every OBS station of the archive with a seismometer, cleaned with ComPy 1.2.7 and
inverted with ComPy 1.3.0 (12 November 2026): 287 stations in 17 networks. 232
are labelled good or usable: 155 of the 172 stations meant for interpretation, and
77 of the 115 with nominal or doubtful gains or in shallow water, which should be
read with caution
([report, 7.1](docs/inversion_overhaul_2026-11/REPORT.md#71-quality)). Vs at 2 km
is resolved at 170 of the 232. The per-station table of this run is not
distributed with ComPy.

<p align="center"><a href="docs/results/whole_archive_2026-11/archive_vs_map.png"><img src="docs/results/whole_archive_2026-11/archive_vs_map.png" width="900" alt="World map of Vs at 2 km below the seafloor for the whole archive"></a></p>
<p align="center"><sub><b>Whole archive.</b> Vs at 2 km below the seafloor where the data resolve it; open circles: not interpreted or 2 km not resolved.</sub></p>

### Global pressure-noise atlas, 381 gauges

`compy-pressure-atlas` on the archive of November 2026: 975 pressure channels of 35
networks recomputed from the waveforms with one estimator (3-h windows, 0.02 to
1260 s). After the channel cascade and the screens, 381 gauges of 21 networks
(186 DPGs, 62 APGs, 133 hydrophones; 52 to 5788 m of water) enter the models
([docs/PRESSURE_ATLAS.md](docs/PRESSURE_ATLAS.md)).

<p align="center"><a href="docs/results/pressure_atlas_2026-11/atlas_map_gauges.png"><img src="docs/results/pressure_atlas_2026-11/atlas_map_gauges.png" width="760" alt="Map of the 381 gauges of the noise models, depth by sensor type, gauges per network"></a></p>
<p align="center"><sub><b>The gauges of the atlas.</b> (a) 381 gauges of 21 networks: differential pressure gauges (DPG), absolute pressure gauges (APG) and hydrophones. (b) Water depth by sensor type. (c) Gauges per network.</sub></p>

<p align="center"><a href="docs/results/pressure_atlas_2026-11/atlas_global_model.png"><img src="docs/results/pressure_atlas_2026-11/atlas_global_model.png" width="760" alt="Density of seafloor pressure spectra with the 5 %, median and 95 % models and published reference curves"></a></p>
<p align="center"><sub><b>Seafloor pressure noise, deep-ocean model.</b> Density of the 3-h spectra of the gauges deeper than 200 m (each gauge counts once), with the 5 %, median and 95 % models (black) and the published curves: moored hydrophones (Brown et al. 2014), the ranges of Webb (1998) and the infragravity model of Godin et al. (2013).</sub></p>

### Depth-dependent noise limits and DART data (in development)

Two additions for BRUIT-FM (December 2026). Tested on synthetic data, and run once on the 418 gauges of the rule-V
atlas and five DART deployments (10 Dec 2026, report in [docs/reports](docs/reports)); the figures below are the
synthetic demonstration.

- `compy-pressure-depth-limits` (`compy_pressure.atlas.depth_limits`): the infragravity waves (and the swell, where a
  swell peak is detected) of each gauge are propagated up to the sea surface by linear free-wave theory,
  $S_\eta = \cosh^2(kh)\,S_p/(\rho g)^2$, only inside a validated band: at least 10 dB above the floor, $\cosh(kh) \le 100$ and
  inside the usable band of the sensor. Their percentiles across sites, propagated down to any depth and combined with
  the measured floor ("max" or "sum"), give depth-dependent limits. Method and caveats: [METHODS.md](METHODS.md).
- `compy-pressure-acquire` (`compy_pressure.acquisition`): finds seafloor pressure gauges at all FDSN centres, compares them
  with the archive, and downloads a few tested days of each. It also lists and fetches
  coastal gauges and wave buoys outside those centres (`others`, `fetch`, `examples`). Numbers, maps and use: [docs/ACQUISITION.md](docs/ACQUISITION.md).
- `compy-pressure-dart` (`compy_pressure.dart`, `compy_pressure.dart_inventory`): inventory of the NOAA DART bottom
  pressure recorders (NCEI and NDBC), download, and conversion of the recovered 15-s records to miniSEED and
  StationXML (`DA.<WMO>.<deployment>.UDH`, gain-only response, tides kept). The recorder resolution (10-14 Pa steps on
  the two real files read) makes the spectra a flat floor below about 60-100 s. Formats and assumptions:
  [FORMAT_ASSUMPTIONS.md](FORMAT_ASSUMPTIONS.md); inventory of 9 Dec 2026 in [docs/dart](docs/dart).

```bash
compy-pressure-depth-limits synthetic --out /tmp/depth_limits_demo --figures-dir /tmp/depth_limits_demo/figures
compy-pressure-depth-limits run --config examples/configs/depth_limits_run.example.json --dry-run
compy-pressure-dart inventory --out dart_inventory.csv --ndbc-pages
compy-pressure-dart download 21413_20230712to20240626 --out dart_raw/ --dry-run
compy-pressure-dart convert dart_raw/21413_20230712to20240626.csv.gz --inventory docs/dart/dart_inventory_2026-12-09.csv --out dart_db/
# on real data (METHODS.md section 8): inputs from an atlas build, the run, its checks and figures; DART spectra
compy-pressure-depth-limits inputs --atlas-tables atlas/tables --native native/ --out inputs/
compy-pressure-depth-limits run --config run.json
compy-pressure-depth-limits checks run_out/ --inputs inputs/ --native native/ --figures-dir figures/
compy-pressure-dart validate dart_db/ --raw dart_raw/ --out validation.json
compy-pressure-dart spectra dart_db/ --out dart_spectra/
```

<p align="center"><a href="docs/figures/fig1_synthetic_round_trip.png"><img src="docs/figures/fig1_synthetic_round_trip.png" width="760" alt="Synthetic round trip of a surface wave spectrum to the seafloor and back"></a></p>
<p align="center"><sub><b>Synthetic round trip.</b> A synthetic surface spectrum (swell + IG) at the seafloor at 50, 200, 1000 and 4000 m, and recovered at the surface inside the validated band.</sub></p>

<p align="center"><a href="docs/figures/fig2_synthetic_depth_limits.png"><img src="docs/figures/fig2_synthetic_depth_limits.png" width="760" alt="Synthetic depth-dependent limits over placeholder static limits"></a></p>
<p align="center"><sub><b>Synthetic depth-dependent limits</b> from a synthetic wave climate and a synthetic DPG floor, over two placeholder curves standing for the static limits.</sub></p>

**Limits as formulas (Peterson form).** The deep (> 1000 m), shallow (< 500 m) and depth-dependent limits are also
given as coefficient tables, `P = A + B log10(T)` in each period band, like Tables 3 and 4 of Peterson (1993). The depth
set is `max(wave term, floor term)`: a sea-surface table sent down to depth h with the explicit wavenumber of Guo (2002)
(within 0.12 dB of the exact solution), and a floor with a depth law in the microseism band (+2.26 dB/km low,
+1.53 dB/km high). Every table is within 1.5 dB of its curve. Tables, figures and the command for the real spectra are in
[docs/limit_formulas](docs/limit_formulas); the method is in [METHODS.md](METHODS.md), section 9.

```python
from compy_pressure import pressure_noise_limits

# dB re 1 Pa^2/Hz at 5 s and 100 s, 3000 m of water
pressure_noise_limits([5.0, 100.0], depth=3000.0, kind="high", set="depth")
# swell of one ocean instead of the global set (see docs/OCEAN_LIMITS.md)
pressure_noise_limits(12.0, depth=100.0, kind="low", set="depth", ocean="Atlantic")
```

### RHUM-RUM (YV), Indian Ocean

Eight broadband stations, 2012–2013, the network of Aminian et al. (2025).
Final inversion: free Vp/Vs, gain sampled, stable and post-jump epochs inverted
together. Vs in m/s, median (5–95 %).

| Station | Setting | χ²/N | R-hat | Sediment [m] | Vs 0.5 km | Vs 1 km | Vs 2 km |
|---|---|---|---|---|---|---|---|
| RR28 | Somali plate | 2.9/6 | 1.012 | 311 (138–398) | 2157 (1450–3760) | 2789 (2150–3725) | 3421 (2910–3931) |
| RR29 | Somali plate | 2.9/5 | 1.005 | 91 (15–139) | 3186 (2333–4252) | 3426 (2709–4217) | 3678 (3106–4218) |
| RR34 | Somali plate | 2.4/6 | 1.008 | 219 (50–309) | 2258 (1723–3727) | 2811 (2203–3560) | 3185 (2757–3686) |
| RR36 | SWIR | 6.8/16 | 1.017 | 72 (10–143) | 2236 (1756–3320) | 2578 (2082–3094) | 3090 (2740–3594) |
| RR38 | SWIR | 33.0/12 | 1.015 | 224 (138–251) | 3062 (2307–4369) | 3722 (3025–4402) | 4058 (3697–4471) |
| RR40 | SWIR | 4.2/10 | 1.009 | 164 (40–219) | 2964 (2092–4165) | 3269 (2581–3978) | 3556 (3078–3994) |
| RR50 | Rodrigues TJ | 5.7/12 | 1.005 | 80 (14–112) | 3389 (2502–4346) | 3672 (2980–4363) | 3964 (3495–4429) |
| RR52 | CIR | 3.3/9 | 1.007 | 46 (6–81) | 2823 (2332–3632) | 3193 (2779–3672) | 3590 (3283–4013) |

RR38's pressure channel changes behaviour after its sensitivity jump, so RR38
is excluded from the interpretation. Figures, variants and full tables:
[docs/results/yv_inversion_2026-10-29](docs/results/yv_inversion_2026-10-29/README.md) and
[docs/results/yv_compliance_2026-10-28](docs/results/yv_compliance_2026-10-28/README.md).

## Repository structure

```text
ComPy/
├── compy/                   # the package
│   ├── streams.py           #   window splitting and stream checks
│   ├── cleaning.py          #   smooth tilt rotation, periodic transients, STA/LTA spans
│   ├── preprocessing.py     #   tilt correction, coherent-noise removal
│   ├── compliance.py        #   spectra, window selection, stacked compliance, errors
│   ├── inversion/           #   Vs inversion
│   │   ├── auto.py          #     default inversion (ComPy 1.3): invert, SeafloorModel
│   │   ├── cli.py           #     compy-invert command
│   │   ├── errors.py        #     covariance of a stacked compliance curve from its windows
│   │   ├── dram.py          #     DRAM sampler, forward model, CRUST1.0, the 1.2.x model, serpentinization
│   │   ├── metropolis.py    #     Metropolis sampler of the GJI paper, tempering
│   │   ├── occam.py         #     Occam smooth-model inversion
│   │   ├── minimum_structure.py  # minimum-structure inversion after Crawford (2004)
│   │   ├── literature_mcmc.py    # Monte Carlo with Zha & Webb (2016), Zheng et al. (2024)
│   │   ├── impedance.py     #     independent forward model (surface impedance)
│   │   ├── propagator.py    #     forward model (Crawford's raydep) and kernels
│   │   └── models.py        #     starting and reference models
│   ├── diagnostics.py       #   R-hat, ESS, reproducible run records
│   ├── results.py           #   read the stage C and E products of processed stations
│   ├── anomaly.py           #   anomaly detection on those products
│   ├── response_check.py    #   low-frequency response of a pressure gauge
│   ├── noise_models.py      #   Peterson and Webb reference noise levels
│   ├── timefreq.py          #   time-resolved spectra, coherence and tilt direction
│   ├── plotting/            #   style, spectra, inversion, diagnostic and QC figures
│   └── numerics.py          #   constants, gravity-wave dispersion, shared maths
├── inv_compy.py, ffplot.py, compy_*.py   # ComPy 1.2.x names (deprecated aliases)
├── compy_pressure/          # DPG QC, Rayleigh/microseism/local-P calibration, noise models
│   └── atlas/               #   global pressure-noise atlas: native-rate spectra, screens, models (compy-pressure-atlas)
├── pipeline/                # end-to-end network pipeline (stages A–G)
├── examples/                # offline synthetic examples, per-step scripts, the step-by-step notebook
├── tests/                   # pytest suite
├── docs/
│   ├── USER_GUIDE.md        # API reference
│   ├── INVERSION.md, PRESSURE.md, VALIDATION.md, ...
│   ├── history/             # records of earlier releases
│   ├── images/              # logos and figures used by the documentation
│   ├── benchmark/           # CI inversion benchmark record
│   └── results/             # processed networks: scripts, figures, tables
│       ├── xe_young_orca_2026-11/      # latest Young ORCA run (README figures)
│       ├── whole_archive_2026-11/
│       ├── pressure_atlas_2026-11/
│       ├── xe_young_orca_2026-10-29/
│       ├── yv_compliance_2026-10-28/
│       └── yv_inversion_2026-10-29/
└── pressure/                # pressure-gauge campaign scripts, method notes and tests
```

## Documentation

| Document | Content |
|---|---|
| [Documentation index](docs/README.md) | All guides, method notes and results |
| [User guide](docs/USER_GUIDE.md) | Input conventions, estimators, inversion API, pressure QC, plotting |
| [Pipeline guide](pipeline/README.md) | Running a whole network, stages and configuration |
| [Examples](examples/README.md) | Offline synthetic examples and per-step scripts |
| [Notebook](examples/notebooks/ComPy_raw_to_profile.ipynb) | Step by step on open data: from the raw records of one station (XE.CC05) to its Vs profile, with a figure and a check at each step |
| [Inversion notes](docs/INVERSION.md) | Parameterization, sampler and validation |
| [Alternative inversions](docs/ALTERNATIVE_INVERSIONS.md) | The Moho rule, published Monte Carlo setups, Crawford's minimum-structure inversion |
| [Pressure tools](docs/PRESSURE.md) | `compy_pressure` commands and outputs |
| [Pressure atlas](docs/PRESSURE_ATLAS.md) | `compy-pressure-atlas`: native-rate spectra, screens, global noise models |
| [Dependence analysis](docs/PRESSURE_DEPENDENCE.md) | What controls the noise of the gauges: dependence matrix, tests on networks left out, wave theory |
| [Depth-dependent limits](METHODS.md) | Surface waves up and down through the water column; validated band; combined limits (synthetic tests only) |
| [DART formats](FORMAT_ASSUMPTIONS.md) | NOAA DART data: access paths, formats, conversion assumptions |
| [Compliance band](docs/COMPLIANCE_BAND.md) | Upper end of the band at kH = 4: papers, data, effect |
| [Validation](docs/VALIDATION.md) | What is checked in this release, and what is not |
| [Changelog](CHANGELOG.md) | Release history |
| [Third-party material](THIRD_PARTY_NOTICES.md) | Sources of reference values, metadata and logos |

## Support

Questions, bug reports and requests: open an issue on
[GitHub](https://github.com/MohammadAmin-Aminian/ComPy/issues). Please give the
ComPy version, the command and the full error message. How to contribute:
[CONTRIBUTING.md](CONTRIBUTING.md).

## Citation

If you use ComPy, please cite the article and the software version you used
([CITATION.cff](CITATION.cff)). The software is archived on Zenodo: [10.5281/zenodo.13380107](https://doi.org/10.5281/zenodo.13380107) always points to the latest version; version 1.3.2.1 is [10.5281/zenodo.24537180](https://doi.org/10.5281/zenodo.24537180).

```bibtex
@article{aminian2025shallow,
  author  = {Aminian, Mohammad Amin and Crawford, Wayne and Stutzmann, Éléonore
             and Montagner, Jean-Paul and Cannat, Mathilde and Hadziioannou, Céline},
  title   = {Shallow crustal structures of the Indian ocean derived from compliance function analysis},
  journal = {Geophysical Journal International},
  year    = {2025},
  volume  = {242},
  number  = {3},
  pages   = {ggaf253},
  doi     = {10.1093/gji/ggaf253}
}
```

## License and acknowledgments

ComPy is released under the [GPL-3.0](LICENSE). Digitised reference values,
station metadata and logos come from others, and the logos are not covered by
that licence: [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md). Contributions are
welcome; see [CONTRIBUTING.md](CONTRIBUTING.md).

**Author:** [Mohammad-Amin Aminian](https://orcid.org/0009-0001-9192-2734) ·
[LinkedIn](https://fr.linkedin.com/in/mohammad-amin-aminian-061b86298) ·
[Research software portfolio](PORTFOLIO.md)

Developed at the Institut de Physique du Globe de Paris with support from the
SPIN Innovative Training Network, funded by the European Commission under
Horizon 2020 Marie Skłodowska-Curie Actions.

<p align="center">
<img src="docs/images/H2020_acknowledgment.png" width="260" alt="Horizon 2020 acknowledgment">
<img src="docs/images/IPGP_UPC.png" width="260" alt="IPGP and Université Paris Cité">
</p>

### Related software

- [OBS Transient Cleaner](https://github.com/MohammadAmin-Aminian/obs-transient-cleaner): periodic OBS instrument-transient removal.
- [ComPy Inversion Tuner](https://github.com/MohammadAmin-Aminian/compy-inversion-tuner): tuning of compliance-inversion controls.
- [RHUM-RUM Geospatial Mapper](https://github.com/MohammadAmin-Aminian/rhum-rum-geospatial-mapper): bathymetry, OBS-network and tectonic maps.
- [VRE Seismic Enhancement](https://github.com/MohammadAmin-Aminian/vre-seismic-enhancement): Virtual Resolution Enhancement for seismic sections.
- [Gabor Seismic Filter](https://github.com/MohammadAmin-Aminian/gabor-seismic-filter): orientation-selective 2-D seismic filtering.
