# Pressure atlas: global seafloor pressure-noise models (`compy_pressure.atlas`)

`compy-pressure-atlas` turns an archive of seafloor pressure gauges (differential pressure gauges, absolute
pressure gauges and hydrophones) into station-balanced noise models from 0.02 to 1260 s, stratified by water
depth, distance to the coast and to the shelf break, sensor type and brand, basin, latitude and season. It
replaces the analysis scripts of the November 2026 atlas with one tested package.

## Four commands

```bash
# 1. native-rate spectra of every channel (one sequential reader of the archive, N workers; resumable)
compy-pressure-atlas native plan.csv --out native/ --cache /fast/disk/sds_cache --sds /Volumes/DATA/SDS --workers 4

# 2. distance of every gauge to the coastline and to the shelf break (Natural Earth 1:10 m, needs cartopy)
compy-pressure-atlas distances channels.csv --out channels_with_distances.csv

# 3. optional: the two frequency limits of rule W or V in a copy of the table (`build` applies them itself
#    when the settings name the rule)
compy-pressure-atlas band-rule channels_with_distances.csv --out channels_with_limits.csv --config atlas.json

# 4. selection, screens, models and figures
compy-pressure-atlas build channels_with_distances.csv --out atlas/ --config atlas.json --workers 4
```

**Memory of `native`.** A worker holds the day files of one chunk at the native rate: about 3.7 GB on a 250 Hz
channel (measured over 260 days), 2 to 2.5 GB at 50 to 125 Hz, 1.4 GB at 40 Hz. Choose `--workers` so that workers
x 4 GB stays well below the memory of the machine. Thirteen workers on a 48 GB machine exhausted it when the
250 Hz channels came together (two kernel panics on 19 November 2026); the default is 4.

`plan.csv` has one row per channel: `seed_id`, `fs`, `xml` (StationXML with the response) and optionally `files`
(day files separated by `;`; otherwise `<sds>/<year>/<NET>/<STA>/<CHA>.D/*`). The channel table of `build` is
described in `compy_pressure/atlas/pipeline.py`; its required columns are the position, depth, sampling rate,
sensor type and brand, and the path of the native-rate file; optional columns carry the gain correction, the
usable band, upstream exclusions with their reason, the P-Z calibration level and the distances. A missing
optional column switches its step off. Every threshold is in `compy_pressure/atlas/config.py`; a JSON or YAML
file overrides any of them.

## One estimator from 0.02 to 1260 s (`native`)

Every channel is read at its own sampling rate. Windows of 3 h with 50 % overlap start on a fixed 1.5-h grid; a
window with a gap is not used. The PSD of a window is the Welch average of 2700-s Hann segments with 75 % overlap
(the ObsPy PPSD convention for that window), divided by the squared modulus of the full StationXML response and
averaged as power over 1/4-octave bands on the 1/8-octave grid of the atlas (nodes 1060 / 2^(j/8) s).

A channel with several response epochs is computed once per epoch; the day files at an epoch limit are computed
with both responses and each window keeps the response of the epoch that contains its start. Traces whose sampling
rate is not the rate of the plan are left out and counted (`traces_other_rate`); a channel with no window at the
plan's rate fails with that reason. Where the day files hold several location codes under one channel code, only
the code of the `seed_id` is read, decided once for the whole channel across its epochs when the SDS file names
(NET.STA.LOC.CHA.D.YYYY.DDD) carry several codes; with other file names it is decided from the data headers of each
response epoch separately; a single code is read as it is, because data and metadata
often disagree on it. `windows_other_location` counts the windows of another location code read and left out.

Periods shorter than 4 s come from the native samples; periods of 4 s and longer from the same window decimated to
1 Hz (zero-phase polyphase filter, flat to 0.4 Hz) and high-passed at 0.2 mHz over 6 h of context on each side,
which removes the tide before it can leak into the lowest Welch bins of absolute gauges. Above about 470 s a
1/4-octave band is narrower than the Welch resolution; there the level is interpolated between Welch bins.

Checks (`tests/test_pressure_atlas.py`):

- white noise of known level is recovered within 1.5 dB from the Nyquist band to 1260 s at 1 and 50 Hz (and
  within 1 dB at 62.5 and 250 Hz in the checks of the November 2026 run);
- a tide of 10^5 counts on 10-count white noise changes no period above 300 s by more than 1.5 dB;
- the vectorised Welch equals `scipy.signal.welch` to 1e-9.

On real data the product equals the 1.25 Hz product of ComPy stage A within 0.2 dB at 3-200 s (YV.RR01, 6360
windows), continues past 667 s where that product is cut by the stage A pre-filter, and does not suffer the
1-octave smoothing of the ObsPy PPSDs (which filled the 15-50 s notch by up to 7 dB).

**1-Hz channels** (most 7D LDH): the data fall by 34 dB between 2.9 and 2.3 s, a decimation filter that their
StationXML does not describe. They are used from 4 s (`population.one_hz_min_period_s`).

## Selection and screens (`build`)

1. **Channel cascade**, each step with its reason: no product; moored or unverified deployment; logger or unknown
   channel; input units not pressure; upstream exclusions (for example metadata known to be placeholders); fewer
   than 7 days; a second channel of the same gauge (the ?DH with the widest band is kept); a level more than 20 dB
   from the basin median at 1-2 s or 2.5-4 s (gross metadata errors); a P-Z calibration level more than 20 dB from
   the DPGs and APGs of the same depth class, or a network and sensor type whose median fails. The level gate
   judges every channel in both bands, also a hydrophone whose usable band ends below 2.5 s (in the November 2026
   archive this removes nine 1T and seven X3 hydrophone channels); `population.level_gate_usable_band_only: true`
   skips a gate band that lies outside the usable band of the channel. A channel without a gauge id is its own
   gauge. A missing or zero lower band limit means no limit.
2. **Window screens**: no level, clipped (99 % of 24-bit full scale, or 32-bit where most windows exceed 24 bits),
   dead (30 dB below the channel median), deployment edges (days at either end whose 1-10 s level departs by more
   than 15 dB; searched over the first and last 20 days and never over more than a third of the record).
3. **Day screen**, in each band inside the gauge's usable band: day levels against the same-day median of the network
   peers of the same depth class whose usable band covers the band (at least three; 20 dB after the gauge's usual
   offset); gauges at 1000 m or deeper with fewer such peers against their own median (30 dB), shallower ones not at
   all in that band.
4. **Band screen**, gauges at 1000 m or deeper: a band median more than 25 dB from peers removes that band.

## Two limits per channel (`band_rule`, rule W)

The usable band of a channel can be the one of the channel table (response 20-dB limit and validated hydrophone
cut-off; the atlas of November 2026) or rule W, selected with `population.band_rule = "W"` or the command
`compy-pressure-atlas band-rule TABLE --out TABLE_W.csv`. Rule W needs the native-rate file of each channel (column
`product`) for its response, and gives every channel a low and a high frequency with a stated reason; for a channel
with several response epochs the most restrictive limits are kept. A bin is kept when its centre lies in
`[f_lo, f_hi]`; in the models the band has hard edges (no taper over the outer octave). The functions
`window_limits` and `band_mask` give the limits of each 3-h window (the epoch of the window, and the context below)
for analyses that need them; `build` and the command line do not call them. A channel whose response is nowhere
within 3 dB of the nominal sensitivity gets an empty band and a warning.

| Limit | Value | Source |
|---|---|---|
| high | `0.4 fs / 2^(1/8)` | sampling rate: the 1/4-octave bin stays under 0.8 Nyquist |
| high | frequency where the response is 3 dB under the nominal sensitivity | StationXML |
| high | self-noise cap by sensor type: highest frequency where the median of the type stays within 6 dB of the hydrophones (gauges deeper than 1000 m): APG 0.745 Hz, DPG 13 Hz, hydrophone none | the gauges (`empirical_caps`) |
| low | the 1/4-octave band holds one Welch bin of the 2700-s segment: a period of 468 s | estimator |
| low | a window with less than 3 h of context on one side (6 h are used when present) has no level beyond 300 s; applied by `native` to each window | window |
| low | hydrophone: the cut-off validated on the pressure-vertical phase, else the response (-3 dB) | phase, StationXML |
| low | DPG: the response (-3 dB) and a period of at most 300 s (time constant implied by the data 241 s against 80 s in the metadata) | StationXML, gauges |
| low | APG: none | flat to DC |

The high limit is the lowest, the low limit the highest of its rows. The quantisation floor of the digitiser,
`-10 log10(6 fs) - 10 log10 |R|^2`, was checked and is at least 30 dB under the levels of every channel of the archive,
so it is not part of the rule. `empirical_caps` recomputes the self-noise caps from the median spectra of a new archive.

On the 381 gauges of the November 2026 archive the median spectrum moves by less than 0.5 dB between 0.3 and 20 s; the
gauges that cover 3-10 s stay 325, those that cover 15-50 s fall from 292 to 210, 100-170 s from 270 to 175 (networks
from 15 to 10), and no gauge covers 300-1000 s (the longest period kept is 468 s, for the APGs). Below 0.2 s only the
hydrophones remain, and the 95 % curve of the model falls by up to 30 dB there (the noise of the APGs and DPGs).
DPGs of other brands than SIO keep less: INSU 117 s, generic 78 s, LDEO 30 s (their responses fall 3 dB there).

### Rule V (validated limits)

`population.band_rule = "V"` keeps the structure of rule W and changes what the evidence supports; the module docstring of
`compy_pressure.atlas.band_rule` lists each change and its evidence. In short: the estimator limit stays 468 s; the SIO DPGs of
the networks whose response was checked against absolute gauges (table column `dpg_validated`) are divided out to 468 s (poles by
`dpg_poles_s`, tolerance by `tolerance_period_s`), other DPGs keep rule W; the DPG high limit comes from the gauge's own noise floor
(column `f_hi_data_hz`); a hydrophone cut-off validated on the phase is never taken beyond 10 dB of response correction;
`band_rule_lo_evidence` and `band_rule_hi_evidence` say which kind of evidence stands behind each limit (physical bound, metadata,
intercomparison, phase, data). Records shorter than `population.min_windows` are dropped; 28 windows (42 h) is advised and such
gauges should be flagged as short records.

**Columns that must be supplied for rule V.** ComPy does not compute `dpg_validated` or `f_hi_data_hz`: they come from the
analysis of each archive and have to be in the channel table. `dpg_validated` counts only when it is explicitly true; a missing
column or an empty cell means unverified. A DPG without `f_hi_data_hz` has no noise-floor limit and, unlike under rule W, no
type-wide cap, so its band reaches the sampling or response limit. `add_limits` warns and lists the channels in both cases.
Consequently the rule V build of the November 2026 archive (418 gauges, below) cannot be rebuilt from ComPy alone.

## Models

Each gauge counts once. Its histogram of window levels, shifted by its gain, is normalised at each period and
weighted by its usable band (cos² taper over the outer octave). Percentiles of the sum give the group's 1-99 %
curves; a continuous piecewise-linear fit in log period with the fewest segments reaching 1 dB RMS gives the low
(5 %), median and high (95 %) models in the form of Peterson (1993), P = A + B log10 T. Curves are drawn only where
at least 8 gauges count (3 for thin groups, flagged); a gauge counts at a period where its band weight is above one
half, so over the inner half of its taper octave it counts as a whole gauge. Models are fitted only where at least
8 gauges and a quarter of the largest number of counting gauges at any period (below 0.5 s, half of that largest)
count. Groups: all, deeper than 200 m, sensor type, depth class, sensor x depth, brand, basin, distance to the
coast, distance to the shelf break, latitude (each also restricted to gauges deeper than 1 km), season, hemisphere
and season, month by hemisphere, and the paired winter-minus-summer difference of each gauge.

## Swell bump, spectrum groups and wave climate (since 1.3.4.0)

Three tools work on the median spectra and the gauge table of the atlas. They take arrays or data frames and return
numbers; they read and write no files. The groups need scikit-learn (`pip install "seafloor-compy[groups]"`).

What controls the noise of the gauges (links between their properties, tests on networks left out, wave theory as a
model) is on its own page: [PRESSURE_DEPENDENCE.md](PRESSURE_DEPENDENCE.md).

The numbers quoted in this section and on that page come from the 418-gauge build of the November 2026 archive: rule V with
`population.min_windows = 28`. The models under [Results](#results) are the build with the default band rule (381 gauges).

### Swell bump (`compy_pressure.atlas.swell`)

On the shelf the pressure of surface gravity waves reaches the seafloor and the median spectrum has a peak between about
10 and 20 s; in deeper water it vanishes. `find_swell_peak` takes the most prominent local maximum of a level curve between
8 and 30 s (the curve from 7 to 40 s is searched so that the peak has neighbours on both sides; only finite levels count).
The prominence is the `scipy.signal.find_peaks` prominence in dB. A peak is a **bump** when its prominence is at least
3 dB and its level at least 20 dB (the level condition removes ripples inside the deep noise notch). A gauge with fewer
than 8 finite points in the searched range gets no judgement (`has_data` is false).

```python
import numpy as np
from compy_pressure.atlas import swell

table = swell.swell_bump_table(periods_s, median_spectra_db, depth_m=depth_m)
swell.bump_counts_by_depth(table, [0, 100, 200, 300, 400, 900])
swell.bottom_pressure_loss_db(15.0, np.array([67.0, 236.0]))  # dB
```

`bottom_pressure_loss_db` is the fall of the pressure of a linear surface gravity wave between the surface and the
seafloor, `20 log10(cosh(k h))` dB, with the wavenumber from `omega**2 = g k tanh(k h)`, `omega = 2 pi / T`, g = 9.81 m/s².
It is a reference for one period, not a fit: a longer wave loses less (between 67 and 236 m a 15 s wave loses 24.3 dB and
an 18 s wave 15.4 dB).

On the archive of November 2026 (418 gauges, 323 with data in the searched range) all 50 gauges with data shallower than
300 m have a bump, at 12 to 18 s; the deepest bump is at 345 m (3.1 dB); none of the 10 gauges between 400 and 900 m has one.
Only 8 gauges lie at 345 to 700 m, so the depth where the bump ends is poorly sampled there.

### Spectrum groups (`compy_pressure.atlas.groups`)

*Features.* Two numbers per gauge from its median spectrum inside its usable band, the differences between the mean levels
of three bands A 3-10 s, B 10-20 s and C 20-28 s: `F1 = level(A) - level(B)` and `F2 = level(B) - level(C)`. A band counts
if at least 80 % of it is usable. They are differences of levels, so a gain error, which adds the same dB at every period,
cancels. The features are standardised (mean 0, standard deviation 1) and grouped with k-means (50 starts, fixed seed).

```python
from compy_pressure.atlas import groups

features = groups.level_difference_features(periods_s, median_spectra_db)
use = np.isfinite(features).all(axis=1)
z, _, _ = groups.standardise(features[use])
labels = groups.kmeans_groups(z, k=3, depth_m=depth_m[use])  # numbered by depth
checks = groups.select_number_of_groups(z, networks[use], ks=range(2, 7))
```

*Checks.* `select_number_of_groups` gives, for each k, the silhouette, the median adjusted Rand index between the grouping
of all gauges and groupings refitted on 100 bootstrap resamples (`boot`), and between it and the grouping refitted without
one network (`lono_median`, `lono_min`). A second method uses no feature: for each gauge the quantiles (5 to 95 %) of its
window levels at each period of 3-28 s (`quantiles_from_histogram`), shifted by one number per gauge so that the gain cancels
(`remove_level_offset`); the distance between two gauges is the mean absolute difference of their quantiles, the
1-Wasserstein distance (`wasserstein_distance_matrix`); the grouping is k-medoids (`kmedoids`). Pass this distance matrix to
`select_number_of_groups` for its stability and its agreement with k-means. `alternative_partitions` gives Ward clustering,
a Gaussian mixture and HDBSCAN on the same features. `predict_group_from_variable` measures how well one site variable
alone predicts the group, with a logistic regression fitted on all networks but one and tested on the one left out.

On the archive of November 2026, 306 gauges of 16 networks have the three bands (the other 112, 105 hydrophones and 7 DPGs with short
bands, do not). Three groups of 50, 133 and 123 gauges; the second method puts 275 of 306 in the same group (adjusted Rand
index 0.69); the groups are stable under resampling (0.98) and when one network is left out (0.85 at worst, without network
7D); with two groups the stability without network 7D is about 0. Ward clustering agrees at 0.97, a Gaussian mixture at 0.56,
and HDBSCAN finds two groups. Water depth predicts the group of a gauge of an unseen network for 74 % of the gauges, against
43 % for always guessing the largest group. The features were chosen after the first results were seen; this is not a
validation on independent data.

### Wave climate (`compy_pressure.atlas.waves`)

The pressure atlas classifies gauges by the waves above them. The functions take the hindcast as arrays, so any product on a
regular grid can be used. The published results use the WAVEWATCH III global hindcast of Ifremer / LOPS (project IOWAGA;
Rascle and Ardhuin, 2013, Ocean Modelling 70, 174-188), 0.5° grid, one value every 3 hours, forced by CFSR winds to May 2020
and by ERA5 winds afterwards. The quantity is `Tm02`, the mean wave period from the second moment of the wave spectrum,
`Tm02 = sqrt(m0 / m2)`.

1. `nearest_sea_cell`: the nearest grid cell that is sea, and its great-circle distance (km).
2. `record_mean`: the mean of all values of that cell from the first to the last time of the record of the gauge, both
   included. A record that spans fewer than 80 hindcast steps (10 days of 3-hour steps) gives NaN.
3. `wave_period_classes`: classes by terciles of these means over the gauges that have one.

```python
from compy_pressure.atlas import waves

i, j, km = waves.nearest_sea_cell(lat, lon, grid_lat, grid_lon, sea_mask)
mean_tm02 = [
    waves.record_mean(times, tm02[:, a, b], start, end)
    for a, b, start, end in zip(i, j, record_starts, record_ends)
]
classes, limits = waves.wave_period_classes(mean_tm02)
```

On the archive of November 2026, 382 of 418 gauges have a value (36 records are shorter than 10 days); the nearest sea cell is
at a median of 20 km and at most 36 km from the 788 stations; the limits are 5.91 and 6.98 s, with 127, 127 and 128 gauges in
the short, medium and long classes. The mean over a record hides storms and seasons, and the classes are not adjusted for
water depth or sensor type; the long class holds only 4 networks.

## Results

The archive of November 2026: 975 pressure channels of 35 networks, recomputed at native rate (run of 18 to 20
November 2026, ComPy 1.3.2.0, default band rule `"atlas"`). The cascade and the screens leave 381 gauges of 21 networks in the models: 186
DPGs, 62 APGs and 133 hydrophones, between 52 and 5788 m of water, with 1.6 million 3-h windows. Against the
merged product used before (1-octave PPSDs joined to a 1.25 Hz product) the band levels of the common gauges
differ by 0.04 to 0.22 dB at the median between 3 and 170 s, and 376 of the 379 earlier gauges are kept.

![Density of the spectra of all gauges with the 5 %, median and 95 % models](results/pressure_atlas_2026-11/global_density.png)

*All gauges: station-balanced density of the 3-h spectra and the 5 %, median and 95 % models (white). Teal: the
low and high hydroacoustic noise models of the IDC (Brown et al. 2014, approximate digitization; dashed below
0.2 Hz).*

![Models by water depth](results/pressure_atlas_2026-11/models_depth.png)

*Models by water depth (median thick, 5 and 95 % thin). The level of the notch and the period at which the
infragravity plateau ends follow the depth: the pressure is 20 dB below the plateau where kH = 4.4 (quartiles
4.0 to 4.5, 207 gauges deeper than 500 m).*

![Models by sensor type](results/pressure_atlas_2026-11/models_sensor_type.png)

*Models by sensor type. The floor of the notch is the noise of the gauge: it is deepest for DPGs.*

The figures are the standard figures of `build` (`figures/` in the output folder).
