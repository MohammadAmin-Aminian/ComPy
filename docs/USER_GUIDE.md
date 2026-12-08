# ComPy user guide

Reference for the ComPy modules: input conventions, the compliance estimators,
the inversions, pressure-gauge QC and the plotting tools.
The step-by-step workflow with figures is in the [README](../README.md).

- [Input conventions](#input-conventions)
- [Compliance estimators](#compliance-estimators)
- [Module layout and ComPy 1.2.x names](#module-layout-and-compy-12x-names)
- [Vs inversion (`compy.inversion.auto`)](#vs-inversion-compyinversionauto)
- [The ComPy 1.2.x Bayesian inversion (`compy.inversion.dram`)](#the-compy-12x-bayesian-inversion-compyinversiondram)
- [Metropolis forward model and inversion (`compy.inversion.metropolis`)](#metropolis-forward-model-and-inversion-compyinversionmetropolis)
- [Deep-crust inversion tools](#deep-crust-inversion-tools)
- [Pressure-gauge QC and calibration (`compy_pressure`)](#pressure-gauge-qc-and-calibration-compy_pressure)
- [Pressure-noise atlas (`compy_pressure.atlas`)](#pressure-noise-atlas-compy_pressureatlas)
- [Plotting](#plotting)
- [Testing and reproducible runs](#testing-and-reproducible-runs)

## Module layout and ComPy 1.2.x names

| Module | Contents |
|---|---|
| `compy.streams` | window splitting, trimming, stream checks |
| `compy.cleaning` | smooth tilt rotation, periodic transients, STA/LTA event spans |
| `compy.preprocessing` | `correct_tilt`, `remove_coherent_noise`, `estimate_tilt_angles` |
| `compy.compliance` | spectra, window selection, `stacked_compliance`, `estimate_compliance`, `calculate_compliance*` |
| `compy.inversion.auto` | default inversion: `invert`, `SeafloorModel`, `compliance_data` |
| `compy.inversion.cli` | the `compy-invert` command |
| `compy.inversion.errors` | covariance of a stacked compliance estimate from its windows |
| `compy.inversion.dram` | DRAM sampler, forward model, data container, CRUST1.0, the 1.2.x model, serpentinization |
| `compy.inversion.metropolis` | Metropolis sampler of the paper, likelihoods, `invert_tempered`, `l_curve` |
| `compy.inversion.occam` | `invert_occam` |
| `compy.inversion.propagator` | forward model (`raydep`, `normalized_compliance`), kernels |
| `compy.inversion.models` | starting and reference models, Vp/density relations |
| `compy.inversion.impedance` | second, independent forward model (surface impedance) |
| `compy.inversion.minimum_structure` | minimum-structure inversion after Crawford (2004) |
| `compy.inversion.literature_mcmc` | Monte Carlo setups of Zha & Webb (2016) and Zheng et al. (2024) |
| `compy.diagnostics` | R-hat, ESS, reproducible run records |
| `compy.results` | `load_station`, `discover`: the stage C and E products of processed stations |
| `compy.anomaly` | robust detectors on those products: change points, periodicity, level dependence, `scan_station`, `scan_network` |
| `compy.response_check` | low-frequency response of a pressure gauge: `fit_leak_factor`, `correct_compliance`, tidal harmonics, sign from phase |
| `compy.noise_models` | Peterson (1993) `nlnm`, `nhnm`; Webb (1998) seafloor pressure bounds |
| `compy.timefreq` | spectra of windows, coherence, admittance, phase and tilt direction from arrays |
| `compy.plotting` | `style`, `spectra`, `inversion`, `auto`, `diagnostics`, `qc` figures |
| `compy.numerics` | constants, dispersion relation, shared maths |

Scripts written for ComPy 1.2.x keep running: `inv_compy`, `ffplot`,
`compy_processing`, `compy_inversion`, `compy_numerics`, `compy_streams`,
`compy_cleaning`, `compy_diagnostics` and the old names on `compy`
(`compy.Calculate_Compliance`, `compy.Rotate`, ...) all resolve, with a
`DeprecationWarning` naming the replacement. Their removal was announced for
ComPy 1.3.0; they are still present in ComPy 1.3 and will go in a later major
version. Main renames:

| ComPy 1.2.x | Now |
|---|---|
| `compy.Calculate_Compliance`, `Calculate_Compliance_beta` | `compy.compliance.calculate_compliance`, `calculate_compliance_gated` |
| `compy.Rotate`, `Rotate_angles` | `compy.preprocessing.correct_tilt`, `estimate_tilt_angles` |
| `compy.optimizer`, `optimizer_rms` | `compy.compliance.select_coherent_windows`, `select_windows_by_rms` |
| `compy.overlap_checker` | `compy.plotting.qc.plot_window_starts` |
| `compy.plt_params`, `ffplot.plt_params` | `compy.plotting.style.set_plot_style`, `set_plot_style_large` |
| `compy_processing.estimate` | `compy.compliance.estimate_compliance` |
| `inv_compy.calc_norm_compliance` | `compy.inversion.propagator.normalized_compliance` |
| `inv_compy.invert_compliace*`, `Lcurve` | `compy.inversion.metropolis.invert_compliance*`, `l_curve` |
| `inv_compy.liklihood`, `liklihood_all`, `liklihood_roughness` | `metropolis.likelihood`, `regularized_likelihood`, `roughness_likelihood` |
| `inv_compy.Model`, `model_exp`, `Model_V2` | `compy.inversion.models.sediment_crust_model`, `exponential_model`, `rhumrum_starting_model` |
| `inv_compy.velp`, `density`, `refrence_models` | `models.vp_from_vs`, `gardner_density`, `reference_models` |
| `inv_compy.start_model_plot`, `start_model_plot_mean` | `models.station_starting_model`, `station_starting_model_mean` |
| `inv_compy.final_plot`, `autocorreletion` | `compy.plotting.inversion.plot_publication_figure`, `plot_autocorrelation` |
| `ffplot.psd`, `coh`, `spectrogram`, `coherogram_spectrogram`, ... | `compy.plotting.spectra.plot_psd`, `plot_coherence`, `plot_spectrogram`, `plot_coherogram`, ... |
| `ffplot.compl`, `rms` | `compy.compliance.uncorrected_compliance`, `compy.numerics.rms` |

The full table is `compy._legacy.LEGACY`.

## Input conventions

| Operation | Vertical channel | Pressure channel | Other inputs |
|---|---|---|---|
| `stacked_compliance`, `calculate_compliance*` | response-corrected **displacement, m** | nominal response-corrected pressure, **Pa** | positive water depth, m; multiplicative pressure gain |
| `compy_pressure` Rayleigh calibration | raw counts in an SDS archive; response removed internally to acceleration | raw counts; response removed internally to pressure | StationXML with full responses, ComCat GeoJSON catalogue |
| `correct_tilt`, `rotate_smoothly` | physically consistent seismic channels | passed through the cleaning workflow | `*1`, `*2`, `*Z` seismic channels |
| `normalized_compliance` / inversion | measured normalized compliance, **1/Pa** | not used directly | Hz, m; model columns below |
| `compy_pressure.rayleigh_dispersion` | not used | not used | layer CSV in **km, km/s, km/s, g/cm³**, or phase/group velocities in m/s |

`*Z` denotes the vertical component and `*H` the pressure channel (normally
`BDH`). ComPy expects exactly one of each for spectral processing. Process one
station and one response epoch at a time, and merge trace fragments and resolve
gaps before analysis. The core helpers reject masked samples, nonfinite data,
duplicate trace IDs, unequal sample rates and off-grid start times.

Model columns for the inversion and the elastic forward calculation:

```text
[finite-layer thickness (m), density (kg/m³), Vp (m/s), Vs (m/s)]
```

The last row is an elastic half-space; its thickness does not enter the
propagator (use zero in custom models). Do not pass a disba model directly to
the elastic compliance solver.

Pressure gain is defined as `calibrated_pressure = gain_factor * nominal_pressure`,
so the pressure PSD scales with `gain_factor**2`. Apply the gain once;
instrument-response removal is a separate step.

Calibration thresholds use **magnitude-squared coherence**; compliance outputs
use **amplitude coherence**, its square root.

## Compliance estimators

### Stacked compliance (recommended)

```python
import compy
from compy.compliance import GJI2025, stacked_compliance

pair = cleaned.select(channel="BHZ") + cleaned.select(channel="BDH")
windows = compy.split_stream(pair, 2100)  # 35-min, non-overlapping
result = stacked_compliance(
    windows, depth, gain, band=(0.007, 0.019), criteria=GJI2025, nseg=1024
)
result.compliance, result.uncertainty, result.phase_deg, result.n_windows
```

`stacked_compliance` returns k·|S_pz|/S_pp from cross-spectra stacked over the
selected windows, with the gravity correction applied, together with the
Bendat & Piersol random error, the phase, and the per-window mean and standard
deviation. `SelectionCriteria` with the `GJI2025` preset applies the published
gates: median coherence ≥ 0.8 (or 0.9), pressure PSD 10–50 dB and
acceleration PSD −170 to −150 dB.

The gravity-wave wavenumber solves `ω² = g k tanh(kH)` with a bounded root
solver. The wave-attraction correction converts acceleration to displacement
units before it is combined with Z/P.

### Window-based estimators

```python
curves, coherence, windows, frequency, full_frequency, scatter = (
    compy.calculate_compliance_gated(
        displacement_pressure_stream,
        depth=4000,
        gain_factor=gain,
        time_window=2,
        f_min_com=0.007,
        f_max_com=0.02,
        nseg=4096,
        plot=False,
    )
)
```

| Function | Return tuple | Processing-window step |
|---|---|---|
| `calculate_compliance_gated` | curves, amplitude coherence, selected streams, selected frequencies, full frequencies, standard deviation across curves | 5 minutes |
| `calculate_compliance` | same first five items, peak-to-peak scatter, theoretical uncertainty estimate | 1 minute |

`curves` has shape `(accepted_windows, frequency_bins)`. The gated estimator returns
frequencies from 0.001–0.1 Hz; the older estimator returns 0.005–0.025 Hz.
Without `depth`, the RESIF FDSN station service is queried and the depth is
minus the elevation of the vertical channel; pass `depth` for data that RESIF
does not serve or when offline. Spectra use a Hann window with 50 % overlap and
`nseg = 4096` by default; the frequency spacing is `sampling_rate / nseg`.
The theoretical uncertainty is `|η|·sqrt(1−γ²)/(γ·sqrt(2n))` with amplitude
coherence γ.

Figures of every processing step for one station are in the
[README workflow](../README.md#workflow-step-by-step).

## Vs inversion (`compy.inversion.auto`)

The default since ComPy 1.3. Method, priors and limits: [INVERSION.md](INVERSION.md);
tests: [inversion_overhaul_2026-11/REPORT.md](inversion_overhaul_2026-11/REPORT.md).

From the command line, on a stage C result or a CSV of the curve:

```bash
compy-invert RR52_compliance_compy.npz --lat -20.4723 --lon 68.1094 \
    --crust1 ~/crust1 --fetch-crust1          # downloads CRUST1.0 once
compy-invert curve.csv --depth 2918 --lat -20.4723 --lon 68.1094 --crust1 ~/crust1
```

It writes `<station>_auto.npz` (draws), `.json` (summary and quality label),
`_profile.csv` (Vs against depth with intervals, prior and a `resolved` flag) and
`.png`. Options: `--gain nominal` for an uncalibrated gauge, `--response corrected`
when the low-frequency pressure response was checked against the tide,
`--sediment-prior MEAN SIGMA` for a sediment-map value, `--band`, `--seed`.

In Python:

The lines below need a stage C file written by ComPy 1.3 or later (it holds `cov_usable`); older files and
your own curves (`ComplianceResult.to_csv`) go through the `compy-invert` command.

```python
import numpy as np
from compy.inversion import auto, dram

d = np.load("RR52_compliance_compy.npz")
keep = d["cov_usable"]
data = auto.compliance_data(
    d["cov_freqs"][keep],
    np.interp(d["cov_freqs"][keep], d["freqs"], d["compliance"]),
    float(d["depth"]),
    cov_rel=d["cov_rel"][np.ix_(keep, keep)],
    response="unchecked",
)
model = auto.model_from_crust1(dram.crust1_column(-20.4723, 68.1094, "crust1"))
result = auto.invert(data, model, gain_sigma=auto.GAIN_SIGMA["compy"])

result.quality()  # label, reasons, chi-square, R-hat, gain pull
result.parameter_resolution()  # posterior width / prior width, per parameter
profile = result.profile()  # z, vs (quantiles), vs_prior, modulus, resolved
result.save("RR52_auto")
result = auto.load_result("RR52_auto")
```

- **Data.** `compliance_data` assembles the covariance: the bootstrap covariance
  of the stack (`cov_rel`, saved by stage C; or `sigma=` for a plain list of
  errors), a tilt term for the pressure response, and a smooth model-error term.
  Bins above 0.8 f_c are dropped. `compy.inversion.errors.stack_covariance`
  computes `cov_rel` from per-window spectra; `usable_bins` trims noisy band edges.
- **Model.** `SeafloorModel`: a soft-sediment unit (thickness, Vs scale, P-modulus
  factor), crustal layers that double in thickness with ln Vs Gaussian about a
  reference model, a free Moho depth, Vp and density tied to Vs with sampled
  factors, a mantle half-space, and the pressure-gain factor. `model_from_crust1`
  builds it from CRUST1.0; pass your own `reference` (rows thickness, density,
  Vp, Vs; last row the half-space) when a seismic model exists.
- **No starting model.** Chains start from independent prior draws; the reference
  is the centre of the prior and is drawn in every figure.
- **Convergence.** Sampling repeats with twice the iterations (up to three rounds)
  until R-hat is at most 1.05 and the effective sample size at least 400.
- **Resolved depths.** Only depths with `resolved` true are constrained by the
  data; elsewhere the profile is the prior.
- **Figure.** `compy.plotting.auto.station_figure(result, "RR52_auto.png")`.

Chains run in spawned processes: call `invert` from a script guarded by
`if __name__ == "__main__":` or from a notebook, or pass `processes=1`.

## The ComPy 1.2.x Bayesian inversion (`compy.inversion.dram`)

The inversion of ComPy 1.2.3 to 1.2.8, kept to repeat earlier runs and as a check
(`pipeline/e_invert.py STATION final`). It shares the sampler and the forward
model with `auto`. Its flat prior with second-difference smoothing, its 1 %
independent error floor and its single Vp/Vs for all layers are the reasons it
is no longer the default; see [INVERSION.md](INVERSION.md) and
[INVERSION_1_2x.md](INVERSION_1_2x.md).

```python
from compy.inversion import dram as ci

column = ci.crust1_column(-20.4723, 68.1094, "crust1.0/")
data = ci.ComplianceData.from_npz(
    "RR52_compliance_compy.npz",
    subsets=monthly_estimates,  # (n_months, n_freqs), optional
    gain_rel=0.0,  # gain is sampled below
    floor_rel=0.01,
)
model = ci.CrustalModel(moho_depth=column["moho_depth"], sediment_max=1000.0)
start = ci.crust1_start(model, column)  # CRUST1.0 starting model
post = ci.sample(
    data,
    model,
    n_chains=8,
    n_iter=80000,
    n_burn=30000,
    thin=10,
    gain_bounds=(0.95, 1.05),
    start=start,
)
prior = ci.sample(
    data, model, prior_only=True, n_chains=8, n_iter=80000, n_burn=30000, start=start
)
post.summary()["max_rhat"], post.summary()["chi2"]
vs_q = post.vs_quantiles(depths)  # (5 quantiles, len(depths)) in m/s
post.save("RR52_final")  # .npz draws and .json summary
```

- **Data.** `ComplianceData` holds a full covariance: random error, monthly
  scatter, an optional gain error shared by all frequencies, and a floor.
  `ComplianceData.join` inverts epochs with different gains together.
- **Model.** `CrustalModel`: Hamilton sediment of free thickness over crustal
  layers that double in thickness to the Moho, above a mantle half-space.
  Vp/Vs is 1.85 by default, free within bounds, Brocher (2005), or Vp fixed
  from a reference.
- **Starting model.** `crust1_start(model, column)` maps the CRUST1.0 cell of
  the station onto the parameters: sediment thickness, thickness-weighted Vs
  of each crustal layer, mantle Vs and crystalline-crust Vp/Vs. With
  `start=`, the first chain starts there and the others are dispersed by
  `start_spread` (default 0.1 of each prior width; 0 starts all chains at
  CRUST1.0). Without it, chains start from prior draws.
- **Sampler.** Independent DRAM chains with a Gibbs-sampled smoothing weight;
  `temperatures=` adds parallel tempering for multimodal posteriors.
- **Results.** `Posterior` gives R-hat, ESS, χ² and Vs-depth quantiles;
  `vs_kernels` and `sensitivity_depth` give the depth sensitivity.
- **Serpentinization.** `ci.serpentinization` and
  `post.serpentinization_quantiles(z)` apply the Miller & Christensen (1997)
  relation (0 % at 4.2 km/s, 100 % at 2.2 km/s) to every posterior draw.

The forward model is the `raydep` propagator, compiled with Numba when it is
installed (it is, with disba). One evaluation of the default 20-layer model at
nine frequencies takes 4 µs compiled and 330 µs as plain Python, measured on an
Apple M-series laptop in November 2026 (about 75 times; the 1.2.x model gave about
140 times). Chains run in spawned processes: call
`sample` from a script guarded by `if __name__ == "__main__":` or from a
notebook, or pass `processes=1`.

## Metropolis forward model and inversion (`compy.inversion.metropolis`)

The sampler of Aminian et al. (2025) and the forward model it uses
(`compy.inversion.propagator`, ported from Crawford's MATLAB `raydep`).

```python
import numpy as np
from compy.inversion import metropolis, propagator

model = np.array(
    [[100, 2200, 3000, 1500], [1000, 2800, 6000, 3500], [0, 3300, 8000, 4500]],
    dtype=float,
)
f = np.array([0.005, 0.007, 0.010, 0.015])
prediction = propagator.normalized_compliance(4000, f, model)

chain, profiles, prior, misfit, predictions, likelihood, acceptance = (
    metropolis.invert_compliance_broad_bounds(
        measured_compliance,
        f,
        4000,
        starting_model=model,
        s=measurement_uncertainty,
        iteration=10000,
        sigma_v=5,
        sigma_h=5,
        alpha=0.25,
        seed=0,
        return_profiles=False,
    )
)
```

`chain` has shape `(layers, 4, iterations)`; `predictions` has shape
`(iterations, frequencies)`; `misfit` and `likelihood` have shape
`(1, iterations)`. For long runs keep `return_profiles=False`: 100 000 profiles
on a 30-km metre grid need about 24 GB.

Density and Vp are fixed; Vs and finite-layer thickness are sampled with a
symmetric Gaussian random walk, and the half-space stays fixed. The data term
is `sum(((observed - predicted)/s)**2)`; the roughness term is the squared
second derivative on a 1-m grid. `s` must be finite and strictly positive.
`seed` controls a local RNG.

The starting model comes from CRUST1.0 at the station, and it also sets the
legacy prior (Vs bounds are fractions of the starting Vs):

```python
from compy.inversion import dram as ci
from compy.inversion.models import crust1_starting_model

column = ci.crust1_column(-20.4723, 68.1094, "crust1.0/")
start = crust1_starting_model(column, sublayers=2)  # 6 crustal layers
result = metropolis.invert_compliance_broad_bounds(
    data, f, depth, starting_model=start, s=sigma
)
# or starting_model=column, with n_layer // 3 sublayers per crustal layer
```

`crust1_starting_model` keeps the CRUST1.0 sediment layers, splits each
crystalline layer into `sublayers` equal parts and adds a 10-km mantle layer
above the half-space, the structure of the RHUM-RUM templates
(`models.rhumrum_starting_model`, formerly `Model_V2`). Those templates are
deprecated: they do not match the CRUST1.0 cell at RR28, RR29, RR34, RR36,
RR38, RR40 and RR50.

## Deep-crust inversion tools

Opt-in additions to the Metropolis sampler; all defaults reproduce earlier chains draw
for draw.

| Addition | Purpose |
|---|---|
| `sigma_v`/`sigma_h` arrays, `adapt_until` | Per-layer steps tuned during burn-in to ~30 % acceptance, then frozen |
| `initial_state`, `vs_bounds` | Dispersed chain starts under an explicit prior |
| `vary_thickness=False` | Fixed-geometry minimum-structure grid (Crawford et al. 1991) |
| `alpha_bounds` | Smoothing weight sampled from the data (Malinverno & Briggs 2004) |
| `data_covariance` | Correlated errors, e.g. a pressure-gain error common to all frequencies |
| `interface_move="adjacent"` | One interface moved at a time in free-interface runs |
| `invert_occam` | Occam minimum-structure inversion (Constable et al. 1987) |
| `invert_tempered` | Parallel tempering (Geyer 1991; Sambridge 2014) |
| `compliance_kernels`, `resample_model` | Numerical Vs sensitivity kernels |
| `compy.diagnostics.rank_rhat_ess` | Rank-normalized split R̂ and bulk ESS without ArviZ |

The propagator agrees with an independent Aki & Richards solver to about 1e-6.
Compliance senses structure to roughly λmax/6 of the longest water wave
(Crawford et al. 1991): about 9 km at 4.2 km water depth and 3.5 mHz. Compare
posterior and prior-only widths to see which depths the data resolve.
Compliance measured with ComPy before 1.2.0 lacks the wave-attraction term and
used the free-air constant 3.07e-5 instead of 3.07e-6. Before inverting it,
multiply it by (ω² + 3.07e-5)/(ω² + 3.07e-6), then add
`compy.numerics.legacy_wave_attraction_correction` (see its docstring).

```bash
python examples/deep_crust_inversion.py --output deep-crust   # ~25 min, 2 cores
python examples/plot_deep_posterior.py deep-crust
```

## Pressure-gauge QC and calibration (`compy_pressure`)

`compy_pressure` runs QC and calibration on every pressure gauge in a waveform
archive. It reads an SDS archive and its StationXML and writes one master table
with every pressure channel. Each check records a status and its diagnostics;
no pass/fail score is set automatically (the pressure-level test writes one only
with `--write-score` and explicit sensor bounds):

- response-corrected PPSDs;
- spectral QC against the Webb (1998) and Brown et al. (2014) seafloor limits,
  against nearby gauges at a similar depth, and against the Godin et al. (2013)
  infragravity model;
- three independent gain estimates: Rayleigh waves, microseisms and local P
  waves;
- percentile noise models by ocean basin, depth, sensor type and season.

Runs are parallel, checkpointed and restartable. The package comes from
PressureQC, where it processed
846 pressure channels from 30 networks.

```bash
python -m pip install -e '.[pressure]'
python examples/5_Pressure_QC.py --output qc-example    # synthetic gauge, offline
compy-pressure inventory --inventory-dir $XML --master-dir run/master
compy-pressure ppsd --data-dir $SDS --inventory-dir $XML --master-dir run/master \
    --results-dir run/results --network YV --pressure-only --workers max
compy-pressure pressure --data-dir $SDS --inventory-dir $XML --master-dir run/master \
    --results-dir run/results --network YV
```

Commands, outputs and the Python interface: [PRESSURE.md](PRESSURE.md).

### Migrating from `Pressure_calibration` (ComPy ≤ 1.2.4.0)

| `calculate_spectral_ratio` | `compy_pressure` |
|---|---|
| raw stream and inventory | SDS archive at the native rate, StationXML file or folder |
| `mag=7`, `event_spans` | ComCat GeoJSON catalogue; Mw ≥ 6 with a magnitude schedule |
| `f_min`, `f_max` | `band` |
| `coh_trsh`, `mean_trsh` (0.97) | squared coherence ≥ 0.95 per bin (`threshold`) |
| `zchan`, `pchan` | pairing from the StationXML; `calibration_master(channels=...)` |
| `filt_freq1`, `filt_freq2` | none: responses are removed in the frequency domain |
| `water_density` | `density` (1028 kg/m³); depth from the StationXML elevation |
| `return_details=True` | `comparison.json`: per-event gains, median and scatter |

Scripts that import `Pressure_calibration` run with ComPy 1.2.4.0 (commit `7ad79c2`).

## Pressure-noise atlas (`compy_pressure.atlas`)

`compy-pressure-atlas` turns an SDS archive of seafloor pressure gauges into
native-rate spectra, screens failing instruments and builds station-balanced
noise models. Commands, inputs, the two frequency limits of a channel and the
products: [PRESSURE_ATLAS.md](PRESSURE_ATLAS.md).

| Module | Contents |
|---|---|
| `atlas.native` | one spectral estimator from 0.02 to about 1260 s |
| `atlas.pipeline`, `atlas.cube`, `atlas.screens`, `atlas.models` | channel selection, per-channel products, screens, noise models |
| `atlas.band_rule` | confident low and high frequency limit of a channel |
| `atlas.classify`, `atlas.geography`, `atlas.waves` | sensor, basin, depth and season classes; distances to coast and shelf break; wave climate |
| `atlas.swell`, `atlas.groups` | swell bump, wave loss with depth, spectrum groups |
| `atlas.dependence`, `atlas.network_skill`, `atlas.thresholds` | dependence matrix, tests on networks left out, limits chosen by the data |
| `atlas.figures`, `atlas.dependence_figures` | figures |

The dependence analysis is described in
[PRESSURE_DEPENDENCE.md](PRESSURE_DEPENDENCE.md), with a synthetic example,
`examples/7_Dependence_analysis.py`.

## Plotting

`compy.plotting.spectra` draws PSDs, coherence, spectrograms and coherograms;
`compy.plotting.inversion` draws posteriors, misfits and the paper figures;
`compy.plotting.style.set_plot_style()` applies the figure style.
`compy.compliance.uncorrected_compliance` is a quick compliance diagnostic
without the gravity terms; use `stacked_compliance` for quality selection and
corrections. Export figures explicitly with `matplotlib.pyplot.savefig(...)`.
`plot_publication_figure(..., image_dir=...)` expects `RR36.png`, `RR38.png`, `RR40.png`,
`RR50.png`, `RR52.png` and `Rift_valley.png` in `image_dir`.

## Testing and reproducible runs

```bash
MPLBACKEND=Agg python -m pytest -q
python -m ruff check .
python -m ruff format --check .
python -m build
```

The regression suite covers dispersion-relation residuals, the homogeneous
elastic half-space limit, identical-layer splitting, known spectral transfer
functions, gravity units, calibration scaling, event handling, sampler state
consistency, RNG isolation, window boundaries and MiniSEED round trips. GitHub
Actions runs it on Linux (Python 3.10–3.13) and macOS (3.12), builds the wheel and
exercises it outside the checkout. What is checked and what is not:
[VALIDATION.md](VALIDATION.md).

A complete offline multi-chain experiment (noisy synthetic observations, a
biased starting model, four seeds) records models, observations, settings,
software versions and checksums, and reports rank-normalized split R̂ and
bulk/tail ESS:

```bash
MPLBACKEND=Agg python examples/reproducible_inversion.py --output synthetic-results
```

See [REPRODUCIBLE_RUNS.md](REPRODUCIBLE_RUNS.md) for the run record format.
