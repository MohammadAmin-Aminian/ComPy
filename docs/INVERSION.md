# Shear-velocity inversion in ComPy 1.3

This note describes the default inversion, `compy.inversion.auto`: what seafloor compliance measures, the errors, the model and its priors, the sampler, the outputs and their limits. The tests behind each choice are in [inversion_overhaul_2026-11/REPORT.md](inversion_overhaul_2026-11/REPORT.md). The inversions of ComPy 1.2.3 to 1.2.8 are described in [INVERSION_1_2x.md](INVERSION_1_2x.md); they still run, as checks.

## 1. Run it

One command on a stage C result:

```bash
compy-invert RR52_compliance_compy.npz --lat -20.47 --lon 68.11 --crust1 ~/crust1 --fetch-crust1
```

The same in Python:

```python
import numpy as np
from compy.inversion import auto, dram

d = np.load("RR52_compliance_compy.npz")
keep = d["cov_usable"]  # bins with a healthy estimate
data = auto.compliance_data(
    d["cov_freqs"][keep],
    np.interp(d["cov_freqs"][keep], d["freqs"], d["compliance"]),
    float(d["depth"]),
    cov_rel=d["cov_rel"][np.ix_(keep, keep)],
)
column = dram.crust1_column(-20.47, 68.11, "crust1")
model = auto.model_from_crust1(column)
result = auto.invert(data, model, gain_sigma=auto.GAIN_SIGMA["compy"])
result.save("RR52_auto")  # .npz, .json, _profile.csv
print(result.quality())
```

In the pipeline, stage C saves the covariance (`cov_rel`, `cov_freqs`, `cov_usable`) and stage E (`pipeline/e_invert.py`) runs this inversion by default. A compliance curve without its windows (a CSV with `freq_hz`, `compliance`, `uncertainty`) also works; its covariance then takes the measured structure from the uncertainties (`errors.default_covariance`).

Nothing is tuned per station. A run takes 1.5 to 10 minutes on six cores.

The Python lines above need a stage C file written by ComPy 1.3 or later (it holds the covariance `cov_rel`,
`cov_freqs` and `cov_usable`). For older `.npz` files or a curve of your own, use the command: it accepts them and
builds a covariance from the stated uncertainties. `ComplianceResult.to_csv("curve.csv")` writes such a curve (the gate band) from
`compy.compliance.stacked_compliance`; then run `compy-invert curve.csv --depth 4000 --lat ... --lon ... --crust1 ...`.

Where the reference model has kilometres of slow sediment, the default rule that Vs never decreases with depth can
admit no model; the command then says so and `--allow-vs-decrease` drops the rule.

## 2. What compliance measures

Normalized compliance is `eta = k u_z / tau_zz` at the seafloor under an infragravity wave of wavenumber `k`, with `omega^2 = g k tanh(kH)` (Crawford 2004, eqs 1 and 4). Three properties decide what an inversion can and cannot say.

1. **It measures stiffness, not velocity.** For a half-space under slow loading, `eta = (lambda + 2 mu) / (2 mu (lambda + mu)) = (1 - nu) / mu` (Crawford 2004, eq. 5). Vs follows from the stiffness only with a density and a Vp/Vs. Between Vp/Vs 1.73 and 2.4 the same compliance gives Vs 11 % apart; a 10 % density error is 5 % in Vs. In relative terms compliance is as sensitive to Vp as to Vs: summed over a normal oceanic crust, `d ln eta / d ln Vs` is about -0.8 to -1.0 and `d ln eta / d ln Vp` about -1.0 to -1.2. The usual statement that it is 2 to 9 times more sensitive to Vs (Crawford 1994, eq. 2.21) is per m/s.
2. **A thin soft layer acts through its P modulus.** A layer much thinner than `1/k`, bonded to stiffer rock, is squeezed uniaxially and adds `k h / (rho Vp^2)` to compliance whatever its Vs. Under 3000 m of water, 300 m of sediment adds 60 to 80 % to the compliance of bare rock at 4 to 6 mHz, and halving the sediment Vs changes that by 1 to 3 %. So sediment thickness and sediment P modulus trade directly with deep crustal Vs, and the sediment Vs matters only above about `kh = 0.15`.
3. **Depth follows wavelength.** Sensitivity lies between `lambda / 2 pi` and `lambda / 4` (Crawford 2004). A deep station with a band of 7 to 17 mHz constrains broad averages between about 0.7 and 6 km below the seafloor, not the top few hundred metres and not individual thin layers.

The forward model is the minor-vector propagator of Crawford et al. (1991) with the full equations of motion. It agrees with a global-matrix solution in 50-digit arithmetic to 4e-7 over 60 random models (`scripts/e01_forward_checks.py`). A velocity gradient needs about 16 sublayers for 0.3 %.

The measured ratio is corrected for the attraction of the wave and the free-air gradient: `eta = k (omega^2 |Z/P| + a_w/p) / (omega^2 + 2g/R)` with `a_w/p = (2 pi G / g) cosh(kH) exp(-kH)` (Crawford et al. 1998, as quoted by Zha et al. 2014, eq. 2; re-derived in the report). The correction raises compliance, by 18 % at 7 mHz under 2900 m of water.

## 3. Data and errors

Measured on 172 stations of the 2026 archive (`scripts/e02_error_model.py`):

| Quantity | Median |
|---|---|
| Bendat & Piersol error of the stack | 0.15 % |
| Scatter when windows are resampled (bootstrap) | 0.23 %, with correlation 0.48 between neighbouring bins |
| The same in 30-day blocks | 0.38 %; 59 % of it a common level, 11 % a tilt |
| First half of the record against the second | level 0.7 %, tilt 0.8 % |
| Two pressure-gain estimates of the same gauge (same records, so not independent) | 2-3 % apart; 16-84 % range -5.4 to +2.6 % |

The bin-to-bin shape of a stacked curve is known to a few tenths of a per cent. Its level and its slope are not. The covariance therefore has four parts (`auto.compliance_data`):

- **Stack**: the bootstrap covariance of the stack from its own windows, plus a slow level and a slow tilt from the longest of 30-, 5- or 1-day blocks that gives at least six blocks (`errors.stack_covariance`). A 39-day record uses 5-day blocks; a record too short for six 1-day blocks gets no slow terms (stage C saves the block length as `cov_block_days`, 0 when none).
- **Tilt**: an error linear in log frequency across the band, for the low-frequency response of the pressure gauge: 4 % edge to edge when the response is unchecked (`response="unchecked"`, the default), 2 % when the curve was corrected for the leak corner (`response="corrected"`, `compy.response_check`). These are fixed values; a larger one only if the caller passes `tilt_rel`. Pipeline stage E sets "corrected" in variant `auto_phase`, whose correction uses the corner fitted to the Z/P phase, not the tide, or through `PRESSURE_RESPONSE` in the run configuration. The whole-archive run of the overhaul (`docs/inversion_overhaul_2026-11/scripts/archive.py`) passed `tilt_rel` itself: the 2 % and half the difference between the tide and the phase estimates of the correction, added in quadrature.
- **Smooth**: 0.5 % with a correlation length of 0.5 in ln f, for what a 1-D elastic model and the estimator leave out.
- **Gain**: not in the covariance. The pressure gain is a sampled factor with a Gaussian prior, 5 % for a calibrated gauge and 20 % for a nominal one.

There is no independent "floor" per bin. The 1 % floor of ComPy 1.2.x was five times the real scatter, which is why its fits had chi-square/N near 0.4, and it was too strict on slope errors.

Band. Stage C chooses the band from coherence. Two further limits are automatic: bins above 0.8 of the cut-off frequency `f_c = sqrt(g / 2 pi H)` are dropped, and bins at the band edges whose bootstrap scatter exceeds 2.5 times that of the quiet half of the band are dropped (`errors.usable_bins`). The second catches the collapse of the estimate where the pressure signal no longer reaches the seafloor, which coherence alone does not: at shelf station 7D.J09B it removes everything above 34 mHz.

Estimator. H1 = |S_pz|/S_pp is right when the incoherent noise is on the vertical. Pressure noise would make H1 rise with the pressure level; it falls by 1.5 % from the quietest to the loudest fifth of windows instead (median), so H1 is kept and H2, which is 9 % higher, is not used as a bracket.

### Resolution bias of the stacked estimate

The estimate is biased where the compliance curve changes within one frequency bin of the Welch spectra. Measured on
nine stations at 741 to 5234 m (December 2026), segments of 1024 samples (the default) gave a compliance 0.6 % higher in
median than segments of 2048 samples (stations: 0.07 to 1.04 %), and the difference changes sign across the band (at
XE.CC05, -1.1 % at 4.9 mHz to +2.1 % at 13.4 mHz). This is often larger than the random error, and in one of three
inversions tested it moved Vs by 0.8 posterior standard deviations at one depth. Do not simply set `nseg=2048` with
35-min windows: each window then holds one segment, its coherence is 1 by construction and the coherence gate rejects
nothing.

## 4. Model and priors

`auto.SeafloorModel`, built for a station by `auto.model_from_crust1`:

| Part | Parameters | Prior | Source |
|---|---|---|---|
| Soft sediment | thickness | uniform 0-2000 m, or Gaussian from a sediment map if given | Zha & Webb (2016) use 0-2000 m |
| | Vs scale on the Hamilton profile | lognormal, sigma 0.3, bounds 0.4-2.5 | Hamilton (1976, 1979) as coded in ComPy 1.2.3; `dram.ruan_vs` (Ruan et al. 2014, the profile of Zha & Webb 2016) can be given as `sediment_vs` and lies inside this prior |
| | P-modulus factor on Hamilton Vp | lognormal, sigma 0.15 | see point 2 of section 2 |
| | density | Nafe-Drake curve of Vp (1.64 g/cc at the seafloor), not a constant 2.0 | Brocher (2005, eq. 1), via a published implementation |
| Crust | Vs of each layer; layers 100 m doubling in thickness | ln Vs Gaussian about the reference, sigma 0.3, correlation 0.7 between neighbours; bounds 300-4800 m/s | layers: Zha & Webb (2016) |
| | Vp | `oceanic_vp(Vs)` times a sampled factor, sigma 7 %, one for the top 1500 m and one below | mafic line of Brocher (2005, eq. 8), Vp/Vs 1.82-1.85 |
| | density | Carlson & Raskin (1984) of Vp, times a sampled factor, sigma 3 % | as in Crawford (1994, eq. 6.1) |
| Moho | depth below basement | Gaussian about the reference, sigma 30 % (at least 1.5 km) | CRUST1.0 |
| Mantle | Vs | uniform 3900-4900 m/s, above the Vs of every layer of the crust and sediment | Moho rule requested by the author; Shen et al. (2013) |
| Whole profile | order | Vs does not decrease with depth anywhere (`monotonic=True`) | off-axis oceanic crust; Mosher et al. (2021) use the same rule for sediment |
| Pressure gain | factor | Gaussian about 1, sigma 5 % or 20 % | section 3 |

The reference is the CRUST1.0 column of the station's 1-degree cell, or any layered model the user gives (`SeafloorModel(reference=...)`), for example from a refraction profile. Where CRUST1.0 has 500 m of sediment or more, its sediment layers join the reference and sigma becomes 0.5.

Why this prior. The earlier inversion used a flat prior on each layer with a hierarchical penalty on second differences. That penalty extrapolates the shallow gradient into the layers the data do not see and pushes them to the bounds. A Gaussian prior about a reference is proper: where the data say nothing the result returns to the prior (this Gaussian, cut by the bounds and by the ordering rules below, so not centred on the reference), and the figure shows it.

**Ordering rules (since 1.3.1).** Two hard rules are part of the prior, in the sense of Tarantola (2005, section 1.4.2): a model that breaks one has prior probability zero.

1. *Moho rule*: the mantle is faster than every layer above it. Until 1.3.0 the rule compared the mantle only with the layer directly above the Moho, so a model could have a mantle slower than its own middle crust; on the Young ORCA array up to 36 % of the sampled models of a station did.
2. *Monotonic rule*: Vs does not decrease with depth, from the seafloor to the mantle. In normal oceanic crust away from a ridge axis, cracks close and porosity falls with depth and there is no melt, so a low-velocity zone is not expected. Without the rule, 95 to 100 % of the sampled models of each Young ORCA station had a velocity decrease somewhere in the crust. The data do not ask for it at 24 of the 26 stations, where chi-square changes by less than 1 with the rule; it rises by 3.3 (9 data) at WC04 and by 10.3 (6 data) at CC02. With the Moho rule alone, the decreases stay: the median profile of 17 stations keeps a downward step of more than 20 m/s. It comes from the anticorrelation of the errors of neighbouring depths, which Mosegaard & Tarantola (1995, figure 16) describe for a gravity example: a layer that is too fast is paid for by a slow one next to it.

Both rules apply to the whole layer grid, including the grid layers below the Moho, so they do not depend on the Moho depth and leave its prior as stated. Because every sampled model is ordered, every quantile of Vs against depth is ordered too: the median profile cannot show a spike or a downward step that the models do not have. The rules change the prior of Vs: three thin layers with the same reference Vs become, on average, a gradient (at Young ORCA the prior median of the top 100 m of basement falls from 2.55 to 1.73 km/s, and the posterior follows it there because the data do not resolve that layer). The prior shown in every figure and used for the resolution ratio is drawn with the rules.

Set `monotonic=False` where a low-velocity zone is the target, for example a melt body under a ridge axis (Crawford et al. 1999). A station where the rule costs fit (chi-square clearly higher than with `monotonic=False`) is a station where the data ask for a velocity decrease or where the curve has a problem; compare the two before interpreting it.

The reference is the centre of the prior Gaussians, not a fixed starting model. The first chain starts at the reference model (when it is a valid model) and the others from independent draws of the prior; R-hat compares chains that began far apart, so the result does not depend on where they start.

## 5. Sampling

Delayed-rejection adaptive Metropolis with parallel tempering (`compy.inversion.dram`; Haario et al. 2001, 2006; ladder 1.6^0 to 1.6^5), eight chains. Sampling repeats with twice the iterations, up to three rounds, until every parameter has rank-normalized R-hat at most 1.05 and bulk effective sample size at least 400 (Vehtari et al. 2021). The prior is drawn directly, not by a chain. A seed makes a run repeat exactly.

## 6. Outputs

- `<stem>_profile.csv`: Vs against depth (5, 16, 50, 84, 95 %), the prior, the stiffness `M = mu / (1 - nu)`, the width ratio and a `resolved` flag.
- `<stem>.json`: every parameter with its prior, fit, convergence, quality label with reasons, and `resolution`.
- `<stem>.npz`: all draws, the prior draws and the data.
- `<stem>.png`: data and fit, residuals, Vs with prior, reference and twelve sampled models, and what the data constrain (`compy.plotting.auto.station_figure`). Depth is on a linear scale. The solution of the inversion is the set of sampled models; the median is a summary of it and is not itself a model that was tested against the data (Tarantola 2005, section 2.2).

**Resolution.** For each parameter, `resolution` is the width of the posterior over the width of the prior (16-84 %, of ln Vs for velocities). A depth is marked resolved when the ratio of the layer that holds it is at most 0.6 and the depth is above the level that holds 90 % of the sensitivity of the lowest frequency. Typical deep-ocean values: sediment thickness 0.02-0.25; top 700 m of crust 0.55-1.0; 0.7-6 km 0.15-0.7; the Vp, density and gain factors 1.0. Do not interpret unresolved depths. Their layer velocity is not much narrower than its prior, but the median at a given depth can still be far from the prior median when the data fix a layer boundary. With the ordering rules a layer can also be narrowed through its neighbours: a fast layer that the data resolve raises the lower limit of everything below it. So "resolved" means narrower than the prior, given the rules; it does not mean that the data sense that depth directly.

**Quality.** *good*: converged, chi-square within the 95 % point for N data, the gain, Vp and density factors within 2 sigma of their priors, some depth resolved, no resolved layer at a hard bound. *usable*: weaker limits (R-hat 1.1, twice the chi-square point, 3 sigma). *poor*: anything else. The label judges the inversion: it does not test the coherence or the phase of the data, so screen the compliance first. A pulled factor usually means a wrong calibration: at 7D.J35A (pressure gain 4.4) the inversion asks for a gain factor of 0.83, Vp 25 % above the rock relation and Vs of 4.7 km/s.

## 7. Limits

- **The pressure response at low frequency is allowed for, not corrected.** Stage C writes the leak corner that fits the Z/P phase and the bias it implies (`response_check` in the station summary); the variant `auto_phase` inverts the curve corrected for it. Compare the two before reading a fast lower crust as geology.
- **Absolute Vs rests on the Vp/Vs and density priors.** Their uncertainty is in the intervals, but a site whose Vp/Vs differs from the mafic line by more than the 7 % prior (thick serpentinite, a melt body) will be biased. Give a measured Vp profile as the reference where one exists; this is what Crawford (1994, 2004) did.
- **Sediment thickness assumes the sediment P modulus** (Hamilton Vp, Nafe-Drake density, 15 %). It is a compliance thickness of soft material, not a stratigraphic one.
- **The top few hundred metres of basement are not resolved** at deep stations, and thin layers are never resolved one by one.
- **The slope of the curve carries the deep information**, and its error allowance (2-4 %) is a judgement supported by section 3, not a measurement at each station. A 3 % slope error moves Vs at 2-5 km by about 6 %.
- **No low-velocity zone by default.** The monotonic rule excludes it. Switch the rule off at ridge axes and wherever melt or a buried slow layer is possible.
- **1-D.** Ridge axes, slopes and seamounts are not 1-D (Crawford et al. 1998; Hulme et al. 2005).
- **Sources.** Crawford et al. (1991, 1998), Ruan et al. (2014), Bell et al. (2015) and Zha & Webb (2016) were checked in the original in November 2026 ([docs/paper_check_2026-11/REPORT.md](paper_check_2026-11/REPORT.md)); nothing had to change. Doran & Laske (2019), Brocher (2005), Hamilton (1976, 1979) and Carlson & Raskin (1984) are still used only as quoted by sources that were read.
- **"Resolved" is relative to the prior.** The label compares posterior and prior widths, so a wider prior (stations with thick reference sediment, or `vs_sigma` raised by hand) marks more depths as resolved. Compare intervals, not labels, between runs with different priors.
- **Shallow Vs depends on the upper limit of the band.** On 35 benchmark stations, cutting the band at 0.6 `f_c` instead of 0.8 changed Vs between 0.5 and 3 km by 20 % or more at 14 of them, most where sediment is thick. Whether the bins near `f_c` are biased is not settled (report of November 2026, section 8).

## References

Read in full or in the sections used: Aminian et al. (2025) GJI 242, ggaf253. Crawford et al. (1991, 1998) JGR. Mosegaard & Tarantola (1995) JGR 100, 12431-12447. Tarantola (2005) Inverse Problem Theory, SIAM (chapters 1 and 2). Crawford et al. (1999) JGR 104, 2923-2939. Crawford (1994) PhD thesis, UCSD. Crawford (2004) GJI 157, 1130-1145. Crawford et al. (2002) EPSL. Hulme et al. (2003, 2005) GJI. Janiszewski et al. (2019) GJI 217. Mosher et al. (2021) GJI 227. Zha (2014) PhD thesis, Columbia (contains Zha et al. 2014 and Zha & Webb 2016).

Used through a secondary source, named where used: Brocher (2005) BSSA 95 (R package hydrogeo). Carlson & Raskin (1984) (Crawford 1994). Christensen & Shaw (1970) (Zha 2014). Haario et al. (2001, 2006) (ComPy 1.2.3; Zha 2014). Hamilton (1976, 1979) (ComPy 1.2.3; Zha 2014). Shen et al. (2013) (Zha 2014). Vehtari et al. (2021) (ComPy 1.2.3).
