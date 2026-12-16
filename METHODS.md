# Methods: depth-dependent pressure-noise limits from surface waves (BRUIT-FM)

Code: `compy_pressure/atlas/depth_limits.py` (physics, masks, statistics, limits), `depth_limits_cli.py`
(`compy-pressure-depth-limits`), `depth_limits_figures.py`, and for real data `depth_limits_inputs.py`,
`depth_limits_checks.py`; DART: `compy_pressure/dart_noise.py`. Tests: `tests/test_depth_limits.py`,
`tests/test_depth_limits_real.py`, `tests/test_dart_noise.py`. Status (10 Dec 2026): sections 1-7 were written and
tested on synthetic data; section 8 is the first run on the BRUIT-FM gauges, with the choices it needed.

## 1. Question

W. Crawford proposed, in addition to the two *static* limits of seafloor pressure noise (deep water, > 1000 m, and
shallow water, < 500 m), *dynamic* limits that depend on the water depth: (1) propagate the infragravity (IG) waves and
the swell measured at each gauge up to the sea surface; (2) describe their statistics (a resource on ocean surface waves
in itself, mainly for IG waves); (3) propagate these statistics down to any depth and combine them with the measured
instrument / microseism floor at the periods the waves do not reach.

## 2. Linear free-wave theory

For a linear surface gravity wave of frequency $f$ ($\omega = 2\pi f$, period $T = 1/f$) over a flat bottom at depth $h$,
the wavenumber $k$ solves the dispersion relation

$$\omega^2 = g\,k \tanh(k h),$$

solved for $x = kh$ by Newton's method on arrays (`swell.wavenumber`, reused): deep-water limit
$k \to \omega^2/g$ for $kh \gg 1$, shallow-water limit $k \to \omega/\sqrt{g h}$ for $kh \ll 1$ (both tested). The
dynamic pressure at the seafloor of a wave of surface elevation $\eta$ is

$$p_b = \frac{\rho g\,\eta}{\cosh(kh)},$$

so power spectral densities convert with the squared transfer function:

$$S_p(f)\;[\mathrm{Pa^2/Hz}] = \frac{(\rho g)^2}{\cosh^2(kh)}\,S_\eta(f)\;[\mathrm{m^2/Hz}], \qquad
S_\eta(f) = \frac{\cosh^2(kh)}{(\rho g)^2}\,S_p(f).$$

In words: going down, the pressure of a wave falls by $20\log_{10}\cosh(kh)$ dB (the same loss as
`swell.bottom_pressure_loss_db`); going up, the level is raised by the same amount. $\log_{10}\cosh(kh)$ is computed
as $(\mathrm{logaddexp}(x,-x) - \ln 2)/\ln 10$, which does not overflow. Settings: `physics.water_density_kg_m3`
(1025, near-surface sea water) and `physics.gravity_m_s2` (9.81, the atlas value). Units are explicit in every name:
`*_pa2_hz`, `*_m2_hz`, levels in dB re 1 Pa²/Hz or dB re 1 m²/Hz.

## 3. Validated band per gauge (upward propagation)

Upward propagation multiplies by $\cosh^2(kh)$: it amplifies the floor as much as the waves. A period bin of a gauge is
propagated only if **all** of these hold (`validity_mask`); elsewhere the surface estimate is NaN, never extrapolated:

| test | rule | default |
|---|---|---|
| band | IG band for every gauge; swell band only where a swell peak is detected | IG 30–300 s, swell 8–30 s |
| swell detection | `spectrum_group` in `swell.group_labels` ("swell peak", "1") or `swell_bump` true (`atlas.swell`) | — |
| instrument | inside the usable response band of the sensor: the channel's own `f_lo_hz`/`f_hi_hz` (atlas table) first, else `instrument_band_s[brand]`, else `[type]`; the short side also capped by `nyquist_fraction · fs` | see TOMORROW.md §4 |
| SNR | $L_{\rm measured} - L_{\rm floor} \ge$ `snr_db` | 10 dB |
| amplification | $\cosh(kh) \le$ `max_cosh` | 100 (40 dB) |

The floor (`validity.floor`) is either one curve per sensor type (default) or the gauge's own low percentile
(`own`, `own_floor_percentile` = 5). The SNR test compares the measured level (waves + floor) with the floor, so without
floor subtraction (default) the surface level is biased high by at most $-10\log_{10}(1-10^{-\mathrm{SNR}/10}) = 0.46$ dB
at SNR = 10 dB (corrected on 10 Dec 2026: an earlier version said 0.41 dB); `subtract_floor: true` removes the floor
power first (unbiased, but sensitive to errors in the floor).

The instrument test exists so that the roll-off of a hydrophone (HTI, DEPAS, OAS) or of a DPG at long periods is never
propagated as IG waves.

## 4. Surface statistics

For each stratum (`all`, `basin`, absolute latitude class, hemisphere × season, sensor type, depth class
< 500 m / 500–1000 m / > 1000 m; `add_strata`) and each period: the 5, 25, 50, 75 and 95 % percentiles of the surface elevation PSD over the sites with a valid value
(percentiles of dB values), the number of sites, their total record length and the number of short records
(< `short_record_days` = 7 d: the YR gauges, ~2 d, and YO, 4–8 d). A percentile with fewer than `min_sites` (3) sites
is NaN. A row of the table can be a gauge (median over its record) or a gauge-season (median over one local season),
which is how season is stratified.

## 5. Downward propagation and combined limit

A surface statistic $S_\eta^{(q)}(f)$ (percentile $q$) gives at depth $h$ the wave-driven curve
$W_h(f) = (\rho g)^2 S^{(q)}_\eta(f)/\cosh^2(k h)$, combined with the floor $F(f)$:

$$L_h(f) = \max\big(W_h(f), F(f)\big) \quad\text{("max", default)}\qquad\text{or}\qquad L_h(f) = W_h(f) + F(f)\quad\text{("sum")}.$$

Where $W_h$ is NaN (no site gives a valid surface value) the limit is $F$ alone, and the table says so (`source`).
"max" vs "sum" is an **open question for W. Crawford**: they differ by at most 3 dB (where both terms are equal);
"sum" is right if waves and floor are independent processes in the same gauge, "max" is the more conservative
envelope of two separately estimated curves. The low limit uses $q = 5$ %, the high limit $q = 95$ %.

## 6. Caveats

- **Bound and edge waves near coasts.** On the shelf a large part of the IG energy is bound to swell groups (it moves
  with the group velocity of the swell) or trapped as edge waves. Neither obeys the free dispersion relation, so
  $1/\cosh(kh)$ is wrong for them. A bound wave has the wavenumber $\omega / c_g$ of the swell group, larger than the
  free one at the same frequency, so the free-wave transfer misrepresents its decay with depth (likely an
  underestimate of its surface level when propagated up; to be checked against Longuet-Higgins and Stewart, 1962).
  Where $kh \ll 1$ for both, the transfer is close to 1 and the error is small; on the outer shelf and slope it is not. Surface
  levels from the shallow gauges (Cascadia 7D/YR, Alaska XO, North Carolina YO) are those of an *equivalent free-wave
  field*. Wave reflection from the coast (standing IG waves) adds nodes and antinodes in depth.
- **The surface statistics are censored.** A bin enters only where the waves stand 10 dB above the floor and
  $\cosh(kh) \le 100$, so quiet sites, and deep sites at short periods, drop out: the low percentiles (5 %, 25 %) are
  biased high, and the set of sites changes with period (at 30 s only gauges shallower than about 1200 m pass the cap;
  at 50 s, about 3300 m; from 100 s, every depth). The low limit built from the 5 % surface level inherits this bias.
  `n_sites` per period is in the table; the percentiles are not corrected for the censoring.
- **One surface climate for every depth is an assumption.** IG waves are stronger over the shelf than over the deep
  ocean (generation at the coast, trapping, shoaling), so in the pooled statistics the high percentiles come mostly
  from shallow gauges and the low ones from deep gauges. Propagating the pooled 95 % level down to 4000 m then
  overestimates the deep high limit, and the pooled 5 % level underestimates the shelf low limit. The `depth_class`
  stratum (added 10 Dec 2026) measures the difference; the limits still use the pooled `all` stratum. Whether to use
  depth-class statistics for the limits is an open question (TOMORROW.md).
- **Swell in deep water** is buried under the microseism floor and removed by the cosh cap: deep gauges say nothing
  about swell, which is why swell is propagated only where a swell peak is detected.
- **Seafloor compliance.** Long waves deform the seafloor; a pressure gauge still measures $p_b$ (the deformation
  changes it only at second order), but the coupling makes the seismometer next to it noisy. Not used here.
- Flat bottom, no current, no dissipation in the water column, uniform density.
- The band edges are hard: the limit falls back to the floor outside the IG and swell bands (below 8 s, above 300 s
  by default) even where waves exist (wind sea under 8 s on the shelf; long IG above 300 s). See TOMORROW.md, open
  questions.
- The floor is measured by gauges and includes everything that is not a free wave (microseisms, instrument self-noise,
  currents, tilt); its choice (per type vs per gauge) changes both the mask and the limit.
- Short records (YR ~2 days) give one weather situation, not a climate; they are counted and flagged.

## 7. Tests (synthetic, `tests/test_depth_limits.py`)

Wavenumber in the deep and shallow limits and against the dispersion relation on a 2-D grid; no overflow of
$\cosh(kh)$; hydrostatic limit; round trip surface → seafloor (50, 200, 1000, 4000 m) → surface identical (rtol 1e-10)
inside the valid band, and masked bins are exactly those over the cosh cap; round trip through the site estimate with
floor subtraction; bias ≤ 0.46 dB without, reached exactly at the SNR threshold; masks for low SNR, cosh explosion, swell not detected, hydrophone roll-off;
precedence of channel limits; statistics counts, record days, short records and min sites; strata, depth classes, zero PSD ignored; the two combination
rules; limits never below the floor and decreasing with depth; the runner on synthetic inputs (dry run writes nothing).

## 8. Real data: inputs, choices and checks (run of 10 Dec 2026)

**Inputs** (`compy-pressure-depth-limits inputs`). From the tables of a rule-V atlas build and the native-rate window
spectra: per gauge the median, 5 % and 95 % of its kept 3-h window levels inside its band (same screens, gain and
per-window band as the atlas models); the static limits as station-balanced models (one normalised histogram per gauge
and period, each gauge counted once, a curve only where at least 8 gauges contribute) for < 500 m and > 1000 m, and the
deck's 350 m split for comparison; per sensor type the 5 % and 50 % models of the gauges deeper than 1000 m.

**Floor.** At 100-300 s IG waves reach every depth, so the deep 5 % curve is made of waves there; as the floor of the
10 dB SNR test it rejected real waves (198 gauges instead of 259 with a valid surface estimate, most gauges deeper than
3000 m lost). The floor used is the deep 5 % curve held at its running minimum from the secondary-microseism peak
(2-10 s) onwards (`notch_held`): the bottom of the noise notch, carried to long periods.

**Statistics.** Depth-matched (`limits.statistics = "depth_matched"`): targets shallower than 750 m use the statistics of
the gauges < 500 m, deeper targets those of the gauges > 1000 m (`limits.depth_matched_classes`); the shelf IG level is
9-12 dB above the deep one at 100-200 s, so pooled statistics would mix two populations. Five gauges whose surface IG
level is 21-41 dB from the pooled median (unit or gain errors, a dead gauge) are left out of the statistics with a
reason each (`statistics.exclude_gauges`); they keep their own surface estimate.

**Taper.** The validated band ends at 300 s; a hard edge made the limits drop by up to 40 dB in one bin. The surface
term now falls to 20 dB below the floor over a quarter decade (raised cosine in dB against log period,
`limits.taper_decades`; 0 keeps the hard edge).

**Checks** (`compy-pressure-depth-limits checks`): the response correction in every bin used (APG 0 dB, hydrophones
<= 10 dB; 7D SIO DPGs up to 21 dB, but their surface level agrees with the 7D APGs within 0.4-1.7 dB); the outlier
screen (gauges > 12 dB from the pooled median in the IG band); the coverage of each statistics bin (Atlantic IG only from
hydrophones); Hs of the percentile curves (median IG 30-300 s: 2.2 cm shelf, 1.6 cm deep; swell 1.1 m); the limits next
to the static limits.

**DART** (`compy-pressure-dart validate`, `spectra`, `alias`). 3-h windows, Welch with 1-h Hann segments, on the atlas
grid. The recorder floor is the median level at 30.5-45 s; a record is usable from the shortest period at which its
median stays 10 dB above that floor up to 300 s. The alias check builds, from a 125 Hz APG near a DART, the record a DART
would make under two readings of the sampling (15-s means or 15-s point samples, each rounded to the recorder step) and
compares both with the real DART: the DART matches the 15-s means; aliasing of the microseism adds 4-21 dB at 30-50 s and
less than 0.6 dB from 79 s, where the DART agrees with the anti-aliased APG within 2 dB.

Reproduce: `compy-pressure-depth-limits inputs --atlas-tables <atlas>/tables --native <native> --groups
<deck>/tables/cluster3_labels.csv --out inputs/`, then `run --config run.json` (the settings of the run, with the
decisions above), then `checks <out> --inputs inputs/ --native <native> --figures-dir figures/`.

## 9. Coefficient tables of the limits (Peterson form; 15 Dec 2026)

`compy-pressure-depth-limits formulas` (`compy_pressure.atlas.depth_limits_formulas`) turns the limits into tables
like Tables 3 and 4 of Peterson (1993): in each period band `[T_start, T_end]`, `P = A + B log10(T)` (P in
dB re 1 Pa²/Hz, T in s). The settings are in the `formulas` section of the run's settings
(`FORMULA_DEFAULTS`; example `examples/configs/depth_formulas.example.json`). Tables and figures of the real run:
[docs/limit_formulas](docs/limit_formulas).

**Three sets.** Two static sets come from the inputs above (station-balanced 5 % and 95 % of the window levels). The
*deep* set covers water depths > `deep_min` (default 1000 m) and the *shallow* set < `shallow_max` (default 500 m).
The atlas coverage and dependence analyses use 350/2000 m; both thresholds are parameters, and
`compy-pressure-depth-limits inputs --shallow-max-m --deep-min-m` writes the matching columns. The third set,
*depth*, is a formula in T and the water depth h:

    P(T, h) = max(W, F)          (or 10 log10(10^(W/10) + 10^(F/10)), formulas.rule = "sum")
    W(T, h) = L_eta(T) + 20 log10(rho g) - 20 log10 cosh(k h)       20 log10(rho g) = 80.05 dB
    k h     = x² (1 - exp(-x^2.5))^-0.4,  x = (2 pi / T) sqrt(h / g)  (Guo 2002)
    F(T, h) = L_F(T) + dF(T, h)

where L_eta (dB re 1 m²/Hz) and L_F (dB re 1 Pa²/Hz) are tables of the same form.

**Explicit wavenumber.** On a grid of 0.5-2000 s and 1-11000 m (400 × 400), compared with the Newton solution of
`swell.wavenumber`: Guo (2002) has a largest |Δk/k| of 0.789 % and changes 20 log10 cosh(kh) by at most 0.119 dB.
Eckart (1952; kh = x²/sqrt(tanh x²), option `wavenumber = "eckart1952"`) has 4.98 % and 0.398 dB. Both errors peak
near kh ≈ 1. Guo is the default; `"exact"` uses Newton.

**Sea surface, L_eta.** The 5 % and 95 % (`formulas.percentiles`) across gauges of the surface spectra of the run
(section 8). Each gauge contributes its median spectrum propagated up inside its validated band. They are pooled over
all depths by default; `surface_statistics = "depth_matched"` keeps one pair below and one above 750 m. The value is
NaN where fewer than `min_sites = 10` gauges are valid, so the tables cover 9.03-289 s only. Where L_eta is NaN but
waves of that period would reach the depth with cosh(kh) ≤ 100, the limit is NaN (`unconstrained_waves = "nan"`;
`"floor"` uses the floor alone). Where cosh(kh) > 100, the waves cannot matter and the floor alone is used.

**Floor, L_F and its depth law.** L_F is the deep 5 % / 95 % curve, notch-held from the secondary-microseism peak
(as the floor of section 8). Its depth dependence was tested on the gauges' own 5 % and 95 % curves, averaged over
2-10 s. Only gauges where 10-s waves do not reach the seafloor count (cosh(kh) > 100, deeper than 132 m), and levels
below -200 dB are ignored (a dead channel, 7D.FS01B, stored at -3000 dB). The test is ordinary least squares on depth
with one intercept per sensor type. A slope is significant when p < 0.05 and it changes the level by at least the fit
tolerance (1.5 dB) over the 10-90 % depth span. On the 314 gauges:

| term | slope (dB/km) | p | change over 285-5139 m | Theil-Sen (95 %) |
|---|---:|---:|---:|---:|
| low (gauges' 5 %) | +2.26 ± 0.26 | 5 × 10⁻¹⁶ | 10.9 dB | 2.14 (1.69-2.57) |
| high (gauges' 95 %) | +1.53 ± 0.21 | 4 × 10⁻¹² | 7.4 dB | 1.32 (0.95-1.72) |

The microseism level therefore grows with depth, and a depth law is applied:
dF = B_h (clip(h, 157, 5328 m) − 3310 m)/1000 in 2-10 s, going to 0 over 0.15 decade outside the band. Here 3310 m
is the median depth of the deep gauges, and the clip keeps h within the 5-95 % depth range of the regression. With
`floor.depth_law = "auto"` the law is applied only when the slope is significant; `"on"` and `"off"` force it.
Outside 2-10 s the per-period slopes (`floor_depth_slopes.csv`, figure 5) are between -1.4 and 0 dB/km below 2 s,
and turn negative above about 18 s, where IG waves enter.

**Max against sum.** The two rules differ by 10 log10(1 + 10^(−|W − F|/10)): at most 3.01 dB, where W = F, and less
than 0.5 dB once the terms are 10 dB apart. On the real tables at 100-4000 m the largest difference is 2.71 dB (high
limit, 500 m, 15 s). The median over periods is below 0.001 dB, and the difference exceeds 1 dB at no more than 5 %
of the periods (`max_vs_sum.csv`).

**Fit.** Each run of finite values of a curve is fitted on its own; NaN gaps are never bridged, and runs shorter than
3 points are dropped and reported. For k = 1, 2, ... segments, a dynamic programme finds the breakpoints of least
squared misfit. Candidate knots sit on samples or where the lines of neighbouring segments cross. The levels at the
knots come from least squares under continuity. The tables are then rounded (edges to 3 significant digits, the
outer ones outwards; A to 0.01 dB, B to 0.001 dB/decade). The first rounded table within `fit.tolerance_db = 1.5` dB of
every point is kept. A step between two samples (a group of gauges leaving the population) carries little squared
misfit. Tables that miss the tolerance are therefore refined: a knot is inserted at the worst point (or one of its
neighbours), then any knot the table does not need is dropped. On the real curves this gives 5-14 bands per curve,
with largest misfits of 1.12-1.46 dB. Without the refinement, the shallow 5 % curve needed 35 bands and still missed
the tolerance by 1.5 dB at its 43-47 s step.

**Caveats.**
- The wave term spans the spread *between gauges* (of their median spectra). The static sets and the floor are
  percentiles of *window* levels, which include the spread in time. In each depth class, the gauges' own 95 % window
  levels are therefore above the depth-set high limit (median over periods +1 to +16 dB; `depth_set_vs_gauges.csv`,
  figure 2).
- L_eta 5 % at 30-43 s is set by 14 YR hydrophones (HTI, usable band to 46 s). Their surface levels there are 5-13 dB
  below the other gauges, and at 46.8 s they leave the population: the 5 % curve falls to −53 dB and jumps back to
  −40 dB. Without them (`formulas.surface_exclude_gauges = {"YR.*": ...}`, S_eta only) it stays at −41 to −40 dB, and
  the 95 % does not change. Tables of both runs are in docs/limit_formulas.
- Steps of the percentile curves are kept within the tolerance, not smoothed (deep 5 % at 0.055 s, shallow 5 % at
  43-45 s, L_eta 5 % at 43-47 s).
- The floor is that of the deep gauges. Its depth law holds only in 2-10 s, and the high floor at 10-30 s (+11 dB) is
  below the 95 % of the 1000-3000 m gauges.

Tests (`tests/test_depth_limits_formulas.py`, synthetic): explicit k against Newton; surface → depth → surface round
trip (≤ 0.125 dB, also through the tables); NaN gaps and short runs; the coefficients reproduce the fitted curves
within the tolerance (also after the CSV/JSON round trip); recovery of a synthetic depth law (2.46 dB/km for 2.5);
steps between samples; sum − max ≤ 3.01 dB.

Reproduce: `bash docs/limit_formulas/run_real.sh INPUTS_DIR OUT_DIR [--install-defaults]`.

## References

Dean, R. G. and Dalrymple, R. A. (1991), *Water Wave Mechanics for Engineers and Scientists*, World Scientific.
Webb, S. C. (1998), Broadband seismology and noise under the ocean, *Rev. Geophys.* 36, 105–142.
Webb, S. C. and Crawford, W. C. (2010), Shallow-water broadband OBS seismology, *Bull. Seismol. Soc. Am.* 100 (page numbers to check).
Longuet-Higgins, M. S. and Stewart, R. W. (1962), Radiation stress and mass transport in gravity waves, *J. Fluid Mech.* 13, 481–504.
Guo, J. (2002), Simple and explicit solution of wave dispersion equation, *Coastal Eng.* 45, 71–74.
Eckart, C. (1952), The propagation of gravity waves from deep to shallow water, *Natl. Bur. Stand. Circ.* 521, 165–173.
Peterson, J. (1993), Observations and modeling of seismic background noise, *U.S. Geol. Surv. Open-File Rep.* 93-322.
Godin, O. A. et al. (2013), Power spectra of infragravity waves in a deep ocean, *Geophys. Res. Lett.* 40, doi:10.1002/grl.50418
(the depth-dependent IG model of `compy_pressure.infragravity_test`, a sanity check for the surface IG levels).
