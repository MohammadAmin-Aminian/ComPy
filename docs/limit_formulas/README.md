# Pressure-noise limits as coefficient tables (Peterson form)

Low and high noise limits of seafloor pressure gauges (APG, DPG, hydrophones) are given as tables like Tables 3 and 4
of Peterson (1993). In each period band `[T_start, T_end]`:

    P = A + B log10(T)        P in dB re 1 Pa²/Hz, T in s

There are three sets:

| set | water depth | what the table gives |
|---|---|---|
| `deep` | > 1000 m | static low/high limits: station-balanced 5 % / 95 % of the 3-h window levels |
| `shallow` | < 500 m | static low/high limits, as above |
| `depth` | any h | `max(W, F)`: wave term `W` (sea-surface table sent down to h) and floor term `F` (microseisms and lowest levels, with a depth law in 2-10 s) |

The depth thresholds, percentiles, combination rule and the other choices are settings (`formulas` section,
[`examples/configs/depth_formulas.example.json`](../../examples/configs/depth_formulas.example.json)). The method,
numbers and caveats are in [METHODS.md, section 9](../../METHODS.md#9-coefficient-tables-of-the-limits-peterson-form-15-dec-2026).

## Use

```python
from compy_pressure import pressure_noise_limits

# dB re 1 Pa^2/Hz
pressure_noise_limits([0.2, 5.0, 100.0], kind="low", set="deep")
pressure_noise_limits(100.0, depth=[100, 1000, 4000], kind="high", set="depth")
# the wave and floor terms too
pressure_noise_limits(20.0, depth=2000.0, set="depth", rule="sum", return_terms=True)
```

By default the function reads the tables shipped in `compy_pressure/reference_data/`
(`pressure_noise_limit_coefficients.csv`, `pressure_noise_limit_parameters.json`). Pass `coefficients=<folder>` to use
the tables of another run. It returns NaN outside the bands of the tables, and for the depth set where the sea surface
is not constrained but waves of that period would reach the depth.

The depth set written out (Guo 2002 explicit wavenumber, so no dispersion solve is needed):

    W(T, h) = L_eta(T) + 80.05 - 20 log10 cosh(k h)       L_eta = A + B log10(T)   (dB re 1 m²/Hz)
    k h     = x² (1 - exp(-x^2.5))^-0.4,  x = (2 pi / T) sqrt(h / 9.81)
    F(T, h) = L_F(T) + dF(T, h)                             L_F = A + B log10(T)     (dB re 1 Pa²/Hz)
    dF      = B_h (clip(h, 157, 5328) - 3310) / 1000 in 2-10 s (to 0 over 0.15 decade outside);
              B_h = 2.26 dB/km (low), 1.53 dB/km (high)

## Run on the real spectra

```bash
bash docs/limit_formulas/run_real.sh /path/to/depth_limits_inputs /path/to/out --install-defaults
```

`INPUTS_DIR` is the folder written by `compy-pressure-depth-limits inputs`. The script copies the example settings
with the paths filled in to `OUT_DIR/config.json`, runs `compy-pressure-depth-limits formulas`, and with
`--install-defaults` copies the tables into `compy_pressure/reference_data`. `--rebuild ATLAS_TABLES NATIVE_DIR` first
rebuilds the inputs with the 500/1000 m static sets. To change a choice, edit `OUT_DIR/config.json` and run:

```bash
compy-pressure-depth-limits formulas --config OUT_DIR/config.json --out OUT_DIR
```

On synthetic data (no real files needed):

```bash
compy-pressure-depth-limits formulas --synthetic --out /tmp/formulas_demo
```

## Contents

- [`run_real.sh`](run_real.sh): the one command for the real data.
- [`2026-12-15/`](2026-12-15): the real run of 15 Dec 2026 (418 gauges, inputs of the 10 Dec build, the five gauges
  of `statistics.exclude_gauges` left out). It holds:
  - the tables: [`pressure_noise_limit_tables.md`](2026-12-15/pressure_noise_limit_tables.md), `.tex`, `.csv`, and `.json` (parameters and provenance);
  - the fit report;
  - the wavenumber check;
  - the floor regression;
  - max against sum;
  - the depth set against the gauges;
  - `figures/`:
    - fig1: tables over the measured percentiles;
    - fig2: depth set against the gauges of each depth class;
    - fig3: depth set at 100-4000 m;
    - fig4: error of the explicit wavenumber;
    - fig5: floor against depth.

  These are the tables shipped in `compy_pressure/reference_data`.
- [`2026-12-15_noYR/`](2026-12-15_noYR): the same run with the 14 YR hydrophones left out of the sea-surface statistics
  only (`formulas.surface_exclude_gauges = {"YR.*": ...}`), for comparison (open choice; see METHODS.md section 9).

<p align="center"><a href="2026-12-15/figures/fig1_tables_vs_measured.png"><img src="2026-12-15/figures/fig1_tables_vs_measured.png" width="760" alt="Coefficient tables over the measured percentiles of each set"></a></p>
<p align="center"><a href="2026-12-15/figures/fig3_depth_limits.png"><img src="2026-12-15/figures/fig3_depth_limits.png" width="760" alt="Depth-dependent limits at 100, 250, 500, 1000, 2000 and 4000 m"></a></p>
