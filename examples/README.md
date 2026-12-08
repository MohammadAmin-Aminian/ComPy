# Examples

Run every example from the repository root. The offline examples need no data.
CI runs `6_End_to_end_synthetic.py`, `synthetic_inversion.py`,
`reproducible_inversion.py`, `5_Pressure_QC.py` and `7_Dependence_analysis.py`
on every push.

The core installation (`pip install -e .`) is enough unless the last column names
an extra. `compy.inversion.auto` is the current inversion; the rows marked
*legacy* use the samplers of earlier releases, kept for reproducing earlier work.

## Offline (synthetic data)

| Script | What it shows | Extra |
|---|---|---|
| [`6_End_to_end_synthetic.py`](6_End_to_end_synthetic.py) | The whole chain on a synthetic record of a known crust: 35-min windows, gates (the 48 windows with a transient are all refused), band, stacked compliance, covariance from the windows, Vs inversion, and the comparison with the known model (about one minute) | |
| [`4_Vs_inversion.py`](4_Vs_inversion.py) | Bayesian Vs inversion with `compy.inversion.auto` (synthetic without arguments, under a minute on 8 cores) | |
| [`5_Pressure_QC.py`](5_Pressure_QC.py) | Pressure-gauge QC on a generated SDS archive (synthetic without arguments, a few seconds) | `pressure` |
| [`7_Dependence_analysis.py`](7_Dependence_analysis.py) | Dependence analysis of pressure noise on a generated archive of 300 gauges with a known answer: dependence matrix, skill on networks left out at every period, depth limits against wave theory, waves plus a floor (a few seconds) | `pressure` |
| [`synthetic_inversion.py`](synthetic_inversion.py) | *Legacy.* Forward model and 100 steps of the Metropolis sampler on a synthetic curve; a smoke test, not a converged inversion | |
| [`reproducible_inversion.py`](reproducible_inversion.py) | *Legacy.* Four-chain benchmark with saved arrays, checksums and diagnostics; short on purpose, so its chains are reported as not mixed | `diagnostics` |
| [`converged_inversion.py`](converged_inversion.py) | *Legacy.* Converged four-chain run with adaptive steps; plot with `plot_posterior_heatmap.py` | |
| [`deep_crust_inversion.py`](deep_crust_inversion.py) | *Legacy.* Deep-crust test (4200 m water, 3.5–18.5 mHz; about 25 min on two cores); plot with `plot_deep_posterior.py` | |

```bash
MPLBACKEND=Agg python examples/6_End_to_end_synthetic.py --output worked_example
MPLBACKEND=Agg python examples/4_Vs_inversion.py
MPLBACKEND=Agg python examples/reproducible_inversion.py --output synthetic-results
python examples/5_Pressure_QC.py --output qc-example
MPLBACKEND=Agg python examples/7_Dependence_analysis.py --output dependence-example
```

## Real data from the open archive, end to end

| Script | What it shows | Extra |
|---|---|---|
| [`8_Young_ORCA_real_data.py`](8_Young_ORCA_real_data.py) | From FDSN requests to a Vs profile at one station of the open Young ORCA experiment (XE.CC05, 39 days): download (about 2.7 GB), stages A, B, D and C of the pipeline, inversion. About 10 minutes with a fast connection; needs a clone (it runs the pipeline scripts) | `pressure`, `fast` |

```bash
python examples/8_Young_ORCA_real_data.py --output young_orca_example
```

It shows how the software is used and is not a study of the station.

The notebook [`notebooks/ComPy_raw_to_profile.ipynb`](notebooks/ComPy_raw_to_profile.ipynb) goes through the same
run step by step: raw records and metadata, response removal, windows and rejection, tilt removal, coherence,
compliance with its uncertainty, gain calibration, the inversion and the profile. Each step has a figure and a line
that says what to check in it. Five short sections follow: the comparison with published studies, the bias with the
segment length, the effect of settings, the use across an archive and the screening of pressure gauges. The outputs
are stored in the file, so it can be read without running it. To run it, install Jupyter
(`python -m pip install jupyter`) in the environment that holds ComPy and open it from a clone; the download goes to
`examples/notebooks/data/`, which git ignores, and the small tables it loads are in `examples/notebooks/tables/`.

## Real data, in workflow order

| Step | Script | Input | Extra |
|---|---|---|---|
| 0 | [`0_Download_data.py`](0_Download_data.py) | FDSN download, decimation and response removal for one station and interval | |
| 1 | [`1_Transients_EQ.py`](1_Transients_EQ.py) | Periodic-transient (glitch) removal on every channel, outside earthquake spans; unattended, as in pipeline stage B (`--interactive` for TiSKitPy's fitter, vertical only) | |
| 2 | [`2_Rotation.py`](2_Rotation.py) | Hourly tilt rotation, then horizontal-coherent noise removal in ≤ 24 h windows (Aminian et al. 2025, §4.1.1 and §4.1.4); hours beyond TiSKitPy's tilt limit are kept and reported | |
| 3 | [`3_DPG_Calibration.py`](3_DPG_Calibration.py) | Rayleigh-wave DPG gain from an SDS archive, StationXML and a ComCat catalogue | `pressure` |
| 4 | [`4_Vs_inversion.py`](4_Vs_inversion.py) | Vs inversion of a `stacked_compliance` result (`.npz`) | |
| 5 | [`5_Pressure_QC.py`](5_Pressure_QC.py) | QC of every pressure gauge in an SDS archive | `pressure` |

```bash
python examples/0_Download_data.py YV RR52 2012-12-01 2012-12-02 day.mseed
python examples/1_Transients_EQ.py day.mseed day_noglitch.mseed
python examples/2_Rotation.py day_noglitch.mseed day_clean.mseed
python examples/3_DPG_Calibration.py SDS/ stationxml/ YV RR52 events.geojson   # XE: add --tilt none
python examples/4_Vs_inversion.py RR52_compliance_compy.npz \
    --lat -20.4723 --lon 68.1094 --crust1 path/to/crust1.0
```

For a whole network, use the [pipeline](../pipeline/README.md) instead.

## Audit of archived results

| Script | What it shows | Extra |
|---|---|---|
| [`audit_diagnostics.py`](audit_diagnostics.py) | Checks and figures on the stage C/E results stored in `docs/results` (no waveforms needed): recomputed compliances, anomaly ranking, phase and response models, coherence-gate bias; writes the numbers of `docs/audit_2026-11` | |
| [`audit_waveform_diagnostics.py`](audit_waveform_diagnostics.py) | Spectrograms, coherograms and tilt per window for one station, from cleaned (stage B) or physical (stage A) MiniSEED | |

```bash
MPLBACKEND=Agg python examples/audit_diagnostics.py --output audit-example
```
