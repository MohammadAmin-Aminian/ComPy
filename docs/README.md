# ComPy documentation

## Guides

| Document | Content |
|---|---|
| [User guide](USER_GUIDE.md) | Input conventions, compliance estimators, inversion API, pressure QC, plotting |
| [Pipeline guide](../pipeline/README.md) | Running a whole network: stages A–G, configuration, restarts |
| [Examples](../examples/README.md) | Offline synthetic examples and per-step scripts for real data |

## Method and validation

| Document | Content |
|---|---|
| [Inversion](INVERSION.md) | Parameterization, priors, sampler, forward model and its validation |
| [Alternative inversions](ALTERNATIVE_INVERSIONS.md) | The Moho rule, published Monte Carlo setups, Crawford's minimum-structure inversion |
| [Pressure tools](PRESSURE.md) | `compy_pressure`: QC tests, three calibration methods, noise models |
| [New gauges](ACQUISITION.md) | `compy-pressure-acquire`: search of all data centres, partial download, maps now and after; coastal gauges and wave buoys outside them |
| **[Guide for IPGP](IPGP.md)** | What was done in December 2026, why, station numbers, and the commands to run |
| [Latest PPSDs and maps](ppsd_latest/README.md) | PPSDs of 326 gauges and of the wave buoys turned into pressure, maps of what we have and will have, numbers |
| [Limits per ocean](OCEAN_LIMITS.md) | Depth-dependent pressure limits for the Pacific, the Atlantic, the Gulf of Mexico and Caribbean, the Indian Ocean |
| [Pressure atlas](PRESSURE_ATLAS.md) | `compy-pressure-atlas`: native-rate spectra, screens and global noise models of seafloor pressure gauges |
| [Dependence analysis](PRESSURE_DEPENDENCE.md) | What controls the noise of the gauges: dependence matrix, tests on networks left out, depth limits, wave theory as a model |
| [Compliance band](COMPLIANCE_BAND.md) | Why the band ends at 0.8 f_c (kH = 4): papers, data, effect |
| [Pressure-gauge audit (November 2026)](../pressure/docs/audit_2026-11/REPORT.md) | QC tests and calibrations audited, anomaly scan of the 846-channel table, physical tests, roadmap and decisions |
| [Report of 31 December 2026](reports/seafloor_pressure_2026-12-31.pdf) | Seafloor pressure in short: models, limits, maps, new gauges, sizes, limits against the new data |
| [Validation](VALIDATION.md) | What is checked in this release, and what is not (the 1.2.1 record is in [history](history/VALIDATION_1.2.1.md)) |
| [Reproducible runs](REPRODUCIBLE_RUNS.md) | Run records, array shapes and chain diagnostics |
| [Compliance audit (October 2026)](AUDIT_2026-10.md) | Review of the compliance chain against the literature and the fixes it led to |
| [ComPy 1.3 audit (November 2026)](audit_2026-11/REPORT.md) | Severity-ranked findings, diagnostic figures, ranked anomalies, physical tests, ComPy 1.3 roadmap and decisions |
| [Whole-archive audit (November 2026)](audit_2026-11-data/REPORT.md) | The two audits' open tests run on 287 stations: the DPG response (phase and tide), polarity, measured gate bias, which sensor stepped, ranked anomalies, decisions |

## Results

| Folder | Content |
|---|---|
| [XE, Pacific Array Young ORCA, November 2026](results/xe_young_orca_2026-11/README.md) | Latest run: compliance (13 Nov), gravity- and drilling-constrained Vs (16 Nov), figures and table |
| [XE, Pacific Array Young ORCA, October 2026](results/xe_young_orca_2026-10-29/README.md) | Run of 29 Oct (ComPy 1.2.4-1.2.8): compliance, Vs, serpentinization, PDF report |
| [Whole archive](results/whole_archive_2026-11/archive_vs_map.png) | Map of the inversion of 287 stations in 17 networks |
| [Pressure atlas](results/pressure_atlas_2026-11/global_density.png) | Density of the spectra of 381 gauges and the models by depth and sensor type ([PRESSURE_ATLAS.md](PRESSURE_ATLAS.md)) |
| [YV compliance, RHUM-RUM](results/yv_compliance_2026-10-28/README.md) | Compliance of eight Indian Ocean stations, gains, stability |
| [YV inversion, RHUM-RUM](results/yv_inversion_2026-10-29/README.md) | Vs posteriors, variants and paper-style figures |
| [Synthetic benchmark](benchmark/README.md) | Settings and diagnostics of the CI inversion benchmark |

Each results folder holds the scripts that produced it, its figures and its
tables. Large intermediate files (waveforms, posterior draws) are not
distributed.

## Releases

- [Changelog](../CHANGELOG.md)
- [Third-party material](../THIRD_PARTY_NOTICES.md)
- [Release notes 1.2.5](RELEASE_1_2_5.md)
