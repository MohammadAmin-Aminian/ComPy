# SPDX-License-Identifier: GPL-3.0-only
"""Global seafloor pressure-noise atlas (ComPy 1.3.2).

From an SDS archive and StationXML to station-balanced noise models of seafloor
pressure gauges (DPG, APG, hydrophone), stratified by sensor, depth, distance to
the coast and to the shelf break, basin, latitude and season.

Modules:
    native      one estimator for native-rate spectra, 0.02 s to about 1260 s
    geography   distance to the coastline and to the shelf break (200 m isobath)
    classify    sensor type and brand, basin, depth and distance classes, seasons
    cube        per-channel window screens, histograms and daily band levels
    screens     channel cascade, level gates, P-Z calibration, day and band screens
    models      station-balanced percentiles and Peterson-style line fits
    figures     standard figures
    band_rule   rule W: two limits per channel and window, from the instrument and the window
    pipeline    the whole build from a channel table
    cli         the ``compy-pressure-atlas`` command
    config      every threshold, with the values of the November 2026 atlas

Analysis of the gauges of an atlas (arrays in, numbers out; docs/PRESSURE_ATLAS.md and
docs/PRESSURE_DEPENDENCE.md):
    swell               swell bump; linear wave theory; surface waves plus a floor
    groups              spectrum groups of gauges
    waves               wave climate from a wave hindcast
    dependence          classes, dependence matrix, links between classifications
    network_skill       tests on networks left out; comparison inside networks
    thresholds          limits chosen by the data; small decision trees
    dependence_figures  figures of the dependence analysis
    coverage            windows rejected per network; depth of the gauges against the world's seafloor

Developed on the ComPy pressure archive (975 channels, 35 networks) in November
2026; see docs/PRESSURE_ATLAS.md.
"""
