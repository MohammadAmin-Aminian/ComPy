# PressureQC's project folder

Moved from PressureQC 1.3.0. This folder is laid out like PressureQC's checkout,
and the code it holds is ComPy's `compy_pressure` package (`../compy_pressure/`):

- [`docs/`](docs/): methods, validation notes, reviews, policies and the data
  behind them; the results report is [`docs/REPORT.md`](docs/REPORT.md).
- [`scripts/`](scripts/): the run and review scripts of the campaign.
- [`tests/`](tests/): the package's tests, run by ComPy's `pytest`.

The dated reports of the campaign (PDFs, figures and scored tables, 136 MB)
are not distributed with ComPy.
The ComPy user guide is [`docs/PRESSURE.md`](../docs/PRESSURE.md).

Run the scripts from this folder with both ComPy and it on the path:
`cd pressure && PYTHONPATH=..:. python scripts/plot_network_median_ppsd.py --help`.
The shell scripts expect the conda environment named in each file.

The documents are PressureQC's, unchanged apart from their links. Where they
name a command, use the installed one: `compy-pressure` or
`compy-pressure-<tool>` (the list is under `[project.scripts]` in
[`../pyproject.toml`](../pyproject.toml)).

PressureQC's README and changelog are here as
[`HISTORY_README.md`](HISTORY_README.md) and
[`HISTORY_CHANGELOG.md`](HISTORY_CHANGELOG.md).
