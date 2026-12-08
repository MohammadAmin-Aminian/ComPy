# SPDX-License-Identifier: GPL-3.0-only
"""Small helpers shared by the spectra, calibration and pilot modules."""

import csv
import os
from pathlib import Path

import numpy as np

# Home of the default exports/ and results/ folders, and the base of relative
# paths in a master table. An installed package must not write next to its
# code, so this is the current directory.
PROJECT_DIRECTORY = Path.cwd()

# Where the commands look for input data when no folder is given. There is no
# built-in folder: every machine keeps its archive somewhere else.
DATA_DIR_VARIABLE = "COMPY_PRESSURE_DATA_DIR"
INVENTORY_DIR_VARIABLE = "COMPY_PRESSURE_INVENTORY_DIR"


def input_folder(value, variable, option):
    """``value``, else the folder named by the environment variable ``variable``.

    Raises ``ValueError`` naming both ways when neither is set; ``option`` is
    the name of the argument that gives ``value``.
    """
    chosen = value or os.environ.get(variable)
    if not chosen:
        raise ValueError(
            f"no folder given: pass {option} or set the environment variable {variable}"
        )
    return Path(chosen).expanduser()


def protected_input_folders():
    """Folders no tool may write into: the input folders of the environment variables and ``exports/``."""
    named = (os.environ.get(v) for v in (DATA_DIR_VARIABLE, INVENTORY_DIR_VARIABLE))
    folders = [Path(v).expanduser() for v in named if v]
    return [*folders, PROJECT_DIRECTORY / "exports"]


def complete_samples(stream, start, sample_rate, npts):
    """Accept one continuous, finite window; never interpolate gaps or pad data."""
    delta = 1 / sample_rate
    for trace in stream:
        if trace.stats.sampling_rate != sample_rate:
            raise ValueError("Waveform sample rate differs from inventory")
        offset = max(
            0, int(np.ceil((start - trace.stats.starttime) * sample_rate - 1e-5))
        )
        actual = trace.stats.starttime + offset * delta
        if actual < start - 1e-6 or actual - start > delta + 1e-6:
            continue
        data = trace.data[offset : offset + npts]
        if len(data) != npts or np.ma.is_masked(data) or not np.isfinite(data).all():
            continue
        if np.ptp(data) == 0:
            continue
        return np.asarray(data, dtype=float), actual
    return None, None


def write_csv(path, rows, *, fieldnames=None):
    """Write dictionaries to a CSV file."""
    if rows or fieldnames:
        with path.open("w", newline="") as stream:
            writer = csv.DictWriter(
                stream,
                fieldnames=list(rows[0]) if rows else fieldnames,
                lineterminator="\n",
            )
            writer.writeheader()
            writer.writerows(rows)
