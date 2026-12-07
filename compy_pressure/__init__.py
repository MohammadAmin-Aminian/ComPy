# SPDX-License-Identifier: GPL-3.0-only
"""compy_pressure: ocean-bottom pressure-gauge QC, calibration and noise models.

Moved from PressureQC 1.3.0 (commit ba735b90af6ec3b9556a60527387679ef4697ae5) by its
integration/export_to_compy.py. This package is the maintained copy.
"""

from importlib.metadata import PackageNotFoundError, version

SOURCE_VERSION = "1.3.0"
SOURCE_COMMIT = "ba735b90af6ec3b9556a60527387679ef4697ae5"

try:
    __version__ = version("seafloor-compy")
except PackageNotFoundError:  # running from a source tree that is not installed
    __version__ = "0+pressureqc1.3.0"
