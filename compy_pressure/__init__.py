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


def __getattr__(name):
    """``compy_pressure.pressure_noise_limits``: imported on first use (keeps ``import compy_pressure`` light)."""
    if name == "pressure_noise_limits":
        from .atlas.depth_limits_formulas import pressure_noise_limits

        return pressure_noise_limits
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
