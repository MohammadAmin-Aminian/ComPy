# SPDX-License-Identifier: GPL-3.0-only
"""Find, check and partly download seafloor pressure records that the archive does not hold yet.

Steps (command ``compy-pressure-acquire``): ``search`` (station lists of every data centre), ``probe`` (is there
really data? short samples only), ``plan`` (which days, how many bytes), ``download`` (day by day, keeping the days
that pass the tests), ``maps`` and ``report``. See docs/ACQUISITION.md.
"""
