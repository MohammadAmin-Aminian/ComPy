# Third-party material

ComPy's code is licensed under GPL-3.0-only (see `LICENSE`). The items below come
from other sources, or are not covered by that licence.

## Reference values

* **IDC hydroacoustic noise curves.**
  `compy_pressure/reference_data/brown_hydroacoustic.csv` and
  `brown_hydroacoustic_fullband.csv` are an approximate digitisation of Figure 8
  of Brown, Ceranna, Prior, Mialle and Le Bras, "The IDC seismic,
  hydroacoustic and infrasound global low and high noise models", *Pure and
  Applied Geophysics*, doi:10.1007/s00024-012-0573-6. The figure is
  distributed under CC BY 2.0. These are not official model data.
* **Seafloor pressure bounds.** `pressure_references.json` holds a few values
  read from Figure 2 of Webb, S. C. (1998), "Broadband seismology and noise
  under the ocean", *Reviews of Geophysics*, 36(1), 105-142,
  doi:10.1029/97RG02287. The figure itself is not included.
* **Land noise models.** The NLNM and NHNM coefficients in
  `compy/noise_models.py` are those of Peterson, J. (1993), *Observations and
  modeling of seismic background noise*, U.S. Geological Survey Open-File
  Report 93-322.

## Station metadata

* `pressure/docs/yv_response_confirmation/official_20261021T113504Z/` holds
  StationXML responses of network YV (RHUM-RUM), downloaded on 21 October 2026
  from the RESIF fdsnws-station service. Cite the network by its DOI,
  doi:10.15778/RESIF.YV2011; the data centre's terms of use apply.

## Logos

The logos below are **not** covered by GPL-3.0. They belong to their owners and
are shown only to acknowledge support:

* `docs/images/H2020_acknowledgment.png` (European Union, Horizon 2020);
* `docs/images/IPGP_UPC.png` (Institut de physique du globe de Paris and
  Université Paris Cité).

`docs/images/ComPy.png`, the ComPy logo, was added to the repository by the
author in June 2024; the tool or source used to draw it is not recorded.
