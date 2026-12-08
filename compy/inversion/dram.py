# SPDX-License-Identifier: GPL-3.0-only
"""Bayesian shear-velocity inversion of normalized seafloor compliance.

The workflow has four parts, each usable on its own:

1. ``ComplianceData`` holds measured normalized compliance and a full data
   covariance. Its terms are the random (Bendat & Piersol) error, the
   month-to-month scatter of the estimate, a pressure-gain error common to
   all frequencies (Aminian et al. 2025, section 4.1.5), and a relative floor
   for forward-model error.
2. ``CrustalModel`` is the parameterization of Zha & Webb (2016, section 3.1).
   A sediment layer of variable thickness has a prescribed Vs(z) profile.
   Below it, crustal layers 100 m thick double in thickness down to a Moho
   depth taken from CRUST1.0 (``crust1_column``). A mantle half-space closes
   the model. Vp and density follow Vs.
3. ``sample`` runs independent chains of a delayed-rejection adaptive
   Metropolis sampler (DRAM; Haario et al. 2001, 2006). The smoothing weight
   of the crustal roughness prior is itself sampled (hierarchical Bayes;
   Malinverno & Briggs 2004). Adaptation stops at the end of burn-in, so the
   retained draws come from a fixed Metropolis kernel.
4. ``Posterior`` provides Vs-depth quantiles, convergence diagnostics
   (Vehtari et al. 2021) and the data fit. Comparing a posterior with a
   prior-only run (``prior_only=True``) shows which depths the data resolve.
5. ``serpentinization`` converts Vs draws into the degree of
   serpentinization of a peridotite crust (Miller & Christensen 1997), the
   interpretation of Aminian et al. (2025, Fig. 10c), with its uncertainty.

The forward model is the minor-vector P-SV propagator of ``compy.inversion.propagator.raydep``
(Crawford et al. 1991), evaluated at the seafloor only. Numba compiles it
when installed; otherwise the same code runs as plain Python.

All quantities are SI: m, m/s, kg/m**3, Pa, Hz.
"""

from __future__ import annotations

import json
import math
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np

from compy.numerics import (
    FREE_AIR_GRADIENT,
    GRAVITATIONAL_CONSTANT,
    GRAVITY,
    integer,
    positive,
    wavenumber,
)

try:
    from numba import njit

    _jit = njit(cache=True)
except ImportError:  # Numba is optional; the kernel is plain Python.

    def _jit(function):
        return function


# --------------------------------------------------------------------------
# Forward model
# --------------------------------------------------------------------------
@_jit
def _cos_sin(wd, h):
    """Layer propagator terms of ``compy.inversion.propagator.argdtray``."""
    hh = math.sqrt(abs(h))
    th = wd * hh
    if th >= 1.5e-14:
        if h <= 0.0:  # propagating wave
            return math.cos(th), -math.sin(th) / hh
        if th > 700.0:
            return math.inf, -math.inf
        e = math.exp(th)  # evanescent wave
        return 0.5 * (e + 1.0 / e), -0.5 * (e - 1.0 / e) / hh
    return 1.0, -wd


# The minor vector grows by exp(theta_a + theta_b) in a layer where both waves are
# evanescent, and overflowed for a stack many decay lengths thick (shallow
# water). Above _SCALED_ABOVE the layer terms are divided by that exponential,
# and the vector is multiplied by _SHRINK (a power of two, so the ratio y3/y5 is
# unchanged to the last bit) whenever it exceeds _SHRINK_ABOVE.
_SCALED_ABOVE = 400.0
_SHRINK_ABOVE = 1e20
_SHRINK = 2.0**-100


@_jit
def _cos_sin_scaled(wd, h):
    """``_cos_sin`` divided by exp(theta) for an evanescent wave, and theta."""
    hh = math.sqrt(abs(h))
    th = wd * hh
    if h > 0.0 and th >= 1.5e-14:
        e2 = math.exp(-2.0 * th)
        return 0.5 * (1.0 + e2), -0.5 * (1.0 - e2) / hh, th
    c, s = _cos_sin(wd, h)
    return c, s, 0.0


@_jit
def _eta_kernel(k, omega, thick, rho, vp, vs):
    """Normalized compliance -k v / (omega sigma_zz) at the top of the stack.

    The upward pass of ``compy.inversion.propagator.raydep``. With the surface vector
    (0, -1/y3, 0, 0), the downward pass gives v = 1, sigma_zx = 0 and
    sigma_zz = y5 / y3 at the seafloor, so no downward pass is needed. The
    minor vector is rescaled on the way up (only its ratio y3/y5 is used), so
    the result stays finite for a stack of any thickness.
    """
    out = np.empty(k.shape[0])
    b = thick.shape[0] - 1
    for j in range(k.shape[0]):
        om = omega[j]
        p = k[j] / om
        psq = p * p
        ra = psq - 1.0 / (vp[b] * vp[b])
        rb = psq - 1.0 / (vs[b] * vs[b])
        if ra <= 0.0 or rb <= 0.0:  # half-space not evanescent
            out[j] = np.nan
            continue
        row, sow = math.sqrt(ra), math.sqrt(rb)
        r2 = 2.0 * rho[b] * vs[b] * vs[b] * p
        y1 = (row * sow - psq) / rho[b]
        y2 = r2 * y1 + p
        y3 = row
        y4 = -sow
        y5 = rho[b] - r2 * (p + y2)
        for i in range(b - 1, -1, -1):
            big = max(abs(y1), abs(y2), abs(y3), abs(y4), abs(y5))
            while _SHRINK_ABOVE < big < math.inf:
                y1 *= _SHRINK
                y2 *= _SHRINK
                y3 *= _SHRINK
                y4 *= _SHRINK
                y5 *= _SHRINK
                big *= _SHRINK
            wd = om * thick[i]
            ha = psq - 1.0 / (vp[i] * vp[i])
            hb = psq - 1.0 / (vs[i] * vs[i])
            growth = 0.0
            if ha > 0.0:
                growth += wd * math.sqrt(ha)
            if hb > 0.0:
                growth += wd * math.sqrt(hb)
            if growth > _SCALED_ABOVE:
                # every term below then carries the factor exp(-growth)
                ca, sa, tha = _cos_sin_scaled(wd, ha)
                cb, sb, thb = _cos_sin_scaled(wd, hb)
                unit = math.exp(-(tha + thb))
            else:
                ca, sa = _cos_sin(wd, ha)
                cb, sb = _cos_sin(wd, hb)
                unit = 1.0
            hbs = hb * sb
            has = ha * sa
            r1 = 1.0 / rho[i]
            r2 = 2.0 * rho[i] * vs[i] * vs[i] * p
            b1 = r2 * y1 - y2
            g3 = (y5 + r2 * (y2 - b1)) * r1
            g1 = b1 + p * g3
            g2 = rho[i] * y1 - p * (g1 + b1)
            e1 = cb * g2 - hbs * y3
            e2 = -sb * g2 + cb * y3
            e3 = cb * y4 + hbs * g3
            e4 = sb * y4 + cb * g3
            y3 = ca * e2 - has * e4
            y4 = sa * e1 + ca * e3
            g3 = ca * e4 - sa * e2
            g1 *= unit  # the only term without a layer exponential
            b1 = g1 - p * g3
            y1 = (ca * e1 + has * e3 + p * (g1 + b1)) * r1
            y2 = r2 * y1 - b1
            y5 = rho[i] * g3 - r2 * (y2 - b1)
        out[j] = -k[j] * y3 / (om * y5)
    return out


class Forward:
    """Normalized compliance of layered models at fixed depth and frequencies.

    Args:
        depth (float): Water depth [m].
        freqs (array): Positive frequencies [Hz].

    Calling the instance with a model ``[thickness, rho, vp, vs]`` (last row
    the half-space, its thickness ignored) returns compliance [1/Pa], or
    raises ``ValueError`` if the propagator is not finite and positive.
    """

    def __init__(self, depth, freqs):
        self.depth = positive(depth, "water depth")
        self.freqs = np.asarray(freqs, float)
        if self.freqs.ndim != 1 or not self.freqs.size or np.any(~(self.freqs > 0)):
            raise ValueError("frequencies must be a nonempty vector of positive values")
        self.omega = 2 * np.pi * self.freqs
        self.k = np.asarray(wavenumber(self.omega, self.depth), float)

    def __call__(self, model):
        m = np.ascontiguousarray(model, dtype=float)
        if m.ndim != 2 or m.shape[1] != 4 or len(m) < 1:
            raise ValueError("model must have columns [thickness, rho, vp, vs]")
        eta = _eta_kernel(self.k, self.omega, m[:, 0].copy(), m[:, 1].copy(),
                          m[:, 2].copy(), m[:, 3].copy())  # fmt: skip
        if not np.all(np.isfinite(eta)) or np.any(eta <= 0):
            raise ValueError(
                "model is outside the finite real-valued propagator domain"
            )
        return eta


def forward(depth, freqs, model):
    """Normalized compliance [1/Pa] of ``model`` (see ``Forward``)."""
    return Forward(depth, freqs)(model)


def attraction_compliance(freqs, depth):
    """Part of gravity-corrected compliance that does not scale with gain.

    ``compy.compliance.gravity_corrected_compliance`` adds the wave
    attraction k (a_w/p) / (omega**2 + FREE_AIR_GRADIENT), which does not
    depend on the pressure calibration. A relative gain error d therefore
    changes compliance by -d (eta - this term).
    """
    f = np.asarray(freqs, float)
    k = wavenumber(2 * np.pi * f, depth)
    kh = k * depth
    pa = 2 * np.pi * (GRAVITATIONAL_CONSTANT / GRAVITY) * (1 + np.exp(-2 * kh)) / 2
    return k * pa / ((2 * np.pi * f) ** 2 + FREE_AIR_GRADIENT)


def slice_model(model, dz, max_depth):
    """Split a layered model into slices of at most ``dz`` down to ``max_depth``.

    Slice edges include every interface above ``max_depth``. The model is cut
    at ``max_depth`` and its half-space is put below, so the sliced model is
    the same Earth only if ``max_depth`` lies at or below the last interface;
    a layer reaching deeper is replaced by the half-space there.
    Returns the sliced model and slice mid-depths [m].
    """
    model = np.asarray(model, float)
    tops = np.concatenate([[0.0], np.cumsum(model[:-1, 0])])
    grid = np.arange(0.0, max_depth, dz)
    edges = np.unique(np.concatenate([grid, tops[tops < max_depth], [max_depth]]))
    edges = edges[np.concatenate([[True], np.diff(edges) > 1e-6])]  # no sliver slices
    mid = 0.5 * (edges[:-1] + edges[1:])
    rows = model[np.searchsorted(tops, mid, side="right") - 1].copy()
    rows[:, 0] = np.diff(edges)
    return np.vstack([rows, model[-1]]), mid


def vs_kernels(depth, freqs, model, *, dz=50.0, max_depth=20000.0, rel=0.01):
    """Sensitivity d ln(eta) / d ln(Vs) per km of depth, at constant Vp/Vs.

    Each slice of ``slice_model`` is perturbed by ``rel`` in Vs and Vp
    together with density fixed, close to the coupling of ``CrustalModel``
    (whose density also follows Vp, a minor effect on compliance). Sums of
    ``K * dz / 1000`` over depth approximate the response to a uniform
    relative change. The kernels are those of the model cut at ``max_depth``
    (see ``slice_model``): give a ``max_depth`` below the last interface to
    keep a deep Moho. Returns ``(z_mid, K)`` with K shaped (len(freqs), slices).
    """
    fine, mid = slice_model(model, dz, max_depth)
    fwd = Forward(depth, freqs)
    base = np.log(fwd(fine))
    kernels = np.empty((len(base), len(mid)))
    for j in range(len(mid)):
        trial = fine.copy()
        trial[j, 2:4] *= 1 + rel
        kernels[:, j] = (np.log(fwd(trial)) - base) / (rel * fine[j, 0] / 1000.0)
    return mid, kernels


def sensitivity_depth(z, kernel, fraction=0.9):
    """Depth above which ``fraction`` of the integrated |kernel| lies."""
    w = np.abs(kernel) * np.gradient(z)
    c = np.cumsum(w) / w.sum()
    return float(np.interp(fraction, c, z))


# --------------------------------------------------------------------------
# Rock-physics relations
# --------------------------------------------------------------------------
def hamilton_vs(z):
    """Vs [m/s] of terrigenous silt-clay at depth ``z`` [m] below the seafloor.

    Hamilton (1976, 1979): 116 + 4.65 z (0-36 m), 237 + 1.28 z (36-120 m),
    322 + 0.58 z (120-650 m). The last segment is extended below 650 m, as by
    Zha & Webb (2016, Figure 8).
    """
    z = np.asarray(z, float)
    return np.where(
        z < 36, 116 + 4.65 * z, np.where(z < 120, 237 + 1.28 * z, 322 + 0.58 * z)
    )


def ruan_vs(z):
    """Vs [m/s] of marine sediment at depth ``z`` [m] below the seafloor (Ruan et al. 2014).

    Their eq. 5 with the inverted parameters of their Table 2 (Juan de Fuca
    plate): Vs = (a h**2 + b h + c v0) / (h + c) km/s with h in km, a = 0.02,
    b = 1.27, c = 0.48 and v0 = 0.1 km/s. Zha & Webb (2016) fix the sediment
    Vs to this profile. It is 15-36 % slower than ``hamilton_vs`` in the top
    100 m and up to 15 % faster between 300 and 1000 m (slower again below),
    inside the prior of the sediment Vs scale. An alternative for
    ``SeafloorModel(sediment_vs=ruan_vs)``; the default stays ``hamilton_vs``.
    """
    h = np.asarray(z, float) / 1000.0
    return 1000.0 * (0.02 * h**2 + 1.27 * h + 0.48 * 0.1) / (h + 0.48)


def hamilton_vp(z):
    """Vp [m/s] of terrigenous sediment at depth ``z`` [m] (Hamilton 1979).

    Vp = 1.511 + 1.304 D - 0.741 D**2 + 0.257 D**3 km/s with D in km.
    """
    d = np.asarray(z, float) / 1000.0
    return 1000.0 * (1.511 + 1.304 * d - 0.741 * d**2 + 0.257 * d**3)


def brocher_vp(vs):
    """Vp [m/s] from Vs [m/s] (Brocher 2005, eq. 9; Vs up to 4.5 km/s)."""
    km = np.asarray(vs, float) / 1000.0
    return 1000.0 * (
        0.9409 + 2.0947 * km - 0.8206 * km**2 + 0.2683 * km**3 - 0.0251 * km**4
    )


def christensen_shaw_density(vp):
    """Density [kg/m**3] from Vp [m/s]: 1.85 + 0.165 Vp (g/cc, km/s).

    Christensen & Shaw (1970) for basalts, as used by Zha & Webb (2016).
    """
    return 1850.0 + 0.165 * np.asarray(vp, float)


# --------------------------------------------------------------------------
# CRUST1.0
# --------------------------------------------------------------------------
CRUST1_LAYERS = ("water", "ice", "upper_sediments", "middle_sediments", "lower_sediments",
                 "upper_crust", "middle_crust", "lower_crust", "mantle")  # fmt: skip


def crust1_column(lat, lon, directory):
    """CRUST1.0 column of the 1x1 degree cell containing (lat, lon).

    Args:
        lat, lon (float): Degrees; longitude in [-180, 360).
        directory (path): Folder with ``crust1.bnds``, ``crust1.vp``,
            ``crust1.vs`` and ``crust1.rho`` (Laske et al. 2013,
            https://igppweb.ucsd.edu/~gabi/crust1.html).

    Returns:
        dict: ``cell`` centre, ``water_depth`` [m], ``layers`` (name,
        thickness [m], vp, vs [m/s], rho [kg/m**3]) below the water for
        layers of nonzero thickness, the ``mantle`` properties, and
        ``moho_depth`` and ``sediment_thickness`` below the seafloor [m].
    """
    directory = Path(directory)
    lon = (float(lon) + 180.0) % 360.0 - 180.0
    row = min(max(int(math.floor(90.0 - float(lat))), 0), 179) * 360
    row += min(max(int(math.floor(lon + 180.0)), 0), 359)
    values = {}
    for key in ("bnds", "vp", "vs", "rho"):
        with open(directory / f"crust1.{key}") as handle:
            for i, line in enumerate(handle):
                if i == row:
                    values[key] = np.array(line.split(), float)
                    break
    thickness = -np.diff(values["bnds"]) * 1000.0
    layers = [
        (CRUST1_LAYERS[i], float(thickness[i]), 1000 * values["vp"][i],
         1000 * values["vs"][i], 1000 * values["rho"][i])
        for i in range(2, 8) if thickness[i] > 0
    ]  # fmt: skip
    return dict(
        cell=(89.5 - row // 360, -179.5 + row % 360),
        water_depth=float(thickness[0]),
        layers=layers,
        mantle=(
            1000 * values["vp"][8],
            1000 * values["vs"][8],
            1000 * values["rho"][8],
        ),
        moho_depth=float(sum(layer[1] for layer in layers)),
        sediment_thickness=float(
            sum(t for name, t, *_ in layers if "sediment" in name)
        ),
    )


def crust1_model(column):
    """Layered ``[thickness, rho, vp, vs]`` model of a ``crust1_column``."""
    rows = [[t, rho, vp, vs] for _, t, vp, vs, rho in column["layers"]]
    vp, vs, rho = column["mantle"]
    return np.array(rows + [[0.0, rho, vp, vs]])


def _interval_mean(thickness, values, below, a, b):
    """Thickness-weighted mean over depths [a, b] of a layered profile.

    ``thickness`` and ``values`` describe the layers from the top (depth 0);
    ``below`` is the value under the last layer.
    """
    edges = np.concatenate([[0.0], np.cumsum(thickness), [np.inf]])
    vals = np.append(values, below)
    if b <= a:
        return float(vals[np.searchsorted(edges, a, side="right") - 1])
    lo = np.clip(edges[:-1], a, b)
    hi = np.clip(edges[1:], a, b)
    return float(np.sum((hi - lo) * vals) / (b - a))


def crust1_start(model, column):
    """Parameter vector of ``model`` that represents a CRUST1.0 column.

    This is the starting model at the station: the CRUST1.0 sediment
    thickness, each crustal layer's thickness-weighted CRUST1.0 Vs over its
    depth interval, the CRUST1.0 mantle Vs and, when Vp/Vs is free, the
    thickness-weighted Vp/Vs of the CRUST1.0 crystalline crust. A sediment
    Vs scale starts at 1 and a Moho shift at 0. Values are clipped to the
    prior bounds of ``model``.

    Args:
        model (CrustalModel): Parameterization to fill.
        column (dict): ``crust1_column`` at the station.

    Returns:
        ndarray: One value per ``model.names``.
    """
    lo, hi = model.bounds[:, 0], model.bounds[:, 1]
    theta = np.clip(np.mean(model.bounds, axis=1), lo, hi)
    defaults = dict(
        sediment_thickness=column["sediment_thickness"],
        sediment_vs_scale=1.0,
        moho_shift=0.0,
        vs_mantle=column["mantle"][1],
    )
    for name, value in defaults.items():
        if name in model._index:
            theta[model._index[name]] = value
    theta = np.clip(theta, lo, hi)
    layers = column["layers"]
    thick = np.array([layer[1] for layer in layers], float)
    vs = np.array([layer[3] for layer in layers], float)
    h, bottoms = model.interfaces(theta)
    edges = np.append(h, bottoms)
    i = model._index["vs_crust_1"]
    for k in range(model.n_crust):
        theta[i + k] = _interval_mean(
            thick, vs, column["mantle"][1], edges[k], edges[k + 1]
        )
    if "vp_vs" in model._index:
        rock = [
            layer for layer in layers if "sediment" not in layer[0] and layer[3] > 0
        ]
        if rock:
            w = np.array([layer[1] for layer in rock])
            ratio = np.array([layer[2] / layer[3] for layer in rock])
            theta[model._index["vp_vs"]] = float(np.sum(w * ratio) / np.sum(w))
    theta = np.clip(theta, lo, hi)
    if model.require_moho_jump:
        # CRUST1.0 can have a lower crust faster than its mantle, or a mantle below the prior.
        i_last = model._index["vs_crust_1"] + model.n_crust - 1
        i_mantle = model._index["vs_mantle"]
        if theta[i_mantle] <= theta[i_last]:
            theta[i_mantle] = min(theta[i_last] + 50.0, hi[i_mantle])
            theta[i_last] = min(theta[i_last], theta[i_mantle] - 50.0)
    return theta


def dispersed_starts(target, start, n_chains, rng, spread=0.1, max_tries=10000):
    """Chain starts around ``start``: the first exactly, the others dispersed.

    Chains 2..n start at ``start`` plus Gaussian noise of standard deviation
    ``spread`` times each parameter's prior width, kept inside the prior and
    redrawn until valid. ``spread=0`` starts every chain at ``start``.
    Dispersed starts keep R-hat able to detect chains that have not mixed.
    """
    start = np.asarray(start, float)
    if target(start) is None:
        raise ValueError(
            "the starting model is outside the prior or has Vp/Vs < sqrt(2)"
        )
    width = target.bounds[:, 1] - target.bounds[:, 0]
    starts = [start]
    while len(starts) < n_chains:
        for _ in range(max_tries):
            theta = start + spread * width * rng.standard_normal(len(start))
            theta = np.clip(theta, target.bounds[:, 0], target.bounds[:, 1])
            if target(theta) is not None:
                starts.append(theta)
                break
        else:
            raise ValueError("no valid dispersed start; reduce spread")
    return starts


# --------------------------------------------------------------------------
# Data and covariance
# --------------------------------------------------------------------------
@dataclass
class ComplianceData:
    """Measured normalized compliance with its full covariance.

    Build instances with ``ComplianceData.build`` or ``from_npz``.

    Attributes:
        freqs (array): Frequencies [Hz].
        eta (array): Normalized compliance [1/Pa].
        depth (float): Water depth [m].
        covariance (array): Data covariance [1/Pa**2].
        components (dict): The named terms that sum to ``covariance``.
        station (str): Label.
    """

    freqs: np.ndarray
    eta: np.ndarray
    depth: float
    covariance: np.ndarray
    components: dict = field(default_factory=dict)
    station: str = ""
    groups: np.ndarray | None = None
    group_names: tuple = ()

    def __post_init__(self):
        self.freqs = np.asarray(self.freqs, float)
        self.eta = np.asarray(self.eta, float)
        self.covariance = np.asarray(self.covariance, float)
        n = len(self.eta)
        if self.freqs.shape != (n,) or n == 0 or np.any(~(self.freqs > 0)):
            raise ValueError(
                "freqs and eta must be equal-length vectors of positive frequencies"
            )
        if np.any(~np.isfinite(self.eta)) or np.any(self.eta <= 0):
            raise ValueError("eta must be finite and positive")
        if self.covariance.shape != (n, n) or not np.allclose(
            self.covariance, self.covariance.T
        ):
            raise ValueError("covariance must be a symmetric N x N matrix")
        positive(self.depth, "water depth")
        try:
            chol = np.linalg.cholesky(self.covariance)
        except np.linalg.LinAlgError as exc:
            raise ValueError("covariance must be positive definite") from exc
        self._whitener = np.linalg.inv(chol)
        if self.groups is None:
            self.groups = np.zeros(n, int)
            self.group_names = self.group_names or (self.station or "data",)
        self.groups = np.asarray(self.groups, int)
        if self.groups.shape != (n,) or len(self.group_names) != self.groups.max() + 1:
            raise ValueError(
                "groups must label every frequency with an index into group_names"
            )

    @classmethod
    def join(cls, parts, names, station=""):
        """Several estimates of one station (e.g. epochs with different gains).

        Frequencies and compliance are concatenated, the covariance is block
        diagonal (the parts are independent), and ``groups`` records the part
        of every frequency so that each part can have its own gain factor.
        """
        if len(parts) != len(names) or not parts:
            raise ValueError("give one name per part")
        if len({float(p.depth) for p in parts}) != 1:
            raise ValueError("parts must share the water depth")
        from scipy.linalg import block_diag

        keys = sorted({k for p in parts for k in p.components})
        components = {k: block_diag(*[p.components.get(k, np.zeros_like(p.covariance)) for p in parts])
                      for k in keys}  # fmt: skip
        return cls(np.concatenate([p.freqs for p in parts]), np.concatenate([p.eta for p in parts]),
                   parts[0].depth, block_diag(*[p.covariance for p in parts]), components,
                   station or parts[0].station,
                   np.concatenate([np.full(len(p.eta), i) for i, p in enumerate(parts)]),
                   tuple(names))  # fmt: skip

    @classmethod
    def build(cls, freqs, eta, depth, *, random=None, subsets=None, shrinkage=0.5,
              gain_rel=0.05, gain_vector=None, floor_rel=0.01, station="",
              random_cov=None, tilt_rel=0.0, smooth_rel=0.0, smooth_length=0.5):  # fmt: skip
        """Assemble the covariance from its physical sources.

        Args:
            freqs, eta, depth: As in the class.
            random (array): Random error per frequency [1/Pa], e.g. the
                Bendat & Piersol error of the stacked estimate.
            subsets (array): Estimates from independent subsets of the
                record, shape (n_subsets, n_freqs), e.g. monthly stacks. Their
                covariance divided by n_subsets is the error of the full
                stack under non-stationary conditions; it is shrunk towards
                its diagonal by ``shrinkage`` because few subsets are
                available.
            gain_rel (float): Relative standard error of the pressure gain,
                0.05 in Aminian et al. (2025, Table 1). It is fully correlated
                across frequency.
            gain_vector (array): Change of compliance per unit relative gain
                change; defaults to eta minus ``attraction_compliance``.
            floor_rel (float): Independent relative error per frequency for
                what the 1-D forward model and the estimator neglect.
            station (str): Label.
            random_cov (array): Full covariance [1/Pa**2] of the stacked
                estimate, e.g. ``compy.inversion.errors.bootstrap_covariance``;
                it carries the correlation between neighbouring bins. Use it
                instead of ``random`` and ``subsets``.
            tilt_rel (float): Standard deviation of an error that is linear in
                log frequency across the band, as a fraction of eta at one
                band edge relative to the other (a slope error of the curve,
                e.g. from the low-frequency response of the pressure gauge).
            smooth_rel (float): Standard deviation, as a fraction of eta, of an
                error that varies smoothly with frequency (what a 1-D elastic
                model and the estimator neglect).
            smooth_length (float): Correlation length of that error in
                ln(frequency); 0.5 is about 0.7 octave.
        """
        freqs, eta = np.asarray(freqs, float), np.asarray(eta, float)
        n = len(eta)
        terms = {}
        if random is not None:
            terms["random"] = np.diag(
                np.broadcast_to(np.asarray(random, float), (n,)) ** 2
            )
        if subsets is not None:
            s = np.atleast_2d(np.asarray(subsets, float))
            if s.shape[1] != n or s.shape[0] < 3:
                raise ValueError("subsets must have shape (n_subsets >= 3, n_freqs)")
            if not 0 <= shrinkage <= 1:
                raise ValueError("shrinkage must lie in [0, 1]")
            c = np.cov(s, rowvar=False) / s.shape[0]
            terms["subsets"] = (1 - shrinkage) * c + shrinkage * np.diag(np.diag(c))
        if gain_rel:
            v = (
                eta - attraction_compliance(freqs, depth)
                if gain_vector is None
                else gain_vector
            )
            v = np.asarray(v, float)
            terms["gain"] = gain_rel**2 * np.outer(v, v)
        if floor_rel:
            terms["floor"] = np.diag((floor_rel * eta) ** 2)
        if random_cov is not None:
            c = np.asarray(random_cov, float)
            if c.shape != (n, n):
                raise ValueError("random_cov must be an N x N matrix")
            terms["random"] = terms.get("random", 0) + 0.5 * (c + c.T)
        x = np.log(freqs)
        if tilt_rel and n > 1:
            ramp = (x - 0.5 * (x[0] + x[-1])) / (x[-1] - x[0])  # -0.5 ... 0.5
            v = eta * ramp
            terms["tilt"] = tilt_rel**2 * np.outer(v, v)
        if smooth_rel:
            positive(smooth_length, "smooth_length")
            kern = np.exp(-0.5 * ((x[:, None] - x[None, :]) / smooth_length) ** 2)
            terms["smooth"] = smooth_rel**2 * np.outer(eta, eta) * kern
        if not terms:
            raise ValueError("at least one covariance term is required")
        return cls(freqs, eta, depth, sum(terms.values()), terms, station)

    @classmethod
    def from_result(cls, result, *, band=None, subsets=None, **kwargs):
        """Build from a ``compy.compliance.ComplianceResult`` (or any object with
        ``freqs``, ``compliance``, ``uncertainty``, ``band`` and ``depth``).

        Frequencies outside ``band`` (default: the result's band) are dropped;
        ``subsets`` must already be restricted to that band. Monthly subsets
        come from ``stacked_compliance`` run on the windows of each month.
        Other keywords go to ``build``.
        """
        get = (
            result.__getitem__
            if isinstance(result, dict)
            else lambda k: getattr(result, k)
        )
        freqs = np.asarray(get("freqs"), float)
        lo, hi = get("band") if band is None else band
        keep = (freqs >= lo - 1e-12) & (freqs <= hi + 1e-12)
        return cls.build(freqs[keep], np.asarray(get("compliance"))[keep], float(get("depth")),
                         random=np.asarray(get("uncertainty"))[keep], subsets=subsets, **kwargs)  # fmt: skip

    @classmethod
    def from_npz(cls, path, *, band=None, subsets=None, **kwargs):
        """Load a ComPy 1.2.2 compliance file (``stacked_compliance`` output).

        Uses the keys ``freqs``, ``compliance``, ``uncertainty``, ``band``
        and ``depth``. Frequencies outside ``band`` (default: the stored band)
        are dropped; ``subsets`` must already be restricted to that band.
        Other keywords go to ``build``.
        """
        with np.load(path) as d:
            return cls.from_result(
                {k: d[k] for k in d.files}, band=band, subsets=subsets, **kwargs
            )

    @property
    def sigma(self):
        """Marginal standard deviation per frequency [1/Pa]."""
        return np.sqrt(np.diag(self.covariance))

    def chi2(self, prediction):
        """Generalized chi-square of a prediction (Mahalanobis distance**2)."""
        r = self._whitener @ (self.eta - np.asarray(prediction, float))
        return float(r @ r)


# --------------------------------------------------------------------------
# Parameterization
# --------------------------------------------------------------------------
@dataclass
class CrustalModel:
    """Sediment, doubling crustal layers and a mantle half-space.

    The free parameters, in order, are the sediment thickness (if
    ``sediment_max`` > 0), a sediment Vs scale (if its bounds differ), one Vs
    per crustal layer, the mantle Vs and a Moho shift (if its bounds differ).

    Attributes:
        moho_depth (float): Moho depth below the seafloor [m], e.g.
            ``crust1_column(...)["moho_depth"]``.
        first_layer (float): Thickness of the top crustal layer [m].
        growth (float): Ratio between successive crustal layers.
        min_last (float): Smallest thickness left for the deepest crustal
            layer, which absorbs sediment and Moho changes [m].
        sediment_max (float): Upper bound of the sediment thickness [m];
            0 removes the sediment.
        sediment_scale (tuple): Bounds on a multiplier of the sediment
            profile; (1, 1) fixes the profile, as in Zha & Webb (2016).
        sediment_vs, sediment_vp (callable): Profiles of depth below the
            seafloor [m -> m/s]; Hamilton (1976, 1979) by default.
        sediment_density (float): Constant sediment density [kg/m**3].
        sediment_sublayers (int): Equal sublayers representing the sediment.
        vs_crust, vs_mantle (tuple): Uniform Vs bounds [m/s].
        moho_shift (tuple): Bounds on a Moho depth change [m]; (-1000, 1000)
            reproduces the freedom allowed by Aminian et al. (2025).
        vp_vs (float or None): Crust and mantle Vp/Vs; None uses
            ``brocher_vp``. Density follows ``christensen_shaw_density``.
        vp_vs_range (tuple or None): Bounds of a free crustal Vp/Vs, sampled
            as one parameter for all crustal layers (the mantle keeps
            ``vp_vs``, or 1.85 if ``vp_vs`` is None). Lets the data weigh
            Poisson's ratio, e.g. high Vp/Vs of serpentinized peridotite.
        reference (array or None): Layered model whose Vp and density, at
            each crustal layer's mid-depth and in the half-space, replace the
            ``vp_vs`` relation: the fixed-Vp choice of Crawford et al. (1991)
            and Aminian et al. (2025, with CRUST1.0). Models with Vp/Vs below
            sqrt(2) (negative Poisson ratio) are then outside the prior.
        require_moho_jump (bool): Reject models whose mantle Vs is not above the
            Vs of every layer above it, sediment included (``breaks_order``): the
            positive velocity jump at the Moho used as a hard prior by Shen et
            al. (2013). Off by default so that published scripts repeat;
            ``pipeline/e_invert.py`` turns it on.
        roughness_order (int): Order of the Vs differences between crustal
            layers penalized by the smoothing prior.
        sigma_rough (tuple): Bounds [m/s] of the roughness scale; the
            smoothing weight alpha = 1/sigma**2 has a Jeffreys prior there.
    """

    moho_depth: float
    first_layer: float = 100.0
    growth: float = 2.0
    min_last: float = 500.0
    sediment_max: float = 1000.0
    sediment_scale: tuple = (1.0, 1.0)
    sediment_vs: object = hamilton_vs
    sediment_vp: object = hamilton_vp
    sediment_density: float = 2000.0
    sediment_sublayers: int = 8
    vs_crust: tuple = (500.0, 4700.0)
    vs_mantle: tuple = (3800.0, 4700.0)
    moho_shift: tuple = (0.0, 0.0)
    vp_vs: float | None = 1.85
    roughness_order: int = 2
    sigma_rough: tuple = (20.0, 3000.0)
    vp_vs_range: tuple | None = None
    reference: np.ndarray | None = None
    require_moho_jump: bool = False

    def __post_init__(self):
        positive(self.moho_depth, "moho_depth")
        positive(self.first_layer, "first_layer")
        integer(self.sediment_sublayers, "sediment_sublayers")
        if self.growth < 1 or self.sediment_max < 0:
            raise ValueError("growth must be >= 1 and sediment_max >= 0")
        for name in (
            "sediment_scale",
            "vs_crust",
            "vs_mantle",
            "moho_shift",
            "sigma_rough",
        ):
            lo, hi = getattr(self, name)
            if not lo <= hi:
                raise ValueError(f"{name} must be (lower, upper)")
        shallowest = (
            self.moho_depth + self.moho_shift[0] - self.sediment_max - self.min_last
        )
        fixed, edge = [], 0.0
        while edge + self.first_layer * self.growth ** len(fixed) <= shallowest:
            fixed.append(self.first_layer * self.growth ** len(fixed))
            edge += fixed[-1]
        if shallowest <= 0:
            raise ValueError("Moho too shallow for the sediment and min_last bounds")
        self.fixed = np.array(fixed)
        self.n_crust = len(fixed) + 1
        names, bounds = [], []
        if self.sediment_max > 0:
            names.append("sediment_thickness")
            bounds.append((0.0, float(self.sediment_max)))
        if self.sediment_max > 0 and self.sediment_scale[0] < self.sediment_scale[1]:
            names.append("sediment_vs_scale")
            bounds.append(tuple(map(float, self.sediment_scale)))
        names += [f"vs_crust_{i + 1}" for i in range(self.n_crust)] + ["vs_mantle"]
        bounds += [tuple(map(float, self.vs_crust))] * self.n_crust
        bounds.append(tuple(map(float, self.vs_mantle)))
        if self.moho_shift[0] < self.moho_shift[1]:
            names.append("moho_shift")
            bounds.append(tuple(map(float, self.moho_shift)))
        if self.vp_vs_range is not None:
            if (
                self.reference is not None
                or not 1.0 < self.vp_vs_range[0] < self.vp_vs_range[1]
            ):
                raise ValueError("vp_vs_range needs 1 < lower < upper and no reference")
            names.append("vp_vs")
            bounds.append(tuple(map(float, self.vp_vs_range)))
        self.names = names
        self.bounds = np.array(bounds, float)
        self._index = {name: i for i, name in enumerate(names)}
        if self.roughness_order >= self.n_crust:
            raise ValueError(
                "roughness_order must be smaller than the number of crustal layers"
            )

    @property
    def n_rough(self):
        """Number of differences in the roughness prior."""
        return self.n_crust - self.roughness_order

    def _get(self, theta, name, default):
        i = self._index.get(name)
        return default if i is None else theta[i]

    def crust_vs(self, theta):
        """Crustal layer shear velocities in the parameter vector ``theta``."""
        i = self._index["vs_crust_1"]
        return np.asarray(theta[i : i + self.n_crust], float)

    def roughness(self, theta):
        """Sum of squared ``roughness_order`` differences of crustal Vs [m**2/s**2]."""
        return float(np.sum(np.diff(self.crust_vs(theta), n=self.roughness_order) ** 2))

    def elastic(self, vs):
        """(Vp, rho) of crust or mantle rows for Vs [m/s]."""
        vp = (
            brocher_vp(vs) if self.vp_vs is None else self.vp_vs * np.asarray(vs, float)
        )
        return vp, christensen_shaw_density(vp)

    def interfaces(self, theta):
        """Sediment base and crustal layer bottoms below the seafloor [m]."""
        h = self._get(theta, "sediment_thickness", 0.0)
        moho = self.moho_depth + self._get(theta, "moho_shift", 0.0)
        return h, np.append(h + np.cumsum(self.fixed), moho)

    def layers(self, theta):
        """Layered model ``[thickness, rho, vp, vs]`` (last row half-space)."""
        theta = np.asarray(theta, float)
        h, bottoms = self.interfaces(theta)
        rows = []
        if h > 1.0:
            edges = np.linspace(0.0, h, self.sediment_sublayers + 1)
            mid = 0.5 * (edges[:-1] + edges[1:])
            vs = self._get(theta, "sediment_vs_scale", 1.0) * self.sediment_vs(mid)
            vp = np.maximum(self.sediment_vp(mid), brocher_vp(vs))
            for t, a, b in zip(np.diff(edges), vp, vs):
                rows.append((t, self.sediment_density, a, b))
        vs = self.crust_vs(theta)
        thick = np.diff(np.append(h, bottoms))
        vsm = theta[self._index["vs_mantle"]]
        if "vp_vs" in self._index:
            vp = theta[self._index["vp_vs"]] * vs
            rho = christensen_shaw_density(vp)
            vpm = (self.vp_vs or 1.85) * vsm
            rhom = christensen_shaw_density(vpm)
        elif self.reference is None:
            vp, rho = self.elastic(vs)
            vpm, rhom = self.elastic(vsm)
        else:
            ref = np.asarray(self.reference, float)
            tops = np.concatenate([[0.0], np.cumsum(ref[:-1, 0])])
            row = ref[np.searchsorted(tops, bottoms - thick / 2, side="right") - 1]
            vp, rho = row[:, 2], row[:, 1]
            rhom, vpm = ref[-1, 1], ref[-1, 2]
        for t, a, b, r in zip(thick, vp, vs, rho):
            rows.append((t, r, a, b))
        rows.append((0.0, float(rhom), float(vpm), float(vsm)))
        return np.array(rows, float)

    def vs_at(self, theta, z):
        """Vs [m/s] of the model at depths ``z`` [m] below the seafloor."""
        model = self.layers(theta)
        tops = np.concatenate([[0.0], np.cumsum(model[:-1, 0])])
        return model[np.searchsorted(tops, np.asarray(z, float), side="right") - 1, 3]

    def in_bounds(self, theta):
        """True if every parameter of ``theta`` lies inside the prior bounds."""
        return bool(
            np.all(theta >= self.bounds[:, 0]) and np.all(theta <= self.bounds[:, 1])
        )

    def random(self, rng):
        """A draw from the uniform part of the prior."""
        return rng.uniform(self.bounds[:, 0], self.bounds[:, 1])

    def settings(self):
        """JSON-ready dictionary of the model settings."""
        out = {k: v for k, v in asdict(self).items() if not callable(v)}
        if self.reference is not None:
            out["reference"] = np.asarray(self.reference).tolist()
        out.update(sediment_vs=getattr(self.sediment_vs, "__name__", "custom"),
                   sediment_vp=getattr(self.sediment_vp, "__name__", "custom"),
                   names=self.names, fixed_layers=self.fixed.tolist())  # fmt: skip
        return out


# --------------------------------------------------------------------------
# Sampler
# --------------------------------------------------------------------------
def truncated_gamma(rng, shape, rate, lower, upper):
    """Draw from Gamma(shape, rate) restricted to [lower, upper]."""
    if rate <= 0:  # density proportional to x**(shape - 1)
        u = rng.random()
        return (lower**shape + u * (upper**shape - lower**shape)) ** (1 / shape)
    for _ in range(64):
        x = rng.gamma(shape, 1 / rate)
        if lower <= x <= upper:
            return float(x)
    from scipy.stats import gamma

    dist = gamma(shape, scale=1 / rate)
    lo, hi = dist.cdf(lower), dist.cdf(upper)
    if hi - lo < 1e-300:
        return float(lower if dist.mean() < lower else upper)
    return float(np.clip(dist.ppf(lo + rng.random() * (hi - lo)), lower, upper))


def breaks_order(vs, moho_jump=True, monotonic=False):
    """True if a Vs profile (top to bottom, half-space last) breaks an ordering rule.

    ``moho_jump``: the mantle must be faster than every layer above it, not only
    the one directly above the Moho. ``monotonic``: Vs may not decrease with
    depth anywhere, from the seafloor to the mantle.
    """
    if monotonic and np.any(vs[1:] < vs[:-1]):
        return True
    return bool(moho_jump and vs[-1] <= vs[:-1].max())


class _Target:
    """Log-likelihood, roughness and prediction of one parameter vector.

    The parameter vector is the ``model`` parameters followed, when
    ``gain_bounds`` is given, by one gain factor per data group. A factor g
    is the ratio of the true pressure gain to the one used for the data, so
    the data predicted for compliance eta are eta_a + g (eta - eta_a), where
    eta_a (``attraction_compliance``) does not depend on the gain.
    """

    def __init__(self, data, model, prior_only, gain_bounds=None, gain_sigma=None):
        self.data, self.model, self.prior_only = data, model, prior_only
        self.gain_sigma = (
            None if gain_sigma is None else positive(gain_sigma, "gain_sigma")
        )
        self.model_log_prior = getattr(model, "log_prior", None)
        self.forward = Forward(data.depth, data.freqs)
        self.n_model = len(model.names)
        self.gain = gain_bounds is not None
        bounds = [model.bounds]
        names = list(model.names)
        if self.gain:
            if "gain" in data.components:
                raise ValueError(
                    "remove the gain covariance term (gain_rel=0) when sampling the gain"
                )
            lo, hi = map(float, gain_bounds)
            if not 0 < lo < 1 < hi:
                raise ValueError("gain_bounds must bracket 1")
            bounds.append(np.tile([lo, hi], (len(data.group_names), 1)))
            names += [
                f"gain_{g}" if len(data.group_names) > 1 else "gain"
                for g in data.group_names
            ]
            self.attraction = attraction_compliance(data.freqs, data.depth)
        self.bounds = np.vstack(bounds)
        self.names = names

    def random(self, rng):
        """Draw parameters uniformly within the prior bounds."""
        return rng.uniform(self.bounds[:, 0], self.bounds[:, 1])

    def __call__(self, theta):
        if np.any(theta < self.bounds[:, 0]) or np.any(theta > self.bounds[:, 1]):
            return None
        layers = self.model.layers(theta[: self.n_model])
        if np.any(layers[:, 2] < math.sqrt(2) * layers[:, 3]):  # Poisson ratio < 0
            return None
        order = getattr(self.model, "ordered_vs", None)  # SeafloorModel: the whole grid
        vs = layers[:, 3] if order is None else order(theta[: self.n_model], layers)
        if breaks_order(vs, self.model.require_moho_jump,
                        getattr(self.model, "monotonic", False)):  # fmt: skip
            return None
        try:
            pred = self.forward(layers)
        except ValueError:
            return None
        if self.gain:
            g = theta[self.n_model :][self.data.groups]
            pred = self.attraction + g * (pred - self.attraction)
        loglik = 0.0 if self.prior_only else -0.5 * self.data.chi2(pred)
        return loglik, self.model.roughness(theta[: self.n_model]), pred

    def log_prior(self, theta):
        """Log prior density beyond the uniform bounds and the roughness term.

        The model's own ``log_prior`` (if it has one) plus, with ``gain_sigma``,
        a Gaussian prior of that standard deviation about 1 on every gain factor.
        Zero for ``CrustalModel`` with a uniform gain prior.
        """
        lp = 0.0
        if self.model_log_prior is not None:
            lp += self.model_log_prior(theta[: self.n_model])
        if self.gain and self.gain_sigma is not None:
            g = theta[self.n_model :]
            lp += -0.5 * float(np.sum(((g - 1.0) / self.gain_sigma) ** 2))
        return lp


class _Dram:
    """One replica of the delayed-rejection adaptive Metropolis sampler.

    Targets exp(beta loglik(theta) - alpha R(theta) / 2) inside the support
    of ``target``; see ``dram_chain`` for the algorithm.
    """

    def __init__(self, target, theta0, bounds, rng, *, beta, n_burn, n_rough, alpha_bounds,
                 alpha0, adapt_start, adapt_every, target_acceptance, delayed_rejection,
                 dr_scale, initial_scale):  # fmt: skip
        self.target, self.rng, self.beta = target, rng, beta
        self.n_burn, self.n_rough, self.alpha_bounds = n_burn, n_rough, alpha_bounds
        self.adapt_start, self.adapt_every = adapt_start, adapt_every
        self.target_acceptance, self.delayed_rejection = (
            target_acceptance,
            delayed_rejection,
        )
        self.dr_scale = dr_scale
        self.x = np.array(theta0, float)
        d = len(self.x)
        width = bounds[:, 1] - bounds[:, 0]
        width = np.where(width > 0, width, 1.0)
        self._set_cov(np.diag((initial_scale * width) ** 2))
        self.eps = np.diag((1e-4 * width) ** 2)
        self.sd = 2.38**2 / d
        self.log_scale = 0.0
        self.history = np.empty((max(n_burn, 1), d))
        self.window = [0, 0]  # accepted, tried since the last adaptation
        self.tried = np.zeros(2)
        self.taken = np.zeros(2)
        state = target(self.x)
        if state is None:
            raise ValueError("theta0 lies outside the support of the target")
        self.loglik, self.rough, self.pred = state
        self._prior = getattr(target, "log_prior", None)
        self.logprior = 0.0 if self._prior is None else self._prior(self.x)
        lo, hi = alpha_bounds
        self.alpha = float(alpha0 if alpha0 is not None else math.sqrt(lo * hi))
        self.lp = self.log_post(self.loglik, self.rough, self.logprior)

    def _set_cov(self, cov):
        self.cov = cov
        self.chol = np.linalg.cholesky(cov)
        self.chol_inv = np.linalg.inv(self.chol)

    def log_post(self, loglik, rough, logprior=0.0):
        """Tempered log posterior: the likelihood is tempered, the priors are not."""
        return self.beta * loglik - 0.5 * self.alpha * rough + logprior

    def step(self, it):
        """One Metropolis (and delayed-rejection) step, alpha update and adaptation."""
        rng, x, d = self.rng, self.x, len(self.x)
        y1 = x + self.chol @ rng.standard_normal(d)
        s1 = self.target(y1)
        a1 = 0.0
        if s1 is not None:
            q1 = 0.0 if self._prior is None else self._prior(y1)
            lp1 = self.log_post(s1[0], s1[1], q1)
            a1 = 1.0 if lp1 >= self.lp else math.exp(lp1 - self.lp)
        stage = None
        if rng.random() < a1:
            stage, new = 0, (y1, s1, lp1, q1)
        elif self.delayed_rejection:
            y2 = x + self.dr_scale * (self.chol @ rng.standard_normal(d))
            s2 = self.target(y2)
            if s2 is not None:
                q2 = 0.0 if self._prior is None else self._prior(y2)
                lp2 = self.log_post(s2[0], s2[1], q2)
                a21 = 0.0 if s1 is None else min(1.0, math.exp(min(lp1 - lp2, 0.0)))
                if a21 < 1.0:
                    u2 = self.chol_inv @ (y1 - y2)
                    ux = self.chol_inv @ (y1 - x)
                    log_a2 = (lp2 - self.lp - 0.5 * (u2 @ u2) + 0.5 * (ux @ ux)
                              + math.log1p(-a21) - math.log1p(-a1))  # fmt: skip
                    if math.log(max(rng.random(), 1e-300)) < log_a2:
                        stage, new = 1, (y2, s2, lp2, q2)
        if it >= self.n_burn:
            self.tried[0] += 1
            self.tried[1] += stage != 0 and self.delayed_rejection
            if stage is not None:
                self.taken[stage] += 1
        if stage is not None:
            self.x, (self.loglik, self.rough, self.pred), self.lp = (
                new[0],
                new[1],
                new[2],
            )
            self.logprior = new[3]
        if self.n_rough:
            lo, hi = self.alpha_bounds
            self.alpha = truncated_gamma(
                rng, 0.5 * self.n_rough, 0.5 * self.rough, lo, hi
            )
            self.lp = self.log_post(self.loglik, self.rough, self.logprior)
        if it < self.n_burn:  # adaptive proposal, frozen after burn-in
            self.history[it] = self.x
            self.window[0] += stage == 0
            self.window[1] += 1
            if (
                it >= self.adapt_start
                and (it - self.adapt_start) % self.adapt_every == 0
            ):
                gain = (1 + (it - self.adapt_start) / self.adapt_every) ** -0.6
                self.log_scale += (
                    2
                    * gain
                    * (self.window[0] / self.window[1] - self.target_acceptance)
                )
                self.window = [0, 0]
                recent = self.history[it // 2 : it + 1]
                self._set_cov(math.exp(2 * self.log_scale) * self.sd
                              * (np.cov(recent, rowvar=False) + self.eps))  # fmt: skip

    def state(self):
        """Current chain state (parameters, likelihood, roughness, prediction, alpha, prior)."""
        return self.x, self.loglik, self.rough, self.pred, self.alpha, self.logprior

    def set_state(self, state):
        """Restore a chain state and recompute its log posterior."""
        self.x, self.loglik, self.rough, self.pred, self.alpha, self.logprior = state
        self.lp = self.log_post(self.loglik, self.rough, self.logprior)


def dram_chain(target, theta0, bounds, *, n_iter, n_burn, seed, thin=1, n_rough=0,
               alpha_bounds=(1.0, 1.0), alpha0=None, adapt_start=500, adapt_every=50,
               target_acceptance=0.234, delayed_rejection=True, dr_scale=0.1,
               initial_scale=0.02, temperatures=(1.0,), swap_every=10):  # fmt: skip
    """One chain of delayed-rejection adaptive Metropolis with Gibbs smoothing.

    The target density is exp(loglik(theta) - alpha R(theta) / 2) inside
    the support of ``target``. With ``n_rough`` > 0, alpha has the prior
    alpha**(n_rough/2 - 1) on ``alpha_bounds`` (a Jeffreys prior times the
    normalization of the Gaussian roughness prior, ignoring the truncation
    by the Vs bounds) and is drawn from its Gamma conditional after every
    Metropolis step.

    The first-stage proposal is Gaussian with covariance lambda**2 (2.38**2/d)
    C, where C is the covariance of the second half of the chain so far
    (Haario et al. 2001; discarding the first half forgets the transient of an
    over-dispersed start) and lambda is tuned by Robbins-Monro towards
    ``target_acceptance`` (Andrieu & Thoms 2008). Both are updated every
    ``adapt_every`` iterations between ``adapt_start`` and ``n_burn``, then
    frozen. A rejected first stage is followed by a second, ``dr_scale``
    times smaller proposal accepted with the delayed-rejection probability of
    Tierney & Mira (1999), which keeps detailed balance (Haario et al. 2006).

    With several ``temperatures`` (the first 1.0), the chain is a parallel
    tempering ensemble (Geyer 1991; Sambridge 2014): replica k samples
    loglik / T_k with the prior untempered, and every ``swap_every``
    iterations adjacent replicas exchange states with probability
    min(1, exp((1/T_i - 1/T_j)(loglik_j - loglik_i))). Only the T = 1
    replica is retained. Use it when chains from different starts disagree
    (high R-hat), e.g. with Vp fixed.

    Args:
        target (callable): theta -> (loglik, roughness, prediction) or None
            outside the support.
        theta0 (array): Starting point inside the support.
        bounds (array): (d, 2) lower and upper bounds, used for the initial
            proposal scale.

    Returns:
        dict of retained draws after ``n_burn``, every ``thin`` iterations:
        ``theta``, ``alpha``, ``loglik``, ``roughness``, ``pred``; the
        acceptance rates of both stages after burn-in, the frozen
        ``proposal_cov``, the ``swap_acceptance`` of adjacent replicas and
        ``trace_loglik``, the log-likelihood of the T = 1 replica at every
        iteration including burn-in.
    """
    temps = np.asarray(temperatures, float)
    if temps.ndim != 1 or temps[0] != 1.0 or np.any(np.diff(temps) <= 0):
        raise ValueError("temperatures must increase strictly from 1.0")
    if n_iter <= n_burn:
        raise ValueError("n_iter must exceed n_burn")
    rng = np.random.default_rng(seed)
    settings = dict(n_burn=n_burn, n_rough=n_rough, alpha_bounds=alpha_bounds, alpha0=alpha0,
                    adapt_start=adapt_start, adapt_every=adapt_every,
                    target_acceptance=target_acceptance, delayed_rejection=delayed_rejection,
                    dr_scale=dr_scale, initial_scale=initial_scale)  # fmt: skip
    replicas = [
        _Dram(target, theta0, bounds, rng, beta=1 / T, **settings) for T in temps
    ]
    swaps = np.zeros((2, max(len(temps) - 1, 1)))
    keep = []
    trace = np.empty(n_iter)
    for it in range(n_iter):
        for replica in replicas:
            replica.step(it)
        trace[it] = replicas[0].loglik
        if len(replicas) > 1 and it % swap_every == 0:
            for j in range((it // swap_every) % 2, len(replicas) - 1, 2):
                a, b = replicas[j], replicas[j + 1]
                log_r = (a.beta - b.beta) * (b.loglik - a.loglik)
                swaps[1, j] += 1
                if math.log(max(rng.random(), 1e-300)) < log_r:
                    swaps[0, j] += 1
                    sa, sb = a.state(), b.state()
                    a.set_state(sb)
                    b.set_state(sa)
        if it >= n_burn and (it - n_burn) % thin == 0:
            cold = replicas[0]
            keep.append((cold.x.copy(), cold.alpha, cold.loglik, cold.rough, cold.pred))
    cold = replicas[0]
    with np.errstate(invalid="ignore", divide="ignore"):
        rates = cold.taken / cold.tried
        swap_rate = swaps[0] / swaps[1]
    return dict(
        theta=np.array([k[0] for k in keep]),
        alpha=np.array([k[1] for k in keep]),
        loglik=np.array([k[2] for k in keep]),
        roughness=np.array([k[3] for k in keep]),
        pred=np.array([k[4] for k in keep]),
        acceptance=float(rates[0]),
        acceptance_dr=float(rates[1]),
        proposal_cov=cold.cov,
        swap_acceptance=swap_rate if len(temps) > 1 else np.array([]),
        trace_loglik=trace,
    )


def _chain_job(job):
    data, model, prior_only, gain_bounds, seed, theta0, kwargs, gain_sigma = job
    target = _Target(data, model, prior_only, gain_bounds, gain_sigma)
    lo, hi = model.sigma_rough
    return dram_chain(target, theta0, target.bounds, seed=seed, n_rough=model.n_rough,
                      alpha_bounds=(1 / hi**2, 1 / lo**2), **kwargs)  # fmt: skip


def sample(data, model, *, n_chains=8, n_iter=60000, n_burn=20000, thin=10, seed=0,
           prior_only=False, processes=None, starts=None, gain_bounds=None,
           start=None, start_spread=0.1, gain_sigma=None, **kwargs):  # fmt: skip
    """Run independent DRAM chains and return a ``Posterior``.

    ``start`` is a starting model, one value per ``model.names``, e.g.
    ``crust1_start(model, column)`` for CRUST1.0 at the station. The first
    chain starts there and the others around it (``dispersed_starts`` with
    ``start_spread``); sampled gains start at 1. Without ``start`` or
    ``starts``, chains start from independent draws of the uniform prior.
    ``starts`` gives one full parameter vector per chain. Draws come from ``_Target``: the Gaussian
    likelihood of ``data`` (or none with ``prior_only``) and the uniform and
    roughness priors of ``model``, with Vp/Vs >= sqrt(2). ``processes`` sets
    the worker count (1 runs serially). Worker processes are spawned, so call
    ``sample`` from a notebook or from a script guarded by
    ``if __name__ == "__main__":``. Remaining keywords go to ``dram_chain``,
    e.g. ``temperatures`` for parallel tempering.

    ``gain_bounds=(lo, hi)`` samples one pressure-gain factor per data group
    (see ``_Target``) with a uniform prior, e.g. (0.95, 1.05) for the 5 %
    freedom of Aminian et al. (2025, section 4.1.5). The data covariance must
    then exclude the gain term (``gain_rel=0``). ``gain_sigma`` adds a Gaussian
    prior of that standard deviation about 1 inside ``gain_bounds``.
    """
    rng = np.random.default_rng(seed)
    target = _Target(data, model, prior_only, gain_bounds, gain_sigma)
    start_record = None
    if start is not None and starts is None:
        start = np.asarray(start, float)
        if len(start) != target.n_model:
            raise ValueError(f"start needs {target.n_model} values ({model.names})")
        full = np.append(start, np.ones(len(target.names) - target.n_model))
        starts = dispersed_starts(target, full, n_chains, rng, start_spread)
        start_record = dict(model=start.tolist(), spread=float(start_spread))
    if starts is None:
        starts = []
        while len(starts) < n_chains:
            theta = target.random(rng)
            if target(theta) is not None:
                starts.append(theta)
    if len(starts) != n_chains:
        raise ValueError("give one start per chain")
    seeds = rng.integers(2**31, size=n_chains)
    settings = dict(n_iter=n_iter, n_burn=n_burn, thin=thin, **kwargs)
    if "temperatures" in settings:
        settings["temperatures"] = [float(v) for v in settings["temperatures"]]
    jobs = [(data, model, prior_only, gain_bounds, int(s), np.asarray(t, float), settings,
             gain_sigma)
            for s, t in zip(seeds, starts)]  # fmt: skip
    if processes == 1 or n_chains == 1:
        chains = [_chain_job(j) for j in jobs]
    else:
        from concurrent.futures import ProcessPoolExecutor

        with ProcessPoolExecutor(max_workers=processes) as pool:
            chains = list(pool.map(_chain_job, jobs))
    stack = {key: np.stack([c[key] for c in chains])
             for key in ("theta", "alpha", "loglik", "roughness", "pred")}  # fmt: skip
    settings["swap_acceptance"] = np.mean(
        [c["swap_acceptance"] for c in chains], axis=0
    ).tolist()
    settings["gain_bounds"] = (
        None if gain_bounds is None else [float(v) for v in gain_bounds]
    )
    settings["gain_sigma"] = None if gain_sigma is None else float(gain_sigma)
    settings["start"] = start_record
    return Posterior(
        data=data, model=model, prior_only=prior_only, **stack,
        acceptance=np.array([c["acceptance"] for c in chains]),
        acceptance_dr=np.array([c["acceptance_dr"] for c in chains]),
        settings=dict(n_chains=n_chains, seed=seed, **settings),
        trace_chi2=-2 * np.stack([c["trace_loglik"] for c in chains]),
        names_extra=target.names[len(model.names):],
    )  # fmt: skip


# --------------------------------------------------------------------------
# Posterior
# --------------------------------------------------------------------------
@dataclass
class Posterior:
    """Retained draws of ``sample``: arrays shaped (chains, draws, ...)."""

    data: ComplianceData
    model: CrustalModel
    prior_only: bool
    theta: np.ndarray
    alpha: np.ndarray
    loglik: np.ndarray
    roughness: np.ndarray
    pred: np.ndarray
    acceptance: np.ndarray
    acceptance_dr: np.ndarray
    settings: dict
    trace_chi2: np.ndarray | None = None
    names_extra: list = field(default_factory=list)

    @property
    def names(self):
        """Model parameters followed by any gain factors."""
        return list(self.model.names) + list(self.names_extra)

    def flat(self, max_draws=None, seed=0):
        """Pooled parameter draws, optionally a random subset."""
        theta = self.theta.reshape(-1, self.theta.shape[-1])
        if max_draws is not None and len(theta) > max_draws:
            theta = theta[
                np.random.default_rng(seed).choice(len(theta), max_draws, replace=False)
            ]
        return theta

    def chi2(self):
        """Generalized chi-square of every draw (chains, draws)."""
        return np.array([[self.data.chi2(p) for p in chain] for chain in self.pred])

    def diagnostics(self):
        """Rank-normalized split R-hat and bulk ESS per parameter and for log alpha."""
        from compy.diagnostics import rank_rhat_ess

        out = {}
        series = {name: self.theta[:, :, i] for i, name in enumerate(self.names)}
        series["log_alpha"] = np.log(self.alpha)
        for name, x in series.items():
            if np.ptp(x) == 0:
                out[name] = dict(rhat=None, ess_bulk=None)
                continue
            r, ess = rank_rhat_ess(x)
            out[name] = dict(rhat=float(r), ess_bulk=float(ess))
        return out

    def vs_draws(self, z, max_draws=4000, seed=0):
        """Vs [m/s] of pooled draws at depths ``z`` [m], shape (draws, len(z))."""
        return np.array([self.model.vs_at(t, z) for t in self.flat(max_draws, seed)])

    def vs_quantiles(self, z, q=(0.05, 0.16, 0.5, 0.84, 0.95), max_draws=4000):
        """Pointwise Vs quantiles at depths ``z``, shape (len(q), len(z))."""
        return np.quantile(self.vs_draws(z, max_draws), q, axis=0)

    def serpentinization_quantiles(self, z, q=(0.05, 0.16, 0.5, 0.84, 0.95), max_draws=4000,
                                   **kwargs):  # fmt: skip
        """Pointwise quantiles of :func:`serpentinization` [%] at depths ``z``.

        ``kwargs`` are passed to :func:`serpentinization` (end-member Vs).
        Returns an array shaped (len(q), len(z)).
        """
        return np.quantile(
            serpentinization(self.vs_draws(z, max_draws), **kwargs), q, axis=0
        )

    def summary(self):
        """JSON-ready summary: parameter quantiles, diagnostics and fit."""
        flat = self.theta.reshape(-1, self.theta.shape[-1])
        diag = self.diagnostics()
        params = {}
        for i, name in enumerate(self.names):
            q = np.quantile(flat[:, i], [0.05, 0.16, 0.5, 0.84, 0.95])
            params[name] = dict(zip(("p05", "p16", "median", "p84", "p95"), map(float, q)),
                                **diag[name])  # fmt: skip
        sigma = 1 / np.sqrt(self.alpha.ravel())
        chi2 = self.chi2().ravel()
        return dict(
            station=self.data.station,
            prior_only=self.prior_only,
            n_data=len(self.data.eta),
            parameters=params,
            sigma_rough=dict(
                zip(
                    ("p05", "median", "p95"),
                    map(float, np.quantile(sigma, [0.05, 0.5, 0.95])),
                ),
                **diag["log_alpha"],
            ),  # fmt: skip
            chi2=dict(
                zip(
                    ("p05", "median", "p95"),
                    map(float, np.quantile(chi2, [0.05, 0.5, 0.95])),
                )
            ),
            max_rhat=max(
                (v["rhat"] for v in diag.values() if v["rhat"] is not None),
                default=None,
            ),
            min_ess=min(
                (v["ess_bulk"] for v in diag.values() if v["ess_bulk"] is not None),
                default=None,
            ),  # fmt: skip
            acceptance=self.acceptance.tolist(),
            acceptance_dr=self.acceptance_dr.tolist(),
            settings=self.settings,
            model=self.model.settings(),
            names=self.names,
            groups=list(self.data.group_names),
        )

    def save(self, path):
        """Write ``<path>.npz`` (draws and data) and ``<path>.json`` (summary)."""
        path = Path(path)
        # Append the suffixes: with_suffix would cut a stem such as "site.v1" at the dot.
        path = path.with_suffix("") if path.suffix in (".npz", ".json") else path
        np.savez_compressed(path.with_name(path.name + ".npz"), theta=self.theta, alpha=self.alpha,
                            loglik=self.loglik, roughness=self.roughness, pred=self.pred,
                            freqs=self.data.freqs, eta=self.data.eta,
                            covariance=self.data.covariance, depth=self.data.depth,
                            groups=self.data.groups, group_names=np.array(self.data.group_names),
                            names=np.array(self.names),
                            trace_chi2=np.array([]) if self.trace_chi2 is None else self.trace_chi2)  # fmt: skip
        path.with_name(path.name + ".json").write_text(
            json.dumps(self.summary(), indent=1, default=float)
        )


def resolution_ratio(posterior, prior, z, q=(0.16, 0.84)):
    """Posterior over prior width of the Vs interval ``q`` at depths ``z``.

    Values well below 1 mark depths constrained by the data; values near 1
    mark depths where the posterior only repeats the prior.
    """
    post = np.quantile(posterior.vs_draws(z), q, axis=0)
    pri = np.quantile(prior.vs_draws(z), q, axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        return (post[1] - post[0]) / (pri[1] - pri[0])


#: Vs of unaltered peridotite [m/s] (Miller & Christensen 1997: 4.2-4.35 km/s;
#: the 0 % end member of Aminian et al. 2025, Fig. 10c).
VS_PERIDOTITE = 4200.0


#: Vs of fully serpentinized peridotite [m/s] (Miller & Christensen 1997:
#: 2.1-2.3 km/s; the 100 % end member of Aminian et al. 2025, Fig. 10c).
VS_SERPENTINITE = 2200.0


def serpentinization(
    vs, vs_peridotite=VS_PERIDOTITE, vs_serpentinite=VS_SERPENTINITE, clip=True
):
    """Degree of serpentinization [%] implied by Vs, for a peridotite crust.

    P and S velocities of peridotite decrease linearly with the degree of
    serpentinization (Miller & Christensen 1997), so

        beta = 100 (Vs_peridotite - Vs) / (Vs_peridotite - Vs_serpentinite).

    The defaults are the end members of Aminian et al. (2025, Fig. 10c):
    0 % at 4.2 km/s and 100 % at 2.2 km/s. The published figure code used
    (9000 - 2 Vs)/30 instead, i.e. 0 % at 4.5 km/s and 100 % at 3.0 km/s
    (docs/INVERSION.md, F2).

    The relation assumes that the rock is ultramafic and that serpentinization
    alone lowers Vs. Porosity, cracks, basalt or gabbro, and temperature also
    lower Vs, and compliance cannot tell them apart (Aminian et al. 2025,
    section 6). Apply it to posterior Vs draws, not to a median profile, so the
    uncertainty is carried through: the transform is monotonic, so quantiles of
    the draws map onto quantiles of serpentinization.

    Args:
        vs (array): Shear velocity [m/s], any shape (e.g. draws x depths).
        vs_peridotite (float): Vs of unaltered peridotite [m/s] (0 %).
        vs_serpentinite (float): Vs of fully serpentinized peridotite [m/s] (100 %).
        clip (bool): Limit the result to [0, 100] %. Vs above the peridotite
            value gives 0 % and below the serpentinite value 100 %.

    Returns:
        ndarray: Serpentinization [%], same shape as ``vs``.

    Raises:
        ValueError: If the end members are not positive with
            ``vs_peridotite > vs_serpentinite``.
    """
    vs_peridotite = positive(vs_peridotite, "vs_peridotite")
    vs_serpentinite = positive(vs_serpentinite, "vs_serpentinite")
    if vs_peridotite <= vs_serpentinite:
        raise ValueError("vs_peridotite must exceed vs_serpentinite")
    beta = (
        100.0
        * (vs_peridotite - np.asarray(vs, dtype=float))
        / (vs_peridotite - vs_serpentinite)
    )
    return np.clip(beta, 0.0, 100.0) if clip else beta
