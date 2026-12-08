# SPDX-License-Identifier: GPL-3.0-only
"""Stage E: Bayesian Vs inversion of one station's compliance.

Usage: python e_invert.py STATION [VARIANT ...] [--processes N]

The default variant is ``auto``, the ComPy 1.3 inversion (``compy.inversion.auto``,
docs/INVERSION.md): errors measured from the station's own windows, a proper
prior about the CRUST1.0 model of the station, free Moho depth, Vp and density
uncertain, sampling repeated until it converges, and a result that says which
depths the data resolve. It writes ``<STA>_auto.{npz,json}``,
``<STA>_auto_profile.csv`` and ``<STA>_auto.png``.

``auto_phase`` is the same inversion after the compliance curve has been
corrected for the leak corner of the pressure gauge that stage C fitted to the
Z/P phase (``response_check`` in the station summary). It is a check of how
much the low-frequency pressure response matters at a station, not the
default: the fitted corner is a model of the response, not a calibration.

The variants below are the ComPy 1.2.3-1.2.8 inversions (``compy.inversion.dram``
with ``CrustalModel``). They are kept to repeat earlier runs and as checks; the
audit of 2026-11 (docs/inversion_overhaul_2026-11/REPORT.md) explains why they
are no longer the default.

Input is Stage C's compliance with the ComPy Rayleigh-wave gain ('compy',
the method of Aminian et al. 2025, section 4.1.5). Where that calibration
failed, the PressureQC gain is used, or else the nominal response. For ``auto``
the gain prior (auto.GAIN_SIGMA) is 5 % for the Rayleigh or PressureQC gain and
20 % for the nominal response; the legacy variants use GAIN_BOUNDS, wider for the
PressureQC gain. Monthly stacks give the month-to-month covariance; the Moho
depth below the seafloor comes from CRUST1.0 at the station.

Every run starts from the CRUST1.0 model of the station's 1x1 degree cell
(``ci.crust1_start``): the first chain exactly there, the others dispersed
around it by START_SPREAD of each prior width, so that R-hat still detects
chains that have not mixed.

Every variant requires Vs to increase across the Moho (MOHO_RULE).

Variants:
  final     free crustal Vp/Vs in [1.7, 2.4], pressure gain sampled within the
            gain bounds, parallel tempering (8 replicas); adds a prior-only
            run (final_prior). This is the model of the YV final run.
  main      Vp/Vs 1.85 (Zha & Webb 2016) and a 5 % gain covariance term
  final_h2  final with the H2 estimator S_zz/|S_pz| (noise on the pressure)
  final_brocher  final with Vp from Vs by Brocher (2005) in crust and mantle
  final_crust1   final with Vp and density fixed from CRUST1.0
                 (Crawford et al. 1991; Aminian et al. 2025)
"""

import argparse
import json
import sys

import numpy as np
from config import COMPY, CRUST1, INVENTORY, RESULTS, ROOT, P
from obspy import read_inventory

sys.path.insert(0, str(COMPY))

import compy.inversion.dram as ci  # noqa: E402
from compy.inversion import auto  # noqa: E402
from compy.inversion.errors import default_covariance  # noqa: E402

SAMPLER = dict(n_chains=8, n_iter=80000, n_burn=30000, thin=10)
MIN_MONTH_WINDOWS = 30
#: Gain prior of the legacy variants (factor on the gain used) by gain source:
#: the paper's +-5 % for the Rayleigh calibration, wider for the microseism
#: (PressureQC) gain.
GAIN_BOUNDS = {"compy": (0.95, 1.05), "pressure": (0.85, 1.15), "nominal": (0.6, 1.4)}
TEMPERATURES = 1.6 ** np.arange(8)
#: Dispersion of the chain starts around the CRUST1.0 model (fraction of each prior width).
START_SPREAD = 0.1


def coordinates(station):
    """Station latitude and longitude from the StationXML."""
    s = read_inventory(str(INVENTORY)).select(station=station)[0][0]
    return s.latitude, s.longitude


#: Order in which stage C results are used: Rayleigh-wave gain, PressureQC gain, nominal.
GAIN_SOURCES = ("compy", "pressure", "nominal")


def result_label(summary):
    """Gain label of the stage C result that stages E, F and G use, or None.

    The one place that defines the choice; f_figures and g_report call it.
    """
    for label in GAIN_SOURCES:
        if summary and "n_windows" in summary["results"].get(label, {}):
            return label
    return None


def gain_label(station):
    """Label of the gain used for a station, with its summary."""
    summary = json.loads((RESULTS / station / f"{station}_summary.json").read_text())
    label = result_label(summary)
    if label is None:
        raise SystemExit(f"{station}: no compliance result")
    return label, summary


def h2_result(stored):
    """The stored result with compliance scaled to the H2 estimate."""
    from compy.compliance import gravity_corrected_compliance

    d = dict(stored)
    f, depth = d["all_freqs"], float(d["depth"])
    spz, spp = np.abs(d["S_pz"]), d["S_pp"]
    ok = spz > 0
    h1 = np.where(
        ok,
        gravity_corrected_compliance(
            f, depth, np.where(ok, spz / spp, 0), np.sqrt(spp)
        ),
        1,
    )
    h2 = np.where(ok, gravity_corrected_compliance(f, depth, np.where(ok, d["S_zz"] / np.where(ok, spz, 1), 0),
                                                   np.sqrt(spp)), 1)  # fmt: skip
    scale = np.interp(d["freqs"], f, h2 / h1)
    d["compliance"] = d["compliance"] * scale
    d["uncertainty"] = d["uncertainty"] * scale
    return d, scale


def load_data(station, gain_rel=0.05, estimator="h1"):
    """Compliance data of a station for the inversion."""
    label, summary = gain_label(station)
    path = RESULTS / station / f"{station}_compliance_{label}.npz"
    stored = dict(np.load(path))
    keep = (stored["freqs"] >= stored["band"][0] - 1e-12) & (
        stored["freqs"] <= stored["band"][1] + 1e-12
    )
    months = summary["results"][label]["monthly"]
    # A month with a bin no window kept (NaN, exclusive gate) gives no covariance.
    subsets = np.array([m["compliance"] for m in months.values()
                        if len(m["compliance"]) == int(keep.sum()) and m["n"] >= MIN_MONTH_WINDOWS
                        and np.isfinite(np.asarray(m["compliance"], float)).all()])  # fmt: skip
    if estimator == "h2":
        stored, scale = h2_result(stored)
        subsets = subsets * scale[keep] if len(subsets) else subsets
    data = ci.ComplianceData.from_result(stored, subsets=subsets if len(subsets) >= 3 else None,
                                         gain_rel=gain_rel, floor_rel=0.01)  # fmt: skip
    data.station = station
    info = dict(file=str(path.relative_to(ROOT)), gain_source=label, gain=float(stored["gain"]),
                months=len(subsets), band=np.asarray(stored["band"]).tolist(), estimator=estimator,
                n_windows=summary["results"][label]["n_windows"])  # fmt: skip
    return data, info


def build_model(station, **overrides):
    """Crustal model of a station from its CRUST1.0 column."""
    column = ci.crust1_column(*coordinates(station), CRUST1)
    settings = dict(moho_depth=column["moho_depth"], sediment_max=1000.0)
    settings.update(overrides)
    if isinstance(settings.get("reference"), str):  # "crust1": the station's own column
        settings["reference"] = ci.crust1_model(column)
    return ci.CrustalModel(**settings), column


#: Vs must increase across the Moho (Shen et al. 2013); without this rule, up to 81 %
#: of the YV draws had a velocity drop there.
MOHO_RULE = dict(require_moho_jump=True)
VARIANTS = {
    "final": dict(model=dict(vp_vs_range=(1.7, 2.4), **MOHO_RULE), data=dict(gain_rel=0.0),
                  sampler=dict(gain=True, temperatures=TEMPERATURES)),
    "main": dict(model=dict(MOHO_RULE)),
    "final_h2": dict(model=dict(vp_vs_range=(1.7, 2.4), **MOHO_RULE),
                     data=dict(gain_rel=0.0, estimator="h2"),
                     sampler=dict(gain=True, temperatures=TEMPERATURES)),
    "final_brocher": dict(model=dict(vp_vs=None, **MOHO_RULE), data=dict(gain_rel=0.0),
                          sampler=dict(gain=True, temperatures=TEMPERATURES)),
    "final_crust1": dict(model=dict(reference="crust1", **MOHO_RULE), data=dict(gain_rel=0.0),
                         sampler=dict(gain=True, temperatures=TEMPERATURES)),
}  # fmt: skip


#: Pressure response of the station: "corrected" when the low-frequency response
#: was corrected for the leak corner (compy.response_check), else "unchecked". Set
#: PRESSURE_RESPONSE in the run configuration; it sets the tilt term of the errors.
RESPONSE = "unchecked"
#: Keyword arguments for ``auto.model_from_crust1`` (e.g. a sediment-thickness prior).
AUTO_MODEL = {}


def leak_correction(station, check, f, eta):
    """``eta`` corrected for the leak corner of ``check`` (stage C), or None if unusable."""
    import config
    from compy.response_check import correct_compliance, paz_stages

    if not check or check["at_grid_edge"]:
        return None
    channel = read_inventory(str(INVENTORY)).select(station=station, channel=P)[0][0][0]
    band = getattr(config, "CALIBRATION_BAND", (0.02, 0.06))
    return correct_compliance(
        eta, paz_stages(channel), f, check["k"], calibration_band=band
    )


def load_auto_data(station, phase_corrected=False):
    """Compliance of a station with the ComPy 1.3 error model, and a record of the input.

    ``phase_corrected`` applies ``leak_correction`` (variant ``auto_phase``).
    """
    import config

    label, summary = gain_label(station)
    path = RESULTS / station / f"{station}_compliance_{label}.npz"
    d = dict(np.load(path))
    lo, hi = d["band"]
    if "cov_rel" in d:  # saved by stage C since ComPy 1.3
        f = d["cov_freqs"]
        eta = np.interp(f, d["freqs"], d["compliance"])
        # A bin no window kept (NaN, exclusive gate) has no datum; it is not a noisy bin.
        noisy = ~d["cov_usable"].astype(bool)
        keep = ~noisy & np.isfinite(eta)
        cov, source = d["cov_rel"], "bootstrap of the windows"
    else:  # result of an earlier stage C: errors from the stored uncertainties
        sel = (d["freqs"] >= lo - 1e-12) & (d["freqs"] <= hi + 1e-12)
        sel &= np.isfinite(d["compliance"])  # a bin no window kept has no datum
        f, eta = d["freqs"][sel], d["compliance"][sel]
        cov = default_covariance(f, eta, d["uncertainty"][sel])
        keep, source = (
            np.ones(len(f), bool),
            "default structure from stored uncertainties",
        )
        noisy = ~keep
    response = getattr(config, "PRESSURE_RESPONSE", RESPONSE)
    leak = None
    if phase_corrected:
        leak = summary["results"][label].get("response_check")
        corrected = leak_correction(station, leak, f, eta)
        if corrected is None:
            raise SystemExit(f"{station}: no usable response check for auto_phase")
        eta, response = corrected, "corrected"
    data = auto.compliance_data(f[keep], eta[keep], float(d["depth"]),
                                cov_rel=cov[np.ix_(keep, keep)], response=response,
                                station=station)  # fmt: skip
    info = dict(file=str(path.relative_to(ROOT)), gain_source=label, gain=float(d["gain"]),
                band=[float(data.freqs[0]), float(data.freqs[-1])], stage_c_band=[float(lo), float(hi)],
                n_windows=summary["results"][label]["n_windows"], covariance=source,
                noisy_bins_cut=int(noisy.sum()), response=response,
                leak_factor=leak["k"] if leak else None)  # fmt: skip
    return data, info


def run_auto(station, processes, seed=0, phase_corrected=False):
    """The ComPy 1.3 inversion of a station (variants ``auto`` and ``auto_phase``)."""
    import config

    name = "auto_phase" if phase_corrected else "auto"
    data, info = load_auto_data(station, phase_corrected)
    column = ci.crust1_column(*coordinates(station), CRUST1)
    model = auto.model_from_crust1(column, **getattr(config, "AUTO_MODEL", AUTO_MODEL))
    result = auto.invert(data, model, gain_sigma=auto.GAIN_SIGMA[info["gain_source"]],
                         processes=processes, seed=seed, info=dict(info, crust1=column))  # fmt: skip
    out = RESULTS / station / "inversion"
    out.mkdir(parents=True, exist_ok=True)
    result.save(out / f"{station}_{name}")
    from compy.plotting.auto import station_figure

    station_figure(result, out / f"{station}_{name}.png")
    q = result.quality()
    print(f"{station} {name}: {q['label']}, chi2 {q['chi2']:.1f} / N={q['n_data']}, "
          f"max R-hat {q['max_rhat']:.3f}, min ESS {q['min_ess']:.0f}, gain {q['gain']:.3f}"
          + (f"; {'; '.join(q['reasons'])}" if q["reasons"] else ""), flush=True)  # fmt: skip
    return result


def run(station, variant, processes, seed=0):
    """Run one inversion variant of a station."""
    if variant in ("auto", "auto_phase"):
        return run_auto(station, processes, seed, variant == "auto_phase")
    spec = VARIANTS[variant]
    data, info = load_data(station, **spec.get("data", {}))
    model, column = build_model(station, **spec.get("model", {}))
    sampler = dict(spec.get("sampler", {}))
    if sampler.pop("gain", False):
        sampler["gain_bounds"] = GAIN_BOUNDS[info["gain_source"]]
    out = RESULTS / station / "inversion"
    out.mkdir(parents=True, exist_ok=True)
    start = ci.crust1_start(model, column)
    post = ci.sample(data, model, seed=seed, processes=processes, start=start,
                     start_spread=START_SPREAD, **SAMPLER, **sampler)  # fmt: skip
    post.save(out / f"{station}_{variant}")
    record = json.loads((out / f"{station}_{variant}.json").read_text())
    record.update(input=info, crust1=column)
    (out / f"{station}_{variant}.json").write_text(
        json.dumps(record, indent=1, default=float)
    )
    print(f"{station} {variant}: chi2 median {record['chi2']['median']:.1f} / N={record['n_data']}, "
          f"max R-hat {record['max_rhat']:.3f}, min ESS {record['min_ess']:.0f}, "
          f"acceptance {np.mean(record['acceptance']):.2f}", flush=True)  # fmt: skip
    if variant == "final":  # tempering is pointless without a likelihood
        settings = {k: v for k, v in sampler.items() if k != "temperatures"}
        prior = ci.sample(data, model, seed=seed + 1, processes=processes, prior_only=True,
                          start=start, start_spread=START_SPREAD, **SAMPLER, **settings)  # fmt: skip
        prior.save(out / f"{station}_final_prior")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("station")
    parser.add_argument(
        "variants",
        nargs="*",
        default=["auto"],
        help="auto (default), auto_phase, or earlier variants: " + ", ".join(VARIANTS),
    )
    parser.add_argument("--processes", type=int, default=8)
    args = parser.parse_args()
    for variant in args.variants:
        run(args.station, variant, args.processes)
