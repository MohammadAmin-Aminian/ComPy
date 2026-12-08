# SPDX-License-Identifier: GPL-3.0-only
"""Command line of the automatic inversion: ``compy-invert``.

Example::

    compy-invert RR52_compliance_compy.npz --lat -20.47 --lon 68.11 --crust1 ~/crust1

reads a stage C result (or a CSV with the columns ``freq_hz``, ``compliance``
and ``uncertainty`` in Hz and 1/Pa, with ``--depth``), builds the model of the
station from CRUST1.0, inverts, and writes ``<out>.npz``, ``<out>.json``,
``<out>_profile.csv`` and ``<out>.png`` next to the input. ``--crust1`` is the
folder with the CRUST1.0 files; ``--fetch-crust1`` downloads them there first
(Laske et al. 2013, about 1 MB).
"""

from __future__ import annotations

import argparse
import sys
import tarfile
import urllib.request
import warnings
from pathlib import Path

import numpy as np

from compy.inversion import auto, dram
from compy.inversion.errors import default_covariance

CRUST1_URL = "https://igppweb.ucsd.edu/~gabi/crust1/crust1.0.tar.gz"
CRUST1_FILES = ("crust1.bnds", "crust1.vp", "crust1.vs", "crust1.rho")


def fetch_crust1(directory):
    """Download the four CRUST1.0 tables into ``directory`` if they are missing."""
    directory = Path(directory).expanduser()
    if all((directory / name).exists() for name in CRUST1_FILES):
        return directory
    directory.mkdir(parents=True, exist_ok=True)
    archive = directory / "crust1.0.tar.gz"
    urllib.request.urlretrieve(CRUST1_URL, archive)  # noqa: S310 (fixed https URL)
    with tarfile.open(archive) as tar:
        for name in CRUST1_FILES:  # only the named data tables, written as plain files
            member = tar.extractfile(name)
            (directory / name).write_bytes(member.read())
    return directory


def read_compliance(path, depth=None, band=None):
    """Frequencies, compliance, relative covariance, depth and a record from a file.

    A stage C ``.npz`` of ComPy 1.3 carries the measured covariance; an earlier
    one, or a CSV, gets ``errors.default_covariance`` from its uncertainties.
    A ``band`` whose data bins lie inside the frequencies of the measured
    covariance keeps its usable bins in that band; a band selecting a bin
    beyond them falls back to ``errors.default_covariance`` with a warning.
    """
    path = Path(path)
    if path.suffix == ".npz":
        d = dict(np.load(path))
        depth = float(d["depth"]) if depth is None else depth
        lo, hi = d["band"] if band is None else band
        fc = d.get("cov_freqs")
        sel = (d["freqs"] >= lo - 1e-12) & (d["freqs"] <= hi + 1e-12)
        fb = d["freqs"][sel]
        # Judge the bins the band selects, not its edges: a rounded band is fine.
        measured = "cov_rel" in d and (
            band is None
            or fb.size == 0
            or (fb.min() >= fc[0] - 1e-12 and fb.max() <= fc[-1] + 1e-12)
        )
        if measured:
            keep = d["cov_usable"].astype(bool)
            if band is not None:
                keep &= (fc >= lo - 1e-12) & (fc <= hi + 1e-12)
                if keep.sum() < 3:
                    raise SystemExit(
                        f"{path}: {keep.sum()} usable frequencies in the band; "
                        "an inversion needs at least three."
                    )
            eta = np.interp(fc, d["freqs"], d["compliance"])
            # A bin no window kept (NaN, exclusive gate) has no datum.
            empty = keep & ~np.isfinite(eta)
            if empty.any():
                print(
                    f"{path}: {int(empty.sum())} bins that no window kept are left out"
                )
                keep &= ~empty
                if keep.sum() < 3:
                    raise SystemExit(
                        f"{path}: {keep.sum()} usable frequencies in the band; "
                        "an inversion needs at least three."
                    )
            f, eta = fc[keep], eta[keep]
            return (
                f,
                eta,
                d["cov_rel"][np.ix_(keep, keep)],
                depth,
                "bootstrap of the windows",
            )
        if "cov_rel" in d:
            warnings.warn(
                f"{path}: the band selects bins {fb.min():g}-{fb.max():g} Hz, beyond "
                f"{fc[0]:g}-{fc[-1]:g} Hz where the covariance was measured; using "
                "errors.default_covariance from the uncertainties instead",
                UserWarning,
                stacklevel=2,
            )
        empty = sel & ~np.isfinite(d["compliance"])  # a bin no window kept has no datum
        if empty.any():
            print(f"{path}: {int(empty.sum())} bins that no window kept are left out")
            sel &= ~empty
        f, eta, sigma = d["freqs"][sel], d["compliance"][sel], d["uncertainty"][sel]
    else:
        table = np.atleast_1d(np.genfromtxt(path, delimiter=",", names=True))
        names = table.dtype.names or ()
        col = {key: next((n for n in names if n.startswith(key)), None) for key in
               ("freq", "compliance", "uncertainty")}  # fmt: skip
        missing = [key for key, name in col.items() if name is None]
        if missing:
            raise SystemExit(
                f"{path}: no column starting with {', '.join(missing)}. A CSV needs a header "
                "line and the columns freq_hz, compliance and uncertainty (Hz and 1/Pa)."
            )
        f, eta, sigma = (table[col[k]] for k in ("freq", "compliance", "uncertainty"))
        bad = ~(np.isfinite(f) & np.isfinite(eta) & np.isfinite(sigma))
        if bad.any() or (sigma <= 0).any() or (eta <= 0).any():
            raise SystemExit(
                f"{path}: frequency, compliance and uncertainty must be numbers, with "
                "compliance and uncertainty above zero, on every line."
            )
        if "in_band" in names and band is None:
            sel = table["in_band"] > 0
            f, eta, sigma = f[sel], eta[sel], sigma[sel]
        elif band is not None:
            sel = (f >= band[0]) & (f <= band[1])
            f, eta, sigma = f[sel], eta[sel], sigma[sel]
        if depth is None:
            raise SystemExit("--depth is required for a CSV file")
    if len(f) < 3:
        raise SystemExit(
            f"{path}: {len(f)} frequencies in the band; an inversion needs at least three."
        )
    return (
        f,
        eta,
        default_covariance(f, eta, sigma),
        depth,
        "default structure from uncertainties",
    )


def main(argv=None):
    """Entry point of ``compy-invert``."""
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)  # fmt: skip
    parser.add_argument(
        "compliance", help="stage C .npz or a CSV of the compliance curve"
    )
    parser.add_argument(
        "--lat", type=float, required=True, help="station latitude [deg]"
    )
    parser.add_argument(
        "--lon", type=float, required=True, help="station longitude [deg]"
    )
    parser.add_argument(
        "--crust1", required=True, help="folder with the CRUST1.0 tables"
    )
    parser.add_argument(
        "--fetch-crust1", action="store_true", help="download CRUST1.0 if missing"
    )
    parser.add_argument(
        "--depth", type=float, help="water depth [m] (read from an .npz)"
    )
    parser.add_argument("--band", type=float, nargs=2, metavar=("F_LO", "F_HI"),
                        help="frequencies used [Hz]; default the stored band")  # fmt: skip
    parser.add_argument("--gain", default="calibrated", choices=sorted(auto.GAIN_SIGMA),
                        help="how the pressure gain was obtained (sets its prior sigma)")  # fmt: skip
    parser.add_argument(
        "--gain-sigma", type=float, help="prior sigma of the gain factor"
    )
    parser.add_argument("--response", default="unchecked", choices=sorted(auto.RESPONSE_TILT),
                        help="low-frequency pressure response: corrected for the leak corner, or unchecked")  # fmt: skip
    parser.add_argument("--sediment-prior", type=float, nargs=2, metavar=("MEAN", "SIGMA"),
                        help="Gaussian prior on sediment thickness [m], e.g. from a sediment map")  # fmt: skip
    parser.add_argument(
        "--allow-vs-decrease",
        action="store_true",
        help="drop the rule that Vs never decreases with depth (thick slow sediment)",
    )
    parser.add_argument(
        "--out",
        help="output stem; default <station>_auto next to the input "
        "(station = file name before '_compliance')",
    )
    parser.add_argument("--processes", type=int, default=None)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--no-figure", action="store_true")
    args = parser.parse_args(argv)
    if args.gain_sigma is not None and not args.gain_sigma > 0:
        parser.error("--gain-sigma must be above zero")

    crust1 = (
        fetch_crust1(args.crust1)
        if args.fetch_crust1
        else Path(args.crust1).expanduser()
    )
    f, eta, cov_rel, depth, source = read_compliance(
        args.compliance, args.depth, args.band
    )
    station = Path(args.compliance).stem.split("_compliance")[0]
    data = auto.compliance_data(f, eta, depth, cov_rel=cov_rel, response=args.response,
                                station=station)  # fmt: skip
    column = dram.crust1_column(args.lat, args.lon, crust1)
    overrides = {}
    if args.sediment_prior:
        overrides["sediment_prior"] = tuple(args.sediment_prior)
    if args.allow_vs_decrease:
        overrides["monotonic"] = False
    model = auto.model_from_crust1(column, **overrides)
    sigma = auto.GAIN_SIGMA[args.gain] if args.gain_sigma is None else args.gain_sigma
    info = dict(file=str(args.compliance), latitude=args.lat, longitude=args.lon,
                covariance=source, response=args.response, crust1=column)  # fmt: skip
    result = auto.invert(data, model, gain_sigma=sigma, processes=args.processes, seed=args.seed,
                         info=info)  # fmt: skip
    stem = (
        Path(args.out)
        if args.out
        else Path(args.compliance).with_name(station + "_auto")
    )
    # The whole stem, as result.save takes it: with_suffix would cut "XE.CC05_auto" at the dot.
    stem = stem.with_suffix("") if stem.suffix in (".npz", ".json") else stem
    result.save(stem)
    if not args.no_figure:
        from compy.plotting.auto import station_figure

        station_figure(result, stem.with_name(stem.name + ".png"))
    q = result.quality()
    print(f"{station}: {q['label']}; chi-square {q['chi2']:.1f} for {q['n_data']} data; "
          f"max R-hat {q['max_rhat']:.3f}; gain factor {q['gain']:.3f}")  # fmt: skip
    for reason in q["reasons"]:
        print(f"  note: {reason}")
    prof = result.profile()
    res = prof["z"][prof["resolved"]]
    if len(res):
        print(
            f"  Vs resolved between {res.min():.0f} and {res.max():.0f} m below the seafloor"
        )
    print(
        f"  written: {stem}.npz, .json, _profile.csv"
        + ("" if args.no_figure else ", .png")
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
