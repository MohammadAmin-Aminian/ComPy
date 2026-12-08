# SPDX-License-Identifier: GPL-3.0-only
"""Real open data: from FDSN requests to a shear-velocity profile (Young ORCA, XE.CC05).

Usage, with a ComPy checkout installed as ``pip install -e ".[pressure,fast]"``
(ComPy 1.3.5.1 or later; the processing stages are the scripts of ``pipeline/``,
which a wheel does not contain)::

    python examples/8_Young_ORCA_real_data.py --output young_orca_example

Data: 39 days (15 November to 23 December 2018) of station CC05 of the Pacific
Array Young ORCA experiment, network XE, https://doi.org/10.7914/1yaj-fm53,
open at the EarthScope data centre without a login: pressure (BDH) and three
seismometer components (BHZ, BH1, BH2) at 50 samples/s. About 2.7 GB are
downloaded, one request at a time; the run folder needs about 3 GB of disk.
The run needs about 4.5 GB of memory.

The span holds four earthquakes that calibrate the pressure gauge. A shorter
one, ``--start 2018-11-30 --days 24`` (1.7 GB), holds three, the fewest that
ComPy accepts.

Steps (each is skipped when its files exist, so a run that stopped goes on):

1. download StationXML, the waveforms and the USGS earthquake catalogue;
2. stage A: decimate to 1.25 samples/s, remove the responses, cut clipped data;
3. stage B: correct tilt and remove noise coherent with the horizontals;
4. stage D: pressure-gauge gain from the Rayleigh waves of large earthquakes
   (the nominal gain, with a wide prior, if fewer than three are usable);
5. stage C: stack the compliance over 35-min windows and measure its covariance;
6. invert for shear velocity (``compy.inversion.auto``) and report which
   depths the data resolve.

Outputs in --output: ``spectra.csv``, ``calibration.csv``, ``compliance.csv``,
``fit.csv``, ``vs_profile.csv``, ``parameters.csv``, ``summary.json``, the
posterior (``inversion.npz``, ``inversion.json``) and ``inversion.png``. The
folder also keeps the downloads (``SDS/``, ``metadata/``) and the products of
the stages (``work/``, ``results/``, ``logs/``).

The example shows how the software is used. It is not a study of the station.
"""

import argparse
import csv
import json
import os
import subprocess
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

import numpy as np
from obspy import UTCDateTime, read, read_inventory

import compy
from compy.inversion import auto

NETWORK, STATION = "XE", "CC05"
CHANNELS = ("BHZ", "BH1", "BH2", "BDH")
#: The span of the example: the shortest one at this station with four usable
#: earthquakes (three are the minimum).
START, DAYS = "2018-11-15", 39
DATASELECT = "https://service.earthscope.org/fdsnws/dataselect/1/query"
STATIONS_WS = "https://service.earthscope.org/fdsnws/station/1/query"
EVENTS_WS = "https://earthquake.usgs.gov/fdsnws/event/1/query"
#: Prior reference of the inversion: the CRUST1.0 cell of the station (Laske et
#: al. 2013) without its thin sediment, as ``auto.model_from_crust1`` takes it.
#: Rows [thickness m, density kg/m3, Vp m/s, Vs m/s]; the last row is the mantle.
REFERENCE = np.array([
    [690.0, 2550.0, 5000.0, 2700.0],
    [1510.0, 2850.0, 6500.0, 3700.0],
    [4700.0, 3050.0, 7100.0, 4050.0],
    [0.0, 3330.0, 8080.0, 4490.0],
])  # fmt: skip


# ---- downloads -----------------------------------------------------------
def fetch(url, path, check=None):
    """Save the answer of one web-service request; skip it if the file exists.

    Returns the number of bytes downloaded now (0 for a file that was there),
    or None when the service has no data for the request.
    """
    if path.exists():
        return 0
    path.parent.mkdir(parents=True, exist_ok=True)
    part = path.with_name(path.name + ".part")
    for attempt in range(5):
        try:
            with urllib.request.urlopen(url, timeout=300) as response:
                if response.status == 204:
                    return None
                data = response.read()
            part.write_bytes(data)
            if check:
                check(part)  # raises if the file cannot be read
            part.replace(path)
            return len(data)
        except urllib.error.HTTPError as exc:
            if exc.code == 404:
                return None
            error = exc
        except Exception as exc:  # a dropped connection: wait and ask again
            error = exc
        time.sleep(15 * (attempt + 1))
    raise SystemExit(f"download failed: {url}\n{error!r}")


def download(out, start, end):
    """StationXML, event catalogue and day files in SDS layout; one stream."""
    inventory = out / "metadata" / f"{NETWORK}.xml"
    fetched = fetch(
        f"{STATIONS_WS}?net={NETWORK}&sta={STATION}&cha={','.join(CHANNELS)}"
        f"&starttime={start.date}&endtime={end.date}&level=response",
        inventory,
        check=lambda p: read_inventory(str(p), format="STATIONXML"),
    )
    # Events from ten days before the start: their coda can reach into the span.
    catalog = out / "work" / "catalog.qml"
    n = fetch(
        f"{EVENTS_WS}?starttime={(start - 10 * 86400).date}&endtime={end.date}"
        "&minmagnitude=5.85&format=quakeml",
        catalog,
    )
    if fetched is None or n is None:
        raise SystemExit(
            "the data centre has no metadata or no earthquakes for this span"
        )
    fetched += n
    day, missing = start, []
    while day < end:
        for channel in CHANNELS:
            name = f"{NETWORK}.{STATION}..{channel}.D.{day.year}.{day.julday:03d}"
            path = (
                out / "SDS" / str(day.year) / NETWORK / STATION / f"{channel}.D" / name
            )
            n = fetch(
                f"{DATASELECT}?net={NETWORK}&sta={STATION}&loc=--&cha={channel}"
                f"&start={day.strftime('%Y-%m-%dT%H:%M:%S')}"
                f"&end={(day + 86400).strftime('%Y-%m-%dT%H:%M:%S')}",
                path,
                check=lambda p: read(str(p), format="MSEED", headonly=True),
            )
            if n is None:
                missing.append(name)
            else:
                fetched += n
        print(
            f"  {day.date}: {fetched / 1e6:7.0f} MB downloaded in this run", flush=True
        )
        day += 86400
    if missing:
        print(
            f"  no data at the data centre for {len(missing)} channel-days: {missing[:4]}"
        )
    return fetched


# ---- processing stages ---------------------------------------------------
def find_pipeline(given):
    """The pipeline folder of the ComPy checkout."""
    candidates = [given] if given else [
        Path(__file__).resolve().parents[1] / "pipeline",
        Path(compy.__file__).resolve().parents[1] / "pipeline",
    ]  # fmt: skip
    for folder in candidates:
        if (Path(folder) / "a_preprocess.py").exists():
            return Path(folder).resolve()
    raise SystemExit("pipeline/ not found: use a ComPy checkout and give --pipeline")


class Stages:
    """Run scripts of pipeline/ on the run folder, once each."""

    def __init__(self, out, pipeline, start, end):
        self.out, self.pipeline = out, pipeline
        # The settings of this network that differ from pipeline/config.py.
        (out / "config.py").write_text(
            f"NETWORK = {NETWORK!r}\n"
            f"STATIONS = ({STATION!r},)\n"
            'SDS_LOCATION = ""  # these data have a blank location code\n'
            f"YEARS = {tuple(range(start.year, (end - 1).year + 1))}\n"
            'CATALOG = WORK / "catalog.qml"\n'
        )
        self.env = dict(os.environ, COMPY_RUN_DIR=str(out), COMPY_SDS=str(out / "SDS"),
                        COMPY_PIPELINE_CONFIG=str(out / "config.py"), MPLBACKEND="Agg",
                        OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                        VECLIB_MAXIMUM_THREADS="1")  # fmt: skip
        self.env.pop("COMPY_STATIONS", None)
        self.seconds = {}

    def run(self, label, command, done):
        """Run one stage unless ``done`` exists; its output goes to logs/."""
        if done.exists():
            print(f"stage {label}: already done")
            return
        log = self.out / "logs" / f"stage_{label}.log"
        log.parent.mkdir(parents=True, exist_ok=True)
        print(f"stage {label}: {' '.join(command)} (log {log.name})", flush=True)
        clock = time.time()
        with open(log, "w") as fh:
            code = subprocess.run([sys.executable, *command], cwd=self.pipeline, env=self.env,
                                  stdout=fh, stderr=subprocess.STDOUT).returncode  # fmt: skip
        if code:
            tail = "\n".join(log.read_text().splitlines()[-15:])
            raise SystemExit(f"stage {label} failed (exit {code}):\n{tail}")
        self.seconds[label] = round(time.time() - clock, 1)
        print(f"stage {label}: {self.seconds[label]:.0f} s", flush=True)


# ---- tables ----------------------------------------------------------------
def save(path, header, columns, fmt="%.8g"):
    """Columns to a CSV file with one header line (names carry the units)."""
    np.savetxt(path, np.column_stack(columns), delimiter=",", header=header,
               comments="", fmt=fmt)  # fmt: skip


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--output", default="young_orca_example", help="run folder")
    parser.add_argument(
        "--start", default=START, help="first day (default %(default)s)"
    )
    parser.add_argument("--days", type=int, default=DAYS, help="number of days")
    parser.add_argument(
        "--workers",
        type=int,
        default=1,
        help="processes of stage A (about 4.5 GB of memory each)",
    )
    parser.add_argument(
        "--processes", type=int, default=4, help="processes of the inversion"
    )
    parser.add_argument("--pipeline", help="pipeline/ folder of the ComPy checkout")
    parser.add_argument("--no-figure", action="store_true")
    args = parser.parse_args()
    out = Path(args.output).expanduser().resolve()
    out.mkdir(parents=True, exist_ok=True)
    start = UTCDateTime(args.start)
    end = start + args.days * 86400
    request = dict(
        network=NETWORK, station=STATION, start=str(start.date), days=args.days
    )
    marker = out / "request.json"
    if marker.exists() and json.loads(marker.read_text()) != request:
        raise SystemExit(f"{out} holds another request ({marker}); use a new --output")
    marker.write_text(json.dumps(request) + "\n")
    pipeline = find_pipeline(args.pipeline)
    clock_all = time.time()

    # ---- 1. download -------------------------------------------------
    print(
        f"{NETWORK}.{STATION}, {args.days} days from {start.date}; ComPy {compy.__version__}"
    )
    clock = time.time()
    new_bytes = download(out, start, end)
    seconds_download = time.time() - clock
    held = sum(p.stat().st_size for folder in ("SDS", "metadata") for p in (out / folder).rglob("*")
               if p.is_file()) + (out / "work" / "catalog.qml").stat().st_size  # fmt: skip

    # ---- 2-5. stages A, B, D, C ----------------------------------------
    stages = Stages(out, pipeline, start, end)
    work, results = out / "work" / STATION, out / "results" / STATION
    stages.run(
        "A",
        ["a_preprocess.py", STATION, "--workers", str(args.workers)],
        work / "stageA.done",
    )
    (work / "stageA.done").touch()
    # b_clean writes summary.json also when it ends with an error: own marker
    stages.run("B", ["b_clean.py", STATION], work / "stageB.done")
    (work / "stageB.done").touch()
    stages.run(
        "D", ["d_calibrate.py", STATION], work / "calibration" / "compy_gain.json"
    )
    stages.run("C", ["c_compliance.py", STATION], results / f"{STATION}_summary.json")

    calibration = json.loads((work / "calibration" / "compy_gain.json").read_text())
    summary_c = json.loads((results / f"{STATION}_summary.json").read_text())
    source = "compy" if "compy" in summary_c["results"] else "nominal"
    entry = summary_c["results"][source]
    if "n_windows" not in entry:
        raise SystemExit(f"no compliance estimate: {entry['attempts']}")
    depth = summary_c["depth_m"]
    if source == "compy":
        gain, spread = calibration["gain"], calibration["gain_std"]
        print(f"gain: {gain:.3f} (spread of the events {spread:.3f}) from "
              f"{calibration['candidate_events']} earthquakes")  # fmt: skip
    else:
        gain, spread = 1.0, None
        print(f"gain: NOT calibrated ({calibration.get('error')}); the nominal response is "
              f"used and the inversion takes a {100 * auto.GAIN_SIGMA['nominal']:.0f} % prior")  # fmt: skip

    # ---- 6. inversion -------------------------------------------------
    d = dict(np.load(results / f"{STATION}_compliance_{source}.npz"))
    lo, hi = d["band"]
    f = d["cov_freqs"]
    keep = d["cov_usable"].astype(bool)
    eta = np.interp(f, d["freqs"], d["compliance"])
    sigma = np.sqrt(np.diag(d["cov_rel"])) * eta
    print(f"compliance: {entry['n_windows']} windows of 35 min accepted (coherence threshold "
          f"{entry['threshold']}), band {1e3 * lo:.2f} to {1e3 * hi:.2f} mHz, median coherence "
          f"{entry['median_coherence_in_band']:.3f}, median error {100 * np.median(sigma / eta):.2f} %")  # fmt: skip
    data = auto.compliance_data(f[keep], eta[keep], depth,
                                cov_rel=d["cov_rel"][np.ix_(keep, keep)],
                                station=f"{NETWORK}.{STATION}")  # fmt: skip
    clock = time.time()
    if (out / "inversion.npz").exists():
        print("inversion: already done")
        inversion = auto.load_result(out / "inversion")
        seconds_inversion = None
    else:
        model = auto.SeafloorModel(REFERENCE)
        inversion = auto.invert(data, model, gain_sigma=auto.GAIN_SIGMA[source],
                                processes=args.processes, seed=0)  # fmt: skip
        seconds_inversion = round(time.time() - clock, 1)
        inversion.save(out / "inversion")
    quality = inversion.quality()
    print(f"inversion: {quality['label']}; chi-square {quality['chi2']:.1f} for {quality['n_data']} "
          f"data; max R-hat {quality['max_rhat']:.3f}"
          + "".join(f"; {r}" for r in quality["reasons"]))  # fmt: skip
    profile = inversion.profile()
    z, vs, resolved = profile["z"], profile["vs"], profile["resolved"]
    print("depth below seafloor    Vs median (5-95 %), m/s    resolved")
    for target in (500.0, 1000.0, 2000.0, 4000.0, 6000.0, 8000.0):
        i = int(np.argmin(np.abs(z - target)))
        print(f"  {target:6.0f} m             {vs[2, i]:5.0f} ({vs[0, i]:.0f} to {vs[4, i]:.0f})".ljust(52)
              + ("yes" if resolved[i] else "no"))  # fmt: skip
    if resolved.any():
        print(
            f"resolved from {z[resolved].min():.0f} to {z[resolved].max():.0f} m below the seafloor"
        )

    # ---- files ----------------------------------------------------------
    sel = (d["all_freqs"] >= 0.002) & (d["all_freqs"] <= 0.1)
    freq = d["all_freqs"][sel]
    with np.errstate(divide="ignore", invalid="ignore"):
        stack_coherence = np.abs(d["S_pz"][sel]) / np.sqrt(
            d["S_pp"][sel] * d["S_zz"][sel]
        )
    save(out / "spectra.csv",
         "freq_hz,pressure_psd_db_re_1pa2_per_hz,vertical_acceleration_psd_db_re_1m2s-4_per_hz,"
         "coherence_of_stack,mean_window_coherence",
         [freq, 10 * np.log10(d["S_pp"][sel]),
          10 * np.log10(d["S_zz"][sel] * (2 * np.pi * freq) ** 4),
          stack_coherence, d["mean_coherence_all"][sel]])  # fmt: skip
    used = np.isin(np.round(d["freqs"], 9), np.round(f[keep], 9))
    in_band = (d["freqs"] >= lo - 1e-12) & (d["freqs"] <= hi + 1e-12)
    stated = np.full(len(d["freqs"]), np.nan)
    stated[np.isin(np.round(d["freqs"], 9), np.round(f, 9))] = sigma
    save(out / "compliance.csv",
         "freq_hz,compliance_1_per_pa,bendat_piersol_error_1_per_pa,stack_covariance_error_1_per_pa,"
         "coherence,phase_deg,in_band,used_in_inversion",
         [d["freqs"], d["compliance"], d["uncertainty"], stated, d["coherence"], d["phase_deg"],
          in_band, used])  # fmt: skip
    with open(out / "calibration.csv", "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["event_origin_utc", "pressure_gain_factor"])
        writer.writerows(
            zip(calibration.get("events_used", []), calibration.get("event_gains", []))
        )
    predicted = np.quantile(inversion.posterior.pred.reshape(-1, len(data.freqs)),
                            (0.05, 0.5, 0.95), axis=0)  # fmt: skip
    save(out / "fit.csv",
         "freq_hz,observed_1_per_pa,error_with_model_terms_1_per_pa,predicted_p05_1_per_pa,"
         "predicted_p50_1_per_pa,predicted_p95_1_per_pa",
         [data.freqs, data.eta, np.sqrt(np.diag(data.covariance)), *predicted])  # fmt: skip
    save(out / "vs_profile.csv",
         "depth_below_seafloor_m,vs_p05_m_s,vs_p16_m_s,vs_p50_m_s,vs_p84_m_s,vs_p95_m_s,"
         "prior_p05_m_s,prior_p50_m_s,prior_p95_m_s,posterior_width_over_prior_width,resolved",
         [z, *vs, profile["vs_prior"][0], profile["vs_prior"][2], profile["vs_prior"][4],
          profile["width_ratio"], resolved])  # fmt: skip
    posterior = inversion.summary()
    units = {"sediment_thickness": "m", "moho_depth": "m", "sediment_vs_scale": "factor",
             "sediment_modulus": "factor", "gain": "factor", "vp_upper": "ln factor",
             "vp_lower": "ln factor", "density": "ln factor"}  # fmt: skip
    with open(out / "parameters.csv", "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(
            [
                "parameter",
                "unit",
                "median",
                "p16",
                "p84",
                "posterior_width_over_prior_width",
            ]
        )
        for name, value in posterior["parameters"].items():
            writer.writerow([name, units.get(name, "m/s"), f"{value['median']:.6g}", f"{value['p16']:.6g}",
                             f"{value['p84']:.6g}", f"{posterior['resolution'].get(name, np.nan):.3f}"])  # fmt: skip
    record = dict(
        compy_version=compy.__version__, network=NETWORK, station=STATION,
        data_doi="10.7914/1yaj-fm53", water_depth_m=depth,
        start=str(start.date), days=args.days,
        downloads_mb=round(held / 1e6, 1), downloaded_in_this_run_mb=round(new_bytes / 1e6, 1),
        gain_source=source, gain=gain, gain_event_std=spread,
        calibration_events=calibration.get("candidate_events"),
        windows=summary_c["windows_total"], windows_dropped_events=summary_c["windows_dropped_events"],
        windows_accepted=entry["n_windows"], windows_rejected=entry["rejected"],
        coherence_threshold=entry["threshold"], band_hz=[float(lo), float(hi)],
        median_coherence=entry["median_coherence_in_band"],
        median_phase_deg=entry["median_phase_deg_in_band"],
        median_error_percent=float(100 * np.median(sigma / eta)),
        pressure_response_check=entry.get("response_check"),
        data_in_inversion=int(len(data.freqs)), quality=quality["label"],
        quality_reasons=quality["reasons"], chi2=float(quality["chi2"]),
        max_rhat=float(quality["max_rhat"]), gain_factor_of_inversion=float(quality["gain"]),
        resolved_from_m=float(z[resolved].min()) if resolved.any() else None,
        resolved_to_m=float(z[resolved].max()) if resolved.any() else None,
        seconds=dict(download=round(seconds_download, 1), **stages.seconds,
                     inversion=seconds_inversion, total=round(time.time() - clock_all, 1)),
    )  # fmt: skip
    (out / "summary.json").write_text(json.dumps(record, indent=1) + "\n")
    if not args.no_figure:
        try:
            import matplotlib

            matplotlib.use("Agg")
            from compy.plotting.auto import station_figure

            station_figure(inversion, out / "inversion.png")
        except ImportError:
            pass
    print(f"time: {time.time() - clock_all:.0f} s; downloads held: {held / 1e6:.0f} MB")
    print(f"written to {out}: spectra.csv, calibration.csv, compliance.csv, fit.csv, "
          "vs_profile.csv, parameters.csv, summary.json, inversion.npz, inversion.json")  # fmt: skip


if __name__ == "__main__":
    main()
