# SPDX-License-Identifier: GPL-3.0-only
"""Stage G: numbers for the paper-style report (results/tables/report_numbers.json).

Collects, for every station, the compliance measurement (gain, band,
threshold, windows, coherence, monthly stability), the final inversion (fit,
convergence, Vp/Vs, sediment, Vs and serpentinization at fixed depths, width
relative to the prior, kernel sensitivity depths) and the Vp/Vs = 1.85
variant, plus network-pooled profiles. The LaTeX report reads this file.
"""

import json

import numpy as np
from config import RESULTS, STATIONS, WORK  # noqa: E402
from f_figures import (
    MIN_WINDOWS,
    compliance_summary,
    coords,
    load_posterior,
    main_variant,
    n_windows,
    result_label,
    usable,
)

import compy.inversion.dram as ci  # noqa: E402  (on sys.path through f_figures/e_invert)

DEPTHS = np.array([100.0, 300.0, 500.0, 1000.0, 2000.0, 3000.0, 4000.0, 6000.0])


def q3(x, axis=0):
    """5th, 50th and 95th percentile along an axis."""
    return np.quantile(x, [0.05, 0.5, 0.95], axis=axis)


def station_record(s, c):
    """Numbers of one station for the report."""
    summ = compliance_summary(s)
    lat, lon, depth = c[s]
    rec = dict(station=s, lat=lat, lon=lon, depth=depth, n_windows=n_windows(s))
    cal_path = WORK / s / "calibration" / "compy_gain.json"
    cal = json.loads(cal_path.read_text()) if cal_path.exists() else {}
    rec.update(gain_compy=cal.get("gain"), gain_compy_std=cal.get("gain_std"),
               gain_events=len(cal.get("events_used", [])), calibration_error=cal.get("error"))  # fmt: skip
    if not summ:
        rec["status"] = "no compliance (stage B: no usable segments)"
        return rec
    rec["gain_pressure"] = summ.get("gains", {}).get("pressure")
    label = result_label(summ)
    if label is None:
        rec["status"] = "no compliance (gates)"
        return rec
    r = summ["results"][label]
    d = np.load(RESULTS / s / f"{s}_compliance_{label}.npz")
    m = (d["freqs"] >= d["band"][0] - 1e-9) & (d["freqs"] <= d["band"][1] + 1e-9)
    full = d["compliance"][m]
    # Bins no window kept (NaN, exclusive gate) have no deviation: a month with
    # one is left out, and a bin empty in the full stack is empty in every month.
    ok = np.isfinite(full)
    months = [np.array(v["compliance"]) for v in r["monthly"].values()
              if len(v["compliance"]) == m.sum() and v["n"] >= 30
              and np.isfinite(np.asarray(v["compliance"], float)[ok]).all()]  # fmt: skip
    dev = [float(np.median(x[ok] / full[ok]) - 1) for x in months]
    rec.update(gain_source=label, gain_used=r["gain"], band=r["band_hz"], threshold=r["threshold"],
               coherence=r["median_coherence_in_band"], rel_error=r["median_relative_uncertainty"],
               months=len(months), monthly_dev=[min(dev), max(dev)] if dev else None,
               eta=dict(freqs=d["freqs"][m].tolist(), eta=full.tolist()))  # fmt: skip
    if rec["n_windows"] < MIN_WINDOWS:
        rec["status"] = f"rejected: {rec['n_windows']} windows < {MIN_WINDOWS}"
        return rec
    if not usable(s):
        rec["status"] = "compliance only (inversion pending or failed)"
        return rec
    rec["status"] = "inverted" + (" (uncalibrated gain)" if label == "nominal" else "")
    variant = main_variant(s)
    post, column = load_posterior(s)
    prior, _ = load_posterior(s, "prior")
    main, _ = load_posterior(s, "main")
    j = json.loads((RESULTS / s / "inversion" / f"{s}_{variant}.json").read_text())
    flat, names = post.flat(), post.names
    vs = post.vs_draws(DEPTHS, 4000)
    rec.update(inversion=variant, chi2=j["chi2"]["median"], n_data=j["n_data"],
               rhat=j["max_rhat"], ess=j["min_ess"],
               crust1_sediment=column["sediment_thickness"], crust1_moho=column["moho_depth"],
               vs=q3(vs).tolist(), serp=q3(ci.serpentinization(vs)).tolist())  # fmt: skip
    for key, name in (("vp_vs", "vp_vs"), ("sediment", "sediment_thickness"),
                      ("moho", "moho_depth")):  # fmt: skip
        if name in names:
            rec[key] = q3(flat[:, names.index(name)]).tolist()
    if "quality" in j:  # ComPy 1.3: label, resolved range and per-parameter resolution
        rec.update(quality=j["quality"]["label"], quality_reasons=j["quality"]["reasons"],
                   resolved_from=j.get("resolved_from_m"), resolved_to=j.get("resolved_to_m"),
                   resolution=j.get("resolution"))  # fmt: skip
    if "gain" in names:
        rec["gain_sampled"] = (q3(flat[:, names.index("gain")]) * r["gain"]).tolist()
    if prior is not None:
        qp = q3(prior.vs_draws(DEPTHS, 4000))
        qv = np.array(rec["vs"])
        rec["width_ratio"] = ((qv[2] - qv[0]) / (qp[2] - qp[0])).tolist()
    if main is not None:
        jm = json.loads((RESULTS / s / "inversion" / f"{s}_main.json").read_text())
        rec.update(
            vs_main=q3(main.vs_draws(DEPTHS, 4000)).tolist(),
            chi2_main=jm["chi2"]["median"],
        )
    model = post.model.layers(np.median(flat, axis=0))
    z, kern = ci.vs_kernels(post.data.depth, post.data.freqs[:1], model)
    rec["sens50"], rec["sens90"] = (
        float(ci.sensitivity_depth(z, kern[0], f)) for f in (0.5, 0.9)
    )
    return rec


def main():
    """Command-line entry point."""
    c = coords()
    recs = [station_record(s, c) for s in STATIONS]
    inv = [s for s, r in zip(STATIONS, recs) if r["status"].startswith("inverted")]
    calibrated = [s for s, r in zip(STATIONS, recs) if r["status"] == "inverted"]
    pooled = {}
    if calibrated:
        draws = np.concatenate(
            [load_posterior(s)[0].vs_draws(DEPTHS, 1500) for s in calibrated]
        )
        pooled["vs"] = q3(draws).tolist()
        pooled["serp"] = q3(ci.serpentinization(draws)).tolist()
        mains = [load_posterior(s, "main")[0] for s in calibrated]
        mains = [m for m in mains if m is not None]
        if mains:
            pooled["vs_main"] = q3(
                np.concatenate([m.vs_draws(DEPTHS, 1500) for m in mains])
            ).tolist()
            pooled["n_main"] = len(mains)
        crust1 = []
        for s in calibrated:
            m = ci.crust1_model(load_posterior(s)[1])
            tops = np.concatenate([[0.0], np.cumsum(m[:-1, 0])])
            crust1.append(m[np.searchsorted(tops, DEPTHS, side="right") - 1, 3])
        pooled["crust1_vs"] = np.mean(crust1, axis=0).tolist()
    out = dict(
        depths=DEPTHS.tolist(),
        stations=recs,
        inverted=inv,
        calibrated=calibrated,
        pooled=pooled,
    )
    (RESULTS / "tables").mkdir(parents=True, exist_ok=True)
    (RESULTS / "tables" / "report_numbers.json").write_text(
        json.dumps(out, indent=1, default=float)
    )
    for r in recs:
        print(r["station"], r["status"])


if __name__ == "__main__":
    main()
