# SPDX-License-Identifier: GPL-3.0-only
"""Stage B: clean one station's 1.25 Hz data for compliance (ComPy 1.2.2).

Order (Aminian et al. 2025, Fig. 2, adapted for unattended processing):
  1. Common coverage of the Z, 1, 2 and pressure channels; segments shorter than MIN_SEGMENT_H
     are skipped.
  2. Earthquake spans from the USGS catalogue, M >= 5.85, 1.5 days per
     magnitude unit (Deen et al. 2017; thesis 3.1.3), as the union of the
     spans of all events (an aftershock does not shorten its mainshock's span).
  3. Periodic-transient (glitch) detection per DEGLITCH_BLOCK_D-day block on
     each channel; a stacked template is subtracted only when the fold
     strength reaches DEGLITCH_MIN_STRENGTH.
  4. Hourly tilt angles (TiSKitPy CleanRotator, hours with earthquakes
     skipped), median smoothed over ROT_SMOOTH_H hours and applied per sample.
  5. Local events by recursive STA/LTA on the rotated vertical.
  6. Removal of horizontal-coherent noise from the vertical in equal windows of at most
     CLEAN_WINDOW_H hours, transfer functions estimated outside the union of
     the earthquake and local-event spans.
Pressure is never modified except by step 3 (if a transient is detected).

Outputs in work/<STA>/clean/: segment MiniSEED files, spans.json,
tilt_hourly.csv, deglitch.json, summary.json.
"""

import argparse
import json
import sys
import warnings

import numpy as np
from config import CATALOG, CHANNELS, COMPY, DEGLITCH, WORK, P, Z
from obspy import Stream, UTCDateTime, read, read_events

sys.path.insert(0, str(COMPY))

import tiskitpy as tiskit  # noqa: E402

import compy  # noqa: E402
import compy.cleaning as cleaning  # noqa: E402

MIN_SEGMENT_H = 13
DEGLITCH_BLOCK_D = 15
DEGLITCH_MIN_STRENGTH = 2.0
ROT_SMOOTH_H = 24
ROT_LIMIT_DEG = 20.0
CLEAN_WINDOW_H = 24
EQ_MINMAG = 5.85
EQ_DAYS_PER_MAG = 1.5
CATALOG_MARGIN_D = 30  # the catalogue must hold an event this close to each end of the data


def load_segments(station):
    """Load a station's stage A data as segments common to all channels."""
    files = sorted((WORK / station / "phys").glob(f"{station}.*.mseed"))
    st = Stream()
    for f in files:
        st += read(str(f))
    st.merge(method=0)
    for tr in st:  # non-finite samples from response removal become gaps
        if not np.all(np.isfinite(tr.data)):
            tr.data = np.ma.masked_invalid(tr.data)
    intervals = None
    for channel in CHANNELS:
        parts = [
            (tr.stats.starttime, tr.stats.endtime)
            for tr in st.select(channel=channel).split()
        ]
        if intervals is None:
            intervals = parts
            continue
        intervals = [
            (max(a0, b0), min(a1, b1))
            for a0, a1 in intervals
            for b0, b1 in parts
            if min(a1, b1) - max(a0, b0) > 0
        ]
    segments = []
    for start, end in intervals or []:
        if end - start < MIN_SEGMENT_H * 3600:
            continue
        seg = st.slice(start, end).split()
        seg.traces = [tr for tr in seg if tr.stats.npts > 0]
        if sorted(tr.stats.channel for tr in seg) == sorted(CHANNELS):
            for tr in seg:
                tr.data = tr.data.astype(np.float64)
            segments.append(seg)
    return segments


def overlaps(t0, t1, spans):
    """True if a time span overlaps any of ``spans``."""
    return any(s < t1 and e > t0 for s, e in spans)


def deglitch(seg, eq_spans):
    """Detect periodic transients per block and subtract those that are strong enough."""
    report = []
    t_start, t_end = seg[0].stats.starttime, seg[0].stats.endtime
    block = DEGLITCH_BLOCK_D * 86400
    for tr in seg:
        t0 = t_start
        while t0 < t_end:
            t1 = min(t0 + block, t_end)
            if t_end - t1 < 3 * 86400:
                t1 = t_end  # a tail shorter than 3 d is treated with this block
            part = tr.slice(t0, t1)
            if part.stats.npts * part.stats.delta < 3 * 86400:
                # only a segment shorter than 3 d: too few cycles to stack
                report.append({"channel": tr.stats.channel, "start": str(t0), "end": str(t1),
                               "period_s": None, "strength": None, "applied": False,
                               "reason": "shorter than 3 d: not tested"})  # fmt: skip
                break
            detect = part.copy()
            detect.detrend("linear")
            if tr.stats.channel != P:
                detect.differentiate()
                detect.differentiate()
            detect.filter("bandpass", freqmin=0.002, freqmax=0.3, zerophase=True)
            found = cleaning.periodic_template(
                detect,
                period_range=(3596.0, 3604.0),
                period_step=0.02,
                exclude=eq_spans,
            )
            entry = {
                "channel": tr.stats.channel,
                "start": str(t0),
                "end": str(t1),
                "period_s": found.period,
                "strength": found.strength,
                "applied": False,
            }
            if found.strength >= DEGLITCH_MIN_STRENGTH:
                disp = part.copy()
                disp.detrend("linear")
                disp.filter("highpass", freq=0.001, zerophase=True)
                template = cleaning.periodic_template(
                    disp,
                    period_range=(found.period - 0.05, found.period + 0.05),
                    period_step=0.01,
                    exclude=eq_spans,
                )
                fs = tr.stats.sampling_rate
                i0 = int(round((t0 - t_start) * fs))
                times = t0.timestamp + np.arange(part.stats.npts) / fs
                tr.data[i0 : i0 + part.stats.npts] -= template.evaluate(times)
                entry.update(applied=True, template_rms=float(np.std(template.template)),
                             data_rms=float(np.std(disp.data)))  # fmt: skip
            report.append(entry)
            t0 = t1
    return report


def hourly_tilt(seg, eq_spans, failures=None):
    """Hourly tilt angle, azimuth and variance reduction, skipping earthquakes.

    An hour whose estimate raises is left out. ``failures`` (a dict), when
    given, receives ``tried`` and ``failed`` (hours) and ``first_error``.
    """
    rows = []
    tried, failed, first_error = 0, 0, None
    for window in compy.split_stream(seg.select(component="[Z12]"), 3600):
        t0 = window[0].stats.starttime
        if overlaps(t0, t0 + 3600, eq_spans):
            continue
        tried += 1
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                rot = tiskit.CleanRotator(window, remove_eqs=False, verbose=False)
        except Exception as exc:
            failed += 1
            first_error = first_error or f"{t0}: {exc!r}"
            continue
        if np.isfinite(rot.angle) and rot.angle <= ROT_LIMIT_DEG:
            rows.append((t0 + 1800, float(rot.angle), float(rot.azimuth % 360),
                         float(rot.variance_reduction)))  # fmt: skip
    if failures is not None:
        failures.update(tried=tried, failed=failed, first_error=first_error)
    return rows


def as_timespans(spans):
    """TiSKitPy TimeSpans covering the union of the pairs, or None if empty.

    The pairs are merged first: TiSKitPy 2.x would end a span at the end of a
    later, shorter span that lies inside it.
    """
    spans = cleaning.merge_spans(spans)
    if not spans:
        return None
    return tiskit.TimeSpans(
        start_times=[s for s, _ in spans], end_times=[e for _, e in spans]
    )


def earthquake_mask(first, last):
    """Earthquake spans for data from ``first`` to ``last`` and a record of the catalogue.

    The catalogue is config.CATALOG (written by fetch_catalog.py). If that file
    is missing, the events are requested from the USGS; if the request fails,
    or if the catalogue does not reach both ends of the data, stage B stops:
    it never continues without an earthquake mask.
    """
    longest = 86400 * EQ_DAYS_PER_MAG * (9.5 - EQ_MINMAG)
    if CATALOG.is_file():
        catalog, source = read_events(str(CATALOG), format="QUAKEML"), CATALOG.name
    else:
        from obspy.clients.fdsn import Client

        print(f"{CATALOG} not found: requesting the events from the USGS",
              file=sys.stderr, flush=True)  # fmt: skip
        try:
            catalog = Client("USGS").get_events(
                starttime=first - longest, endtime=last, minmagnitude=EQ_MINMAG
            )
        except Exception as exc:
            raise SystemExit(
                f"no earthquake catalogue: {CATALOG} is missing and the USGS request "
                f"failed ({exc!r}); run fetch_catalog.py"
            ) from exc
        source = "USGS request (not saved)"
    spans = cleaning.earthquake_spans(catalog, EQ_MINMAG, EQ_DAYS_PER_MAG)
    origins = [e.preferred_origin() or (e.origins or [None])[0] for e in catalog]
    times = sorted(o.time for o in origins if o is not None)
    record = {"catalog": source, "catalog_events": len(catalog),
              "catalog_first_event": str(times[0]) if times else None,
              "catalog_last_event": str(times[-1]) if times else None,
              "earthquake_spans": len(spans)}  # fmt: skip
    margin = CATALOG_MARGIN_D * 86400
    if last - first >= margin and not (
        times and times[0] <= first + margin and times[-1] >= last - margin
    ):
        raise SystemExit(
            f"the earthquake catalogue ({source}: {len(catalog)} events, "
            f"{record['catalog_first_event']} to {record['catalog_last_event']}) does not "
            f"cover the data ({first} to {last}): set CATALOG_SPAN and run fetch_catalog.py"
        )
    return spans, record


def main():
    """Command-line entry point."""
    import logging

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("station")
    args = parser.parse_args()
    logging.disable(logging.INFO)
    station = args.station
    out_dir = WORK / station / "clean"
    out_dir.mkdir(parents=True, exist_ok=True)
    segments = load_segments(station)
    if not segments:
        raise SystemExit(f"{station}: no usable segments")
    first, last = segments[0][0].stats.starttime, segments[-1][0].stats.endtime
    eq_spans, catalog_record = earthquake_mask(first, last)
    all_local, tilt_rows, glitch_rows, seg_info = [], [], [], []
    tilt_tried, tilt_failed, tilt_error, fallbacks = 0, 0, None, []
    for k, seg in enumerate(segments):
        start, end = seg[0].stats.starttime, seg[0].stats.endtime
        print(f"{station} segment {k}: {start} - {end}", flush=True)
        clock = UTCDateTime()
        if DEGLITCH:
            glitch_rows += deglitch(seg, eq_spans)
        print(f"  deglitch {'done' if DEGLITCH else 'skipped (config.DEGLITCH)'} "
              f"{UTCDateTime() - clock:.0f} s", flush=True)  # fmt: skip
        failures = {}
        rows = hourly_tilt(seg, eq_spans, failures)
        print(
            f"  tilt done {UTCDateTime() - clock:.0f} s ({len(rows)} hours)", flush=True
        )
        tilt_rows += rows
        tilt_tried += failures["tried"]
        tilt_failed += failures["failed"]
        tilt_error = tilt_error or failures["first_error"]
        if failures["failed"]:
            print(f"{station} segment {k}: the tilt estimate failed in {failures['failed']} of "
                  f"{failures['tried']} hours; first error {failures['first_error']}",
                  file=sys.stderr, flush=True)  # fmt: skip
        if len(rows) < 3:
            print(f"{station} segment {k}: {len(rows)} tilt estimates, fewer than 3: "
                  "the vertical is not rotated", file=sys.stderr, flush=True)  # fmt: skip
        else:
            seg = cleaning.rotate_smoothly(
                seg, [r[0] for r in rows], [r[1] for r in rows], [r[2] for r in rows],
                ROT_SMOOTH_H,
            )  # fmt: skip
        local = cleaning.sta_lta_spans(seg.select(channel=Z)[0])
        all_local += local
        avoid = as_timespans(eq_spans + local)
        print(f"  rotation + STA/LTA done {UTCDateTime() - clock:.0f} s", flush=True)
        cleaned = compy.remove_coherent_noise(
            seg, CLEAN_WINDOW_H, avoid_spans=avoid, cover_all=True, fallbacks=fallbacks
        )
        print(
            f"  coherent-noise removal done {UTCDateTime() - clock:.0f} s", flush=True
        )
        # MiniSEED cannot store gaps left between cleaning windows.
        cleaned = cleaned.split()
        for tr in cleaned:
            tr.data = tr.data.astype(np.float32)
        path = out_dir / f"{station}_seg{k:02d}.mseed"
        cleaned.write(str(path), format="MSEED", encoding="FLOAT32")
        seg_info.append({"file": path.name, "start": str(start), "end": str(end),
                         "tilt_estimates": len(rows), "rotated": len(rows) >= 3,
                         "local_events": len(local)})  # fmt: skip
    (out_dir / "spans.json").write_text(json.dumps({
        "earthquakes": [[str(s), str(e)] for s, e in eq_spans],
        "local": [[str(s), str(e)] for s, e in all_local],
        "rule": f"USGS M>={EQ_MINMAG}, {EQ_DAYS_PER_MAG} d per magnitude unit "
                "(union of all events); STA/LTA 60/1800 s",
    }, indent=1))  # fmt: skip
    with open(out_dir / "tilt_hourly.csv", "w") as fh:
        fh.write("centre_utc,angle_deg,azimuth_deg,variance_reduction\n")
        for t, a, az, vr in tilt_rows:
            fh.write(f"{t},{a:.5f},{az:.3f},{vr:.5f}\n")
    (out_dir / "deglitch.json").write_text(json.dumps(glitch_rows, indent=1))
    summary = {"station": station, "segments": seg_info,
               "deglitch_applied": sum(r["applied"] for r in glitch_rows),
               "deglitch_blocks": sum(r["strength"] is not None for r in glitch_rows),
               "deglitch_untested": sum(r["strength"] is None for r in glitch_rows),
               "deglitch_enabled": DEGLITCH, **catalog_record,
               "rotation_smoothing_h": ROT_SMOOTH_H, "clean_window_h": CLEAN_WINDOW_H,
               "tilt_hours_tried": tilt_tried, "tilt_hours_failed": tilt_failed,
               "tilt_first_error": tilt_error,
               "cleaning_windows_without_spans": sum(f["kind"] == "without_spans" for f in fallbacks),
               "cleaning_windows_uncleaned": sum(f["kind"] == "uncleaned" for f in fallbacks),
               "created": str(UTCDateTime())}  # fmt: skip
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=1))
    print(json.dumps(summary), flush=True)
    if tilt_tried and tilt_failed == tilt_tried:
        raise SystemExit(f"{station}: the tilt estimate failed in all {tilt_tried} hours "
                         f"(first error {tilt_error}); the vertical was not rotated")  # fmt: skip


if __name__ == "__main__":
    main()
