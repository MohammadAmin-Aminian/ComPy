# SPDX-License-Identifier: GPL-3.0-only
"""Run Stage E for every station whose compliance is ready, as results arrive.

A station is ready when results/<STA>/<STA>_summary.json is older than 30 s
and not older than its logs/c_compliance_<STA>.log (a rerun of stage C has
not started since); it is inverted once (variant auto, the ComPy 1.3
inversion, unless --variants names others). Stations listed with --redo-dc first rerun stages D and C.
Stops when all stations in config.STATIONS are inverted, have failed, or are
held by another queue, or after --max-hours. A failed station is retried by the
next call.
"""

import argparse
import os
import subprocess
import sys
import time
from pathlib import Path

from config import RESULTS, ROOT, STATIONS

try:
    import fcntl
except ImportError:  # Windows: the lock file itself is the lock
    fcntl = None

HERE = Path(__file__).resolve().parent
ENV = dict(os.environ, MPLBACKEND="Agg", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
           VECLIB_MAXIMUM_THREADS="1")  # fmt: skip


def run(args, log):
    """Run a script with its output in a log file; return the exit code."""
    (ROOT / "logs").mkdir(parents=True, exist_ok=True)
    with open(ROOT / "logs" / log, "w") as fh:
        return subprocess.run([sys.executable, *args], cwd=HERE, env=ENV, stdout=fh,
                              stderr=subprocess.STDOUT).returncode  # fmt: skip


def ready(station):
    """True when a station's compliance result is finished."""
    summary = RESULTS / station / f"{station}_summary.json"
    log = ROOT / "logs" / f"c_compliance_{station}.log"
    if not (summary.exists() and log.exists()):
        return False
    age = time.time() - summary.stat().st_mtime
    # A log newer than the summary means stage C is running again: the summary is old.
    return age > 30 and log.stat().st_mtime - summary.stat().st_mtime < 30


def take(lock):
    """Open and lock a station's lock file; None when another running queue holds it.

    The system releases the lock when its queue ends, also after a crash, so a
    file left by a stopped queue does not block the station.
    """
    if fcntl is None:  # no flock: a file left by a crash must be deleted by hand
        try:
            return lock.open("x")
        except FileExistsError:
            return None
    handle = lock.open("a")
    try:
        fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        handle.close()
        return None
    return handle


def main():
    """Command-line entry point."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--processes", type=int, default=6)
    parser.add_argument("--redo-dc", nargs="*", default=[])
    parser.add_argument("--max-hours", type=float, default=12)
    parser.add_argument("--variants", nargs="+", default=["auto"])
    parser.add_argument(
        "--reverse", action="store_true", help="take stations from the end"
    )
    args = parser.parse_args()
    for s in args.redo_dc:
        code = run(["d_calibrate.py", s], f"d_calibrate_{s}.log") or run(["c_compliance.py", s],
                                                                       f"c_compliance_{s}.log")  # fmt: skip
        print(f"{time.strftime('%H:%M:%S')} {s} redo D/C exit {code}", flush=True)
    done = {
        s
        for s in STATIONS
        if (RESULTS / s / "inversion" / f"{s}_{args.variants[0]}.json").exists()
    }
    t_end = time.time() + 3600 * args.max_hours
    order = list(reversed(STATIONS)) if args.reverse else list(STATIONS)
    failed, taken = set(), set()
    while len(done | failed | taken) < len(STATIONS) and time.time() < t_end:
        todo = [s for s in order if s not in done | failed | taken and ready(s)]
        if not todo:
            time.sleep(60)
            continue
        s = todo[0]
        lock = RESULTS / s / "inversion" / f".{args.variants[0]}.lock"
        lock.parent.mkdir(parents=True, exist_ok=True)
        # Several queues may run; the lock gives each station to one.
        handle = take(lock)
        if handle is None:
            taken.add(s)
            print(f"{time.strftime('%H:%M:%S')} {s} held by another queue", flush=True)
            continue
        with handle:
            if (RESULTS / s / "inversion" / f"{s}_{args.variants[0]}.json").exists():
                done.add(s)  # another queue finished it meanwhile
                continue
            code = run(["e_invert.py", s, *args.variants, "--processes", str(args.processes)],
                       f"e_invert_{s}.log")  # fmt: skip
        (done if code == 0 else failed).add(s)
        print(f"{time.strftime('%H:%M:%S')} {s} inversion exit {code}", flush=True)
    print("INVERSIONS_DONE", sorted(done), flush=True)
    if failed:
        print("INVERSIONS_FAILED", sorted(failed), flush=True)
    if taken:
        print("INVERSIONS_HELD_BY_OTHER_QUEUES", sorted(taken), flush=True)


if __name__ == "__main__":
    main()
