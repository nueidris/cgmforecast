#!/usr/bin/env python3
"""Measure two isolated ReplaceBG runs on Linux; no fitting occurs until invoked.

Run from the package root after preparing the frozen training targets:
  python3 scripts/measure-replacebg-workers.py --workers 2 --output-dir /private/path

The sampled aggregate RSS can miss short peaks and counts shared pages once per
process. The two RDS files may contain sensitive data; keep them private.
"""

import argparse
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import time


THREAD_LIMITS = (
    "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS",
    "R_DATATABLE_NUM_THREADS",
)


def process_group_rss(pgid):
    """Sum current RSS for the dedicated process group, including workers."""
    total = 0
    count = 0
    page_size = os.sysconf("SC_PAGE_SIZE")
    for entry in Path("/proc").iterdir():
        if not entry.name.isdecimal():
            continue
        try:
            # comm may contain spaces and parentheses; fields after its final
            # closing parenthesis start with state, ppid, pgrp, session.
            stat = (entry / "stat").read_text().rsplit(")", 1)[1].split()
            if int(stat[2]) != pgid:
                continue
            resident_pages = int((entry / "statm").read_text().split()[1])
        except (OSError, ValueError, IndexError):
            continue  # Processes can exit between listing and reading /proc.
        total += resident_pages * page_size
        count += 1
    return total, count


def measure(workers, output, interval, rscript):
    env = os.environ.copy()
    env["CGMFORECAST_WORKERS"] = str(workers)
    for name in THREAD_LIMITS:
        env[name] = "1"
    started = time.monotonic()
    with output.with_suffix(".log").open("x") as log:
        proc = subprocess.Popen(
            [rscript, "scripts/run-replacebg-parallel-case.R", str(output)],
            env=env,
            stdin=subprocess.DEVNULL,
            stdout=log,
            stderr=subprocess.STDOUT,
            start_new_session=True,
        )
    peak_rss = 0
    peak_processes = 0
    try:
        while True:
            rss, count = process_group_rss(proc.pid)
            peak_rss = max(peak_rss, rss)
            peak_processes = max(peak_processes, count)
            if proc.poll() is not None:
                break
            time.sleep(interval)
    except BaseException:
        os.killpg(proc.pid, signal.SIGTERM)
        proc.wait()
        raise
    elapsed = time.monotonic() - started
    return {
        "workers": workers,
        "elapsed_seconds": round(elapsed, 3),
        "peak_aggregate_rss_bytes": peak_rss,
        "peak_process_count": peak_processes,
        "exit_code": proc.returncode,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, required=True,
                        help="number of workers in the parallel run (at least 2)")
    parser.add_argument("--output-dir", type=Path, required=True,
                        help="private directory for result RDS files")
    parser.add_argument("--interval", type=float, default=0.05,
                        help="RSS sampling interval in seconds (default: 0.05)")
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    if args.workers < 2 or not (0 < args.interval <= 10):
        parser.error("--workers must be at least 2 and --interval in (0, 10]")
    if not Path("/proc/self/statm").exists():
        parser.error("Linux /proc is required")
    if not Path("scripts/run-replacebg-parallel-case.R").is_file():
        parser.error("run from the package root with the case script available")

    os.umask(0o077)
    args.output_dir.mkdir(parents=True, exist_ok=True, mode=0o700)
    if args.output_dir.stat().st_mode & 0o077:
        parser.error("output directory must not be accessible by group or others")
    outputs = [args.output_dir / f"workers-{n}.rds" for n in (1, args.workers)]
    if any(path.exists() for path in outputs):
        parser.error("result file already exists; choose a new output directory")
    report = {
        "logical_cpus": len(os.sched_getaffinity(0)),
        "sample_interval_seconds": args.interval,
        "rss_note": "sampled sum of RSS; shared pages are counted per process",
        "runs": [],
    }
    for workers, output in zip((1, args.workers), outputs):
        result = measure(workers, output, args.interval, args.rscript)
        report["runs"].append(result)
        print(f"Finished {workers} worker(s) in {result['elapsed_seconds']} s.",
              file=sys.stderr)
        if result["exit_code"] != 0 or not output.is_file():
            print(json.dumps(report, indent=2))
            print("Run failed or did not produce its result file.", file=sys.stderr)
            return 1
    print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
