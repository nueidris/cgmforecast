#!/usr/bin/env python3
"""Measure two concurrent, isolated TV-AR fits on one GPU.

Run from the package root: python scripts/measure-tvar-workers.py INPUT OUTPUT
    [fit-tvar-endpoint.py options]. INPUT contains the private training design;
OUTPUT must not exist. Set TVAR_PYTHON to the GPU Python interpreter.
"""
import csv
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time


def gpu():
    out = subprocess.check_output([
        "nvidia-smi", "--id=0", "--query-gpu=utilization.gpu,memory.used,memory.total",
        "--format=csv,noheader,nounits"], text=True)
    return [int(x.strip()) for x in out.strip().split(",")]


def rss(pid):
    try:
        for line in Path(f"/proc/{pid}/status").read_text().splitlines():
            if line.startswith("VmRSS:"):
                return int(line.split()[1])
    except FileNotFoundError:
        pass
    return 0


def main():
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    source, dest = map(Path, sys.argv[1:3])
    dest.mkdir(mode=0o700, parents=True, exist_ok=False)
    env = os.environ.copy()
    env.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    python = env.get("TVAR_PYTHON", sys.executable)
    processes, logs = [], []
    baseline = gpu()
    started = time.monotonic()
    try:
        for order in (1, 6):
            work = dest / f"p{order}"
            work.mkdir(mode=0o700)
            for name in ("initial-design.csv", "design-manifest.csv"):
                shutil.copyfile(source / name, work / name)
            log = (work / "fit.log").open("w")
            logs.append(log)
            processes.append(subprocess.Popen(
                [python, "scripts/fit-tvar-endpoint.py", str(work), str(order),
                 *sys.argv[3:]], stdout=log, stderr=subprocess.STDOUT, env=env))
        with (dest / "samples.csv").open("w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["elapsed_seconds", "p1_rss_kib", "p6_rss_kib",
                             "combined_rss_kib", "gpu_util_percent", "device_used_mib",
                             "device_total_mib"])
            while any(p.poll() is None for p in processes):
                memory = [rss(p.pid) for p in processes]
                writer.writerow([round(time.monotonic() - started, 2), *memory,
                                 sum(memory), *gpu()])
                f.flush()
                time.sleep(1)
        statuses = [p.wait() for p in processes]
    finally:
        for p in processes:
            if p.poll() is None:
                p.terminate()
                p.wait()
        for log in logs:
            log.close()
    with (dest / "samples.csv").open() as f:
        samples = list(csv.DictReader(f))
    print(f"baseline_device_mib={baseline[1]} wall_seconds={time.monotonic()-started:.2f} "
          f"peak_combined_rss_kib={max(int(r['combined_rss_kib']) for r in samples)} "
          f"peak_device_mib={max(int(r['device_used_mib']) for r in samples)} "
          f"peak_gpu_util_percent={max(int(r['gpu_util_percent']) for r in samples)} "
          f"statuses={statuses}")
    if any(statuses):
        raise SystemExit("At least one fit failed; inspect the individual fit logs.")


if __name__ == "__main__":
    main()
