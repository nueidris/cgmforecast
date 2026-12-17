"""Fit and time one isolated identity TV-AR initial-stage GPU pilot."""
import argparse
import csv
import json
import os
from pathlib import Path
import sys
import time

import numpy as np
import tensorflow as tf

# The local GPU Python build may keep TFP in a separate package directory.
if os.environ.get("TVAR_TFP_SITE"):
    sys.path.append(os.environ["TVAR_TFP_SITE"])
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "inst" / "python"))
from tvar_gpu import build_constants, configure_gpu, fit_hmc


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("order", type=int, choices=(1, 6))
    parser.add_argument("--rows", type=int, help="Optional initial-prefix timing subset")
    parser.add_argument("--burnin", type=int, default=30)
    parser.add_argument("--draws", type=int, default=40)
    parser.add_argument("--leapfrog", type=int, default=5)
    parser.add_argument("--map-iterations", type=int, default=50)
    parser.add_argument("--prior-scale", type=float, default=0.02)
    parser.add_argument("--priors", type=Path,
        default=Path("outputs/tvar-prior-calibration/priors.csv"))
    parser.add_argument("--vram-mib", type=int, default=2400)
    args = parser.parse_args()

    with args.priors.open() as handle:
        prior = next(row for row in csv.DictReader(handle)
                     if row["family"] == "tighter" and int(row["order"]) == args.order and
                     float(row["s_halfnormal_scale"]) == args.prior_scale)
    gpu = configure_gpu(args.vram_mib)
    with (args.directory / "design-manifest.csv").open() as handle:
        manifest = next(csv.DictReader(handle))
    data = np.loadtxt(args.directory / "initial-design.csv", delimiter=",", skiprows=1)
    center, scale = float(manifest["center"]), float(manifest["scale"])
    prior_center, prior_scale = float(prior["center"]), float(prior["scale"])
    # Transform the same permitted rows to the calibration's frozen units.
    series = (data[:, [0] + list(range(2, 2 + args.order))] * scale
              + center - prior_center) / prior_scale
    series = series[:args.rows]
    resets = np.flatnonzero(data[:len(series), 1])
    pacf = np.zeros(args.order)
    pacf[0] = float(prior["pacf1_atanh_mean"])
    pacf_sd = [float(x) for x in prior["pacf_atanh_sds"].split(";")]
    print(f"GPU TV-AR({args.order}), {len(series)} initial rows, seed 20261213", flush=True)
    started = time.monotonic()
    with tf.device("/GPU:0"):
        const = build_constants(series[:, 0], series[:, 1:], resets)
        fit = fit_hmc(
            const, args.prior_scale, num_burnin=args.burnin, num_results=args.draws,
            num_leapfrog_steps=args.leapfrog, seed=20261213,
            map_max_iterations=args.map_iterations,
            intercept_sd=float(prior["intercept_sd"]), pacf_mean=pacf, pacf_sd=pacf_sd,
            sigma_log_mean=float(prior["log_sigma_mean"]),
            sigma_log_sd=float(prior["log_sigma_sd"]),
            half_life_median=np.exp(float(prior["log_half_life_minutes_mean"])),
            half_life_log_sd=float(prior["log_half_life_sd"]),
        )
    stem = args.directory / f"p{args.order}"
    np.savez_compressed(stem.with_suffix(".npz"), raw_draws=fit["raw_samples"],
                        **fit["natural"])
    draws, chains = fit["natural"]["s"].shape
    with stem.with_suffix(".csv").open("w") as handle:
        writer = csv.writer(handle)
        writer.writerow(["iteration", "chain", "s", "H_minutes", "sigma", "sigma_mg_dl"])
        for i in range(draws):
            for j in range(chains):
                s, h, sigma = [fit["natural"][k][i, j] for k in ("s", "half_life", "sigma")]
                writer.writerow([i+1, j+1, s, h, sigma, sigma * prior_scale])
    diagnostics = {k: fit[k] for k in ("accept_rate", "n_divergent", "map_converged", "map_iterations")}
    diagnostics["map_candidates"] = fit.get("map_candidates", [])
    diagnostics["precision"] = str(fit["raw_samples"].dtype)
    diagnostics.update(order=args.order, rows=len(series), elapsed_seconds=time.monotonic()-started,
                       gpu=gpu, burnin=args.burnin, draws=draws, chains=chains,
                       leapfrog=args.leapfrog, prior=prior)
    for phase in ("map_seconds", "hessian_seconds", "hmc_seconds"):
        diagnostics[phase] = fit[phase]
    stem.with_suffix(".json").write_text(json.dumps(diagnostics, indent=2) + "\n")
    print(json.dumps(diagnostics), flush=True)


if __name__ == "__main__":
    main()
