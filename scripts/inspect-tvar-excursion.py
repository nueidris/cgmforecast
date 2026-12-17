"""Summarize filtered coefficient movement in the private real training trace."""
import argparse
import csv
from pathlib import Path

import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trace", type=Path)
    parser.add_argument("fit_directory", type=Path)
    args = parser.parse_args()
    with args.trace.open() as stream:
        rows = list(csv.DictReader(stream))
    elapsed = np.array([float(row["elapsed_minutes"]) for row in rows])
    if not np.all(np.diff(elapsed) == 5):
        raise ValueError("The selected trace must be continuous at five-minute spacing.")
    with (args.fit_directory / "design-manifest.csv").open() as stream:
        design = next(csv.DictReader(stream))
    glucose = np.array([float(row["glucose_mg_dl"]) for row in rows])
    y = (glucose - float(design["center"])) / float(design["scale"])
    for p in (1, 6):
        with np.load(args.fit_directory / f"p{p}.npz") as draws:
            phi = draws["phi"].astype(float).reshape(-1, p)
            rho = np.exp(-5 * np.log(2) / draws["half_life"].astype(float).reshape(-1))
            stationary = (draws["s"].astype(float).reshape(-1)**2 / p)[:, None, None] * np.eye(p)
            sigma = draws["sigma"].astype(float).reshape(-1)
            intercept = draws["intercept"].astype(float).reshape(-1)
        mean = np.zeros_like(phi)
        cov = stationary.copy()
        moves = {"quiet": [], "excursion": []}
        for i in range(p, len(y)):
            x = y[i-p:i][::-1]
            predicted = rho[:, None] * mean
            cov = rho[:, None, None]**2 * cov + (1-rho**2)[:, None, None] * stationary
            cross = cov @ x
            obs_var = sigma**2 + cross @ x
            error = y[i] - intercept - (phi + predicted) @ x
            updated = predicted + cross * (error / obs_var)[:, None]
            cov -= cross[:, :, None] * cross[:, None, :] / obs_var[:, None, None]
            key = rows[i]["history_class"]
            if key in moves:
                moves[key].append(np.sqrt(np.mean((updated - mean)**2, axis=1)))
            mean = updated
        for key, group in moves.items():
            print(f"p={p} {key} n={len(group)} "
                  f"median_filtered_rms_move={np.median(group):.6g}")


if __name__ == "__main__":
    main()
