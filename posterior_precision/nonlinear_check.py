"""Nonlinear delta-CP block bootstrap on compact counts, never on individual rows."""
import argparse
import csv
import json
import math
from pathlib import Path
import time

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.special import logsumexp

from estimators import aggregate, log_bias, quantile, solve

HERE = Path(__file__).resolve().parent


def main(replicates=100):
    results = HERE / "results"
    output = results / "nonlinear_delta_bootstrap.csv"
    if output.exists():
        raise RuntimeError("Nonlinear check already exists; preserve it or choose a fresh analysis folder")
    meta = json.loads((HERE / "cache/metadata.json").read_text())
    edges = np.load(HERE / "cache/axes.npz")["delta_cp"]
    grid = (edges[:-1]+edges[1:])/2
    counts = np.memmap(HERE / "cache/delta_counts.bin", dtype=np.uint32,
                       mode="r", shape=(12000, len(grid)))
    logpsi = log_bias(grid, meta["centers"], meta["width"])
    f, _ = solve(logpsi, counts.sum(axis=0), -np.log(meta["z"]))
    quantiles = [(sigma, side, q) for sigma in [1,3,5]
                 for side,q in [("lower",.5*math.erfc(sigma/math.sqrt(2))),
                                ("upper",1-.5*math.erfc(sigma/math.sqrt(2)))]]
    generator = np.random.default_rng(20261119)
    records, checks = [], []
    start = time.monotonic()
    with (results / "credible_boundaries.csv").open() as stream:
        reference = list(csv.DictReader(stream))
    for length in [100000, 200000]:
        batches = aggregate(counts, length//10000).reshape(60, -1, len(grid)).astype(float)
        m = batches.shape[1]
        multiplicities = generator.multinomial(m, np.full(m,1/m), size=(replicates,60))
        pooled = np.zeros((replicates, len(grid)))
        for window in range(60):
            pooled += multiplicities[:,window] @ batches[window]
        for iteration, c in enumerate(pooled):
            fit, diagnostic = solve(logpsi, c, f)
            logw = -logsumexp(logpsi+fit, axis=1)
            p = c*np.exp(logw-logw.max())
            p /= p.sum()
            record = dict(block_entries=length, replicate=iteration, mean=float(grid @ p),
                          **{f"q{sigma}_{side}": quantile(p, edges,q)[0] for sigma,side,q in quantiles},
                          newton_iterations=diagnostic["iterations"], max_score=diagnostic["max_score"])
            records.append(record)
            if iteration % 20 == 0:
                print(f"{length}: replicate {iteration+1}/{replicates}", flush=True)
        selected = [r for r in records if r["block_entries"]==length]
        for sigma,side,q in quantiles:
            values = np.array([r[f"q{sigma}_{side}"] for r in selected])
            ref = next(r for r in reference if r["observable"]=="delta_cp" and
                       int(r["block_entries"])==length and int(r["sigma"])==sigma and r["side"]==side)
            sd = float(values.std(ddof=1))
            checks.append(dict(block_entries=length, sigma=sigma, side=side,
                               nonlinear_bootstrap_sd=sd,
                               linearized_mcse=float(ref["mcse_linearized"]),
                               sd_ratio=sd/float(ref["mcse_linearized"]),
                               bootstrap_mean_boundary=float(values.mean()),
                               full_data_boundary=float(ref["estimate"]),
                               empirical_025=float(np.quantile(values,.025)),
                               empirical_975=float(np.quantile(values,.975)),
                               replicates=replicates))
    for path, rows in [(output, records), (results / "nonlinear_delta_validation.csv", checks)]:
        with path.open("x", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    fig, axes = plt.subplots(1,2,figsize=(12,5))
    for ax,length in zip(axes, [100000,200000]):
        selected = [r for r in checks if r["block_entries"]==length]
        locations = np.arange(len(selected))
        ax.bar(locations-.16, [r["linearized_mcse"] for r in selected], .32, label="Linearized MCSE")
        ax.bar(locations+.16, [r["nonlinear_bootstrap_sd"] for r in selected], .32, label=f"Nonlinear bootstrap SD ({replicates})")
        ax.set_xticks(locations, [f"{r['sigma']} sigma\n{r['side']}" for r in selected], fontsize=8)
        ax.set(title=f"delta_CP, {length:,}-entry batches", ylabel="Boundary uncertainty (rad)")
        ax.legend(fontsize=8)
        ax.grid(axis="y", alpha=.2)
    fig.suptitle("Compressed estimating equations re-solved in every replicate; no fixed-weight bootstrap")
    fig.tight_layout()
    fig.savefig(HERE / "plots/nonlinear_delta_bootstrap.pdf")
    plt.close(fig)
    (results / "nonlinear_bootstrap_method.json").write_text(json.dumps(dict(
        replicates_per_block_length=replicates, seed=20261119, seconds=time.monotonic()-start,
        method="Resample equal-length, non-overlapping batches independently within each window, "
               "pool all five jobs' batches; solve equal-population umbrella equations for each replicate; "
               "evaluate normalized delta-CP histogram.",
        approximation="4096-bin delta-CP counts with center-evaluated biases; validates delta only, not sine near -1 or Jarlskog.",
        limitations="Batches treated as independent, no new exploration, no guarantee at 5sigma. "
                    "100 bootstrap replicates give roughly 7% relative noise on an approximately Gaussian SD estimate."
    ), indent=2))
    print("Elapsed seconds:", time.monotonic()-start, flush=True)
    print(json.dumps(checks,indent=2), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--replicates", type=int, default=100)
    args = parser.parse_args()
    if args.replicates < 2:
        parser.error("At least two bootstrap replicates required")
    main(args.replicates)
