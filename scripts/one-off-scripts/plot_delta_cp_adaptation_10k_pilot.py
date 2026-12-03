#!/usr/bin/env python3
"""Plot a completed pilot: run with the matplot environment's Python."""

import argparse
import csv
import json
import math
import os
from pathlib import Path
import re
import subprocess
import tempfile


WORKSPACE = Path(__file__).resolve().parents[2]
RUNNER = WORKSPACE / "MaCh3-batch-manager/runners/mpihalf_stat_dcp_adapt_10k"
ROOT_VIEW = Path("/cvmfs/sft.cern.ch/lcg/views/LCG_104/x86_64-el9-gcc11-opt")
GCC_BIN = Path("/cvmfs/sft.cern.ch/lcg/releases/gcc/11.3.0-de683/x86_64-el9/bin")


def extract(runner, destination):
    import ROOT

    ROOT.gROOT.SetBatch(True)
    centers = [(int(i), float(degrees)) for i, degrees, _ in
               (line.split() for line in (runner / "umbrella_centers.txt").read_text().splitlines())]
    manifest = json.loads((runner / "status/burnin_stage_status.json").read_text())
    if not manifest["passed"] or sorted(manifest["completed_task_ids"]) != sorted(i for i, _ in centers):
        raise ValueError("The burn-in manifest does not confirm all windows passed")

    def open_root(path):
        file = ROOT.TFile.Open(str(path), "READ")
        if not file or file.IsZombie() or file.TestBit(ROOT.TFile.kRecovered):
            raise ValueError(f"Cannot read complete ROOT file: {path}")
        return file

    records = []
    for window, center in centers:
        chain_file = open_root(runner / f"output/burnin_window_{window}.root")
        tree = chain_file.Get("posteriors")
        corr = chain_file.Get("CovarianceFolder/xsec_cov_Corr")
        if not tree or not all(tree.GetBranch(name) for name in ("delta_cp", "step", "LogL")) or not corr:
            raise ValueError(f"Missing posterior branches or parameter labels in {chain_file.GetName()}")
        axis = corr.GetXaxis()
        indices = [i - 1 for i in range(1, axis.GetNbins() + 1) if axis.GetBinLabel(i) == "delta_cp"]
        if len(indices) != 1:
            raise ValueError(f"Expected one delta_cp covariance label in {chain_file.GetName()}")
        steps, angles, logl = zip(*[(int(row.step), float(row.delta_cp), float(row.LogL)) for row in tree])
        if len(steps) != 10000 or any(b != a + 1 for a, b in zip(steps, steps[1:])):
            raise ValueError(f"Expected 10,000 consecutive steps in window {window}")
        if not all(math.isfinite(value) for value in logl):
            raise ValueError(f"Nonfinite LogL in window {window}")
        worker_log = (runner / f"screen_output/output_burnin_{window}.txt").read_text()
        start_update = re.findall(r"Adaption Matrix Start Update\s*:\s*(\d+)", worker_log)
        start_throw = re.findall(r"Throwing from New Matrix from Step\s*:\s*(\d+)", worker_log)
        if len(start_update) != 1 or len(start_throw) != 1:
            raise ValueError(f"Expected one adaptive schedule in worker log for window {window}")

        matrix_file = open_root(runner / f"output/burnin_matrix_{window}.root")

        def width(key):
            matrix = matrix_file.Get(key)
            if not matrix or matrix.GetNrows() != axis.GetNbins():
                raise ValueError(f"Missing or incompatible {key} in {matrix_file.GetName()}")
            index = indices[0]
            variance = float(matrix[index][index])
            if not math.isfinite(variance) or variance < 0:
                raise ValueError(f"Invalid delta_cp variance in {matrix_file.GetName()}:{key}")
            return math.sqrt(variance)

        checkpoint_keys = {}
        for key in matrix_file.GetListOfKeys():
            match = re.fullmatch(r"(\d+)_xsec_cov_throw_matrix", key.GetName())
            if match:
                checkpoint_keys[int(match[1])] = key.GetName()
        if not checkpoint_keys:
            raise ValueError(f"No adaptive checkpoints in window {window}")
        checkpoints = [(step, width(key)) for step, key in sorted(checkpoint_keys.items())]
        final = width("xsec_cov_posfit_matrix")
        records.append(dict(window=window, center=center, steps=steps, angles=angles, logl=logl,
                            start_update=int(start_update[0]), start_throw=int(start_throw[0]),
                            checkpoints=checkpoints, final=final))
        matrix_file.Close()
        chain_file.Close()

    destination.write_text(json.dumps(records, allow_nan=False))


def integrated_acf(acf):
    """Estimate 1 + 2 sum rho using initial positive, monotone lag pairs."""
    if acf is None:
        return None, None, "constant_chain"
    previous = math.inf
    pair_sum = 0.0
    last_lag = None
    status = "lag_limit"
    for lag in range(0, len(acf) - 1, 2):
        pair = float(acf[lag] + acf[lag + 1])
        if pair <= 0:
            status = "ok"
            break
        previous = min(previous, pair)
        pair_sum += previous
        last_lag = lag + 1
    tau = 2 * pair_sum - 1
    return (tau, last_lag, status) if tau > 0 else (None, last_lag, "nonpositive_estimate")


def plot(records, output):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    import numpy as np

    plots = output / "plots"
    histograms = output / "histograms"
    support = output / "support"
    for directory in (plots, histograms, support):
        directory.mkdir(parents=True, exist_ok=True)

    for record in records:
        angle = np.array(record["angles"])
        offset = angle - np.deg2rad(record["center"])
        record["offset"] = np.rad2deg(np.arctan2(np.sin(offset), np.cos(offset)))
        # Sum the sine/cosine autocovariances before normalizing, so the result
        # does not depend on the arbitrary branch cut for an angle.
        xy = np.array([np.cos(angle), np.sin(angle)])
        xy -= xy.mean(axis=1, keepdims=True)
        spectrum = np.fft.rfft(xy, n=2 * angle.size, axis=1)
        corr = np.fft.irfft(np.sum(abs(spectrum) ** 2, axis=0), n=2 * angle.size)
        circular_acf = corr[:angle.size // 2] / corr[0] if np.ptp(angle) > 0 else None
        record["acf"] = circular_acf[:1001] if circular_acf is not None else None
        record["iat"] = integrated_acf(circular_acf)
        record["hist"], record["edges"] = np.histogram(record["offset"], bins=120, range=(-180, 180))

    def panels(filename, title, xlabel, ylabel, draw):
        with PdfPages(plots / filename) as pdf:
            for start in range(0, len(records), 12):
                fig, axes = plt.subplots(4, 3, figsize=(13, 10), layout="constrained")
                fig.suptitle(title)
                for ax, record in zip(axes.flat, records[start:start + 12]):
                    draw(ax, record)
                    ax.set_title(f"Window {record['window']} | center {record['center']:g}°", fontsize=9)
                for ax in list(axes.flat)[len(records[start:start + 12]):]:
                    ax.set_visible(False)
                fig.supxlabel(xlabel)
                fig.supylabel(ylabel)
                pdf.savefig(fig)
                plt.close(fig)

    def trace(ax, record):
        values = record["offset"].copy()
        values[1:][np.abs(np.diff(values)) > 180] = np.nan
        ax.plot(record["steps"], values, lw=0.55, rasterized=True)
        ax.axhline(0, color="grey", lw=0.5)

    def acf(ax, record):
        if record["acf"] is None:
            ax.text(0.5, 0.5, "Constant chain", ha="center", transform=ax.transAxes)
        else:
            ax.plot(record["acf"], lw=0.8)
        ax.axhline(0, color="grey", lw=0.5)
        ax.set_ylim(-0.25, 1.05)

    def widths(ax, record):
        steps, widths = zip(*record["checkpoints"])
        ax.plot(steps, np.rad2deg(widths), "o-", ms=2, lw=0.75, label="Checkpoint")
        ax.plot(record["steps"][-1] + 1, np.rad2deg(record["final"]), "D", ms=3, label="Final")
        ax.set_ylim(bottom=0)

    def logl_trace(ax, record):
        ax.plot(record["steps"], record["logl"], lw=0.55, rasterized=True)
        ax.axvline(record["start_update"], color="tab:purple", linestyle=":", lw=1.2,
                   label=f"Collect: {record['start_update']}")
        ax.axvline(record["start_throw"], color="tab:red", linestyle=":", lw=1.2,
                   label=f"Switch proposal: {record['start_throw']}")
        ax.legend(loc="upper right", fontsize=6)

    panels("dcp_trace.pdf", "Burn-in trace by window", "MCMC step", "Offset from window center (deg)", trace)
    panels("logl_vs_step_by_window.pdf", "Stored LogL trace by window", "MCMC step", "LogL", logl_trace)
    panels("dcp_histograms.pdf", "Burn-in histogram by window", "Offset from window center (deg)", "Samples",
           lambda ax, r: ax.stairs(r["hist"], r["edges"]))
    panels("dcp_autocorrelation.pdf", "Circular autocorrelation (adaptive burn-in)",
           "Lag (steps)", "Autocorrelation", acf)
    iat_rows = [(r["window"], r["center"], *r["iat"]) for r in records]
    fig, ax = plt.subplots(figsize=(10, 4), layout="constrained")
    ax.plot([row[0] for row in iat_rows],
            [row[2] if row[2] is not None else np.nan for row in iat_rows],
            ".-", lw=1, label="Circular IAT")
    capped = [(row[0], row[2]) for row in iat_rows if row[4] == "lag_limit"]
    if capped:
        ax.scatter(*zip(*capped), marker="x", label="Reached lag limit")
        ax.legend()
    ax.set(title="Delta CP integrated autocorrelation (adaptive burn-in)",
           xlabel="Window index", ylabel="Integrated autocorrelation time (steps)", yscale="log")
    ax.grid(axis="y", alpha=0.25)
    fig.savefig(plots / "dcp_integrated_autocorrelation_by_window.pdf")
    plt.close(fig)
    with (support / "dcp_integrated_autocorrelation_by_window.csv").open("w", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(["window", "center_deg", "iat_steps", "last_lag", "status"])
        writer.writerows(iat_rows)
    panels("dcp_step_size_evolution.pdf", "Saved proposal widths (dots: checkpoints; diamond: final)",
           "MCMC step", "Proposal width (deg)", widths)

    fig, ax = plt.subplots(figsize=(10, 4), layout="constrained")
    ax.plot([r["center"] for r in records], np.rad2deg([r["final"] for r in records]), "o-", ms=3)
    ax.set(xlabel="Delta CP window center (deg)", ylabel="Final proposal width (deg)", ylim=(0, None))
    fig.savefig(plots / "dcp_final_step_size_by_center.pdf")
    plt.close(fig)

    with (support / "step_sizes.csv").open("w", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(["window", "center_deg", "step", "kind", "width_rad", "width_deg"])
        for r in records:
            entries = [(s, w, "checkpoint") for s, w in r["checkpoints"]]
            entries.append((r["steps"][-1] + 1, r["final"], "final"))
            for step, width, kind in entries:
                writer.writerow([r["window"], r["center"], step, kind, width, math.degrees(width)])
    with (histograms / "dcp_histograms.csv").open("w", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(["window", "center_deg", "offset_low_deg", "offset_high_deg", "count"])
        for r in records:
            for left, right, count in zip(r["edges"], r["edges"][1:], r["hist"]):
                writer.writerow([r["window"], r["center"], left, right, count])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runner", type=Path, default=RUNNER)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--extract", type=Path, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.extract:
        extract(args.runner, args.extract)
        return
    output = args.out or (args.runner / "output" / "pilot_diagnostics")
    if not (args.runner / "status/burnin_stage_status.json").is_file():
        parser.error("Wait for the burn-in validation manifest before plotting")
    output.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, ROOTSYS=str(ROOT_VIEW), LD_LIBRARY_PATH=str(ROOT_VIEW / "lib"),
               PYTHONPATH=str(ROOT_VIEW / "lib"), ROOT_INCLUDE_PATH=str(ROOT_VIEW / "include"),
               CLING_PREBUILT_MODULE_PATH=str(ROOT_VIEW / "lib"),
               PATH=f"{ROOT_VIEW / 'bin'}:{GCC_BIN}:{os.environ['PATH']}")
    with tempfile.TemporaryDirectory(dir=output) as temp:
        data = Path(temp) / "chains.json"
        subprocess.run([str(ROOT_VIEW / "bin/python3"), str(Path(__file__).resolve()),
                        "--runner", str(args.runner), "--extract", str(data)], env=env, check=True)
        plot(json.loads(data.read_text()), output)
    print(f"Diagnostics written under {output.resolve()}")


if __name__ == "__main__":
    main()
