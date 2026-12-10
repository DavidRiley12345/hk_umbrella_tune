#!/usr/bin/env python3
"""Plot the five frozen continuations and their ordinary between-chain R-hat."""

import csv
import importlib.util
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
import numpy as np
import ROOT


BASE = Path(__file__).resolve().parent
SOURCE = Path("/project/6008045/driley/umbrella_stat_only_adaptive/tests/pipeline_60_windows")
RUNNER = Path("/home/driley/Projects-HK-MaCh3/hk_umbrella_tune/MaCh3-batch-manager/runners/high_statistics_pipeline_60_windows")
PLOTTER = Path("/home/driley/Projects-HK-MaCh3/hk_umbrella_tune/scripts/core-scripts/plot_oscillation_diagnostics.py")
spec = importlib.util.spec_from_file_location("oscillation_plotter", PLOTTER)
if spec is None or spec.loader is None:
    raise RuntimeError(f"Cannot load {PLOTTER}")
plotter = importlib.util.module_from_spec(spec)
spec.loader.exec_module(plotter)
ROOT.gROOT.SetBatch(True)
PARAMS = plotter.PARAMS
COLORS = plt.get_cmap("tab10").colors[:5]


def rhat(chains):
    """Ordinary, unsplit Gelman-Rubin R-hat using sample variances."""
    data = np.asarray(chains, dtype=float)
    _, n = data.shape
    constant = np.ptp(data, axis=1) == 0
    variances = np.var(data, axis=1, ddof=1)
    variances[constant] = 0
    within = float(np.mean(variances))
    between = float(n * np.var(np.mean(data, axis=1), ddof=1))
    if within == 0:
        return None, "zero_within_variance"
    value = math.sqrt(((n - 1) / n * within + between / n) / within)
    if not math.isfinite(value):
        raise ValueError("Nonfinite R-hat for nonzero within-chain variance")
    return value, "ok_with_constant_chain" if np.any(constant) else "ok"


def read_chain(path):
    root = ROOT.TFile.Open(str(path), "READ")
    if not root or root.IsZombie() or root.TestBit(ROOT.TFile.kRecovered):
        raise RuntimeError(f"Invalid ROOT file {path}")
    tree = root.Get("posteriors")
    names = ["step"] + [name for name, _ in PARAMS]
    if not tree or tree.GetEntries() != 100 or any(not tree.GetBranch(n) for n in names):
        raise RuntimeError(f"Invalid posterior tree {path}")
    root.Close()
    data = ROOT.RDataFrame("posteriors", str(path)).AsNumpy(names)
    if any(len(data[n]) != 100 or not np.all(np.isfinite(data[n])) for n in names):
        raise RuntimeError(f"Invalid values {path}")
    if np.any(np.diff(data["step"].astype(np.int64)) != 1):
        raise RuntimeError(f"Nonconsecutive steps {path}")
    return data


def plot_rhat(rows, destination):
    fig, axes = plt.subplots(3, 2, figsize=(15, 11), sharex=True)
    for ax, (name, label) in zip(axes.flat, PARAMS):
        subset = [r for r in rows if r["parameter"] == name]
        good = [r for r in subset if r["rhat"] is not None]
        bad = [r for r in subset if r["rhat"] is None]
        ax.scatter([r["center_degrees"] for r in good], [r["rhat"] for r in good], s=15)
        ax.axhline(1.01, color="red", ls="--", lw=1)
        ax.set_yscale("log")
        ax.set_title(label)
        ax.set_ylabel("Ordinary unsplit R-hat (log scale)")
        if bad:
            ax.text(0.02, 0.95, f"{len(bad)} undefined; see CSV", transform=ax.transAxes, va="top")
        ax.grid(alpha=0.25)
    for ax in axes[-1]:
        ax.set_xlabel("Umbrella center (degrees)")
    fig.suptitle("Five continuations per window | 100 entries each | shared initial state\n"
                 "Short pipeline test; dashed red line: R-hat = 1.01; not evidence of convergence")
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(destination)
    plt.close(fig)


def main():
    status = json.loads((RUNNER / "status/parallel_stage_status.json").read_text())
    if not status.get("passed") or set(status["completed_task_ids"]) != set(range(300)):
        raise RuntimeError("Parallel manifest does not confirm all 300 chains")
    centers = {}
    for line in (RUNNER / "umbrella_centers.txt").read_text().splitlines():
        window, center, *_ = line.split()
        centers[int(window)] = float(center)
    if set(centers) != set(range(60)):
        raise RuntimeError("Expected 60 window centers")
    plots = BASE / "plots"
    results = BASE / "results"
    plots.mkdir(parents=True, exist_ok=True)
    results.mkdir(parents=True, exist_ok=True)
    combined = plots / "parallel_trace_histogram_autocorrelation_all_windows.pdf"
    rhat_pdf = plots / "parallel_rhat_by_window.pdf"
    summary = results / "parallel_rhat_by_window.csv"
    method = results / "parallel_diagnostics_method.json"
    if any(p.exists() for p in (combined, rhat_pdf, summary, method)):
        raise FileExistsError("Parallel diagnostics already exist; refusing to overwrite")
    rows = []
    with PdfPages(combined) as pdf:
        for window in range(60):
            center = centers[window]
            chains = [read_chain(SOURCE / f"parallel_window_{window}_job_{i}.root") for i in range(5)]
            fig, axes = plt.subplots(6, 3, figsize=(18, 15),
                                     gridspec_kw={"width_ratios": [2.4, 1, 1.4]})
            fig.suptitle(f"Window {window:02d}, center {center:+g}° | five frozen continuations | 100 entries each\n"
                         "Short pipeline test; not a convergence assessment", fontsize=13)
            for col, title in enumerate(("Trace (all saved entries)", "Marginal histogram", "Autocorrelation")):
                axes[0, col].set_title(title)
            for row, (name, label) in enumerate(PARAMS):
                raw = [np.asarray(c[name], dtype=float) for c in chains]
                circular = name == "delta_cp"
                displayed = [np.rad2deg(np.angle(np.exp(1j * (v - math.radians(center)))))
                             if circular else v for v in raw]
                joined = np.concatenate(displayed)
                edges = np.histogram_bin_edges(joined, bins=25)
                trace_ax, hist_ax, acf_ax = axes[row]
                for i, (c, x, original) in enumerate(zip(chains, displayed, raw)):
                    trace = x.copy()
                    if circular:
                        trace[1:][np.abs(np.diff(x)) > 180] = np.nan
                    trace_ax.plot(c["step"], trace, lw=0.8, color=COLORS[i])
                    hist_ax.hist(x, bins=edges, histtype="step", density=True, color=COLORS[i], lw=1)
                    acf = None if np.ptp(original) == 0 else plotter.normalized_acf(original, circular)
                    if acf is None:
                        acf_ax.text(0.03, 0.9 - i * 0.14, f"Chain {i}: constant",
                                    color=COLORS[i], transform=acf_ax.transAxes, fontsize=7)
                    else:
                        acf_ax.plot(np.arange(len(acf)), acf, color=COLORS[i], lw=0.8)
                seam = circular and (float(np.ptp(joined)) > 180 or
                                     any(np.any(np.abs(np.diff(x)) > 180) for x in displayed))
                value, state = (None, "circular_seam") if seam else rhat(displayed)
                rows.append(dict(window=window, center_degrees=center, parameter=name,
                                 chains=5, entries_per_chain=100, rhat=value, status=state))
                trace_ax.set_ylabel(label, fontsize=8)
                hist_ax.set_ylabel("Density", fontsize=8)
                acf_ax.set_ylabel("Correlation", fontsize=8)
                acf_ax.axhline(0, color="grey", linewidth=0.5)
                acf_ax.set_ylim(-1.05, 1.05)
                acf_ax.set_xlabel("Lag (steps)", fontsize=8)
                for ax in (trace_ax, hist_ax, acf_ax):
                    ax.grid(alpha=0.2)
                    ax.tick_params(labelsize=7)
            axes[-1, 0].set_xlabel("Stored MCMC step")
            fig.legend(handles=[Line2D([0], [0], color=COLORS[i], label=f"Chain {i}") for i in range(5)],
                       loc="upper center", bbox_to_anchor=(0.5, 0.965), ncol=5, frameon=False)
            fig.tight_layout(rect=(0, 0, 1, 0.94))
            pdf.savefig(fig, dpi=120)
            plt.close(fig)
            print(f"Parallel diagnostics: window {window + 1}/60", flush=True)
    with summary.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    plot_rhat(rows, rhat_pdf)
    method.write_text(json.dumps({
        "source": str(SOURCE), "plotter": str(PLOTTER),
        "windows": 60, "chains_per_window": 5, "entries_per_chain": 100,
        "selection": "All saved continuation entries; burn-in excluded; no thinning",
        "rhat": "Ordinary unsplit, unranked R-hat using sample within-chain variance; no folding.",
        "delta_cp": "Wrapped window-centered coordinate in degrees for trace/histogram/R-hat; circular ACF. R-hat undefined if samples span or cross the display seam.",
        "acf": "Existing plotter normalized_acf; lags 0-49; constant chains have undefined ACF.",
        "caution": "Chains share a burn-in endpoint, remain in normal ordering, and are only 100 steps; do not infer convergence from these values."
    }, indent=2) + "\n")
    print(f"Saved {combined}, {rhat_pdf}, and {summary}", flush=True)


if __name__ == "__main__":
    main()
