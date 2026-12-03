#!/usr/bin/env python3
"""Plot complete 500k burn-ins, with post-adaptation distributions and ACFs."""

import argparse
import csv
import importlib.util
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import ROOT
import yaml


ROOT.gROOT.SetBatch(True)
OUTPUT = Path(__file__).resolve().parent
RUNNER = Path("/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager/runners/ordering_dcp_adapt_hk10yr_dcp_m1601_30w_500k_20261129")
SOURCE = Path("/data/neutrino02/driley/hk_umbrella_window_allocation/ordering_specific_delta_cp_adaptation_hk10yr_three_truths_20261129/dcp_m1601/output")
PLOTTER = Path("/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/oscillation_all_adapt_3x20k/analysis/plot_oscillation_diagnostics.py")
ENTRIES = 500_000
FROZEN_START = 400_000

spec = importlib.util.spec_from_file_location("existing_oscillation_plotter", PLOTTER)
if spec is None or spec.loader is None:
    raise RuntimeError(f"Cannot load existing plotter: {PLOTTER}")
plotter = importlib.util.module_from_spec(spec)
spec.loader.exec_module(plotter)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--runner", type=Path, default=RUNNER)
    parser.add_argument("--source", type=Path, default=SOURCE)
    parser.add_argument("--output", type=Path, default=OUTPUT)
    parser.add_argument("--truth", default="-1.601")
    args = parser.parse_args()
    manifest_path = args.runner / "status/burnin_stage_status.json"
    manifest = json.loads(manifest_path.read_text())
    if not manifest.get("passed") or set(manifest["completed_task_ids"]) != set(range(30)):
        raise ValueError(f"Workflow has not validated all 30 windows: {manifest_path}")
    centers = {}
    for line in (args.runner / "umbrella_centers.txt").read_text().splitlines():
        window, center, _ = line.split()
        centers[int(window)] = float(center)
    if set(centers) != set(range(30)):
        raise ValueError("Unexpected umbrella centers")

    plots = args.output / "plots"
    previews = args.output / "support" / "previews"
    results = args.output / "results"
    for path in (plots, previews, results):
        path.mkdir(parents=True, exist_ok=True)
    metrics = []
    branches = ["step"] + [name for name, _ in plotter.PARAMS]
    for window in range(30):
        center = centers[window]
        center_tag = f"m{abs(int(center)):03d}" if center < 0 else f"p{int(center):03d}"
        name = f"window_{window:02d}_center_{center_tag}_oscillation_diagnostics"
        pdf, png = plots / f"{name}.pdf", previews / f"{name}.png"
        if pdf.exists() or png.exists():
            raise FileExistsError(f"Refusing to overwrite {pdf} or {png}")
        source = args.source / f"burnin_window_{window}.root"
        root_file = ROOT.TFile.Open(str(source), "READ")
        if not root_file or root_file.IsZombie() or root_file.TestBit(ROOT.TFile.kRecovered):
            raise ValueError(f"Invalid or recovered ROOT file: {source}")
        tree = root_file.Get("posteriors")
        macro = root_file.Get("MaCh3_Config")
        if not tree or not macro or tree.GetEntries() != ENTRIES:
            raise ValueError(f"Missing posterior/config or wrong entry count: {source}")
        if any(not tree.GetBranch(branch) for branch in branches):
            raise ValueError(f"Missing required branch in {source}")
        config = yaml.safe_load("\n".join(str(line.GetString()) for line in macro.GetListOfLines()))
        settings = config["AdaptionOptions"]["Settings"]
        mcmc = config["General"]["MCMC"]
        center_rad = float(mcmc["Multicanonical"]["Umbrella"]["UmbrellaMean"])
        if (mcmc["NSteps"] != ENTRIES or settings["EndUpdate"] != FROZEN_START
                or settings["OrderingParameter"] != "delm2_23"
                or not math.isclose(math.degrees(center_rad), center, abs_tol=1e-7)):
            raise ValueError(f"Unexpected embedded fit settings: {source}")
        root_file.Close()
        arrays = ROOT.RDataFrame("posteriors", str(source)).AsNumpy(branches)
        steps = np.asarray(arrays["step"], dtype=np.int64)
        if len(steps) != ENTRIES or steps[0] != 0 or np.any(np.diff(steps) != 1):
            raise ValueError(f"Invalid step sequence: {source}")
        frozen = steps >= FROZEN_START
        if frozen.sum() != 100_000:
            raise ValueError(f"Unexpected post-adaptation sample count: {source}")

        fig, axes = plt.subplots(6, 3, figsize=(18, 15), squeeze=False,
                                 gridspec_kw={"width_ratios": [2.4, 1.0, 1.4]})
        fig.suptitle(f"Asimov delta-CP {args.truth} rad | window {window}, centre {center:+g}° | one chain",
                     fontsize=14)
        for ax, title in zip(axes[0], ("Trace (all 500k steps)",
                                       "Histogram (last 100k steps)",
                                       "Autocorrelation (last 100k steps)")):
            ax.set_title(title, fontsize=10)
        for row, (parameter, label) in enumerate(plotter.PARAMS):
            values = np.asarray(arrays[parameter], dtype=np.float64)
            if not np.all(np.isfinite(values)):
                raise ValueError(f"Nonfinite {parameter} in {source}")
            circular = parameter == "delta_cp"
            displayed = np.rad2deg(np.angle(np.exp(1j * (values - center_rad)))) if circular else values
            trace = displayed.copy()
            if circular:
                trace[1:][np.abs(np.diff(displayed)) > 180] = np.nan
            trace_ax, hist_ax, acf_ax = axes[row]
            trace_ax.plot(steps, trace, linewidth=0.4, rasterized=True)
            for boundary in (50_000, 400_000):
                trace_ax.axvline(boundary, color="grey", linestyle=":", linewidth=0.8)
            trace_ax.set_ylabel(label, fontsize=8)
            if circular:
                trace_ax.axhline(0, color="grey", linewidth=0.5)
                bins = np.linspace(-180, 180, 81)
                hist_ax.set_xlabel("Offset from centre (deg)", fontsize=8)
            else:
                bins = 80
                hist_ax.set_xlabel(label, fontsize=8)
            hist_ax.hist(displayed[frozen], bins=bins, histtype="step", density=True, linewidth=0.9)
            hist_ax.set_ylabel("Density", fontsize=8)
            acf = plotter.normalized_acf(values[frozen], circular)
            tau, last_lag, status = plotter.integrated_acf(acf)
            ess = None if tau is None else int(frozen.sum()) / tau
            if acf is None:
                acf_ax.text(0.5, 0.5, "Constant chain", ha="center", transform=acf_ax.transAxes)
            else:
                max_lag = min(5000, len(acf) - 1)
                acf_ax.plot(np.arange(max_lag + 1), acf[:max_lag + 1], linewidth=0.7)
                tau_text = "unavailable" if tau is None else f"{tau:.0f} steps"
                ess_text = "unavailable" if ess is None else f"{ess:.0f}"
                acf_ax.text(0.98, 0.94, f"τint {tau_text}\nESS ~ {ess_text}\n{status}",
                            ha="right", va="top", fontsize=7, transform=acf_ax.transAxes,
                            bbox={"facecolor": "white", "alpha": 0.75, "edgecolor": "none"})
            acf_ax.axhline(0, color="grey", linewidth=0.5)
            acf_ax.set_ylim(-0.3, 1.05)
            acf_ax.set_xlabel("Lag (steps; display capped at 5,000)", fontsize=8)
            acf_ax.set_ylabel("Correlation", fontsize=8)
            for ax in (trace_ax, hist_ax, acf_ax):
                ax.grid(alpha=0.2)
                ax.tick_params(labelsize=7)
            metrics.append({"window": window, "center_deg": center, "parameter": parameter,
                            "first_step": FROZEN_START, "entries": int(frozen.sum()),
                            "integrated_autocorrelation_time": tau, "ess_estimate": ess,
                            "acf_last_lag": last_lag, "acf_status": status})
        axes[-1, 0].set_xlabel("MCMC step (dotted: adaptation starts/stops)", fontsize=8)
        fig.tight_layout(rect=(0, 0, 1, 0.98), h_pad=0.8, w_pad=0.6)
        fig.savefig(pdf, dpi=120)
        fig.savefig(png, dpi=120)
        plt.close(fig)
        print(f"Completed {window + 1}/30: {pdf}", flush=True)

    with (results / "post_adaptation_autocorrelation.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(metrics[0]))
        writer.writeheader()
        writer.writerows(metrics)
    with (results / "method.json").open("x") as stream:
        json.dump({"source": str(args.source), "manifest": str(manifest_path), "windows": list(range(30)),
                   "full_trace_steps": [0, 499999], "histogram_acf_steps": [400000, 499999],
                   "plotter": str(PLOTTER), "rhat": "not calculated; only one chain per window"}, stream, indent=2)
        stream.write("\n")


if __name__ == "__main__":
    main()
