#!/usr/bin/env python3
"""Plot six oscillation diagnostics for each complete four-chain window."""

import csv
import importlib.util
import json
import math
from pathlib import Path

import ROOT

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np


RUNNER = Path(
    "/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/"
    "MaCh3-batch-manager/runners/"
    "ordering_specific_adapt_hk10yr_dcp_zero_30w_40k_4x200k_20261127"
)
SOURCE = Path(
    "/data/neutrino02/driley/hk_umbrella_window_allocation/"
    "ordering_specific_adaptation_hk10yr_dcp_scan_30w_40k_4x200k_20261127/"
    "runs/dcp_zero/output"
)
PLOTTER = Path(
    "/data/neutrino02/driley/hk_umbrella_window_allocation/"
    "adaptive_matrix_handoff/oscillation_all_adapt_3x20k/"
    "analysis/plot_oscillation_diagnostics.py"
)
STATUS = RUNNER / "status/parallel_stage_status.json"
OUTPUT = Path(__file__).resolve().parent / "parallel_window_diagnostics"
WINDOWS = 30
CHAINS = 4
ENTRIES = 200_000
BRANCHES = ("step", "sin2th_13", "sin2th_23", "delta_cp", "delm2_23", "delm2_12", "sin2th_12")

spec = importlib.util.spec_from_file_location("existing_oscillation_plotter", PLOTTER)
if spec is None or spec.loader is None:
    raise RuntimeError(f"Cannot load existing plotter: {PLOTTER}")
plotter = importlib.util.module_from_spec(spec)
spec.loader.exec_module(plotter)

ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)


def load_status_and_centers():
    status = json.loads(STATUS.read_text())
    expected = set(range(WINDOWS * CHAINS))
    if status.get("stage") != "parallel" or set(status.get("expected_task_ids", [])) != expected:
        raise RuntimeError(f"Unexpected parallel workflow manifest: {STATUS}")
    failed = {int(item["task_id"]) for item in status.get("failed_tasks", [])}
    complete = {int(task) for task in status.get("completed_task_ids", [])} - failed
    windows = [
        window
        for window in range(WINDOWS)
        if {window * CHAINS + chain for chain in range(CHAINS)} <= complete
    ]
    if not windows:
        raise RuntimeError("No window has four successfully completed parallel chains")

    center_file = RUNNER / "umbrella_centers.txt"
    centers = {}
    for line in center_file.read_text().splitlines():
        window, center, *_ = line.split()
        centers[int(window)] = float(center)
    if set(centers) != set(range(WINDOWS)):
        raise RuntimeError(f"Expected {WINDOWS} umbrella centres in {center_file}")
    return status, failed, windows, centers


def validate_root_metadata(windows):
    for window in windows:
        for chain in range(CHAINS):
            path = SOURCE / f"parallel_window_{window}_job_{chain}.root"
            root_file = ROOT.TFile.Open(str(path), "READ")
            if (
                not root_file
                or root_file.IsZombie()
                or root_file.TestBit(ROOT.TFile.kRecovered)
            ):
                raise RuntimeError(f"Invalid or recovered successful chain: {path}")
            tree = root_file.Get("posteriors")
            if (
                not tree
                or tree.GetEntries() != ENTRIES
                or any(not tree.GetBranch(branch) for branch in BRANCHES)
            ):
                root_file.Close()
                raise RuntimeError(f"Missing branches or unexpected chain length: {path}")
            root_file.Close()


def read_window(window):
    records = []
    for chain in range(CHAINS):
        path = SOURCE / f"parallel_window_{window}_job_{chain}.root"
        arrays = ROOT.RDataFrame("posteriors", str(path)).AsNumpy(list(BRANCHES))
        steps = np.asarray(arrays["step"], dtype=np.int64)
        if len(steps) != ENTRIES or np.any(np.diff(steps) != 1):
            raise RuntimeError(f"Unexpected step sequence in {path}")
        values = {
            name: np.asarray(arrays[name], dtype=np.float64)
            for name, _ in plotter.PARAMS
        }
        if any(not np.all(np.isfinite(series)) for series in values.values()):
            raise RuntimeError(f"Nonfinite oscillation parameter values in {path}")
        records.append({"chain": chain, "steps": steps, "parameters": values})
    return records


def window_label(window, center):
    center_int = int(round(center))
    center_tag = f"m{abs(center_int):03d}" if center_int < 0 else f"p{center_int:03d}"
    return f"window_{window:03d}_center_{center_tag}_oscillation_diagnostics"


def plot_window(window, center, records, colors, plot_dir, preview_dir, metric_rows):
    label = window_label(window, center)
    pdf_path = plot_dir / f"{label}.pdf"
    png_path = preview_dir / f"{label}.png"
    center_rad = math.radians(center)
    fig, axes = plt.subplots(
        6,
        3,
        figsize=(18, 15),
        squeeze=False,
        gridspec_kw={"width_ratios": [2.4, 1.0, 1.4]},
    )
    fig.suptitle(
        f"Window {window} | centre {center:+g}° | four parallel chains | "
        f"{ENTRIES:,} entries per chain",
        fontsize=14,
        y=0.998,
    )
    for column, title in enumerate(
        ("Trace (all steps)", "Marginal histogram", "Autocorrelation")
    ):
        axes[0, column].set_title(title, fontsize=10)

    legend = [
        Line2D([0], [0], color=colors[chain], lw=1.2, label=f"parallel chain {chain}")
        for chain in range(CHAINS)
    ]
    fig.legend(
        handles=legend,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.982),
        ncol=CHAINS,
        frameon=False,
        fontsize=9,
    )

    for row, (parameter, axis_label) in enumerate(plotter.PARAMS):
        trace_ax, hist_ax, acf_ax = axes[row]
        circular = parameter == "delta_cp"
        raw_chains = [record["parameters"][parameter] for record in records]
        displayed_chains = []
        for record, values in zip(records, raw_chains):
            if circular:
                displayed = np.rad2deg(
                    np.angle(np.exp(1j * (values - center_rad)))
                )
                trace = displayed.copy()
                trace[1:][np.abs(np.diff(displayed)) > 180] = np.nan
            else:
                displayed = values
                trace = values
            displayed_chains.append(displayed)
            trace_ax.plot(
                record["steps"],
                trace,
                linewidth=0.4,
                alpha=0.8,
                color=colors[record["chain"]],
                rasterized=True,
            )

        if circular:
            edges = np.linspace(-180, 180, 81)
            hist_ax.set_xlabel("Offset from centre (deg)", fontsize=8)
            trace_ax.axhline(0, color="grey", linewidth=0.5)
        else:
            edges = np.histogram_bin_edges(
                np.concatenate(displayed_chains), bins=80
            )
            hist_ax.set_xlabel(axis_label, fontsize=8)
        for record, displayed, values in zip(records, displayed_chains, raw_chains):
            chain = record["chain"]
            hist_ax.hist(
                displayed,
                bins=edges,
                histtype="step",
                density=True,
                linewidth=0.9,
                color=colors[chain],
            )

            acf = plotter.normalized_acf(values, circular)
            tau, last_lag, acf_status = plotter.integrated_acf(acf)
            if acf is None:
                acf_ax.text(
                    0.5,
                    0.5,
                    f"Chain {chain}: constant",
                    ha="center",
                    va="center",
                    color=colors[chain],
                    transform=acf_ax.transAxes,
                    fontsize=7,
                )
                ess = None
            else:
                show_lags = min(5000, len(acf) - 1)
                acf_ax.plot(
                    np.arange(show_lags + 1),
                    acf[: show_lags + 1],
                    linewidth=0.7,
                    color=colors[chain],
                )
                ess = len(values) / tau if tau else None
            quantiles = np.quantile(values, [0.05, 0.5, 0.95])
            metric_rows.append(
                {
                    "window": window,
                    "center_degrees": center,
                    "chain": chain,
                    "parameter": parameter,
                    "entries": len(values),
                    "mean": float(values.mean()),
                    "sd": float(values.std(ddof=1)),
                    "q05": float(quantiles[0]),
                    "median": float(quantiles[1]),
                    "q95": float(quantiles[2]),
                    "integrated_autocorrelation_time": tau,
                    "ess_estimate": ess,
                    "acf_last_lag": last_lag,
                    "acf_status": acf_status,
                }
            )

        trace_ax.grid(alpha=0.2)
        trace_ax.set_ylabel(axis_label, fontsize=8)
        trace_ax.tick_params(labelsize=7)
        hist_ax.grid(alpha=0.2)
        hist_ax.set_ylabel("Density", fontsize=8)
        hist_ax.tick_params(labelsize=7)
        acf_ax.axhline(0, color="grey", linewidth=0.5)
        acf_ax.set_ylim(-0.3, 1.05)
        acf_ax.set_ylabel("Correlation", fontsize=8)
        acf_ax.set_xlabel("Lag (steps; display capped at 5,000)", fontsize=8)
        acf_ax.grid(alpha=0.2)
        acf_ax.tick_params(labelsize=7)

    axes[-1, 0].set_xlabel("MCMC step", fontsize=8)
    fig.tight_layout(rect=(0, 0, 1, 0.96), h_pad=0.8, w_pad=0.6)
    fig.savefig(pdf_path, dpi=120)
    fig.savefig(png_path, dpi=120)
    plt.close(fig)
    if not pdf_path.is_file() or pdf_path.stat().st_size == 0:
        raise RuntimeError(f"Failed to create {pdf_path}")
    if not png_path.is_file() or png_path.stat().st_size == 0:
        raise RuntimeError(f"Failed to create {png_path}")
    return pdf_path


def main():
    if OUTPUT.exists() and any(path.is_file() for path in OUTPUT.rglob("*")):
        raise RuntimeError(f"Refusing to overwrite existing diagnostics: {OUTPUT}")
    status, failed, windows, centers = load_status_and_centers()
    validate_root_metadata(windows)

    plot_dir = OUTPUT / "plots"
    preview_dir = plot_dir / "previews"
    result_dir = OUTPUT / "results"
    for directory in (plot_dir, preview_dir, result_dir):
        directory.mkdir(parents=True, exist_ok=True)

    colors = plt.get_cmap("tab10").colors[:CHAINS]
    metric_rows = []
    for window in windows:
        records = read_window(window)
        path = plot_window(
            window,
            centers[window],
            records,
            colors,
            plot_dir,
            preview_dir,
            metric_rows,
        )
        print(f"Saved window {window:02d}: {path}", flush=True)

    csv_path = result_dir / "chain_oscillation_diagnostics.csv"
    with csv_path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(metric_rows[0]))
        writer.writeheader()
        writer.writerows(metric_rows)
    metadata = {
        "plot_layout": "six oscillation-parameter rows by trace, histogram, and autocorrelation columns",
        "chain_overlay": "four parallel chains per window; color is consistent with chain index",
        "plotter_reference": str(PLOTTER),
        "source": str(SOURCE),
        "workflow_stage": status["stage"],
        "workflow_stage_passed": status.get("passed"),
        "windows_expected": WINDOWS,
        "windows_included": windows,
        "windows_excluded": sorted(set(range(WINDOWS)) - set(windows)),
        "failed_task_ids": sorted(failed),
        "chains_per_window": CHAINS,
        "entries_per_chain": ENTRIES,
        "trace_and_histogram": "all saved posterior entries",
        "autocorrelation": "same normalized FFT ACF and integrated-ACF routines as the existing six-parameter plotter; displayed through lag 5,000",
        "delta_cp_display": "wrapped offset from each umbrella-window centre in degrees; ACF computed circularly",
        "note": "The two windows without four successful parallel chains are excluded.",
    }
    with (result_dir / "method.json").open("x") as stream:
        json.dump(metadata, stream, indent=2)
        stream.write("\n")
    print(
        f"Created {len(windows)} per-window figures; excluded windows "
        f"{sorted(set(range(WINDOWS)) - set(windows))}.",
        flush=True,
    )


if __name__ == "__main__":
    main()
