#!/usr/bin/env python3
"""Plot final ordering-specific xsec Robbins-Monro scales by burn-in window."""

import csv
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import ROOT
import yaml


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
STATUS = RUNNER / "status/burnin_stage_status.json"
OUTPUT = Path(__file__).resolve().parent
WINDOWS = 30
ENTRIES = 40_000
ORDERINGS = ((1, "NO"), (-1, "IO"))

ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)


def main():
    status = json.loads(STATUS.read_text())
    expected = set(range(WINDOWS))
    completed = set(int(task) for task in status.get("completed_task_ids", []))
    failed = {int(item["task_id"]) for item in status.get("failed_tasks", [])}
    if (
        status.get("stage") != "burnin"
        or status.get("passed") is not True
        or set(status.get("expected_task_ids", [])) != expected
        or completed - failed != expected
    ):
        raise RuntimeError(f"Burn-in manifest does not confirm all 30 chains: {STATUS}")

    center_file = RUNNER / "umbrella_centers.txt"
    centers = {}
    for line in center_file.read_text().splitlines():
        window, center, *_ = line.split()
        centers[int(window)] = float(center)
    if set(centers) != expected:
        raise RuntimeError(f"Expected 30 umbrella centres in {center_file}")

    config_path = RUNNER / "temp_configs/tempConfig_burnin_0.yaml"
    config = yaml.safe_load(config_path.read_text())
    settings = config["AdaptionOptions"]["Settings"]
    if settings["OrderingParameter"] != "delm2_23":
        raise RuntimeError(f"Unexpected ordering parameter in {config_path}")
    start_throw = int(settings["StartThrow"])
    chains = []

    for window in range(WINDOWS):
        chain_path = SOURCE / f"burnin_window_{window}.root"
        matrix_path = SOURCE / f"burnin_matrix_{window}.root"
        chain_file = ROOT.TFile.Open(str(chain_path), "READ")
        if (
            not chain_file
            or chain_file.IsZombie()
            or chain_file.TestBit(ROOT.TFile.kRecovered)
        ):
            raise RuntimeError(f"Invalid or recovered burn-in chain: {chain_path}")
        tree = chain_file.Get("posteriors")
        branches = ("step", "delm2_23", "GlobalStepScale_xsec_cov")
        if (
            not tree
            or tree.GetEntries() != ENTRIES
            or any(not tree.GetBranch(name) for name in branches)
        ):
            chain_file.Close()
            raise RuntimeError(f"Missing branch or unexpected chain length: {chain_path}")
        chain_file.Close()

        matrix_file = ROOT.TFile.Open(str(matrix_path), "READ")
        if (
            not matrix_file
            or matrix_file.IsZombie()
            or matrix_file.TestBit(ROOT.TFile.kRecovered)
        ):
            raise RuntimeError(f"Invalid or recovered adaptive matrix: {matrix_path}")
        initial_matrix = matrix_file.Get("0_xsec_cov_initial_throw_matrix")
        final_scale_parameter = matrix_file.Get("xsec_cov_posfit_matrix_adaptive_scale")
        if not initial_matrix or not final_scale_parameter:
            matrix_file.Close()
            raise RuntimeError(f"Missing initial matrix or final scale: {matrix_path}")
        parameter_count = int(initial_matrix.GetNrows())
        final_active_scale = float(final_scale_parameter.GetVal())
        matrix_file.Close()

        arrays = ROOT.RDataFrame("posteriors", str(chain_path)).AsNumpy(list(branches))
        steps = np.asarray(arrays["step"], dtype=np.int64)
        ordering = np.asarray(arrays["delm2_23"], dtype=np.float64)
        scales = np.asarray(arrays["GlobalStepScale_xsec_cov"], dtype=np.float64)
        if (
            len(steps) != ENTRIES
            or np.any(np.diff(steps) != 1)
            or not np.all(np.isfinite(ordering))
            or np.any(ordering == 0)
            or not np.all(np.isfinite(scales))
            or np.any(scales <= 0)
            or not math.isfinite(final_active_scale)
            or final_active_scale <= 0
        ):
            raise RuntimeError(f"Invalid step, order, or scale values in {chain_path}")

        signs = np.sign(ordering).astype(np.int8)
        final_sign = int(signs[-1])
        initial_rm_scale = 2.38 / math.sqrt(parameter_count)
        final_by_order = {}
        source_steps_after_start = {}
        source = signs[:-1]
        target = signs[1:]
        proposal_steps = steps[1:]

        for sign, name in ORDERINGS:
            source_steps_after_start[name] = int(
                np.count_nonzero((source == sign) & (proposal_steps > start_throw))
            )
            if sign == final_sign:
                final_by_order[name] = (final_active_scale, "final_matrix_scale")
                continue

            exits = np.flatnonzero((source == sign) & (target != sign))
            if len(exits):
                last_flip_row = int(exits[-1] + 1)
                final_by_order[name] = (
                    float(scales[last_flip_row]),
                    "last_scale_before_accepted_order_flip",
                )
            else:
                final_by_order[name] = (initial_rm_scale, "unchanged_initial_rm_scale")

        chains.append(
            {
                "window": window,
                "center_degrees": centers[window],
                "final_ordering": "NO" if final_sign > 0 else "IO",
                "NO_scale": final_by_order["NO"][0],
                "NO_scale_source": final_by_order["NO"][1],
                "NO_source_steps_after_startthrow": source_steps_after_start["NO"],
                "IO_scale": final_by_order["IO"][0],
                "IO_scale_source": final_by_order["IO"][1],
                "IO_source_steps_after_startthrow": source_steps_after_start["IO"],
                "initial_rm_scale": initial_rm_scale,
                "final_active_scale_parameter": final_active_scale,
                "final_branch_scale": float(scales[-1]),
            }
        )

    plot_dir = OUTPUT / "plots"
    preview_dir = plot_dir / "previews"
    results_dir = OUTPUT / "results"
    pdf_path = plot_dir / "final_ordering_step_scale_by_window.pdf"
    png_path = preview_dir / "final_ordering_step_scale_by_window.png"
    csv_path = results_dir / "final_ordering_step_scale_by_window.csv"
    method_path = results_dir / "final_ordering_step_scale_method.json"
    for path in (pdf_path, png_path, csv_path, method_path):
        if path.exists():
            raise RuntimeError(f"Refusing to overwrite existing output: {path}")
    for directory in (plot_dir, preview_dir, results_dir):
        directory.mkdir(parents=True, exist_ok=True)

    windows = np.asarray([row["window"] for row in chains], dtype=np.float64)
    fig, ax = plt.subplots(figsize=(12, 7))
    series = (
        ("NO_scale", "NO (positive delm2_23)", "#2166ac", "o",
         "NO_source_steps_after_startthrow"),
        ("IO_scale", "IO (negative delm2_23)", "#b2182b", "s",
         "IO_source_steps_after_startthrow"),
    )
    for value_key, label, color, marker, count_key in series:
        values = np.asarray([row[value_key] for row in chains], dtype=np.float64)
        observed = np.asarray([row[count_key] > 0 for row in chains], dtype=bool)
        ax.plot(windows, values, color=color, linewidth=1.0, alpha=0.8)
        ax.scatter(
            windows[observed],
            values[observed],
            marker=marker,
            color=color,
            label=f"{label}: sampled after StartThrow",
            zorder=3,
        )
        ax.scatter(
            windows[~observed],
            values[~observed],
            marker=marker,
            facecolors="none",
            edgecolors=color,
            label=f"{label}: unchanged initial scale",
            zorder=3,
        )
    baseline = chains[0]["initial_rm_scale"]
    ax.axhline(
        baseline,
        color="grey",
        linestyle=":",
        linewidth=0.9,
        label=f"Initial ordering scale = {baseline:.5g}",
    )
    ax.set_yscale("log")
    ax.set_xticks(np.arange(WINDOWS))
    ax.set(
        xlabel="Umbrella window number",
        ylabel="Final xsec global step-scale multiplier",
        title="Final ordering-specific Robbins–Monro scale by window\n"
        "HK10-year stat-only Asimov fit, δCP = 0",
    )
    ax.grid(alpha=0.2, which="both")
    ax.legend(fontsize=8, ncol=2, loc="best")
    fig.tight_layout()
    fig.savefig(pdf_path, dpi=150)
    fig.savefig(png_path, dpi=150)
    plt.close(fig)

    with csv_path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(chains[0]))
        writer.writeheader()
        writer.writerows(chains)
    metadata = {
        "fit": "dcp_zero",
        "stage": "burnin",
        "windows": WINDOWS,
        "entries_per_chain": ENTRIES,
        "scale": "Final ordering-specific Robbins-Monro global multiplier for xsec_cov, not per-parameter physical sigma.",
        "ordering_sign": "positive delm2_23 is NO; negative delm2_23 is IO",
        "initial_ordering_scale": "2.38 / sqrt(number of xsec covariance parameters)",
        "unvisited_ordering": "retains its initialized ordering-specific scale",
        "final_scale_sources": {
            "chain_final_ordering": "final saved xsec_cov_posfit_matrix_adaptive_scale",
            "other_ordering": "last GlobalStepScale_xsec_cov value on an accepted flip out of that ordering",
            "no_observed_exit": "initialized Robbins-Monro scale",
        },
        "start_throw": start_throw,
        "plot": str(pdf_path),
    }
    with method_path.open("x") as stream:
        json.dump(metadata, stream, indent=2)
        stream.write("\n")
    print(pdf_path)
    print(png_path)
    print(csv_path)


if __name__ == "__main__":
    main()
