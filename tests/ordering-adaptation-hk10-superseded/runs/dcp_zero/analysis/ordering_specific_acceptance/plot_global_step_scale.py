#!/usr/bin/env python3
"""Plot the recorded xsec global step scale for every completed burn-in chain."""

import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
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
EXPECTED_ENTRIES = 40_000

ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)


def main():
    status = json.loads(STATUS.read_text())
    expected = set(range(WINDOWS))
    completed = set(status.get("completed_task_ids", []))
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
    mcmc = config["General"]["MCMC"]
    if (
        int(mcmc["NSteps"]) != EXPECTED_ENTRIES
        or settings["OrderingParameter"] != "delm2_23"
        or not settings["UseRobbinsMonro"]
    ):
        raise RuntimeError(f"Unexpected ordering-adaptation config: {config_path}")
    start_throw = int(settings["StartThrow"])
    end_update = int(settings["EndUpdate"])

    chains = []
    summary = []
    for window in range(WINDOWS):
        path = SOURCE / f"burnin_window_{window}.root"
        root_file = ROOT.TFile.Open(str(path), "READ")
        if (
            not root_file
            or root_file.IsZombie()
            or root_file.TestBit(ROOT.TFile.kRecovered)
        ):
            raise RuntimeError(f"Invalid or recovered burn-in chain: {path}")
        tree = root_file.Get("posteriors")
        required = ("step", "GlobalStepScale_xsec_cov", "delm2_23")
        if (
            not tree
            or tree.GetEntries() != EXPECTED_ENTRIES
            or any(not tree.GetBranch(name) for name in required)
        ):
            root_file.Close()
            raise RuntimeError(f"Missing branch or unexpected chain length: {path}")
        root_file.Close()

        arrays = ROOT.RDataFrame("posteriors", str(path)).AsNumpy(list(required))
        steps = np.asarray(arrays["step"], dtype=np.int64)
        scale = np.asarray(arrays["GlobalStepScale_xsec_cov"], dtype=np.float64)
        ordering = np.asarray(arrays["delm2_23"], dtype=np.float64)
        if (
            len(steps) != EXPECTED_ENTRIES
            or np.any(np.diff(steps) != 1)
            or not np.all(np.isfinite(scale))
            or np.any(scale <= 0)
            or not np.all(np.isfinite(ordering))
            or np.any(ordering == 0)
        ):
            raise RuntimeError(f"Invalid step, scale, or ordering values in {path}")
        chains.append((window, steps, scale))
        summary.append(
            {
                "window": window,
                "center_degrees": centers[window],
                "entries": len(steps),
                "initial_global_scale": float(scale[0]),
                "final_global_scale": float(scale[-1]),
                "minimum_global_scale": float(scale.min()),
                "maximum_global_scale": float(scale.max()),
                "normal_ordering_entries": int(np.count_nonzero(ordering > 0)),
                "inverted_ordering_entries": int(np.count_nonzero(ordering < 0)),
                "start_throw": start_throw,
                "end_update": end_update,
            }
        )

    plot_dir = OUTPUT / "plots"
    preview_dir = plot_dir / "previews"
    results_dir = OUTPUT / "results"
    for directory in (plot_dir, preview_dir, results_dir):
        if directory.exists() and any(directory.iterdir()):
            raise RuntimeError(f"Refusing to overwrite existing output: {directory}")
        directory.mkdir(parents=True, exist_ok=True)

    cmap = plt.get_cmap("viridis")
    norm = Normalize(vmin=0, vmax=WINDOWS - 1)
    fig, ax = plt.subplots(figsize=(12, 7))
    for window, steps, scale in chains:
        ax.plot(
            steps,
            scale,
            color=cmap(norm(window)),
            linewidth=0.75,
            alpha=0.8,
            rasterized=True,
        )
    ax.axvline(
        start_throw,
        color="black",
        linestyle=":",
        linewidth=0.9,
        label=f"StartThrow = {start_throw:,}",
    )
    ax.axvline(
        end_update,
        color="red",
        linestyle="--",
        linewidth=0.9,
        label=f"EndUpdate = {end_update:,}",
    )
    ax.set_yscale("log")
    ax.set(
        xlabel="MCMC step",
        ylabel="GlobalStepScale_xsec_cov",
        title="Ordering-specific Robbins–Monro scale by burn-in chain\n"
        "HK10-year stat-only Asimov fit, δCP = 0",
    )
    ax.grid(alpha=0.2, which="both")
    ax.legend(loc="best", fontsize=8)
    colorbar = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), ax=ax)
    colorbar.set_label("Burn-in chain / umbrella window")
    fig.tight_layout()
    pdf_path = plot_dir / "xsec_global_step_scale_by_burnin_chain.pdf"
    png_path = preview_dir / "xsec_global_step_scale_by_burnin_chain.png"
    fig.savefig(pdf_path, dpi=150)
    fig.savefig(png_path, dpi=150)
    plt.close(fig)

    summary_path = results_dir / "global_step_scale_by_chain.csv"
    with summary_path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(summary[0]))
        writer.writeheader()
        writer.writerows(summary)
    metadata = {
        "stage": "burnin",
        "fit": "dcp_zero",
        "windows": WINDOWS,
        "entries_per_chain": EXPECTED_ENTRIES,
        "adaptation": "ordering-specific Robbins-Monro on delm2_23",
        "scale_branch": "GlobalStepScale_xsec_cov",
        "start_throw": start_throw,
        "end_update": end_update,
        "line_color": "viridis mapped to umbrella-window index",
        "plot": str(pdf_path),
        "note": "The scale branch is plotted as recorded for each burn-in step; parallel chains do not adapt.",
    }
    (results_dir / "method.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print(pdf_path)
    print(png_path)
    print(summary_path)


if __name__ == "__main__":
    main()
