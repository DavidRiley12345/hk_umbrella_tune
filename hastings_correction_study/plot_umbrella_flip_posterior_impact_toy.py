#!/usr/bin/env python3
"""Plot the saved replica summaries from the ordering-flip posterior toy."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.backends.backend_pdf import PdfPages


STUDY = Path(__file__).resolve().parent
OUTPUT = STUDY / "plots"
SCENARIOS = [
    ("Constant", 0, STUDY / "results/umbrella_flip_toy_standalone_equal_ordering_results.txt"),
    ("Moderate", 1, STUDY / "results/umbrella_flip_toy_standalone_moderate_ordering_results.txt"),
    ("Strong", 2, STUDY / "results/umbrella_flip_toy_standalone_variable_ordering_results.txt"),
]
BINS = [
    "P(delta in [-180,-90))",
    "P(delta in [-90,0))",
    "P(delta in [0,90))",
    "P(delta in [90,180))",
]
BIN_LABELS = ["−180 to −90°", "−90 to 0°", "0 to 90°", "90 to 180°"]


def read_results(path, strength):
    lines = path.read_text().splitlines()
    metadata = dict(part.split("=", 1) for part in lines[0].split())
    if float(metadata["ordering_preference_strength"]) != strength:
        raise ValueError(f"{path}: unexpected ordering strength")
    if lines[1] != "observable,truth,original,original_se,corrected,corrected_se,original_minus_corrected,paired_se":
        raise ValueError(f"{path}: unexpected results header")
    results = {}
    for line in lines[2:]:
        if line.startswith(("original acceptance=", "corrected acceptance=", "elapsed_seconds=")):
            break
        name, *values = line.rsplit(",", 7)
        if len(values) != 7:
            raise ValueError(f"{path}: malformed result: {line}")
        results[name] = [float(value) for value in values]
    for name in ["P(IO)", *BINS]:
        if name not in results:
            raise ValueError(f"{path}: missing {name}")
    return results


def read_standalone_results(path, expected):
    lines = path.read_text().splitlines()
    header = "standalone_observable,truth,standalone,standalone_se,standalone_minus_corrected,paired_se,standalone_minus_original,original_paired_se"
    start = lines.index(header) + 1
    results = {}
    for line in lines[start:]:
        if line.startswith("standalone acceptance="):
            break
        name, *values = line.rsplit(",", 7)
        if len(values) != 7:
            raise ValueError(f"{path}: malformed standalone result: {line}")
        results[name] = [float(value) for value in values]
    for name in ["P(IO)", *BINS]:
        if name not in results or results[name][0] != expected[name][0]:
            raise ValueError(f"{path}: missing or inconsistent standalone result for {name}")
    return results


def save_figures():
    cases = []
    for name, strength, path in SCENARIOS:
        results = read_results(path, strength)
        cases.append((name, strength, results, read_standalone_results(path, results)))
    plt.rcParams.update({
        "font.size": 11,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.alpha": 0.18,
        "axes.axisbelow": True,
        "savefig.facecolor": "white",
    })
    fig, (ax_io, ax_first, ax_second) = plt.subplots(
        3, 1, figsize=(10, 11.5), gridspec_kw={"height_ratios": [1, 1.05, 1.05]}
    )
    x = np.arange(len(cases))
    for offset, index, error, label, color in [
        (-0.20, 1, 2, "Combined, likelihood only", "#D55E00"),
        (0, 3, 4, "Combined, Hastings corrected", "#0072B2"),
    ]:
        ax_io.errorbar(
            x + offset, [100 * case[2]["P(IO)"][index] for case in cases],
            yerr=[100 * case[2]["P(IO)"][error] for case in cases],
            fmt="o", capsize=4, markersize=7, color=color, label=label,
        )
    ax_io.errorbar(
        x + 0.20, [100 * case[3]["P(IO)"][1] for case in cases],
        yerr=[100 * case[3]["P(IO)"][2] for case in cases],
        fmt="o", capsize=4, markersize=7, color="#009E73", label="Standalone ordering flip",
    )
    ax_io.axhline(50, color="black", linestyle="--", linewidth=1, label="Known target")
    ax_io.set_xticks(x, [f"{name}\na = {strength}" for name, strength, _, _ in cases])
    ax_io.set_ylabel("IO probability (%)")
    ax_io.set_title("Ordering probability", loc="left", fontweight="bold")
    ax_io.set_ylim(49.75, 51.08)
    ax_io.legend(loc="upper left", ncol=2, fontsize=9, frameon=False)

    for ax, bin_name, bin_label in zip((ax_first, ax_second), BINS, BIN_LABELS):
        truths = [case[2][bin_name][0] for case in cases]
        if not np.allclose(truths, truths[0], rtol=0, atol=1e-12):
            raise ValueError(f"{bin_name}: known target differs across scenarios")
        for offset, result_index, error_index, color in [
            (-0.20, 1, 2, "#D55E00"),
            (0, 3, 4, "#0072B2"),
        ]:
            ax.errorbar(
                x + offset, [100 * case[2][bin_name][result_index] for case in cases],
                yerr=[100 * case[2][bin_name][error_index] for case in cases],
                fmt="o", capsize=4, markersize=7, color=color,
            )
        ax.errorbar(
            x + 0.20, [100 * case[3][bin_name][1] for case in cases],
            yerr=[100 * case[3][bin_name][2] for case in cases],
            fmt="o", capsize=4, markersize=7, color="#009E73",
        )
        ax.axhline(100 * truths[0], color="black", linestyle="--", linewidth=1)
        ax.set_xticks(x, [f"{name}\na = {strength}" for name, strength, _, _ in cases])
        ax.set_ylabel("Probability (%)")
        ax.set_title(f"Probability that δCP is {bin_label}  (known target: {100 * truths[0]:.2f}%)",
                     loc="left", fontweight="bold")
        ax.margins(y=0.25)
    positions = np.arange(len(BINS))
    fig.suptitle("Flip-kernel impact: synthetic posterior toy", fontsize=17, fontweight="bold")
    fig.text(0.5, 0.015, "Points show probabilities, not differences. Vertical axes are zoomed; error bars are ±1 standard error.",
             ha="center", fontsize=10)
    fig.tight_layout(rect=(0.03, 0.04, 0.98, 0.95))

    detail, axes = plt.subplots(3, 1, figsize=(10, 9.5), sharex=True, sharey=True)
    for ax, (name, strength, data, standalone) in zip(axes, cases):
        truth = np.array([100 * data[bin_name][0] for bin_name in BINS])
        original = np.array([100 * data[bin_name][1] for bin_name in BINS])
        corrected = np.array([100 * data[bin_name][3] for bin_name in BINS])
        separate = np.array([100 * standalone[bin_name][1] for bin_name in BINS])
        ax.bar(positions - 0.25, original, 0.24, color="#D55E00", alpha=0.8, label="Combined, likelihood only")
        ax.bar(positions, corrected, 0.24, color="#0072B2", alpha=0.8, label="Combined, corrected")
        ax.bar(positions + 0.25, separate, 0.24, color="#009E73", alpha=0.8, label="Standalone ordering flip")
        ax.errorbar(positions - 0.25, original, yerr=[100 * data[b][2] for b in BINS],
                    fmt="none", ecolor="black", capsize=2, linewidth=1)
        ax.errorbar(positions, corrected, yerr=[100 * data[b][4] for b in BINS],
                    fmt="none", ecolor="black", capsize=2, linewidth=1)
        ax.errorbar(positions + 0.25, separate, yerr=[100 * standalone[b][2] for b in BINS],
                    fmt="none", ecolor="black", capsize=2, linewidth=1)
        ax.plot(positions, truth, "D", color="black", markersize=5, label="Known target", zorder=5)
        ax.set_ylabel("Probability (%)")
        ax.set_title(f"{name} ordering dependence (a = {strength})", loc="left", fontweight="bold")
        ax.set_ylim(0, 51)
    axes[0].legend(loc="upper right", ncol=2, fontsize=9, frameon=False)
    axes[-1].set_xticks(positions, BIN_LABELS)
    axes[-1].set_xlabel("δCP interval (90° bins)")
    detail.suptitle("Binned δCP posterior: all toy scenarios", fontsize=17, fontweight="bold")
    detail.text(0.5, 0.012, "Error bars: ±1 standard error  •  Bars are bin probabilities, not continuous densities",
                ha="center", fontsize=10)
    detail.tight_layout(rect=(0.03, 0.04, 0.98, 0.95))

    pdf_path = OUTPUT / "umbrella_flip_posterior_toy_comparison.pdf"
    with PdfPages(pdf_path) as pdf:
        pdf.savefig(fig)
        pdf.savefig(detail)
    fig.savefig(OUTPUT / "previews/umbrella_flip_posterior_toy_summary.png", dpi=160)
    detail.savefig(OUTPUT / "previews/umbrella_flip_posterior_toy_delta_bins.png", dpi=160)
    plt.close(fig)
    plt.close(detail)
    print(f"Wrote {pdf_path}")


def save_target_model_figures():
    delta_truth = -1.601
    delta_kappa = 1.5
    delta = np.linspace(-np.pi, np.pi, 721)
    degrees = np.degrees(delta)
    delta_density = (
        np.exp(delta_kappa * np.cos(delta - delta_truth))
        / (2 * np.pi * np.i0(delta_kappa)) * np.pi / 180 * 100
    )
    model, axes = plt.subplots(2, 3, figsize=(14, 8), sharex=True)
    for column, (name, strength, _) in enumerate(SCENARIOS):
        io = 1 / (1 + np.exp(-strength * np.sin(delta - delta_truth)))
        ax = axes[0, column]
        ax.plot(degrees, delta_density, color="black", linewidth=2, label="Total")
        ax.plot(degrees, delta_density * (1 - io), color="#0072B2", linewidth=2, label="NO")
        ax.plot(degrees, delta_density * io, color="#D55E00", linewidth=2, label="IO")
        ax.set_title(f"{name} (a = {strength})", fontweight="bold")
        axes[1, column].plot(degrees, 100 * io, color="#D55E00", linewidth=2, label="IO")
        axes[1, column].plot(degrees, 100 * (1 - io), color="#0072B2", linewidth=2, label="NO")
        axes[1, column].set_ylim(0, 100)
        axes[1, column].set_xlabel("δCP (degrees)")
        for panel in axes[:, column]:
            panel.axvline(np.degrees(delta_truth), color="0.5", linestyle=":", linewidth=1)
            panel.set_xticks([-180, -90, 0, 90, 180])
            panel.set_xlim(-180, 180)
    axes[0, 0].set_ylabel("δCP density (% per degree)")
    axes[1, 0].set_ylabel("P(ordering | δCP) (%)")
    axes[0, 0].legend(frameon=False, fontsize=9)
    axes[1, 0].legend(frameon=False, fontsize=9)
    model.suptitle("Synthetic target model: δCP and ordering", fontsize=17, fontweight="bold")
    model.text(0.5, 0.012, "Top: joint ordering contributions sum to the total; bottom: conditional probabilities. Dotted line: −1.601 rad.",
               ha="center", fontsize=10)
    model.tight_layout(rect=(0.02, 0.045, 0.98, 0.94))

    theta = np.linspace(0.42, 0.64, 250)
    no_mass = np.linspace(0.00238, 0.00264, 240)
    io_mass = np.linspace(-0.00272, -0.00243, 240)
    slices, axes = plt.subplots(2, 2, figsize=(12, 8), sharex=True)
    for row, phase in enumerate([delta_truth, 0.0]):
        io_weight = 1 / (1 + np.exp(-2 * np.sin(phase - delta_truth)))
        correction = 2 * 7.53e-5 * (
            0.307 + np.cos(phase) * np.sqrt(0.0218) * np.sqrt(theta / (1 - theta))
            * 2 * np.sqrt(0.307 * (1 - 0.307))
        )
        for column, mass in enumerate([no_mass, io_mass]):
            mean = np.full_like(theta, 0.002509) if column == 0 else -0.002509 - correction
            weight = 1 - io_weight if column == 0 else io_weight
            density = weight * np.exp(
                -0.5 * ((theta[None, :] - 0.528) / 0.03) ** 2
                -0.5 * ((mass[:, None] - mean[None, :]) / 3e-5) ** 2
            )
            image = axes[row, column].pcolormesh(
                theta, mass * 1000, density, shading="auto", cmap="viridis", vmin=0, vmax=1,
                rasterized=True,
            )
            axes[row, column].plot(theta, mean * 1000, color="white", linestyle="--", linewidth=1.2)
            axes[row, column].set_title(
                f"{'NO' if column == 0 else 'IO'}, δCP = {np.degrees(phase):.1f}°"
            )
            axes[row, column].set_ylabel("Δm²23 (10⁻³ eV²)")
            axes[row, column].set_xlabel("sin²θ23")
            axes[row, column].grid(False)
    slices.suptitle("Synthetic target slices: strong ordering dependence (a = 2)",
                    fontsize=16, fontweight="bold")
    slices.text(0.5, 0.012, "Conditional on δCP; all panels share one colour scale. Dashed line: Gaussian mass-mode centre.",
                ha="center", fontsize=10)
    slices.subplots_adjust(left=0.09, right=0.86, top=0.9, bottom=0.1, hspace=0.4, wspace=0.28)
    colorbar = slices.colorbar(image, ax=axes, fraction=0.04, pad=0.04)
    colorbar.set_label("Relative conditional density (common scale)")

    pdf_path = OUTPUT / "umbrella_flip_posterior_toy_target_model.pdf"
    with PdfPages(pdf_path) as pdf:
        pdf.savefig(model)
        pdf.savefig(slices)
    model.savefig(OUTPUT / "previews/umbrella_flip_posterior_toy_delta_model.png", dpi=160)
    slices.savefig(OUTPUT / "previews/umbrella_flip_posterior_toy_mass_theta_model.png", dpi=160)
    plt.close(model)
    plt.close(slices)
    print(f"Wrote {pdf_path}")


if __name__ == "__main__":
    save_figures()
    save_target_model_figures()
