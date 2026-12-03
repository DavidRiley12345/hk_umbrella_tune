#!/usr/bin/env python3
"""Compare fixed nominal and derived oscillation StepScale chains."""

import csv
import json
import math
import re
from pathlib import Path

import ROOT
import numpy as np
import yaml


RUN_DIR = Path(__file__).resolve().parents[1]
RUNNER_DIR = Path(
    "/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/"
    "MaCh3-batch-manager/runners/oscillation_step_scale_derived_vs_nominal_3x20k"
)
PARAMS = (
    ("sin2th_13", r"$\sin^2\theta_{13}$"),
    ("sin2th_23", r"$\sin^2\theta_{23}$"),
    ("delta_cp", r"$\delta_{CP}$ offset from centre (deg)"),
    ("delm2_23", r"$\Delta m^2_{23}$"),
    ("delm2_12", r"$\Delta m^2_{12}$"),
    ("sin2th_12", r"$\sin^2\theta_{12}$"),
)
CENTERS = (-90.0, -90.0, 0.0, 0.0, 90.0, 90.0)
ARMS = ("nominal", "derived", "nominal", "derived", "nominal", "derived")
EXPECTED_ENTRIES = 20_000


def macro_yaml(root_file, name):
    macro = root_file.Get(name)
    if not macro:
        raise ValueError(f"Missing embedded config {name} in {root_file.GetName()}")
    return yaml.safe_load(
        "\n".join(str(line.GetString()) for line in macro.GetListOfLines())
    )


def normalized_acf(values, circular):
    values = np.asarray(values, dtype=np.float64)
    n = len(values)
    fft_size = 1 << (2 * n - 1).bit_length()
    if circular:
        components = np.array([np.cos(values), np.sin(values)])
        components -= components.mean(axis=1, keepdims=True)
        spectrum = np.fft.rfft(components, n=fft_size, axis=1)
        covariance = np.fft.irfft(
            np.sum(np.abs(spectrum) ** 2, axis=0), n=fft_size
        )[:n]
    else:
        centered = values - values.mean()
        if np.dot(centered, centered) == 0:
            return None
        spectrum = np.fft.rfft(centered, n=fft_size)
        covariance = np.fft.irfft(spectrum * spectrum.conjugate(), n=fft_size)[:n]
    if not math.isfinite(float(covariance[0])) or covariance[0] <= 0:
        return None
    return covariance[: n // 2] / covariance[0]


def integrated_acf(acf):
    if acf is None:
        return None, None, "constant_chain"
    pairs = acf[: len(acf) // 2 * 2].reshape(-1, 2).sum(axis=1)
    nonpositive = np.flatnonzero(pairs <= 0)
    stop = int(nonpositive[0]) if len(nonpositive) else len(pairs)
    if stop == 0:
        return None, 1, "nonpositive_first_pair"
    tau = -1 + 2 * np.minimum.accumulate(pairs[:stop]).sum()
    if not math.isfinite(float(tau)) or tau <= 0:
        return None, (stop - 1) * 2 + 1, "nonpositive_estimate"
    return float(tau), stop * 2 - 1, "ok" if len(nonpositive) else "lag_limit"


def read_chain(job):
    arm = ARMS[job]
    center = CENTERS[job]
    root_path = RUN_DIR / f"burnin_window_{job}.root"
    screen_path = RUNNER_DIR / f"screen_output/output_burnin_{job}.txt"
    root_file = ROOT.TFile.Open(str(root_path), "READ")
    if (
        not root_file
        or root_file.IsZombie()
        or root_file.TestBit(ROOT.TFile.kRecovered)
    ):
        raise ValueError(f"Could not open complete ROOT output: {root_path}")

    config = macro_yaml(root_file, "MaCh3_Config")
    mcmc = config["General"]["MCMC"]
    umbrella = mcmc["Multicanonical"]["Umbrella"]
    adaptation = config["AdaptionOptions"]["Covariance"]["xsec_cov"]
    rm = config["AdaptionOptions"]["Settings"]["UseRobbinsMonro"]
    covariance_path = Path(config["General"]["Systematics"]["XsecCovFile"][-1])
    expected_covariance = f"OscCov_PDG2021_v2_{arm}_no_flips.yaml"
    if (
        int(mcmc["NSteps"]) != EXPECTED_ENTRIES
        or bool(adaptation["DoAdaption"])
        or bool(rm)
        or bool(umbrella["UmbrellaAdjustStepScale"])
        or bool(umbrella["AutoOverlapMode"])
        or bool(umbrella["FlipWindow"])
        or not math.isclose(
            math.degrees(float(umbrella["UmbrellaMean"])), center, abs_tol=1e-7
        )
        or float(mcmc["StartParameters"][4]) <= 0
        or covariance_path.name != expected_covariance
    ):
        raise ValueError(f"Unexpected fixed-proposal config in {root_path}")

    covariance_config = yaml.safe_load(covariance_path.read_text())
    step_scales = {
        item["Systematic"]["Names"]["FancyName"]: float(
            item["Systematic"]["StepScale"]
        )
        for item in covariance_config["Systematics"]
    }

    tree = root_file.Get("posteriors")
    branches = ["step"] + [name for name, _ in PARAMS]
    if (
        not tree
        or tree.GetEntries() != EXPECTED_ENTRIES
        or any(not tree.GetBranch(name) for name in branches)
    ):
        raise ValueError(f"Missing posterior tree/branches or wrong length: {root_path}")
    arrays = ROOT.RDataFrame("posteriors", str(root_path)).AsNumpy(branches)
    steps = np.asarray(arrays["step"], dtype=np.int64)
    if len(steps) != EXPECTED_ENTRIES or np.any(np.diff(steps) != 1):
        raise ValueError(f"Expected {EXPECTED_ENTRIES} consecutive steps: {root_path}")
    values = {
        name: np.asarray(arrays[name], dtype=np.float64)
        for name, _ in PARAMS
    }
    if any(not np.all(np.isfinite(series)) for series in values.values()):
        raise ValueError(f"Nonfinite oscillation parameter values: {root_path}")

    match = re.search(r"(\d+) steps were accepted\.", screen_path.read_text())
    if not match:
        raise ValueError(f"Missing accepted-step count in {screen_path}")
    accepted_steps = int(match.group(1))
    if not 0 <= accepted_steps <= EXPECTED_ENTRIES:
        raise ValueError(f"Invalid accepted-step count in {screen_path}")
    root_file.Close()
    return {
        "job": job,
        "center_deg": center,
        "proposal": arm,
        "accepted_steps": accepted_steps,
        "acceptance_fraction": accepted_steps / EXPECTED_ENTRIES,
        "step_scales": step_scales,
        "values": values,
    }


def chain_metrics(record):
    rows = []
    center_rad = math.radians(record["center_deg"])
    for parameter, _ in PARAMS:
        values = record["values"][parameter]
        circular = parameter == "delta_cp"
        increments = np.diff(values)
        if circular:
            increments = (increments + math.pi) % (2 * math.pi) - math.pi
            displayed = np.rad2deg(
                np.angle(np.exp(1j * (values - center_rad)))
            )
            units = "deg_offset" 
            increments = np.rad2deg(increments)
        else:
            displayed = values
            units = "native"
        changed = increments != 0
        accepted_increments = increments[changed]
        acf = normalized_acf(values, circular)
        tau, last_lag, acf_status = integrated_acf(acf)
        quantiles = np.quantile(displayed, [0.05, 0.5, 0.95])
        rows.append({
            "job": record["job"],
            "center_deg": record["center_deg"],
            "proposal": record["proposal"],
            "parameter": parameter,
            "display_units": units,
            "entries": len(values),
            "step_scale": record["step_scales"][parameter],
            "accepted_steps": record["accepted_steps"],
            "acceptance_fraction": record["acceptance_fraction"],
            "changed_transitions": int(np.count_nonzero(changed)),
            "changed_transition_fraction": float(np.mean(changed)),
            "rms_accepted_increment": (
                float(np.sqrt(np.mean(accepted_increments ** 2)))
                if len(accepted_increments) else 0.0
            ),
            "mean": float(np.mean(displayed)),
            "sd": float(np.std(displayed, ddof=1)),
            "q05": float(quantiles[0]),
            "median": float(quantiles[1]),
            "q95": float(quantiles[2]),
            "integrated_autocorrelation_time": tau,
            "ess_estimate": len(values) / tau if tau else None,
            "acf_last_lag": last_lag,
            "acf_status": acf_status,
        })
    return rows


def plot_chain(record, output):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    center = record["center_deg"]
    arm = record["proposal"]
    center_label = f"m{abs(int(center))}" if center < 0 else f"p{int(center)}"
    name = f"fit_{record['job']}_{arm}_center_{center_label}_oscillation_diagnostics"
    pdf_path = output / "plots" / f"{name}.pdf"
    png_path = output / "support/previews" / f"{name}.png"
    if pdf_path.exists() or png_path.exists():
        raise FileExistsError(f"Refusing to overwrite diagnostics for job {record['job']}")

    fig, axes = plt.subplots(
        6, 3, figsize=(18, 15), squeeze=False,
        gridspec_kw={"width_ratios": [2.4, 1.0, 1.4]},
    )
    fig.suptitle(
        f"Fit {record['job']} | {arm} proposal | centre {center:+g} deg | "
        f"{EXPECTED_ENTRIES:,} steps | acceptance {record['acceptance_fraction']:.1%}",
        fontsize=13,
    )
    for column, title in enumerate(
        ("Trace (all steps)", "Marginal histogram", "Autocorrelation")
    ):
        axes[0, column].set_title(title, fontsize=10)

    for row, (parameter, label) in enumerate(PARAMS):
        values = record["values"][parameter]
        circular = parameter == "delta_cp"
        if circular:
            displayed = np.rad2deg(
                np.angle(np.exp(1j * (values - math.radians(center))))
            )
            trace = displayed.copy()
            trace[1:][np.abs(np.diff(displayed)) > 180] = np.nan
        else:
            displayed = values
            trace = values

        trace_ax, hist_ax, acf_ax = axes[row]
        trace_ax.plot(np.arange(len(values)), trace, linewidth=0.45, rasterized=True)
        trace_ax.grid(alpha=0.2)
        trace_ax.set_ylabel(label, fontsize=8)
        trace_ax.tick_params(labelsize=7)
        if circular:
            trace_ax.axhline(0, color="grey", linewidth=0.5)
            hist_ax.hist(
                displayed, bins=np.linspace(-180, 180, 81),
                histtype="step", density=True, linewidth=0.9,
            )
            hist_ax.set_xlabel("Offset from centre (deg)", fontsize=8)
        else:
            hist_ax.hist(
                displayed, bins=80, histtype="step", density=True, linewidth=0.9
            )
            hist_ax.set_xlabel(label, fontsize=8)
        hist_ax.grid(alpha=0.2)
        hist_ax.set_ylabel("Density", fontsize=8)
        hist_ax.tick_params(labelsize=7)

        acf = normalized_acf(values, circular)
        tau, _, status = integrated_acf(acf)
        if acf is None:
            acf_ax.text(
                0.5, 0.5, "Constant chain", ha="center", va="center",
                transform=acf_ax.transAxes,
            )
            ess_text = "unavailable"
        else:
            show_lags = min(5000, len(acf) - 1)
            acf_ax.plot(np.arange(show_lags + 1), acf[:show_lags + 1], linewidth=0.7)
            ess_text = (
                "unavailable" if tau is None else f"{len(values) / tau:.0f}"
            )
            tau_text = "unavailable" if tau is None else f"{tau:.0f}"
            acf_ax.text(
                0.98, 0.94, f"tau_int {tau_text}\nESS ~ {ess_text}\n{status}",
                ha="right", va="top", fontsize=7, transform=acf_ax.transAxes,
                bbox={"facecolor": "white", "alpha": 0.75, "edgecolor": "none"},
            )
        acf_ax.axhline(0, color="grey", linewidth=0.5)
        acf_ax.set_ylim(-0.3, 1.05)
        acf_ax.set_ylabel("Correlation", fontsize=8)
        acf_ax.set_xlabel("Lag (steps; display capped at 5,000)", fontsize=8)
        acf_ax.grid(alpha=0.2)
        acf_ax.tick_params(labelsize=7)

    axes[-1, 0].set_xlabel("MCMC step", fontsize=8)
    fig.tight_layout(rect=(0, 0, 1, 0.98), h_pad=0.8, w_pad=0.6)
    fig.savefig(pdf_path, dpi=120)
    fig.savefig(png_path, dpi=120)
    plt.close(fig)
    print(f"Saved {pdf_path}", flush=True)


def write_csv(path, rows):
    if path.exists():
        raise FileExistsError(f"Refusing to overwrite {path}")
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    ROOT.gROOT.SetBatch(True)
    manifest_path = RUNNER_DIR / "status/burnin_stage_status.json"
    manifest = json.loads(manifest_path.read_text())
    if (
        not manifest.get("passed")
        or manifest.get("completed_task_ids") != list(range(len(CENTERS)))
    ):
        raise ValueError(f"Burn-in manifest does not confirm all six jobs: {manifest_path}")

    for directory in (
        RUN_DIR / "plots",
        RUN_DIR / "support/previews",
        RUN_DIR / "results",
    ):
        directory.mkdir(parents=True, exist_ok=True)

    records = [read_chain(job) for job in range(len(CENTERS))]
    acceptance_rows = [
        {
            "job": record["job"],
            "center_deg": record["center_deg"],
            "proposal": record["proposal"],
            "accepted_steps": record["accepted_steps"],
            "attempted_steps": EXPECTED_ENTRIES,
            "acceptance_fraction": record["acceptance_fraction"],
        }
        for record in records
    ]
    metric_rows = [
        metric
        for record in records
        for metric in chain_metrics(record)
    ]
    by_key = {
        (row["center_deg"], row["proposal"], row["parameter"]): row
        for row in metric_rows
    }
    paired_rows = []
    for center in sorted(set(CENTERS)):
        for parameter, _ in PARAMS:
            nominal = by_key[(center, "nominal", parameter)]
            derived = by_key[(center, "derived", parameter)]
            paired_rows.append({
                "center_deg": center,
                "parameter": parameter,
                "nominal_job": nominal["job"],
                "derived_job": derived["job"],
                "nominal_step_scale": nominal["step_scale"],
                "derived_step_scale": derived["step_scale"],
                "nominal_acceptance_fraction": nominal["acceptance_fraction"],
                "derived_acceptance_fraction": derived["acceptance_fraction"],
                "nominal_changed_transitions": nominal["changed_transitions"],
                "derived_changed_transitions": derived["changed_transitions"],
                "nominal_rms_accepted_increment": nominal["rms_accepted_increment"],
                "derived_rms_accepted_increment": derived["rms_accepted_increment"],
                "nominal_ess_estimate": nominal["ess_estimate"],
                "derived_ess_estimate": derived["ess_estimate"],
                "derived_to_nominal_ess_ratio": (
                    derived["ess_estimate"] / nominal["ess_estimate"]
                    if nominal["ess_estimate"] and derived["ess_estimate"] else None
                ),
            })

    write_csv(RUN_DIR / "results/chain_acceptance_summary.csv", acceptance_rows)
    write_csv(RUN_DIR / "results/oscillation_parameter_diagnostics.csv", metric_rows)
    write_csv(RUN_DIR / "results/paired_step_scale_comparison.csv", paired_rows)
    for record in records:
        plot_chain(record, RUN_DIR)

    print("job,center_deg,proposal,accepted_steps,acceptance_fraction")
    for row in acceptance_rows:
        print(
            f"{row['job']},{row['center_deg']:.0f},{row['proposal']},"
            f"{row['accepted_steps']},{row['acceptance_fraction']:.6f}"
        )
    print("center_deg,parameter,nominal_ess,derived_ess,derived_to_nominal_ess_ratio")
    for row in paired_rows:
        ratio = row["derived_to_nominal_ess_ratio"]
        print(
            f"{row['center_deg']:.0f},{row['parameter']},"
            f"{row['nominal_ess_estimate']},{row['derived_ess_estimate']},"
            f"{ratio}"
        )


if __name__ == "__main__":
    main()
