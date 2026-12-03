#!/usr/bin/env python3
"""Make per-fit trace, histogram, and ACF grids for the six-parameter comparison."""

import argparse
import csv
import json
import math
from pathlib import Path
import shlex
import subprocess
import tempfile


PARAMS = (
    ("sin2th_13", r"$\sin^2\theta_{13}$"),
    ("sin2th_23", r"$\sin^2\theta_{23}$"),
    ("delta_cp", r"$\delta_{CP}$ offset from window centre (deg)"),
    ("delm2_23", r"$\Delta m^2_{23}$"),
    ("delm2_12", r"$\Delta m^2_{12}$"),
    ("sin2th_12", r"$\sin^2\theta_{12}$"),
)
EXPECTED_ENTRIES = 20_000


def extract(runner, destination):
    import ROOT
    import numpy as np

    ROOT.gROOT.SetBatch(True)
    manifest_path = runner / "status/burnin_stage_status.json"
    manifest = json.loads(manifest_path.read_text())
    expected_ids = list(range(6))
    if not manifest.get("passed") or manifest.get("completed_task_ids") != expected_ids:
        raise ValueError(f"Burn-in manifest does not confirm all six jobs: {manifest_path}")

    centers = {}
    for line in (runner / "umbrella_centers.txt").read_text().splitlines():
        window, degrees, _ = line.split()
        centers[int(window)] = float(degrees)
    if set(centers) != set(expected_ids):
        raise ValueError("Expected exactly six umbrella-centre entries")

    records = []
    for job in expected_ids:
        config_text = (runner / f"temp_configs/tempConfig_burnin_{job}.yaml").read_text()
        if "OscCov_PDG2021_v2_step170.yaml" in config_text:
            scale = 170
        elif "Configs/CovObjs/OscCov_PDG2021_v2.yaml" in config_text:
            scale = 6
        else:
            raise ValueError(f"Cannot identify proposal scale for job {job}")
        if scale != (170 if job % 2 else 6):
            raise ValueError(f"Unexpected proposal assignment for job {job}: {scale}")

        path = runner / f"output/burnin_window_{job}.root"
        root_file = ROOT.TFile.Open(str(path), "READ")
        if not root_file or root_file.IsZombie() or root_file.TestBit(ROOT.TFile.kRecovered):
            raise ValueError(f"Cannot read complete ROOT file: {path}")
        tree = root_file.Get("posteriors")
        branches = ["step"] + [name for name, _ in PARAMS]
        if not tree or tree.GetEntries() != EXPECTED_ENTRIES or any(
            not tree.GetBranch(name) for name in branches
        ):
            raise ValueError(f"Missing posterior tree/branches or wrong length: {path}")

        arrays = ROOT.RDataFrame("posteriors", str(path)).AsNumpy(branches)
        steps = np.asarray(arrays["step"], dtype=np.int64)
        if len(steps) != EXPECTED_ENTRIES or np.any(np.diff(steps) != 1):
            raise ValueError(f"Expected {EXPECTED_ENTRIES} consecutive steps: {path}")

        parameters = {}
        for name, _ in PARAMS:
            values = np.asarray(arrays[name], dtype=np.float64)
            if not np.all(np.isfinite(values)):
                raise ValueError(f"Nonfinite values for {name}: {path}")
            parameters[name] = values.tolist()

        records.append({
            "job": job,
            "center_deg": centers[job],
            "step_scale": scale,
            "steps": steps.tolist(),
            "parameters": parameters,
        })
        root_file.Close()

    destination.write_text(json.dumps(records, allow_nan=False))


def normalized_acf(values, circular):
    import numpy as np

    values = np.asarray(values, dtype=np.float64)
    n = len(values)
    if n < 4:
        raise ValueError("At least four samples are required for an ACF")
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
    import numpy as np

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
    status = "lag_limit" if not len(nonpositive) else "ok"
    return float(tau), stop * 2 - 1, status


def plot(records, output):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    import numpy as np

    plots = output / "plots"
    previews = plots / "previews"
    results = output / "results"
    for directory in (plots, previews, results):
        directory.mkdir(parents=True, exist_ok=True)

    pdf_paths = []
    metric_rows = []
    for record in records:
        center = record["center_deg"]
        center_label = f"m{abs(int(center))}" if center < 0 else f"p{int(center)}"
        name = (
            f"fit_{record['job']}_center_{center_label}_scale_{record['step_scale']}"
            "_oscillation_diagnostics"
        )
        pdf_path = plots / f"{name}.pdf"
        png_path = previews / f"{name}.png"
        if pdf_path.exists() or png_path.exists():
            raise FileExistsError(f"Refusing to overwrite diagnostics for job {record['job']}")
        pdf_paths.append(pdf_path)

        steps = np.asarray(record["steps"], dtype=np.int64)
        fig, axes = plt.subplots(
            6, 3, figsize=(18, 15), squeeze=False,
            gridspec_kw={"width_ratios": [2.4, 1.0, 1.4]},
        )
        fig.suptitle(
            f"Fit {record['job']} | centre {center:+g}° | StepScale {record['step_scale']} "
            f"| {len(steps):,} steps",
            fontsize=14,
        )
        for column, title in enumerate(
            ("Trace (all steps)", "Marginal histogram", "Autocorrelation")
        ):
            axes[0, column].set_title(title, fontsize=10)

        for row, (parameter, label) in enumerate(PARAMS):
            values = np.asarray(record["parameters"][parameter], dtype=np.float64)
            circular = parameter == "delta_cp"
            if circular:
                displayed = np.rad2deg(np.angle(
                    np.exp(1j * (values - math.radians(center)))
                ))
                trace = displayed.copy()
                trace[1:][np.abs(np.diff(displayed)) > 180] = np.nan
            else:
                displayed = values
                trace = values

            trace_ax, hist_ax, acf_ax = axes[row]
            trace_ax.plot(steps, trace, linewidth=0.45, rasterized=True)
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
                hist_ax.hist(displayed, bins=80, histtype="step", density=True, linewidth=0.9)
                hist_ax.set_xlabel(label, fontsize=8)
            hist_ax.grid(alpha=0.2)
            hist_ax.set_ylabel("Density", fontsize=8)
            hist_ax.tick_params(labelsize=7)

            acf = normalized_acf(values, circular)
            tau, last_lag, status = integrated_acf(acf)
            if acf is None:
                acf_ax.text(0.5, 0.5, "Constant chain", ha="center", va="center",
                            transform=acf_ax.transAxes)
                ess = None
            else:
                show_lags = min(5000, len(acf) - 1)
                acf_ax.plot(np.arange(show_lags + 1), acf[:show_lags + 1], linewidth=0.7)
                ess = len(values) / tau if tau else None
                tau_text = "unavailable" if tau is None else f"{tau:.0f} steps"
                ess_text = "unavailable" if ess is None else f"{ess:.0f}"
                acf_ax.text(
                    0.98, 0.94, f"τint {tau_text}\nESS ~ {ess_text}\n{status}",
                    ha="right", va="top", fontsize=7, transform=acf_ax.transAxes,
                    bbox={"facecolor": "white", "alpha": 0.75, "edgecolor": "none"},
                )
            acf_ax.axhline(0, color="grey", linewidth=0.5)
            acf_ax.set_ylim(-0.3, 1.05)
            acf_ax.set_ylabel("Correlation", fontsize=8)
            acf_ax.set_xlabel("Lag (steps; display capped at 5,000)", fontsize=8)
            acf_ax.grid(alpha=0.2)
            acf_ax.tick_params(labelsize=7)

            delta = np.diff(values)
            moved = delta != 0
            quantiles = np.quantile(values, [0.05, 0.5, 0.95])
            metric_rows.append({
                "job": record["job"],
                "center_deg": center,
                "StepScale": record["step_scale"],
                "parameter": parameter,
                "entries": len(values),
                "changed_transitions": int(moved.sum()),
                "rms_changed_step": (
                    float(np.sqrt(np.mean(delta[moved] ** 2))) if moved.any() else 0.0
                ),
                "mean": float(values.mean()),
                "sd": float(values.std(ddof=1)),
                "q05": float(quantiles[0]),
                "median": float(quantiles[1]),
                "q95": float(quantiles[2]),
                "integrated_autocorrelation_time": tau,
                "ess_estimate": ess,
                "acf_last_lag": last_lag,
                "acf_status": status,
            })

        axes[-1, 0].set_xlabel("MCMC step", fontsize=8)
        fig.tight_layout(rect=(0, 0, 1, 0.98), h_pad=0.8, w_pad=0.6)
        with PdfPages(pdf_path) as pdf:
            pdf.savefig(fig, dpi=120)
        fig.savefig(png_path, dpi=120)
        plt.close(fig)
        print(f"Saved {pdf_path}", flush=True)

    csv_path = results / "oscillation_parameter_diagnostics.csv"
    if csv_path.exists():
        raise FileExistsError(f"Refusing to overwrite {csv_path}")
    with csv_path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(metric_rows[0]))
        writer.writeheader()
        writer.writerows(metric_rows)
    print(f"Saved {csv_path}", flush=True)
    return pdf_paths


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runner", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--extract", type=Path, help=argparse.SUPPRESS)
    args = parser.parse_args()
    runner = args.runner.resolve()
    output = args.out.resolve()

    if args.extract:
        extract(runner, args.extract)
        return

    if not (runner / "status/burnin_stage_status.json").is_file():
        parser.error("Wait for the burn-in validation manifest before plotting")
    output.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output) as temp:
        data = Path(temp) / "chains.json"
        extract_command = "conda activate mach3_core && setupATLAS && startroota9 && " + shlex.join([
            "python3",
            str(Path(__file__).resolve()),
            "--runner", str(runner),
            "--out", str(output),
            "--extract", str(data),
        ])
        subprocess.run(
            ["bash", "-ic", extract_command],
            check=True,
        )
        records = json.loads(data.read_text())
    plot(records, output)


if __name__ == "__main__":
    main()
