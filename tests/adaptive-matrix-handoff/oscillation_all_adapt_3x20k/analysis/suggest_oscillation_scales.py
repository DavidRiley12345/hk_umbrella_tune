#!/usr/bin/env python3
"""Summarize learned oscillation scales from the three adaptive burn-in matrices."""

import csv
import math
import re
import statistics
from pathlib import Path

import ROOT
import yaml


RUN_DIR = Path(__file__).resolve().parents[1]
RUNNER_DIR = Path(
    "/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/"
    "MaCh3-batch-manager/runners/oscillation_all_adapt_3x20k"
)
PARAMETERS = (
    "sin2th_12",
    "sin2th_23",
    "sin2th_13",
    "delm2_12",
    "delm2_23",
    "delta_cp",
)
EXPECTED_CENTERS = (-90.0, 0.0, 90.0)
ENTRIES = 20_000


def macro_yaml(root_file, name):
    macro = root_file.Get(name)
    if not macro:
        raise ValueError(f"Missing embedded config {name} in {root_file.GetName()}")
    return yaml.safe_load(
        "\n".join(str(line.GetString()) for line in macro.GetListOfLines())
    )


def accepted_steps(job):
    screen = RUNNER_DIR / f"screen_output/output_burnin_{job}.txt"
    match = re.search(r"(\d+) steps were accepted\.", screen.read_text())
    if not match:
        raise ValueError(f"Missing accepted-step count in {screen}")
    return int(match.group(1))


def write_csv(path, rows):
    if path.exists():
        raise FileExistsError(f"Refusing to overwrite {path}")
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    per_center = []
    correlations = []
    scales_by_parameter = {name: [] for name in PARAMETERS}
    input_scales = {}
    max_corr_by_parameter = {name: 0.0 for name in PARAMETERS}

    for job, center in enumerate(EXPECTED_CENTERS):
        chain_path = RUN_DIR / f"burnin_window_{job}.root"
        matrix_path = RUN_DIR / f"burnin_matrix_{job}.root"
        chain_file = ROOT.TFile.Open(str(chain_path), "READ")
        matrix_file = ROOT.TFile.Open(str(matrix_path), "READ")
        if (
            not chain_file
            or chain_file.IsZombie()
            or chain_file.TestBit(ROOT.TFile.kRecovered)
            or not matrix_file
            or matrix_file.IsZombie()
            or matrix_file.TestBit(ROOT.TFile.kRecovered)
        ):
            raise ValueError(f"Could not open complete ROOT outputs for job {job}")

        fit_config = macro_yaml(chain_file, "MaCh3_Config")
        cov_config = macro_yaml(chain_file, "CovarianceFolder/Config_xsec_cov")
        systematics = [
            item["Systematic"] for item in cov_config["Systematics"]
        ]
        indices = {
            item["Names"]["FancyName"]: index
            for index, item in enumerate(systematics)
        }
        if any(name not in indices for name in PARAMETERS):
            raise ValueError(f"Missing oscillation parameter in job {job}")

        tree = chain_file.Get("posteriors")
        if not tree or tree.GetEntries() != ENTRIES:
            raise ValueError(f"Expected {ENTRIES} posterior entries in {chain_path}")
        values = {name: [] for name in PARAMETERS}
        steps = []
        for entry in range(ENTRIES):
            tree.GetEntry(entry)
            steps.append(int(tree.step))
            for name in PARAMETERS:
                values[name].append(float(getattr(tree, name)))
        if any(right - left != 1 for left, right in zip(steps, steps[1:])):
            raise ValueError(f"Non-consecutive posterior steps in {chain_path}")

        initial = matrix_file.Get("0_xsec_cov_initial_throw_matrix")
        final = matrix_file.Get("xsec_cov_posfit_matrix")
        if not initial or not final:
            raise ValueError(f"Missing initial/final covariance matrix for job {job}")

        global_scale = float(fit_config["General"]["MCMC"]["XsecStepScale"])
        if global_scale <= 0:
            raise ValueError(f"Invalid global step scale in job {job}")
        accepted = accepted_steps(job)
        if not 0 <= accepted <= ENTRIES:
            raise ValueError(f"Invalid accepted-step count for job {job}: {accepted}")

        job_scales = {}
        for name in PARAMETERS:
            index = indices[name]
            systematic = systematics[index]
            error = float(systematic["Error"])
            initial_sigma = math.sqrt(float(initial[index][index]))
            final_sigma = math.sqrt(float(final[index][index]))
            if error <= 0 or final_sigma <= 0:
                raise ValueError(f"Invalid covariance diagonal for {name} in job {job}")

            # The saved matrix includes the adaptive global scale. Divide it out
            # to express the learned width as an individual MaCh3 StepScale.
            suggested_scale = final_sigma / (error * global_scale)
            current_scale = float(systematic["StepScale"])
            input_scales[name] = current_scale
            scales_by_parameter[name].append(suggested_scale)
            job_scales[name] = suggested_scale

            series = values[name]
            changed = sum(a != b for a, b in zip(series, series[1:]))
            per_center.append({
                "job": job,
                "center_deg": center,
                "parameter": name,
                "entries": ENTRIES,
                "accepted_steps": accepted,
                "acceptance_fraction": accepted / ENTRIES,
                "input_step_scale": current_scale,
                "proposal_error": error,
                "xsec_global_scale": global_scale,
                "initial_matrix_sigma": initial_sigma,
                "final_matrix_sigma": final_sigma,
                "suggested_step_scale": suggested_scale,
                "changed_transitions": changed,
                "chain_min": min(series),
                "chain_max": max(series),
            })

        for i, name in enumerate(PARAMETERS):
            ii = indices[name]
            for other in PARAMETERS[i + 1:]:
                jj = indices[other]
                corr = float(final[ii][jj]) / math.sqrt(
                    float(final[ii][ii]) * float(final[jj][jj])
                )
                correlations.append({
                    "job": job,
                    "center_deg": center,
                    "parameter_a": name,
                    "parameter_b": other,
                    "correlation": corr,
                })
                max_corr_by_parameter[name] = max(
                    max_corr_by_parameter[name], abs(corr)
                )
                max_corr_by_parameter[other] = max(
                    max_corr_by_parameter[other], abs(corr)
                )

        chain_file.Close()
        matrix_file.Close()

    summary = []
    for name in PARAMETERS:
        scales = scales_by_parameter[name]
        summary.append({
            "parameter": name,
            "input_step_scale": input_scales[name],
            "suggested_step_scale_median": statistics.median(scales),
            "suggested_step_scale_min": min(scales),
            "suggested_step_scale_max": max(scales),
            "max_abs_oscillation_correlation": max_corr_by_parameter[name],
        })

    write_csv(RUN_DIR / "results/step_scale_suggestions_by_center.csv", per_center)
    write_csv(RUN_DIR / "results/oscillation_covariance_correlations.csv", correlations)
    write_csv(RUN_DIR / "results/step_scale_recommendation_summary.csv", summary)

    print("parameter,input,median,min,max,max_abs_corr")
    for row in summary:
        print(
            f"{row['parameter']},{row['input_step_scale']:.6g},"
            f"{row['suggested_step_scale_median']:.6g},"
            f"{row['suggested_step_scale_min']:.6g},"
            f"{row['suggested_step_scale_max']:.6g},"
            f"{row['max_abs_oscillation_correlation']:.4f}"
        )


if __name__ == "__main__":
    main()
