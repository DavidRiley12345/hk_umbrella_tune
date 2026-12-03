from array import array
import csv
from concurrent.futures import ThreadPoolExecutor
import argparse
import json
import math
import os
from pathlib import Path
import resource
import subprocess

import ROOT


BASE = Path(__file__).resolve().parent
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
STATUS = RUNNER / "status/parallel_stage_status.json"
EXE = Path(
    "/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/"
    "mach3-core/build-ordering-adaptation/bin/RHat"
)
PARAMETERS = (
    "sin2th_13",
    "sin2th_23",
    "delta_cp",
    "delm2_23",
    "delm2_12",
    "sin2th_12",
)
PARAMETER_ORDER = (
    "sin2th_12",
    "sin2th_23",
    "sin2th_13",
    "delm2_12",
    "delm2_23",
    "delta_cp",
)
EXPECTED_WINDOWS = 30
JOBS_PER_WINDOW = 4
EXPECTED_ENTRIES = 200_000

ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)
ROOT.gInterpreter.Declare(
    r"""
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>
#include "TFile.h"
#include "TTree.h"

std::vector<double> preview_chain_moments(const char* path) {
  TFile file(path, "READ");
  auto* tree = file.Get<TTree>("posteriors");
  if(file.IsZombie() || file.TestBit(TFile::kRecovered) || !tree)
    throw std::runtime_error("Invalid or recovered posterior input");

  const std::array<const char*, 6> names{{
    "sin2th_13", "sin2th_23", "delta_cp",
    "delm2_23", "delm2_12", "sin2th_12"
  }};
  std::array<double, 6> values{}, means{}, m2{}, low{}, high{};
  low.fill(std::numeric_limits<double>::infinity());
  high.fill(-std::numeric_limits<double>::infinity());

  unsigned int step = 0;
  tree->SetBranchStatus("*", false);
  tree->SetBranchStatus("step", true);
  if(tree->SetBranchAddress("step", &step) < 0)
    throw std::runtime_error("Missing step branch");
  for(size_t j = 0; j < names.size(); ++j) {
    tree->SetBranchStatus(names[j], true);
    if(tree->SetBranchAddress(names[j], &values[j]) < 0)
      throw std::runtime_error("Missing oscillation parameter branch");
  }

  const auto entries = tree->GetEntries();
  const auto cutoff = entries / 5;
  long long count = 0;
  unsigned int minstep = std::numeric_limits<unsigned int>::max();
  unsigned int maxstep = 0;
  for(long long i = 0; i < entries; ++i) {
    if(tree->GetEntry(i) <= 0)
      throw std::runtime_error("Unreadable posterior entry");
    minstep = std::min(minstep, step);
    maxstep = std::max(maxstep, step);
    if(step < cutoff) continue;

    ++count;
    for(size_t j = 0; j < names.size(); ++j) {
      if(!std::isfinite(values[j]))
        throw std::runtime_error("Non-finite oscillation parameter");
      const auto delta = values[j] - means[j];
      means[j] += delta / static_cast<double>(count);
      m2[j] += delta * (values[j] - means[j]);
      low[j] = std::min(low[j], values[j]);
      high[j] = std::max(high[j], values[j]);
    }
  }
  if(count < 2)
    throw std::runtime_error("Insufficient retained posterior entries");

  std::vector<double> result{
    static_cast<double>(entries), static_cast<double>(count),
    static_cast<double>(cutoff), static_cast<double>(minstep),
    static_cast<double>(maxstep)
  };
  for(size_t j = 0; j < names.size(); ++j) {
    result.insert(result.end(), {
      means[j], m2[j] / static_cast<double>(count), low[j], high[j]
    });
  }
  tree->ResetBranchAddresses();
  return result;
}
"""
)


def successful_windows():
    status = json.loads(STATUS.read_text())
    if status.get("stage") != "parallel":
        raise RuntimeError(f"Unexpected workflow stage in {STATUS}")
    expected = set(status["expected_task_ids"])
    if expected != set(range(EXPECTED_WINDOWS * JOBS_PER_WINDOW)):
        raise RuntimeError("Parallel status does not describe the expected 120 jobs")
    failed = {item["task_id"] for item in status.get("failed_tasks", [])}
    complete = set(status["completed_task_ids"]) - failed

    windows = []
    for window in range(EXPECTED_WINDOWS):
        task_ids = {
            window * JOBS_PER_WINDOW + job
            for job in range(JOBS_PER_WINDOW)
        }
        if task_ids <= complete:
            windows.append(window)
    if not windows:
        raise RuntimeError("No window has four successfully completed parallel chains")
    return status, failed, windows


def validate_inputs(windows):
    if not EXE.is_file() or not os.access(EXE, os.X_OK):
        raise RuntimeError(f"RHat executable is unavailable: {EXE}")

    for window in windows:
        for job in range(JOBS_PER_WINDOW):
            path = SOURCE / f"parallel_window_{window}_job_{job}.root"
            if not path.is_file() or path.stat().st_size == 0:
                raise RuntimeError(f"Missing or empty successful chain: {path}")
            file = ROOT.TFile.Open(str(path))
            if not file or file.IsZombie() or file.TestBit(ROOT.TFile.kRecovered):
                raise RuntimeError(f"Invalid or recovered successful chain: {path}")
            tree = file.Get("posteriors")
            if not tree or tree.GetEntries() != EXPECTED_ENTRIES:
                entries = tree.GetEntries() if tree else "missing tree"
                file.Close()
                raise RuntimeError(
                    f"Unexpected posterior entries in {path}: {entries}"
                )
            file.Close()


def run_window(window):
    result_dir = BASE / "results" / f"window_{window:03d}"
    result_dir.mkdir(parents=True, exist_ok=True)
    inputs = []
    for job in range(JOBS_PER_WINDOW):
        source = SOURCE / f"parallel_window_{window}_job_{job}.root"
        local = result_dir / source.name
        if local.exists() or local.is_symlink():
            raise RuntimeError(f"Refusing to overwrite diagnostic input link: {local}")
        local.symlink_to(source)
        inputs.append(str(local))

    log_path = BASE / "log" / f"window_{window:03d}_rhat.log"
    if log_path.exists():
        raise RuntimeError(f"Refusing to overwrite existing log: {log_path}")
    environment = dict(os.environ, OMP_NUM_THREADS="1", OMP_DYNAMIC="FALSE")
    with log_path.open("x") as stream:
        subprocess.run(
            [
                "taskset",
                "-c",
                str(16 + window % 2),
                str(EXE),
                "1",
                *inputs,
            ],
            cwd=result_dir,
            env=environment,
            stdout=stream,
            stderr=subprocess.STDOUT,
            check=True,
        )
    outputs = list(result_dir.glob("*_diag.root"))
    if len(outputs) != 1 or outputs[0].stat().st_size == 0:
        raise RuntimeError(f"Expected one non-empty RHat output in {result_dir}")
    return window, inputs, outputs[0]


def collect_window(window, inputs, output):
    moments = [
        list(ROOT.preview_chain_moments(path))
        for path in inputs
    ]
    counts = [int(item[1]) for item in moments]
    if len(set(counts)) != 1:
        raise RuntimeError(f"Unequal retained sample counts in window {window}")
    retained = counts[0]

    file = ROOT.TFile.Open(str(output))
    if not file or file.IsZombie() or file.TestBit(ROOT.TFile.kRecovered):
        raise RuntimeError(f"Invalid RHat output: {output}")
    try:
        within_hist = file.Get("StandardDeviationGlobalPlot")
        marginal_hist = file.Get("MarginalPosteriorVariancePlot")
        if not within_hist or not marginal_hist:
            raise RuntimeError(f"Missing RHat variance histograms in {output}")

        rows = []
        job_rows = []
        for parameter in PARAMETERS:
            index_in_params = PARAMETERS.index(parameter)
            means = [item[5 + 4 * index_in_params] for item in moments]
            variances = [item[6 + 4 * index_in_params] for item in moments]
            within = sum(variances) / JOBS_PER_WINDOW
            mean = sum(means) / JOBS_PER_WINDOW
            between = retained * sum((value - mean) ** 2 for value in means) / (
                JOBS_PER_WINDOW - 1
            )
            if within <= 0:
                raise RuntimeError(
                    f"Non-positive within-chain variance for {parameter}, window {window}"
                )
            rhat = math.sqrt(
                (retained - 1) / retained + between / (retained * within)
            )

            # Match the parameter ordering used by the prior Rhat-versus-window analysis.
            bin_index = 126 + PARAMETER_ORDER.index(parameter)
            macro_within = within_hist.GetBinContent(bin_index)
            macro_marginal = marginal_hist.GetBinContent(bin_index)
            macro_rhat = (
                math.sqrt(macro_marginal / macro_within)
                if macro_within > 0 and macro_marginal >= 0
                else None
            )
            if (
                not math.isclose(within, macro_within, rel_tol=1e-4, abs_tol=1e-25)
                or macro_rhat is None
                or not math.isclose(rhat, macro_rhat, rel_tol=1e-5)
            ):
                raise RuntimeError(
                    f"Independent Rhat cross-check failed for {parameter}, "
                    f"window {window}: {rhat} vs {macro_rhat}"
                )

            rows.append(
                {
                    "window": window,
                    "center_degrees": -174 + 12 * window,
                    "parameter": parameter,
                    "jobs": JOBS_PER_WINDOW,
                    "retained_per_job": retained,
                    "rhat": rhat,
                    "macro_rhat": macro_rhat,
                    "status": "finite",
                }
            )
            for job, item in enumerate(moments):
                job_rows.append(
                    {
                        "window": window,
                        "center_degrees": -174 + 12 * window,
                        "job": job,
                        "parameter": parameter,
                        "entries": int(item[0]),
                        "retained": int(item[1]),
                        "step_cutoff": int(item[2]),
                        "step_min": int(item[3]),
                        "step_max": int(item[4]),
                        "mean": means[job],
                        "population_variance": variances[job],
                        "minimum": item[7 + 4 * index_in_params],
                        "maximum": item[8 + 4 * index_in_params],
                    }
                )
        return rows, job_rows
    finally:
        file.Close()


def write_csv(path, rows):
    if not rows:
        raise RuntimeError(f"Refusing to write an empty CSV: {path}")
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def make_plot(rows, overwrite=False):
    plot_dir = BASE / "plots"
    plot_dir.mkdir(exist_ok=True)
    pdf = plot_dir / "rhat_by_window.pdf"
    png = plot_dir / "rhat_by_window.png"
    if not overwrite and (pdf.exists() or png.exists()):
        raise RuntimeError("Refusing to overwrite an existing Rhat plot")

    canvas = ROOT.TCanvas(
        "rhat_preview",
        "Four-chain ordinary R-hat by umbrella window, Asimov delta CP zero",
        1200,
        850,
    )
    canvas.Divide(3, 2)
    panels = (
        ("sin2th_13", "sin^{2}(#theta_{13})"),
        ("sin2th_23", "sin^{2}(#theta_{23})"),
        ("delta_cp", "#delta_{CP}"),
        ("delm2_23", "#Delta m^{2}_{23}"),
        ("delm2_12", "#Delta m^{2}_{12}"),
        ("sin2th_12", "sin^{2}(#theta_{12})"),
    )
    objects = []
    for panel_index, (parameter, label) in enumerate(panels, 1):
        selected = sorted(
            (row for row in rows if row["parameter"] == parameter),
            key=lambda row: int(row["window"]),
        )
        if not selected:
            raise RuntimeError(f"No valid Rhat values for {parameter}")
        canvas.cd(panel_index).SetGrid()

        segments = []
        for row in selected:
            window = int(row["window"])
            if not segments or window != int(segments[-1][-1]["window"]) + 1:
                segments.append([])
            segments[-1].append(row)

        ymax = max(1.015, max(row["rhat"] for row in selected) * 1.005)
        frame = ROOT.gPad.DrawFrame(
            0,
            0.998,
            EXPECTED_WINDOWS - 1,
            ymax,
            f"{label}: ordinary unsplit R-hat;"
            "Window number (0-based);R-hat",
        )
        objects.append(frame)
        for segment_index, segment in enumerate(segments):
            graph = ROOT.TGraph(
                len(segment),
                array("d", [float(row["window"]) for row in segment]),
                array("d", [float(row["rhat"]) for row in segment]),
            )
            graph.SetMarkerStyle(20)
            graph.SetMarkerSize(0.65)
            graph.Draw("LP SAME")
            objects.append(graph)

        line = ROOT.TLine(0, 1.01, EXPECTED_WINDOWS - 1, 1.01)
        line.SetLineColor(ROOT.kRed + 1)
        line.SetLineStyle(2)
        line.Draw()
        objects.append(line)

    canvas.Print(str(pdf))
    canvas.Print(str(png))
    if not pdf.is_file() or pdf.stat().st_size == 0:
        raise RuntimeError("Rhat PDF was not created")
    if not png.is_file() or png.stat().st_size == 0:
        raise RuntimeError("Rhat PNG preview was not created")
    return pdf, png


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--plot-only",
        action="store_true",
        help="Regenerate the figure from previously validated Rhat results",
    )
    args = parser.parse_args()
    if args.plot_only:
        rows = list(
            csv.DictReader((BASE / "results/oscillation_rhat.csv").open())
        )
        if not rows:
            raise RuntimeError("No saved Rhat rows are available to plot")
        for row in rows:
            row["window"] = int(row["window"])
            row["rhat"] = float(row["rhat"])
        method_path = BASE / "results/method.json"
        method = json.loads(method_path.read_text())
        status = json.loads(STATUS.read_text())
        failed = {item["task_id"] for item in status.get("failed_tasks", [])}
        method["successful_jobs"] = len(
            set(status["completed_task_ids"]) - failed
        )
        method["workflow_stage_passed"] = status["passed"]
        method_path.write_text(json.dumps(method, indent=2) + "\n")
        pdf, png = make_plot(rows, overwrite=True)
        print(f"PDF: {pdf}", flush=True)
        print(f"PNG: {png}", flush=True)
        return

    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    if not {16, 17} <= os.sched_getaffinity(0):
        raise RuntimeError("Required E-core CPUs 16 and 17 are unavailable")
    os.sched_setaffinity(0, {16, 17})

    results_dir = BASE / "results"
    log_dir = BASE / "log"
    for path in (results_dir, log_dir):
        if path.exists() and any(path.iterdir()):
            raise RuntimeError(f"Refusing to overwrite existing analysis data: {path}")
        path.mkdir(exist_ok=True)

    status, failed, windows = successful_windows()
    validate_inputs(windows)
    print(
        f"Analyzing {len(windows)} complete windows with four successful "
        f"parallel chains each; excluded task IDs: {sorted(failed)}",
        flush=True,
    )

    rows = []
    job_rows = []
    with ThreadPoolExecutor(max_workers=2) as pool:
        for window, inputs, output in pool.map(run_window, windows):
            current, per_job = collect_window(window, inputs, output)
            rows.extend(current)
            job_rows.extend(per_job)
            print(
                f"Window {window:02d} ({-174 + 12 * window:+d} deg): "
                f"Rhat macro cross-check passed; "
                f"{current[0]['retained_per_job']:,} samples/job",
                flush=True,
            )

    write_csv(results_dir / "oscillation_rhat.csv", rows)
    write_csv(results_dir / "job_moments.csv", job_rows)
    method = {
        "method": "ordinary unsplit Rhat, raw parameters, no rank normalization or folding",
        "executable": str(EXE),
        "thinning": 1,
        "selection": "step >= floor(tree_entries / 5), matching RHatCalculator",
        "windows_expected": EXPECTED_WINDOWS,
        "windows_included": windows,
        "windows_excluded": sorted(set(range(EXPECTED_WINDOWS)) - set(windows)),
        "jobs_per_window": JOBS_PER_WINDOW,
        "entries_per_successful_chain": EXPECTED_ENTRIES,
        "successful_jobs": len(set(status["completed_task_ids"]) - failed),
        "failed_task_ids_excluded": sorted(failed),
        "workflow_stage_passed": status["passed"],
        "note": (
            "This is a preview from the delta_cp=0 fit only. Rhat is shown "
            "only where all four parallel jobs completed successfully. "
            "Raw delta_cp Rhat is coordinate-dependent."
        ),
    }
    with (results_dir / "method.json").open("x") as stream:
        json.dump(method, stream, indent=2)
        stream.write("\n")

    pdf, png = make_plot(rows)
    print(f"PDF: {pdf}", flush=True)
    print(f"PNG: {png}", flush=True)
    for parameter in PARAMETERS:
        values = [row for row in rows if row["parameter"] == parameter]
        worst = max(values, key=lambda row: row["rhat"])
        print(
            f"{parameter}: max Rhat={worst['rhat']:.6f} at window "
            f"{worst['window']} ({worst['center_degrees']:+d} deg); "
            f"{sum(row['rhat'] > 1.01 for row in values)} valid windows > 1.01",
            flush=True,
        )


if __name__ == "__main__":
    main()
