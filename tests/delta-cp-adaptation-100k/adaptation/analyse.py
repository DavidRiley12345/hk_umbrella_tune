import csv
import importlib.util
import json
import math
import os
from pathlib import Path
import re
import subprocess

os.sched_setaffinity(0, {16, 17})
import ROOT
import numpy as np
import yaml
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

BASE = Path(__file__).resolve().parent
SOURCE = BASE.parent
WINDOWS = [0, 10, 20, 30, 40, 50]
PARAMS = ["sin2th_12", "sin2th_23", "sin2th_13", "delm2_12", "delm2_23", "delta_cp"]
reference = SOURCE.parent / "MO_mpihalf/mixing/analyse.py"
spec = importlib.util.spec_from_file_location("previous_mixing", reference)
previous = importlib.util.module_from_spec(spec)
spec.loader.exec_module(previous)
ROOT.gROOT.SetBatch(True)


def open_file(path):
    file = ROOT.TFile.Open(str(path))
    if not file or file.IsZombie() or file.TestBit(ROOT.TFile.kRecovered):
        raise RuntimeError(f"Invalid ROOT file: {path}")
    return file


def configuration(file):
    macro = file.Get("MaCh3_Config")
    if not macro:
        raise RuntimeError("Missing embedded production configuration")
    return yaml.safe_load("\n".join(str(line.GetString()) for line in macro.GetListOfLines()))


def table(name, rows):
    with (BASE / "results" / name).open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    if (BASE / "results/final_burnin_scales.csv").exists():
        raise RuntimeError("Refusing to overwrite previous adaptation analysis")
    summaries, proposals, histories = [], [], []
    with PdfPages(BASE / "plots/burnin_scale_evolution.pdf") as pdf:
        fig_all, ax_all = plt.subplots(figsize=(12, 7))
        example_fig, example_axes = plt.subplots(3, 2, figsize=(12, 11))
        for w in range(60):
            path = SOURCE / f"burnin_window_{w}.root"
            file = open_file(path)
            config = configuration(file)
            settings = config["AdaptionOptions"]["Settings"]
            options = config["AdaptionOptions"]["Covariance"]["xsec_cov"]
            if not options["DoAdaption"] or not settings["UseRobbinsMonro"]:
                raise RuntimeError(f"Burn-in {w} does not enable Robbins-Monro")
            covariance_macro = file.Get("CovarianceFolder/Config_xsec_cov")
            cov = yaml.safe_load("\n".join(str(line.GetString()) for line in covariance_macro.GetListOfLines()))
            # Preserve the recorded parameter ordering, not a hard-coded index.
            if not isinstance(cov, dict) or "Systematics" not in cov:
                raise RuntimeError(f"Unexpected covariance metadata: {list(cov)[:5]}")
            names = [entry["Systematic"]["Names"]["FancyName"] for entry in cov["Systematics"]]
            indices = {p: names.index(p) for p in PARAMS}
            file.Close()
            data = ROOT.RDataFrame("posteriors", str(path)).AsNumpy(
                ["step", "GlobalStepScale_xsec_cov", "accProb"])
            step, scale, acc = [np.asarray(data[k]) for k in ["step", "GlobalStepScale_xsec_cov", "accProb"]]
            if len(step) != 100000 or not np.all(np.diff(step.astype(np.int64)) == 1):
                raise RuntimeError("Unexpected burn-in length/step sequence")
            if not np.all(np.isfinite(scale)) or np.any(scale <= 0):
                raise RuntimeError("Invalid recorded global scale")
            end = int(settings["EndUpdate"])
            plateau = scale[step > end]
            if not len(plateau) or not np.all(plateau == plateau[0]):
                raise RuntimeError(f"Burn-in scale not frozen after EndUpdate in window {w}")
            row = dict(window=w, entries=len(step), initial_global_scale=scale[0],
                       final_global_scale=scale[-1], minimum_global_scale=scale.min(),
                       maximum_global_scale=scale.max(), final_over_initial=scale[-1]/scale[0],
                       scale_at_start_throw=scale[np.flatnonzero(step == settings["StartThrow"])[0]],
                       start_throw=settings["StartThrow"], end_update=end,
                       last_scale_change_step=int(step[np.flatnonzero(np.diff(scale) != 0)[-1]+1]),
                       mean_acceptance_after_adaptation=float(acc[step > end].mean()),
                       target_acceptance=settings["TargetAcceptance"])
            summaries.append(row)
            matrix_file = open_file(SOURCE / f"burnin_matrix_{w}.root")
            final_matrix = matrix_file.Get("xsec_cov_posfit_matrix")
            initial_matrix = matrix_file.Get("0_xsec_cov_initial_throw_matrix")
            if not final_matrix or not initial_matrix:
                raise RuntimeError("Missing final/initial proposal matrix")
            for p in PARAMS:
                i = indices[p]
                initial = math.sqrt(initial_matrix[i][i])
                final = math.sqrt(final_matrix[i][i])
                if not initial > 0 or not final > 0:
                    raise RuntimeError("Invalid proposal variance")
                proposals.append(dict(window=w, parameter=p, initial_saved_sigma=initial,
                                      final_saved_sigma=final, final_over_initial=final/initial,
                                      skipped_adaptation=p in options["ParametersToSkip"]))
            for key in matrix_file.GetListOfKeys():
                match = re.fullmatch(r"(\d+)_xsec_cov_throw_matrix", key.GetName())
                if match:
                    matrix = key.ReadObj()
                    histories.append(dict(window=w, step=int(match[1]),
                                          saved_dcp_sigma=math.sqrt(matrix[indices["delta_cp"]][indices["delta_cp"]])))
            matrix_file.Close()
            ax_all.semilogy(step[::100], scale[::100], lw=.5, alpha=.4,
                            color=plt.cm.viridis(w/59))
            if w in WINDOWS:
                ax = example_axes.flat[WINDOWS.index(w)]
                ax.semilogy(step[::100], scale[::100], lw=1)
                ax.axvline(settings["StartThrow"], color="green", ls=":", label="StartThrow")
                ax.axvline(end, color="red", ls=":", label="EndUpdate")
                ax.set(title=f"Window {w}: final = {scale[-1]:.4g}",
                       xlabel="Burn-in step", ylabel="GlobalStepScale_xsec_cov")
                ax.legend(fontsize=7)
                ax.grid(alpha=.2)
            print(f"Burn-in {w}: final scale {scale[-1]:.6g}", flush=True)
        ax_all.set(xlabel="Burn-in step", ylabel="GlobalStepScale_xsec_cov",
                   title="All 60 burn-in scale histories; decimated display (every 100th entry)")
        ax_all.axvline(30000, color="green", ls=":", label="StartThrow = 30,000")
        ax_all.axvline(80000, color="red", ls=":", label="EndUpdate = 80,000")
        ax_all.legend()
        ax_all.grid(alpha=.2)
        fig_all.tight_layout()
        pdf.savefig(fig_all)
        plt.close(fig_all)
        example_fig.suptitle("Representative burn-in histories; parallels do not adapt")
        example_fig.tight_layout()
        pdf.savefig(example_fig)
        plt.close(example_fig)
    table("final_burnin_scales.csv", summaries)
    table("saved_proposal_sigmas.csv", proposals)
    table("saved_dcp_sigma_history.csv", histories)
    fig, axes = plt.subplots(3, 1, figsize=(12, 11), sharex=True)
    x = np.arange(60)
    axes[0].semilogy(x, [r["final_global_scale"] for r in summaries], ".-")
    axes[0].axhline(.01, color="grey", ls="--", label="Initial global scale = 0.01")
    axes[0].set_ylabel("Final recorded global scale")
    axes[0].legend()
    dcp = [r for r in proposals if r["parameter"] == "delta_cp"]
    axes[1].semilogy(x, [r["final_saved_sigma"] for r in dcp], ".-",
                     label="Final saved dCP proposal sigma")
    axes[1].set_ylabel("Saved dCP sigma (rad)")
    axes[1].legend()
    for p in PARAMS:
        selected = [r for r in proposals if r["parameter"] == p]
        axes[2].semilogy(x, [r["final_over_initial"] for r in selected], ".-", label=p)
    axes[2].axhline(1, color="grey", ls="--")
    axes[2].set(xlabel="Window number", ylabel="Final / initial saved matrix sigma")
    axes[2].legend(ncol=3, fontsize=8)
    for ax in axes:
        ax.grid(alpha=.2)
    fig.suptitle("Burn-in adaptation: final scale versus window\n"
                 "Global multiplier alone is not the physical proposal width")
    fig.tight_layout()
    fig.savefig(BASE / "plots/final_step_scale_by_window.pdf")
    plt.close(fig)
    rhats = {(int(r["window"]), r["parameter"]): float(r["rhat"])
             for r in previous.read_csv(SOURCE / "rhat/results/oscillation_rhat.csv")}
    for w in WINDOWS:
        for j in range(5):
            path = SOURCE / f"parallel_window_{w}_job_{j}.root"
            file = open_file(path)
            config = configuration(file)
            if config["AdaptionOptions"]["Covariance"]["xsec_cov"]["DoAdaption"]:
                raise RuntimeError("Unexpected adaptation in a parallel job")
            if file.Get("posteriors").GetBranch("GlobalStepScale_xsec_cov"):
                raise RuntimeError("Unexpected adaptive-scale branch in parallel")
            file.Close()
            local = BASE / "diagnostics" / f"window_{w:03d}_job_{j}.root"
            if not local.exists():
                local.symlink_to(path)
            if local.resolve() != path.resolve():
                raise RuntimeError("Unexpected input symlink")
            summary = local.with_suffix(".csv")
            with (BASE / "log" / f"window_{w:03d}_job_{j}.log").open("x") as stream:
                subprocess.run(["taskset", "-c", "16", str(BASE / "diagnose"),
                                str(local), str(summary)],
                               stdout=stream, stderr=subprocess.STDOUT,
                               env=dict(os.environ, OMP_NUM_THREADS="1"), check=True)
    checked = previous.plot_parallel_examples(
        SOURCE, BASE / "diagnostics", BASE / "plots/dcp_trace_acf_every_10_windows.pdf",
        WINDOWS, rhats, entries=5000, n_lags=2500, block_size=1)
    table("parallel_examples_checks.csv", checked)
    metadata = dict(
        source=str(SOURCE), burnin_windows=60, burnin_entries=100000,
        parallel_windows=WINDOWS, jobs_per_window=5, parallel_entries=5000,
        selection="All entries; adaptation in burn-in only, disabled in all 30 plotted parallel jobs.",
        scale="GlobalStepScale_xsec_cov recorded in burn-in; final saved matrix diagonal also shown because scale and covariance both change.",
        saved_matrix="Already includes Robbins-Monro scale; do not multiply its sigma by final global scale again.",
        acf="Existing MaCh3 FFT driver, 2500 lags; circular ACF, lag0 at ROOT underflow. All 30 checked independently with NumPy; linear job0 overlay.",
        trace="All 5000 entries plotted; shared histogram bin edges across jobs in each window; no sampler, no new sampling.",
        comparison="Prior run used AutoOverlapMode false width 0.25. This run uses AutoOverlapMode true with 60 windows and SigmaOverlap 3: actual width pi/(59*3) = 0.01775 rad, not YAML's unused 0.25.",
        caution="Global scale reduction alone does not establish collapse of physical proposal widths, or causation of high Rhat. Short production runs and different bias widths confound comparison."
    )
    (BASE / "results/method.json").write_text(json.dumps(metadata, indent=2)+"\n")
    print(json.dumps(metadata, indent=2), flush=True)


if __name__ == "__main__":
    main()
