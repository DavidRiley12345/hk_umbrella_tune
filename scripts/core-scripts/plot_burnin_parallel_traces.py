import argparse
import csv
import json
from pathlib import Path

import ROOT
import numpy as np
import yaml
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D

PARAMS = [
    ("sin2th_13", r"$\sin^2\theta_{13}$"),
    ("sin2th_23", r"$\sin^2\theta_{23}$"),
    ("delta_cp", r"$\delta_{CP}$ offset (rad)"),
    ("delm2_23", r"$\Delta m^2_{23}$"),
    ("delm2_12", r"$\Delta m^2_{12}$"),
    ("sin2th_12", r"$\sin^2\theta_{12}$"),
]
COLORS = ["tab:orange", "tab:green", "tab:red", "tab:purple", "tab:brown"]
ROOT.gROOT.SetBatch(True)


def read(path):
    file = ROOT.TFile.Open(str(path))
    if not file or file.IsZombie() or file.TestBit(ROOT.TFile.kRecovered):
        raise RuntimeError(f"Invalid file: {path}")
    tree = file.Get("posteriors")
    names = ["step"] + [p for p, _ in PARAMS]
    if not tree or tree.GetEntries() < 2 or any(not tree.GetBranch(k) for k in names):
        raise RuntimeError(f"Unexpected tree/branches: {path}")
    entries = tree.GetEntries()
    macro = file.Get("MaCh3_Config")
    if not macro:
        raise RuntimeError(f"Missing embedded config: {path}")
    config = yaml.safe_load("\n".join(str(line.GetString()) for line in macro.GetListOfLines()))
    file.Close()
    data = ROOT.RDataFrame("posteriors", str(path)).AsNumpy(names)
    if any(len(data[k]) != entries or not np.all(np.isfinite(data[k])) for k in names):
        raise RuntimeError(f"Invalid entries: {path}")
    if not np.all(np.diff(data["step"].astype(np.int64)) == 1):
        raise RuntimeError(f"Unexpected step sequence: {path}")
    return data, config


def display(values, parameter, center):
    if parameter != "delta_cp":
        return values.copy()
    return np.angle(np.exp(1j * (values - center)))


def break_seam(values):
    values = values.copy()
    values[1:][np.abs(np.diff(values)) > np.pi] = np.nan
    return values


def main(source, base, windows, parallel_jobs):
    if not source.is_dir():
        raise RuntimeError(f"Missing input directory: {source}")
    for directory in ("plots", "results"):
        (base / directory).mkdir(parents=True, exist_ok=True)
    output = base / "plots/burnin_and_parallel_osc_traces.pdf"
    csv_path = base / "results/burnin_parallel_start_differences.csv"
    method = base / "results/burnin_parallel_traces_method.json"
    if any(path.exists() for path in (output, csv_path, method)):
        raise RuntimeError("Refusing to overwrite previous plots or results")
    checks = []
    lengths = []
    with PdfPages(output) as pdf:
        for w in windows:
            burn, config = read(source / f"burnin_window_{w}.root")
            center = config["General"]["MCMC"]["Multicanonical"]["Umbrella"]["UmbrellaMean"]
            options = config["AdaptionOptions"]
            if not options["Covariance"]["xsec_cov"]["DoAdaption"]:
                raise RuntimeError("Burn-in adaptation disabled")
            setting = options["Settings"]
            markers = tuple(setting[k] for k in ("StartUpdate", "StartThrow", "EndUpdate"))
            parallels = []
            for j in range(parallel_jobs):
                data, pcfg = read(source / f"parallel_window_{w}_job_{j}.root")
                if pcfg["AdaptionOptions"]["Covariance"]["xsec_cov"]["DoAdaption"]:
                    raise RuntimeError("Unexpected parallel adaptation")
                if int(data["step"][0]) not in (int(burn["step"][-1]), int(burn["step"][-1])+1):
                    raise RuntimeError("Unexpected continuation stored step")
                parallels.append(data)
                for p, _ in PARAMS:
                    diff = float(data[p][0] - burn[p][-1])
                    wrapped = float(np.angle(np.exp(1j * diff))) if p == "delta_cp" else diff
                    checks.append(dict(window=w, job=j, parameter=p,
                                       burnin_last_step=int(burn["step"][-1]),
                                       parallel_first_stored_step=int(data["step"][0]),
                                       first_minus_burnin_last=diff, wrapped_difference=wrapped))
            if len({len(data["step"]) for data in parallels}) != 1:
                raise RuntimeError(f"Parallel job lengths differ for window {w}")
            last_step = int(burn["step"][-1])
            n_parallel = len(parallels[0]["step"])
            lengths.append(dict(window=w, burnin_entries=len(burn["step"]),
                                parallel_entries=n_parallel, markers=markers))
            fig, axes = plt.subplots(3, 4, figsize=(18, 12),
                                     gridspec_kw={"width_ratios": [3, 2, 3, 2]},
                                     squeeze=False)
            fig.suptitle(f"Window {w}, centre {np.rad2deg(center):.0f}°: burn-in followed by {parallel_jobs} fixed-matrix continuations\n"
                         "Burn-in blue; parallel section has an expanded time axis", fontsize=15)
            for i, (parameter, label) in enumerate(PARAMS):
                row, side = divmod(i, 2)
                left, right = axes[row, 2*side], axes[row, 2*side+1]
                b = display(burn[parameter], parameter, center)
                ps = [display(p[parameter], parameter, center) for p in parallels]
                lo = min(float(np.min(b)), *(float(np.min(x)) for x in ps))
                hi = max(float(np.max(b)), *(float(np.max(x)) for x in ps))
                margin = (hi-lo)*.05 if hi > lo else max(abs(hi)*.01, 1e-12)
                bplot = break_seam(b) if parameter == "delta_cp" else b
                left.plot(burn["step"], bplot, color="tab:blue", lw=.4, rasterized=True)
                # Expose the endpoint, then show all 5,000 continuation entries.
                for j, p in enumerate(ps):
                    trace = np.r_[b[-1], p]
                    if parameter == "delta_cp":
                        trace = break_seam(trace)
                    right.plot(np.arange(last_step, last_step+n_parallel+1), trace, color=COLORS[j],
                               lw=.65, alpha=.9, rasterized=True)
                for step, color in zip(markers, ["purple", "red", "green"]):
                    left.axvline(step, color=color, ls=":", lw=.9)
                right.axvline(last_step+1, color="black", ls=":", lw=1)
                for ax in (left, right):
                    ax.set_ylim(lo-margin, hi+margin)
                    ax.grid(alpha=.2)
                    ax.tick_params(labelsize=8)
                left.set_xlim(int(burn["step"][0]), last_step)
                right.set_xlim(last_step, last_step+n_parallel)
                right.tick_params(labelleft=False)
                left.set_ylabel(label)
                left.set_title("Burn-in", fontsize=9)
                right.set_title("Parallel jobs (expanded)", fontsize=9)
                if row == 2:
                    left.set_xlabel("Burn-in step")
                    right.set_xlabel("Continuation display step")
            legend = [Line2D([0], [0], color="tab:blue", label="Burn-in")]
            legend += [Line2D([0], [0], color=c, label=f"Job {j}") for j, c in enumerate(COLORS[:parallel_jobs])]
            legend += [Line2D([0], [0], color=c, ls=":", label=label) for c, label in
                       [("purple", f"{markers[0]}: collect"), ("red", f"{markers[1]}: adaptive throw"),
                        ("green", f"{markers[2]}: freeze"), ("black", "handoff")]]
            fig.legend(handles=legend, loc="lower center", ncol=5, fontsize=9)
            fig.tight_layout(rect=(0, .06, 1, .93))
            pdf.savefig(fig, dpi=120)
            plt.close(fig)
            print(f"Plotted window {w}", flush=True)
    with csv_path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(checks[0]))
        writer.writeheader()
        writer.writerows(checks)
    method.write_text(json.dumps(dict(
        source=str(source), windows=windows, parallel_jobs=parallel_jobs, lengths=lengths,
        all_entries_used=True,
        display="Side-by-side time axes; parallel axis is expanded. Last burn-in sample connected to each first production sample.",
        stored_step="The first parallel sample is displayed one step after the last burn-in entry, even if stored step numbers overlap.",
        delta_cp="Principal circular offset from embedded umbrella centre in radians; traces break at +/-pi seam.",
        adaptation="Markers taken from each burn-in's embedded configuration; parallel adaptation disabled.",
        start_differences="First production row need not equal last burn-in row; differences recorded separately."
    ), indent=2)+"\n")
    print(f"Saved {output}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Plot burn-in and parallel oscillation traces by window.")
    parser.add_argument("source", type=Path, help="Directory holding burnin_window_N.root and parallel_window_N_job_J.root")
    parser.add_argument("--output-dir", type=Path, help="Destination (default: source/burnin_parallel_diagnostics)")
    parser.add_argument("--windows", type=int, nargs="+", default=[0, 10, 20, 30, 40, 50])
    parser.add_argument("--parallel-jobs", type=int, choices=range(1, len(COLORS) + 1), default=5,
                        help="Number of parallel continuation files per window (default: 5)")
    args = parser.parse_args()
    if any(w < 0 for w in args.windows) or len(set(args.windows)) != len(args.windows):
        parser.error("windows must be distinct nonnegative indices")
    source = args.source.resolve()
    main(source, (args.output_dir or source / "burnin_parallel_diagnostics").resolve(), args.windows,
         args.parallel_jobs)
