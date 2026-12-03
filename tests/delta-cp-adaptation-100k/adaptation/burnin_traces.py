import argparse
import os
from pathlib import Path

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
ROOT.gROOT.SetBatch(True)
parser = argparse.ArgumentParser()
parser.add_argument("--shared-logl-range", action="store_true",
                    help="Only generate LogL panels with a common -5 to 250 y range")
args = parser.parse_args()
destinations = ([BASE / "plots/burnin_logl_vs_step_shared_range.pdf"]
                if args.shared_logl_range else
                [BASE / "plots/burnin_logl_vs_step.pdf",
                 BASE / "plots/burnin_dcp_trace_by_window.pdf"])
if any(path.exists() for path in destinations):
    raise RuntimeError("Refusing to overwrite existing burn-in plots")
records = []
for w in range(60):
    path = SOURCE / f"burnin_window_{w}.root"
    file = ROOT.TFile.Open(str(path))
    if not file or file.IsZombie() or file.TestBit(ROOT.TFile.kRecovered):
        raise RuntimeError(f"Invalid file: {path}")
    tree = file.Get("posteriors")
    if not tree or tree.GetEntries() != 100000 or any(
        not tree.GetBranch(k) for k in ("step", "delta_cp", "LogL")
    ):
        raise RuntimeError(f"Unexpected burn-in tree: {path}")
    macro = file.Get("MaCh3_Config")
    if not macro:
        raise RuntimeError(f"Missing embedded config: {path}")
    config = yaml.safe_load("\n".join(str(line.GetString()) for line in macro.GetListOfLines()))
    center = config["General"]["MCMC"]["Multicanonical"]["Umbrella"]["UmbrellaMean"]
    settings = config["AdaptionOptions"]["Settings"]
    markers = tuple(settings[k] for k in ("StartUpdate", "StartThrow", "EndUpdate"))
    file.Close()
    data = ROOT.RDataFrame("posteriors", str(path)).AsNumpy(["step", "delta_cp", "LogL"])
    if any(len(data[k]) != 100000 or not np.all(np.isfinite(data[k]))
           for k in ("step", "delta_cp", "LogL")):
        raise RuntimeError(f"Invalid burn-in entries: {path}")
    if not np.all(np.diff(data["step"].astype(np.int64)) == 1):
        raise RuntimeError(f"Nonconsecutive burn-in steps: {path}")
    offset = np.angle(np.exp(1j*(data["delta_cp"] - center)))
    # Break the line at the offset seam; the underlying values remain unchanged.
    offset[1:][np.abs(np.diff(offset)) > np.pi] = np.nan
    records.append(dict(window=w, step=data["step"], logl=data["LogL"],
                        offset=np.rad2deg(offset), center=np.rad2deg(center), markers=markers))
    print(f"Read window {w}: {len(data['step'])} entries", flush=True)

plots = [(destinations[0], "logl", "Stored LogL")]
if not args.shared_logl_range:
    plots.append((destinations[1], "offset", "delta_cp offset from window centre (degrees)"))
for destination, field, ylabel in plots:
    with PdfPages(destination) as pdf:
        for start in range(0, 60, 12):
            fig, axes = plt.subplots(4, 3, figsize=(13, 10), layout="constrained")
            fig.suptitle(f"{ylabel} versus burn-in step; all 100,000 entries/window\n"
                         "purple: collect 5k; red: throw 30k; green: stop 80k")
            for ax, record in zip(axes.flat, records[start:start+12]):
                ax.plot(record["step"], record[field], lw=.35, rasterized=True)
                if args.shared_logl_range:
                    ax.set_ylim(-5, 250)
                for x, color in zip(record["markers"], ["purple", "red", "green"]):
                    ax.axvline(x, color=color, ls=":", lw=.9)
                if field == "offset":
                    ax.axhline(0, color="grey", lw=.4)
                ax.set_title(f"Window {record['window']} | centre {record['center']:.0f}°", fontsize=9)
                ax.grid(alpha=.15)
            fig.supxlabel("Burn-in step")
            fig.supylabel(ylabel)
            if args.shared_logl_range:
                fig.text(.5, .001, "Shared LogL range [-5, 250]; values outside are clipped.",
                         ha="center", fontsize=8)
            pdf.savefig(fig, dpi=120)
            plt.close(fig)
    print(f"Saved {destination}", flush=True)
