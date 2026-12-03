import argparse
import csv
import json
import os
from pathlib import Path

os.sched_setaffinity(0, {16, 17})
import ROOT
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable

BASE = Path(__file__).resolve().parent
SOURCE = BASE.parent
WINDOWS = 60
JOBS = 5
ENTRIES = 5000
# Resolve the extremely narrow observed production distributions.
edges = np.linspace(-np.pi, np.pi, 125665)


def main(replace=False):
    for subdir in ["plots", "results"]:
        (BASE / subdir).mkdir(exist_ok=True)
    paths = [BASE / "plots/raw_dcp_all_windows_fine.pdf",
             BASE / "results/raw_dcp_counts_fine.npz",
             BASE / "results/window_counts_fine.csv",
             BASE / "results/method_fine.json"]
    if not replace and any(p.exists() for p in paths):
        raise RuntimeError("Refusing to overwrite previous outputs")
    ROOT.gROOT.SetBatch(True)
    counts = np.zeros((WINDOWS, len(edges)-1), dtype=np.int64)
    summaries = []
    for window in range(WINDOWS):
        low, high, n = np.inf, -np.inf, 0
        for job in range(JOBS):
            path = SOURCE / f"parallel_window_{window}_job_{job}.root"
            if not path.is_file():
                raise RuntimeError(f"Missing input: {path}")
            file = ROOT.TFile.Open(str(path))
            if not file or file.IsZombie() or file.TestBit(ROOT.TFile.kRecovered):
                raise RuntimeError(f"Invalid ROOT file: {path}")
            tree = file.Get("posteriors")
            if not tree or not tree.GetBranch("delta_cp") or tree.GetEntries() != ENTRIES:
                raise RuntimeError(f"Unexpected tree/entry count: {path}")
            file.Close()
            values = np.asarray(ROOT.RDataFrame("posteriors", str(path)).AsNumpy(["delta_cp"])["delta_cp"])
            if len(values) != ENTRIES or not np.all(np.isfinite(values)):
                raise RuntimeError(f"Invalid delta_cp values: {path}")
            if np.any(values < edges[0]) or np.any(values > edges[-1]):
                raise RuntimeError(f"Samples outside histogram range: {path}")
            hist, _ = np.histogram(values, bins=edges)
            if hist.sum() != len(values):
                raise RuntimeError(f"Histogram lost samples: {path}")
            counts[window] += hist
            n += len(values)
            low, high = min(low, values.min()), max(high, values.max())
        summaries.append(dict(window=window, jobs=JOBS, entries=n,
                              minimum=low, maximum=high,
                              peak_bin_count=int(counts[window].max())))
        print(f"window {window}: {n} entries", flush=True)
    if not np.all(counts.sum(axis=1) == JOBS*ENTRIES):
        raise RuntimeError("Unexpected total in histogram")
    np.savez_compressed(paths[1], edges=edges, counts=counts)
    with paths[2].open("w" if replace else "x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(summaries[0]))
        writer.writeheader()
        writer.writerows(summaries)
    method = dict(
        source=str(SOURCE), windows=WINDOWS, jobs_per_window=JOBS,
        entries_per_job=ENTRIES, combined_entries_per_window=JOBS*ENTRIES,
        selection="all 5000 entries of each parallel job; raw, unweighted counts",
        no_solver=True, bin_count=len(edges)-1,
        bin_width_rad=float(edges[1]-edges[0]), range_rad=[float(edges[0]), float(edges[-1])],
        log_view="zero bins are absent on the logarithmic y axis; counts and bin edges are identical",
        angular_seam="Histograms use raw delta_cp on [-pi, pi]; windows crossing the seam appear at both ends."
    )
    paths[3].write_text(json.dumps(method, indent=2)+"\n")
    norm = Normalize(vmin=0, vmax=59)
    cmap = plt.get_cmap("turbo")
    def draw(ax, log):
        for window in range(WINDOWS):
            # Split at the circular seam so we do not draw enormous empty spans.
            for start, end in [(0, len(edges)//2), (len(edges)//2, len(edges)-1)]:
                section = counts[window, start:end]
                occupied = np.flatnonzero(section)
                if not len(occupied):
                    continue
                lo = start + max(0, occupied[0]-1)
                hi = start + min(len(section), occupied[-1]+2)
                values = counts[window, lo:hi].astype(float)
                if log:
                    values[values == 0] = np.nan
                ax.stairs(values, edges[lo:hi+1], color=cmap(norm(window)), lw=.9, alpha=.9)
        if log:
            ax.set_yscale("log")
            ax.set_ylim(bottom=.8)
        ax.grid(alpha=.2)

    with PdfPages(paths[0]) as pdf:
        for log in (False, True):
            fig, ax = plt.subplots(figsize=(16, 8))
            draw(ax, log)
            ax.set(xlim=(-np.pi, np.pi), xlabel="Raw delta_cp (rad)",
                   ylabel="Entries per bin (five jobs combined)",
                   title=f"Raw delta_cp: 60 windows, 25,000 entries/window; "
                         f"{len(edges)-1} bins ({edges[1]-edges[0]:.4f} rad) — "
                         f"{'log' if log else 'linear'} y-axis")
            ax.grid(alpha=.2)
            fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), ax=ax, label="Window number")
            fig.text(.5, .015, "Unweighted raw counts; no solver. "
                     "Each window contains five 5,000-entry parallel jobs. "
                     "Seam-crossing distributions appear at both ends.", ha="center", fontsize=9)
            fig.tight_layout(rect=(0, .04, 1, 1))
            pdf.savefig(fig)
            plt.close(fig)
        for log in (False, True):
            fig, axes = plt.subplots(3, 2, figsize=(16, 12))
            for ax, (lo, hi) in zip(axes.flat, zip(np.linspace(-np.pi, np.pi, 7)[:-1],
                                                    np.linspace(-np.pi, np.pi, 7)[1:])):
                draw(ax, log)
                ax.set_xlim(lo, hi)
                first = max(0, np.searchsorted(edges, lo, side="right")-1)
                last = min(len(edges)-1, np.searchsorted(edges, hi, side="left"))
                maximum = counts[:, first:last].max()
                ax.set_ylim(.8 if log else 0, max(2, maximum*1.12))
                ax.set(xlabel="Raw delta_cp (rad)", ylabel="Entries per bin")
            fig.suptitle(f"Same raw 60-window histograms, split into six x ranges — "
                         f"{'log' if log else 'linear'} y-axis")
            fig.subplots_adjust(hspace=.34, wspace=.25, right=.85, top=.93)
            fig.colorbar(ScalarMappable(norm=norm, cmap=cmap),
                         cax=fig.add_axes([.88, .15, .02, .7]), label="Window number")
            pdf.savefig(fig)
            plt.close(fig)
    print(f"Saved {paths[0]}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--replace", action="store_true", help="Regenerate this analysis's outputs")
    main(parser.parse_args().replace)
