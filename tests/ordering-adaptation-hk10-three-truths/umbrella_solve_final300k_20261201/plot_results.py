#!/usr/bin/env python3
"""Plot validated weighted solutions using the existing histogram helpers."""

import argparse
import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
import ROOT


WORK = Path(__file__).resolve().parent
HELPERS = Path("/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/length_sweep")
sys.path.insert(0, str(HELPERS))
from plot_dcp import load_density
from plot_triangle import get_ranges, histograms


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--delta-cp-only", action="store_true", help="Only generate delta-CP plots.")
    parser.add_argument("--replace", action="store_true", help="Replace delta-CP plots.")
    args = parser.parse_args()
    if args.replace and not args.delta_cp_only:
        parser.error("--replace requires --delta-cp-only")
    ROOT.gROOT.SetBatch(True)
    fits = {"dcp_m1601": -1.601, "dcp_zero": 0.0, "dcp_p1601": 1.601}
    colors = ("#0072B2", "#009E73", "#D55E00")
    plots = WORK / "plots"
    support = WORK / "support/plot_histograms"
    previews = WORK / "support/previews"
    names = [f"reweighted_delta_cp_three_asimovs{suffix}.pdf" for suffix in ("", "_log")]
    if not args.delta_cp_only:
        names += [f"reweighted_oscillation_triangle_{fit}.pdf" for fit in fits]
    for name in names:
        if (plots / name).exists() and not args.replace:
            raise FileExistsError(plots / name)
    for directory in (plots, support, previews):
        directory.mkdir(parents=True, exist_ok=True)
    frames, densities, metadata = {}, {}, {}
    for fit, truth in fits.items():
        status = json.loads((WORK / "status" / f"{fit}.json").read_text())
        flag = WORK / "flags" / f"{fit}_complete.flag"
        if not flag.is_file() or not status["success"] or status["entries"] != 9000000:
            raise RuntimeError(f"Solve is not validated: {fit}")
        source = Path(status["output"])
        densities[fit] = load_density(source, fit)
        frames[fit] = ROOT.RDataFrame("posteriors", str(source)), status["entries"]
        metadata[fit] = {"truth_delta_cp": truth, "source": str(source), "entries": status["entries"]}

    selections = {"three_asimovs": tuple(fits), **{fit: (fit,) for fit in fits}}
    for logarithmic in (False, True):
        suffix = "_log" if logarithmic else ""
        with PdfPages(plots / f"reweighted_delta_cp_three_asimovs{suffix}.pdf") as pdf:
            for selection, selected in selections.items():
                if len(selected) == 1:
                    fig, (ax, hpd_ax) = plt.subplots(
                        2, 1, figsize=(10, 7), sharex=True,
                        gridspec_kw={"height_ratios": [5, 1], "hspace": 0.08})
                else:
                    fig, ax = plt.subplots(figsize=(10, 6))
                for (fit, truth), color in zip(fits.items(), colors):
                    if fit not in selected:
                        continue
                    hist, edges = densities[fit]
                    edges = np.asarray(edges)
                    values = np.array([hist.GetBinContent(i) for i in range(1, hist.GetNbinsX() + 1)])
                    ax.stairs(values, edges, color=color, label=f"Asimov δCP = {truth:+g} rad")
                    ax.axvline(truth, color=color, linestyle=":", linewidth=1.5)
                    if len(selected) == 1:
                        masses = values * np.diff(edges)
                        order = np.argsort(-values, kind="stable")
                        cumulative = np.cumsum(masses[order]) / masses.sum()
                        for sigma, alpha in ((5, 0.25), (3, 0.5), (1, 0.9)):
                            target = math.erf(sigma / math.sqrt(2))
                            count = np.searchsorted(cumulative, target, side="left") + 1
                            if count > len(order):
                                raise RuntimeError(f"Cannot reach {sigma}σ HPD threshold for {fit}")
                            chosen = np.sort(order[:count])
                            groups = np.split(chosen, np.where(np.diff(chosen) != 1)[0] + 1)
                            intervals = [(edges[group[0]], edges[group[-1] + 1] - edges[group[0]])
                                         for group in groups]
                            hpd_ax.broken_barh(intervals, (0, 1), facecolors=color, alpha=alpha)
                            for index, (start, width) in enumerate(intervals):
                                ax.axvline(start, color=color, linestyle="--", alpha=alpha,
                                           label=f"{sigma}σ HPD boundary" if index == 0 else None)
                                ax.axvline(start + width, color=color, linestyle="--", alpha=alpha)
                            print(f"{fit}: {sigma} sigma HPD target {target:.9f}, "
                                  f"achieved {cumulative[count - 1]:.9f}, {count} bins", flush=True)
                        hpd_ax.set(yticks=[], ylim=(0, 1), xlabel="δCP [rad]")
                        hpd_ax.set_ylabel("HPD bins")
                        hpd_ax.axvline(truth, color=color, linestyle=":", linewidth=1.5)
                        hpd_ax.grid(axis="x", alpha=0.2)
                ax.set(ylabel="Probability density [rad⁻¹]",
                       title="HK10-year stat-only: umbrella-reweighted δCP\n"
                             "Final 300k steps/window; includes adaptive samples", xlim=(-math.pi, math.pi))
                if len(selected) != 1:
                    ax.set_xlabel("δCP [rad]")
                if logarithmic:
                    ax.set_yscale("log")
                legend_title = ("Dotted: Asimov; dashed: HPD boundaries"
                                if len(selected) == 1 else "Dotted lines: Asimov values")
                ax.legend(title=legend_title)
                ax.grid(alpha=0.2)
                if len(selected) == 1:
                    fig.subplots_adjust(left=0.12, right=0.98, bottom=0.10, top=0.88, hspace=0.08)
                else:
                    fig.tight_layout()
                pdf.savefig(fig)
                fig.savefig(previews / f"reweighted_delta_cp_{selection}{suffix}.png", dpi=140)
                plt.close(fig)

    if args.delta_cp_only:
        return

    ranges = get_ranges(frames)
    pages = {fit: histograms(frame, entries, fit, ranges, 50)
             for fit, (frame, entries) in frames.items()}
    labels = [r"$\sin^2\theta_{13}$", r"$\sin^2\theta_{23}$", r"$\delta_{\rm CP}$ [rad]",
              r"$\Delta m^2_{23}$ [eV²]", r"$\Delta m^2_{12}$ [eV²]", r"$\sin^2\theta_{12}$"]
    for fit, truth in fits.items():
        fig, axes = plt.subplots(6, 6, figsize=(15, 14))
        for row in range(6):
            for col in range(6):
                ax = axes[row, col]
                if col > row:
                    ax.set_visible(False)
                    continue
                hist = pages[fit][row, col]
                x = [hist.GetXaxis().GetBinLowEdge(i) for i in range(1, 52)]
                if row == col:
                    ax.stairs([hist.GetBinContent(i) for i in range(1, 51)], x, color="#0072B2")
                else:
                    y = [hist.GetYaxis().GetBinLowEdge(i) for i in range(1, 52)]
                    values = np.array([[hist.GetBinContent(i, j) for i in range(1, 51)]
                                       for j in range(1, 51)])
                    ax.pcolormesh(x, y, values, cmap="viridis", rasterized=True)
                ax.tick_params(labelsize=7)
                if row == 5 or row == col:
                    ax.set_xlabel(labels[col], fontsize=9)
                if col == 0 and row != col:
                    ax.set_ylabel(labels[row], fontsize=9)
        fig.suptitle(f"HK10-year stat-only | Asimov δCP = {truth:+g} rad\n"
                     "Umbrella-weighted probability per bin; final 300k/window, includes adaptation")
        fig.tight_layout(rect=(0, 0, 1, 0.95))
        name = f"reweighted_oscillation_triangle_{fit}"
        fig.savefig(plots / f"{name}.pdf")
        fig.savefig(previews / f"{name}.png", dpi=120)
        plt.close(fig)
        output = ROOT.TFile.Open(str(support / f"{fit}.root"), "CREATE")
        if not output or output.IsZombie():
            raise RuntimeError(f"Cannot save histogram support for {fit}")
        for hist in pages[fit].values():
            hist.Write()
        output.Close()
        print(f"Finished {fit}: 21 histograms verified and triangle saved", flush=True)
    (support / "method.json").write_text(json.dumps({
        "fits": metadata, "selection": "steps 200000-499999 inclusive, no thinning",
        "delta_cp": "Existing saved weighted histogram, normalized to unit density integral.",
        "triangles": "Existing plot_triangle.py routines; 50 bins; shared ranges across truths; each panel normalized to unit probability.",
        "limitations": "Includes 200k adaptive steps/window. Solver convergence is not chain convergence. Triangle colors are normalized independently per panel.",
    }, indent=2) + "\n")


if __name__ == "__main__":
    main()
