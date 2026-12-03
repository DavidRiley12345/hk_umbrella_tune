#!/usr/bin/env python3
"""Replot triangles with occupied mass-ordering regions in the original cells."""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np
import ROOT
import yaml


ROOT.gROOT.SetBatch(True)
WORK = Path(__file__).resolve().parent
FITS = {"dcp_m1601": -1.601, "dcp_zero": 0.0, "dcp_p1601": 1.601}
PARAMS = ("sin2th_13", "sin2th_23", "delta_cp", "delm2_23", "delm2_12", "sin2th_12")
LABELS = [r"$\sin^2\theta_{13}$", r"$\sin^2\theta_{23}$", r"$\delta_{\rm CP}$ [rad]",
          r"$\Delta m^2_{23}$ [$10^{-3}$ eV²]", r"$\Delta m^2_{12}$ [eV²]",
          r"$\sin^2\theta_{12}$"]
PAIRS = [(r, c) for r in range(6) for c in range(r + 1)]
DM_PAIRS = [pair for pair in PAIRS if 3 in pair]


def edges(hist, dimension):
    axis = hist.GetXaxis() if dimension == 0 else hist.GetYaxis()
    return np.array([axis.GetBinLowEdge(i) for i in range(1, axis.GetNbins() + 2)])


def contents(hist):
    if hist.GetDimension() == 1:
        return np.array([hist.GetBinContent(i) for i in range(1, hist.GetNbinsX() + 1)])
    return np.array([[hist.GetBinContent(i, j) for i in range(1, hist.GetNbinsX() + 1)]
                     for j in range(1, hist.GetNbinsY() + 1)])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--replace", action="store_true", help="Replace this script's plots and support files.")
    args = parser.parse_args()
    support = WORK / "support/split_ordering_triangles"
    support.mkdir(exist_ok=args.replace)
    cmap = plt.get_cmap("viridis").copy()
    cmap.set_bad("white")
    originals, frames, sectors, asimov_points = {}, {}, {}, {}
    for fit in FITS:
        config = yaml.safe_load((WORK.parent / fit / "base.yaml").read_text())
        truth_values = config["General"]["OscillationParameters"]
        truth_by_parameter = dict(zip(
            ("sin2th_12", "sin2th_23", "sin2th_13", "delm2_12", "delm2_23", "delta_cp"),
            truth_values[:6],
        ))
        asimov_points[fit] = [float(truth_by_parameter[name]) for name in PARAMS]
        if not np.all(np.isfinite(asimov_points[fit])):
            raise RuntimeError(f"Invalid Asimov truth: {fit}")
        if not args.replace and (WORK / "plots" / f"reweighted_oscillation_triangle_split_ordering_{fit}.pdf").exists():
            raise FileExistsError(f"Split triangle already exists: {fit}")
        source = ROOT.TFile.Open(str(WORK / "support/plot_histograms" / f"{fit}.root"), "READ")
        if not source or source.IsZombie():
            raise RuntimeError(f"Cannot read existing histograms: {fit}")
        originals[fit] = {}
        for r, c in PAIRS:
            hist = source.Get(f"triangle_{fit}_{r}_{c}")
            if not hist:
                raise RuntimeError(f"Missing original panel {fit}, {r}, {c}")
            hist = hist.Clone()
            hist.SetDirectory(0)
            originals[fit][r, c] = hist
        source.Close()
        status = json.loads((WORK / "status" / f"{fit}.json").read_text())
        if not status["success"] or not (WORK / "flags" / f"{fit}_complete.flag").is_file():
            raise RuntimeError(f"Unvalidated solve: {fit}")
        frame = ROOT.RDataFrame("posteriors", status["output"])
        frames[fit] = frame
        sectors[fit] = {}
        for name, cut in (("IO", "delm2_23 < 0"), ("NO", "delm2_23 > 0")):
            selected = frame.Filter(cut)
            count, low, high, weight = (selected.Count(), selected.Min("delm2_23"),
                                        selected.Max("delm2_23"), selected.Sum("umbrella_weight"))
            n = int(count.GetValue())
            sectors[fit][name] = {
                "entries": n, "weight": float(weight.GetValue()),
                "minimum": float(low.GetValue()) if n else None,
                "maximum": float(high.GetValue()) if n else None,
            }
        if sum(s["entries"] for s in sectors[fit].values()) != status["entries"]:
            raise RuntimeError(f"Unclassified ordering samples: {fit}")
    limits = {}
    for name in ("IO", "NO"):
        occupied = [s[name] for s in sectors.values() if s[name]["entries"]]
        low, high = min(s["minimum"] for s in occupied), max(s["maximum"] for s in occupied)
        pad = max((high - low) * 0.02, 1e-10)
        limits[name] = (low - pad, high + pad)

    for fit, truth in FITS.items():
        active = [name for name in ("IO", "NO") if sectors[fit][name]["entries"]]
        total_weight = sum(s["weight"] for s in sectors[fit].values())
        actions, panels = {}, {}
        for name in active:
            selected = frames[fit].Filter("delm2_23 < 0" if name == "IO" else "delm2_23 > 0")
            for r, c in DM_PAIRS:
                old = originals[fit][r, c]
                xlow, xhigh = limits[name] if c == 3 else (edges(old, 0)[0], edges(old, 0)[-1])
                title = f"split_{fit}_{name}_{r}_{c}"
                if r == c:
                    action = selected.Histo1D((title, "", 50, xlow, xhigh), PARAMS[c], "umbrella_weight")
                else:
                    ylow, yhigh = limits[name] if r == 3 else (edges(old, 1)[0], edges(old, 1)[-1])
                    action = selected.Histo2D((title, "", 50, xlow, xhigh, 50, ylow, yhigh),
                                             PARAMS[c], PARAMS[r], "umbrella_weight")
                actions[name, r, c] = action
        for key, action in actions.items():
            hist = action.GetValue().Clone()
            hist.SetDirectory(0)
            sector = sectors[fit][key[0]]
            if (hist.GetEntries() != sector["entries"]
                    or not np.isclose(hist.Integral(), sector["weight"], rtol=1e-8)):
                raise RuntimeError(f"Sector histogram lost samples/weight: {fit}, {key}")
            hist.Scale(1 / total_weight)
            panels[key] = hist
        for r, c in DM_PAIRS:
            if not np.isclose(sum(panels[name, r, c].Integral() for name in active), 1):
                raise RuntimeError(f"Joint ordering normalization failed: {fit}, {r}, {c}")

        fig = plt.figure(figsize=(15, 14))
        grid = fig.add_gridspec(6, 6, left=0.07, right=0.98, bottom=0.06,
                               top=0.90, wspace=0.10, hspace=0.10)
        for r, c in PAIRS:
            split = 3 in (r, c) and len(active) == 2
            horizontal = c == 3
            if split:
                nested = grid[r, c].subgridspec(1, 2, wspace=0.07) if horizontal else grid[r, c].subgridspec(2, 1, hspace=0.07)
                order = ["IO", "NO"] if horizontal else ["NO", "IO"]
                axes = [fig.add_subplot(nested[i]) for i in range(2)]
                if horizontal:
                    axes[1].sharey(axes[0])
                else:
                    axes[1].sharex(axes[0])
            else:
                order = [active[0]] if 3 in (r, c) else [None]
                axes = [fig.add_subplot(grid[r, c])]
            vmax = max(panels[name, r, c].GetMaximum() for name in active) if 3 in (r, c) else originals[fit][r, c].GetMaximum()
            for i, (ax, name) in enumerate(zip(axes, order)):
                hist = panels[name, r, c] if name else originals[fit][r, c]
                x = edges(hist, 0) * (1000 if c == 3 else 1)
                if r == c:
                    ax.stairs(contents(hist), x, color="#0072B2")
                    ax.set_ylim(0, vmax * 1.08)
                else:
                    y = edges(hist, 1) * (1000 if r == 3 else 1)
                    values = contents(hist)
                    ax.pcolormesh(x, y, np.ma.masked_equal(values, 0), cmap=cmap, vmin=0,
                                  vmax=vmax, rasterized=True)
                    ax.set_ylim(y[0], y[-1])
                ax.set_xlim(x[0], x[-1])
                truth_x = asimov_points[fit][c] * (1000 if c == 3 else 1)
                truth_y = asimov_points[fit][r] * (1000 if r == 3 else 1)
                if r == c:
                    if x[0] <= truth_x <= x[-1]:
                        ax.axvline(truth_x, color="black", linestyle=":", linewidth=1)
                elif x[0] <= truth_x <= x[-1] and y[0] <= truth_y <= y[-1]:
                    ax.plot(truth_x, truth_y, marker="o", color="red",
                            markersize=3, linestyle="none", zorder=5)
                ax.tick_params(labelsize=7)
                ax.tick_params(labelbottom=r == 5, labelleft=c == 0)
                ax.xaxis.get_offset_text().set_visible(r == 5)
                ax.yaxis.get_offset_text().set_visible(c == 0)
                ax.xaxis.set_major_locator(MaxNLocator(2 if split and horizontal else 3))
                ax.yaxis.set_major_locator(MaxNLocator(3))
                if name:
                    ax.text(0.04, 0.94, name, transform=ax.transAxes, va="top", fontsize=8,
                            bbox={"facecolor": "white", "alpha": 0.75, "edgecolor": "none"})
                if r == 5 and (not split or not horizontal and i == 1):
                    ax.set_xlabel(LABELS[c], fontsize=9)
                if c == 0 and r != c and (not split or i == 0):
                    ax.set_ylabel(LABELS[r], fontsize=9)
                if split:
                    d = 0.025
                    if horizontal:
                        ax.spines["right" if i == 0 else "left"].set_visible(False)
                        if i == 1:
                            ax.tick_params(axis="y", left=False, labelleft=False)
                        xbreak = 1 if i == 0 else 0
                        for ybreak in (0, 1):
                            ax.plot((xbreak-d, xbreak+d), (ybreak-d, ybreak+d),
                                    transform=ax.transAxes, color="black", clip_on=False, lw=0.7)
                    else:
                        ax.spines["bottom" if i == 0 else "top"].set_visible(False)
                        if i == 0:
                            ax.tick_params(axis="x", bottom=False, labelbottom=False)
                        ybreak = 0 if i == 0 else 1
                        for xbreak in (0, 1):
                            ax.plot((xbreak-d, xbreak+d), (ybreak-d, ybreak+d),
                                    transform=ax.transAxes, color="black", clip_on=False, lw=0.7)
            if split and horizontal and r == 5:
                position = grid[r, c].get_position(fig)
                fig.text((position.x0 + position.x1) / 2, position.y0 - 0.033,
                         LABELS[c], ha="center", fontsize=9)
        fig.suptitle(f"HK10-year stat-only | Asimov δCP = {truth:+g} rad\n"
                     "Weighted probability per bin; final 300k/window, includes adaptation\n"
                     "Asimov: dotted lines / red dots; Δm²₂₃ IO/NO share normalization and panel color scale")
        stem = f"reweighted_oscillation_triangle_split_ordering_{fit}"
        fig.savefig(WORK / "plots" / f"{stem}.pdf")
        fig.savefig(WORK / "support/previews" / f"{stem}.png", dpi=120)
        plt.close(fig)
        output = ROOT.TFile.Open(str(support / f"{fit}.root"), "RECREATE" if args.replace else "CREATE")
        if not output or output.IsZombie():
            raise RuntimeError(f"Cannot save sector histograms: {fit}")
        for hist in panels.values():
            hist.Write()
        output.Close()
        print(f"{fit}: {active}; sector counts {sectors[fit]}; verified all split panels", flush=True)
    (support / "method.json").write_text(json.dumps({
        "sectors": sectors, "shared_sector_limits": limits, "bins_per_sector": 50,
        "normalization": "Each IO+NO panel integrates to 1 jointly; absent sectors are omitted.",
        "layout": "6x6 unchanged; nested axes only in occupied delm2_23 cells; IO left/bottom, NO right/top.",
        "other_panels": "Reused unchanged from original triangle histogram support.",
        "empty_bins": "Exactly zero-weight 2D bins masked white; positive-weight bins retain the color map.",
        "axis_titles": "Bottom and left edges only; compact spacing within the unchanged page size.",
        "asimov_points_parameter_order": list(PARAMS),
        "asimov_points": asimov_points,
        "asimov_markers": "Truth from each base.yaml: dotted black lines on 1D, small red dots on 2D; only on axes containing the true coordinate.",
    }, indent=2) + "\n")


if __name__ == "__main__":
    main()
