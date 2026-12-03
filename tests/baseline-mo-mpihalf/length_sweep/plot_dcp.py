import argparse
import json
import math
from pathlib import Path

import ROOT


def load_density(path, percent):
    with ROOT.TFile.Open(str(path), "READ") as file:
        if file.IsZombie() or file.TestBit(ROOT.TFile.kRecovered):
            raise RuntimeError(f"Invalid or recovered solution: {path}")
        source = file.Get("Umbrealla/h_delta_cp_weighted")
        if not source or not source.InheritsFrom("TH1") or source.GetDimension() != 1:
            raise RuntimeError(f"Missing reweighted delta_cp histogram: {path}")
        hist = source.Clone(f"dcp_{percent}")
        hist.SetDirectory(0)
    count = hist.GetNbinsX()
    weights = [hist.GetBinContent(i) for i in range(count + 2)]
    if any(not math.isfinite(w) or w < 0 for w in weights):
        raise RuntimeError(f"Invalid histogram weights: {path}")
    total = sum(weights[1:-1])
    if not math.isfinite(total) or total <= 0:
        raise RuntimeError(f"No finite positive in-range weight: {path}")
    flow = weights[0] + weights[-1]
    if flow:
        print(f"Warning: {percent}% has {flow / (total + flow):.3g} of weight outside the plotted range")
    hist.Scale(1 / total, "width")
    if not math.isclose(hist.Integral("width"), 1, rel_tol=1e-12):
        raise RuntimeError(f"Density failed unit-area check: {path}")
    axis = hist.GetXaxis()
    return hist, tuple(axis.GetBinLowEdge(i) for i in range(1, count + 2))


def completed_fractions(manifest, requested, parser):
    runs = json.loads(manifest.read_text())["runs"]
    complete = {}
    for key, run in runs.items():
        attempt = next((a for a in reversed(run["attempts"]) if a["status"] == "complete"), None)
        if attempt:
            complete[int(key)] = (Path(attempt["output_file"]), run["selection"]["total_entries"])
    fractions = sorted(set(requested) if requested else complete)
    missing = set(fractions) - complete.keys()
    if missing:
        parser.error(f"Fractions not marked complete: {sorted(missing)}")
    if not fractions:
        parser.error("No completed fractions found")
    return {percent: complete[percent] for percent in fractions}


def main():
    base = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description="Overlay reweighted delta_cp densities from completed suffix solves.")
    parser.add_argument("--manifest", type=Path, default=base / "run_manifest.json")
    parser.add_argument("--fractions", type=int, nargs="+", help="Require these fractions; default: all completed")
    parser.add_argument("--output", type=Path, help="Override the PDF path")
    parser.add_argument("--log-y", action="store_true", help="Use a logarithmic density axis")
    parser.add_argument("--replace", action="store_true", help="Replace the selected output PDF")
    args = parser.parse_args()

    complete = completed_fractions(args.manifest, args.fractions, parser)
    suffix = "_".join(f"{p:03d}" for p in complete)
    scale_suffix = "_log" if args.log_y else ""
    output = args.output or args.manifest.resolve().parent / "plots" / f"reweighted_dcp_{suffix}{scale_suffix}.pdf"
    if output.suffix.lower() != ".pdf":
        parser.error("--output must end in .pdf")
    if output.exists() and not args.replace:
        parser.error(f"Output already exists: {output}; choose another --output")

    ROOT.gROOT.SetBatch(True)
    ROOT.gStyle.SetOptStat(0)
    colors = ("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#333333")
    plots = []
    for index, (percent, (path, entries)) in enumerate(complete.items()):
        hist, edges = load_density(path, percent)
        if plots and edges != plots[0][3]:
            raise RuntimeError(f"Histogram binning does not match: {path}")
        hist.SetLineColor(ROOT.TColor.GetColor(colors[index % len(colors)]))
        hist.SetLineStyle(1 + index % len(colors))
        hist.SetLineWidth(3)
        plots.append((percent, entries, hist, edges))
        print(f"{percent}%: {entries:,} entries; normalized density area = {hist.Integral('width'):.12g}")

    canvas = ROOT.TCanvas("reweighted_dcp", "", 950, 650)
    canvas.SetLeftMargin(0.13)
    canvas.SetRightMargin(0.05)
    canvas.SetBottomMargin(0.13)
    canvas.SetTicks(1, 1)
    canvas.SetGridy()
    peak = max(hist.GetMaximum() for _, _, hist, _ in plots)
    lower = 0
    upper = peak / 0.60
    if args.log_y:
        positive = [hist.GetBinContent(i) for _, _, hist, _ in plots
                    for i in range(1, hist.GetNbinsX() + 1) if hist.GetBinContent(i) > 0]
        lower = max(min(positive) / 2, peak * 1e-6)
        upper = lower * (peak / lower) ** (1 / 0.60)
        canvas.SetLogy()
        print(f"Log axis range: {lower:.6g} to {upper:.6g}; bins below the display floor are not visible")
    legend = ROOT.TLegend(0.15, 0.70, 0.94, 0.88)
    legend.SetNColumns(2)
    legend.SetTextSize(0.027)
    legend.SetBorderSize(0)
    for index, (percent, entries, hist, _) in enumerate(plots):
        if index == 0:
            hist.SetTitle("Reweighted #delta_{CP};#delta_{CP} [rad];Probability density [rad^{-1}]")
            hist.SetMinimum(lower)
            hist.SetMaximum(upper)
        hist.Draw("HIST SAME" if index else "HIST")
        legend.AddEntry(hist, f"{percent}% suffix ({entries:,} samples)", "l")
    legend.Draw()
    canvas.RedrawAxis()
    output.parent.mkdir(parents=True, exist_ok=True)
    canvas.SaveAs(str(output))
    with output.open("rb") as file:
        if file.read(5) != b"%PDF-":
            raise RuntimeError(f"ROOT did not produce a PDF: {output}")
    print(output.resolve())


if __name__ == "__main__":
    main()
