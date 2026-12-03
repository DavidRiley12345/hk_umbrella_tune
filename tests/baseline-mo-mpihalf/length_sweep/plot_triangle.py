import argparse
import math
import os
from pathlib import Path
from tempfile import TemporaryDirectory

import ROOT

from plot_dcp import completed_fractions


PARAMETERS = (
    ("sin2th_13", "sin^{2}(#theta_{13})"),
    ("sin2th_23", "sin^{2}(#theta_{23})"),
    ("delta_cp", "#delta_{CP} [rad]"),
    ("delm2_23", "#Delta m^{2}_{23} [eV^{2}]"),
    ("delm2_12", "#Delta m^{2}_{12} [eV^{2}]"),
    ("sin2th_12", "sin^{2}(#theta_{12})"),
)
WEIGHT = "umbrella_weight"
PAIRS = [(row, col) for row in range(len(PARAMETERS)) for col in range(row + 1)]


def get_ranges(frames):
    bounds = [[math.inf, -math.inf] for _ in PARAMETERS]
    check = " && ".join(f"std::isfinite({name})" for name, _ in PARAMETERS)
    for percent, (frame, entries) in frames.items():
        print(f"{percent}%: checking axis ranges ({entries:,} entries)", flush=True)
        valid = frame.Filter(check + f" && std::isfinite({WEIGHT}) && {WEIGHT} > 0")
        count = valid.Count()
        extrema = [(valid.Min(name), valid.Max(name)) for name, _ in PARAMETERS]
        if count.GetValue() != entries:
            raise RuntimeError(f"{percent}%: unexpected row count or invalid parameter/weight")
        for bound, (low, high) in zip(bounds, extrema):
            bound[0] = min(bound[0], float(low.GetValue()))
            bound[1] = max(bound[1], float(high.GetValue()))

    ranges = []
    for (name, _), (low, high) in zip(PARAMETERS, bounds):
        fixed = low == high
        if name == "delta_cp":
            # Include +pi itself in the final bin without moving it to -pi.
            limits = (min(low, -math.pi), max(high, math.pi) + 1e-12)
        else:
            pad = (high - low) * 0.02 if not fixed else max(abs(low) * 0.02, 1e-10)
            limits = (low - pad, high + pad)
        ranges.append((*limits, low if fixed else None))
    return ranges


def histograms(frame, entries, percent, ranges, bins):
    actions = {}
    total = frame.Sum(WEIGHT)
    for row, col in PAIRS:
        x, _ = PARAMETERS[col]
        y, _ = PARAMETERS[row]
        xlow, xhigh, _ = ranges[col]
        ylow, yhigh, _ = ranges[row]
        name = f"triangle_{percent}_{row}_{col}"
        if row == col:
            actions[row, col] = frame.Histo1D((name, "", bins, xlow, xhigh), x, WEIGHT)
        else:
            actions[row, col] = frame.Histo2D(
                (name, "", bins, xlow, xhigh, bins, ylow, yhigh), x, y, WEIGHT
            )
    weight = float(total.GetValue())
    if not math.isfinite(weight) or weight <= 0:
        raise RuntimeError(f"{percent}%: invalid total weight")
    result = {}
    for pair, action in actions.items():
        hist = action.GetValue().Clone()
        hist.SetDirectory(0)
        if hist.GetEntries() != entries or not math.isclose(hist.Integral(), weight, rel_tol=1e-8):
            raise RuntimeError(f"{percent}%: histogram {pair} lost entries or weight")
        hist.Scale(1 / hist.Integral())
        result[pair] = hist
    print(f"{percent}%: verified all {len(result)} weighted histograms", flush=True)
    return result


def render(path, frames, pages, ranges):
    ROOT.gROOT.SetBatch(True)
    ROOT.gStyle.SetOptStat(0)
    ROOT.gStyle.SetPalette(ROOT.kViridis)
    canvas = ROOT.TCanvas("triangle", "Reweighted posteriors", 1400, 1300)
    size = len(PARAMETERS)
    peaks = {pair: max(page[pair].GetMaximum() for page in pages.values()) for pair in PAIRS}

    canvas.Print(str(path) + "[")
    for percent, page in pages.items():
        canvas.Clear()
        canvas.cd()
        title = ROOT.TLatex()
        title.SetTextSize(0.026)
        title.DrawLatexNDC(0.04, 0.963, f"Reweighted posteriors: {percent}% suffix ({frames[percent][1]:,} entries)")
        title.SetTextSize(0.016)
        title.DrawLatexNDC(0.04, 0.93, "Probability per bin; axes and corresponding panel scales shared across pages")
        grid = ROOT.TPad(f"grid_{percent}", "", 0.01, 0.01, 0.99, 0.91)
        grid.Draw()
        grid.Divide(size, size, 0, 0)
        for row, col in PAIRS:
            pad = grid.cd(row * size + col + 1)
            pad.SetMargin(0.20, 0.05, 0.24, 0.08)
            pad.SetTicks(1, 1)
            hist = page[row, col]
            hist.SetMinimum(0)
            hist.SetMaximum(peaks[row, col] * (1.25 if row == col else 1))
            for axis in (hist.GetXaxis(), hist.GetYaxis()):
                axis.SetNdivisions(404)
                axis.SetLabelSize(0.064)
                axis.SetTitleSize(0.077)
            hist.GetXaxis().SetTitle(PARAMETERS[col][1] if row == size - 1 or row == col else "")
            hist.GetYaxis().SetTitle(PARAMETERS[row][1] if col == 0 and row != col else "")
            if row == col:
                hist.SetLineColor(ROOT.kBlue + 2)
                hist.SetLineWidth(2)
                hist.Draw("HIST")
                if ranges[col][2] is not None:
                    fixed = ROOT.TLatex()
                    fixed.SetTextSize(0.078)
                    fixed.DrawLatexNDC(0.24, 0.86, f"Fixed: {ranges[col][2]:.5g}")
            else:
                hist.Draw("COL")
        canvas.Print(str(path))
    canvas.Print(str(path) + "]")


def main():
    base = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description="Reweighted triangle plots, one page per completed suffix solve.")
    parser.add_argument("--manifest", type=Path, default=base / "run_manifest.json")
    parser.add_argument("--fractions", type=int, nargs="+", help="Require these fractions; default: all completed")
    parser.add_argument("--bins", type=int, default=50)
    parser.add_argument("--output", type=Path, help="Override the PDF path (must not already exist)")
    args = parser.parse_args()
    if args.bins < 2:
        parser.error("--bins must be at least 2")
    complete = completed_fractions(args.manifest, args.fractions, parser)
    suffix = "_".join(f"{p:03d}" for p in complete)
    output = args.output or args.manifest.resolve().parent / "plots" / f"reweighted_triangle_{suffix}.pdf"
    if output.suffix.lower() != ".pdf" or output.exists():
        parser.error(f"Output must be a new PDF: {output}")

    frames = {}
    required = {name for name, _ in PARAMETERS} | {WEIGHT}
    for percent, (path, entries) in complete.items():
        frame = ROOT.RDataFrame("posteriors", str(path))
        missing = required - {str(name) for name in frame.GetColumnNames()}
        if missing:
            raise RuntimeError(f"Missing columns in {path}: {sorted(missing)}")
        frames[percent] = frame, entries

    ranges = get_ranges(frames)
    pages = {percent: histograms(frame, entries, percent, ranges, args.bins)
             for percent, (frame, entries) in frames.items()}
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as temp:
        pdf = Path(temp) / "triangle.pdf"
        render(pdf, frames, pages, ranges)
        with pdf.open("rb") as file:
            if file.read(5) != b"%PDF-":
                raise RuntimeError("ROOT did not produce a PDF")
        os.link(pdf, output)
    print(output.resolve())


if __name__ == "__main__":
    main()
