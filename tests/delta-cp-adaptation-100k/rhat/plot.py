from array import array
import csv
from pathlib import Path

import ROOT

BASE = Path(__file__).resolve().parent
ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)
rows = list(csv.DictReader((BASE / "results/oscillation_rhat.csv").open()))
panels = (("sin2th_13", "sin^{2}(#theta_{13})"), ("sin2th_23", "sin^{2}(#theta_{23})"),
          ("delta_cp", "#delta_{CP}"), ("delm2_23", "#Delta m^{2}_{23}"),
          ("delm2_12", "#Delta m^{2}_{12}"), ("sin2th_12", "sin^{2}(#theta_{12})"))
output = BASE / "plots/rhat_by_window.pdf"
output.parent.mkdir(exist_ok=True)
if output.exists():
    raise RuntimeError(f"Refusing to overwrite {output}")
canvas = ROOT.TCanvas("rhat", "Five-job Rhat by window", 1200, 850)
canvas.Divide(3, 2)
objects = []
for index, (parameter, label) in enumerate(panels):
    selected = [r for r in rows if r["parameter"] == parameter]
    if len(selected) != 60 or any(not r["rhat"] for r in selected):
        raise RuntimeError(f"Incomplete or undefined results: {parameter}")
    canvas.cd(index + 1).SetGrid()
    graph = ROOT.TGraph(60, array("d", [int(r["window"]) for r in selected]),
                        array("d", [float(r["rhat"]) for r in selected]))
    graph.SetTitle(f"{label}: ordinary unsplit R-hat;Window index;R-hat")
    graph.SetMarkerStyle(20)
    graph.SetMarkerSize(0.65)
    graph.SetMinimum(0.998)
    graph.SetMaximum(max(1.015, max(float(r["rhat"]) for r in selected) * 1.005))
    graph.Draw("APL")
    line = ROOT.TLine(0, 1.01, 59, 1.01)
    line.SetLineColor(ROOT.kRed + 1)
    line.SetLineStyle(2)
    line.Draw()
    objects.extend((graph, line))
canvas.Print(str(output))
print(output)
