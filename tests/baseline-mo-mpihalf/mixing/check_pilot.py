import csv
from pathlib import Path
import ROOT
import numpy as np

ROOT.gROOT.SetBatch(True)
BASE = Path(__file__).resolve().parent
full = ROOT.TFile.Open(str(BASE / "diagnostics/window_17_job_0_MCMC_Diag.root"))
selective = ROOT.TFile.Open(str(BASE / "diagnostics/window_17_job_0_Mixing.root"))
assert full and selective and not full.IsZombie() and not selective.IsZombie()
print("ACF keys", [key.GetName() for key in full.Get("Auto_corr").GetListOfKeys()])
count = 0
for key in full.Get("Auto_corr").GetListOfKeys():
    a = key.ReadObj()
    b = selective.Get("Auto_corr/" + key.GetName())
    assert b and a.GetNbinsX() == b.GetNbinsX()
    av = np.array([a.GetBinContent(i) for i in range(25000)])
    bv = np.array([b.GetBinContent(i) for i in range(25000)])
    np.testing.assert_array_equal(av, bv)
    assert abs(av[0] - 1) < 1e-12
    print(key.GetName(), "rho[1,100,1000,10000,24999]=", av[[1,100,1000,10000,24999]])
    count += 1
assert count == 6
moments = {}
with (BASE.parent / "rhat/results/job_moments.csv").open() as stream:
    for row in csv.DictReader(stream):
        if int(row["window"]) == 17 and int(row["job"]) == 0:
            moments[row["parameter"]] = row
with (BASE / "diagnostics/pilot.csv").open() as stream:
    for row in csv.DictReader(stream):
        reference = moments[row["parameter"]]
        np.testing.assert_allclose(float(row["mean"]), float(reference["mean"]), rtol=1e-10)
        np.testing.assert_allclose(float(row["sd"])**2, float(reference["population_variance"]), rtol=1e-10)
print("Six ACFs identical to full diagnostic; summary moments match independent Welford scan")
