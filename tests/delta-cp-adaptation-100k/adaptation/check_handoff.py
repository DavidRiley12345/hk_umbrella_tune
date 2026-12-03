import csv
import os
from pathlib import Path
os.sched_setaffinity(0, {16, 17})
import ROOT
import numpy as np

BASE = Path(__file__).resolve().parent
SOURCE = BASE.parent
PARAMS = ["sin2th_12", "sin2th_13", "delm2_12", "delta_cp"]


def metrics(data, p):
    a = data[p]
    moved = np.diff(data["delta_cp"]) != 0
    increment = np.diff(a)
    if p == "delta_cp":
        increment = np.angle(np.exp(1j*increment))
    if not np.any(moved):
        raise RuntimeError("No state changes")
    return np.sqrt(np.mean(increment[moved]**2))


rows = []
for w in [0, 10, 20, 30, 40, 50]:
    tail = ROOT.RDataFrame("posteriors", str(SOURCE / f"burnin_window_{w}.root")).Range(80001, 100000).AsNumpy(PARAMS)
    production = [ROOT.RDataFrame("posteriors", str(SOURCE / f"parallel_window_{w}_job_{j}.root")).AsNumpy(PARAMS)
                  for j in range(5)]
    for p in PARAMS:
        before = metrics(tail, p)
        after = np.mean([metrics(a, p) for a in production])
        rows.append(dict(window=w, parameter=p, burnin_tail_conditional_rms=before,
                         parallel_mean_conditional_rms=after, parallel_over_burnin=after/before))
with (BASE / "results/burnin_parallel_increment_comparison.csv").open("x", newline="") as stream:
    writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)
for row in rows:
    print(row)
