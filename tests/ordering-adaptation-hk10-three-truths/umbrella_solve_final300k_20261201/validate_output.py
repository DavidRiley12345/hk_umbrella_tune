#!/usr/bin/env python3
"""Validate the one-off solve's output selection before marking completion."""

import json
import sys
from pathlib import Path

import numpy as np
import ROOT


ROOT.gROOT.SetBatch(True)
work, fit = Path(sys.argv[1]), sys.argv[2]
path = work / "results" / fit / "umbrella_final300k.root"
root_file = ROOT.TFile.Open(str(path), "READ")
if not root_file or root_file.IsZombie() or root_file.TestBit(ROOT.TFile.kRecovered):
    raise RuntimeError(f"Invalid solver output: {path}")
tree = root_file.Get("posteriors")
if (not tree or tree.GetEntries() != 9000000
        or any(not tree.GetBranch(name) for name in ("step", "window_id", "umbrella_weight"))):
    raise RuntimeError(f"Missing branches or unexpected output entry count: {path}")
root_file.Close()
arrays = ROOT.RDataFrame("posteriors", str(path)).AsNumpy(["step", "window_id", "umbrella_weight"])
steps, windows, weights = arrays["step"], arrays["window_id"], arrays["umbrella_weight"]
if (not np.all(np.isfinite(weights)) or np.any(weights <= 0)
        or np.any(windows < 0) or np.any(windows >= 30)):
    raise RuntimeError(f"Invalid solver weights or window IDs: {path}")
expected = np.arange(200000, 500000)
for window in range(30):
    if not np.array_equal(steps[windows == window], expected):
        raise RuntimeError(f"Wrong retained steps for window {window}: {path}")
status = {"fit": fit, "exit_code": 0, "success": True, "output": str(path),
          "entries": len(steps), "windows": 30, "entries_per_window": 300000,
          "first_step": 200000, "last_step": 499999}
with (work / "status" / f"{fit}.json").open("x") as stream:
    json.dump(status, stream, indent=2)
    stream.write("\n")
print(json.dumps(status), flush=True)
