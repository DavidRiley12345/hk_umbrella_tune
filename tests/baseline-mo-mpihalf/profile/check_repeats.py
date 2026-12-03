import json
from pathlib import Path

import numpy as np
import ROOT

source = Path("/data/neutrino02/driley/CC_backups/stat_only/MO_mpihalf")
results = []
for window in (0, 15, 30, 45, 59):
    path = source / f"parallel_window_{window}_job_0.root"
    file = ROOT.TFile.Open(str(path))
    tree = file.Get("posteriors")
    names = [branch.GetName() for branch in tree.GetListOfBranches()]
    parameters = [name for name in names if name.startswith("param_")]
    parameters += ["sin2th_12", "sin2th_23", "sin2th_13", "delm2_12", "delm2_23", "delta_cp", "baseline", "density"]
    values = ROOT.RDataFrame(tree).AsNumpy(parameters)
    repeat_dcp = values["delta_cp"][1:] == values["delta_cp"][:-1]
    same_state = np.ones(len(repeat_dcp), dtype=bool)
    for array in values.values():
        same_state &= array[1:] == array[:-1]
    results.append({
        "file": str(path),
        "entries": int(tree.GetEntries()),
        "acceptance_related_branches": [name for name in names if "acc" in name.lower()],
        "consecutive_equal_dcp": int(repeat_dcp.sum()),
        "consecutive_equal_all_parameters": int(same_state.sum()),
        "equal_dcp_but_other_parameters_changed": int((repeat_dcp & ~same_state).sum()),
        "fraction_equal_dcp": float(repeat_dcp.mean()),
    })
    file.Close()
destination = Path(__file__).with_name("repeated_samples.json")
destination.write_text(json.dumps(results, indent=2) + "\n")
print(json.dumps(results, indent=2))
