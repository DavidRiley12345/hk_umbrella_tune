import argparse
import importlib.util
import json
import math
import os
from pathlib import Path
import resource
import subprocess
import sys

import ROOT

ROOT.gROOT.SetBatch(True)
directory = Path(__file__).resolve().parent
base = directory.parent
spec = importlib.util.spec_from_file_location("sweep", directory / "run.py")
sweep = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sweep)
tests = directory / "tests"
fixture = tests / "fixture"
fixture.mkdir(parents=True, exist_ok=False)
inputs = fixture / "inputs"
inputs.mkdir()
resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
windows = []
expected = []
for index in range(3):
    source = ROOT.TFile.Open(str(base / "combined" / f"window_{index}.root"), "READ")
    tree = source.Get("posteriors")
    target_path = inputs / f"window_{index}.root"
    target = ROOT.TFile(str(target_path), "RECREATE")
    clone = tree.CloneTree(0)
    rows = []
    for entry in range(tree.GetEntries() - 64, tree.GetEntries()):
        assert tree.GetEntry(entry) > 0
        rows.append({leaf.GetName(): float(leaf.GetValue()) for leaf in tree.GetListOfLeaves()})
        assert clone.Fill() >= 0
    clone.Write()
    macro = source.Get("MaCh3_Config")
    macro.Write("MaCh3_Config")
    text = "\n".join(str(line.GetString()) for line in macro.GetListOfLines())
    center = float(sweep.re.search(r"^\s*UmbrellaMean:\s*(\S+)", text, sweep.re.MULTILINE).group(1))
    target.Close()
    source.Close()
    expected.append(rows)
    windows.append({"window": index, "combined_path": str(target_path), "entries": 64,
                    "parts": [{"path": str(target_path), "entries": 64, "center": center,
                               "combined_entry_start": 0, "combined_entry_stop": 64}]})
manifest = fixture / "source_manifest.json"
manifest.write_text(json.dumps({"test_fixture": True, "windows": windows, "total_entries": 192}))
work = fixture / "sweep"
command = [sys.executable, str(directory / "run.py"), "--source-manifest", str(manifest),
           "--work-dir", str(work), "--fractions", "25", "100", "--max-iterations", "1",
           "--tolerance", "1000000", "--no-robustness-check"]
subprocess.run(command, check=True)
state = json.loads((work / "run_manifest.json").read_text())
for percent, cutoff in ((25, 48), (100, 0)):
    attempt = state["runs"][str(percent)]["attempts"][0]
    assert attempt["status"] == "complete"
    file = ROOT.TFile.Open(attempt["output_file"], "READ")
    tree = file.Get("posteriors")
    position = 0
    for index, rows in enumerate(expected):
        for expected_row in rows[cutoff:]:
            assert tree.GetEntry(position) > 0
            for name, value in expected_row.items():
                actual = tree.GetLeaf(name).GetValue()
                assert actual == value or (math.isnan(actual) and math.isnan(value)), (percent, index, position, name, actual, value)
            assert tree.GetLeaf("window_id").GetValue() == index
            position += 1
    assert position == tree.GetEntries()
    file.Close()
subprocess.run(command + ["--resume"], check=True)
after = json.loads((work / "run_manifest.json").read_text())
assert all(len(run["attempts"]) == 1 for run in after["runs"].values())

environment = dict(os.environ, OMP_NUM_THREADS="16", OMP_DYNAMIC="FALSE",
                   OMP_PLACES="threads", OMP_PROC_BIND="close")
planned, schema, input_directory = sweep.preflight(manifest)
for label, cutoff, tolerance, success in (
    ("single-entry", 63, 1e6, True),
    ("negative-cutoff", -1, 1e6, False),
    ("empty-selection", 64, 1e6, False),
    ("past-end-selection", 65, 1e6, False),
    ("unconverged", 0, 1e-30, False),
):
    output = fixture / f"{label}.root"
    config = fixture / f"{label}.yaml"
    args = argparse.Namespace(max_iterations=1, tolerance=tolerance, robustness_check=False)
    plan = sweep.selection(planned, 100)
    plan["burnin_cutoff"] = cutoff
    config.write_text(sweep.config_text(args, inputs, output, plan, 3))
    with (fixture / f"{label}.log").open("x") as log:
        result = subprocess.run(["taskset", "--cpu-list", "0-15", str(sweep.SOLVER), str(config)],
                                stdout=log, stderr=subprocess.STDOUT, env=environment)
    assert (result.returncode == 0) == success, label
    if success:
        file = ROOT.TFile.Open(str(output), "READ")
        tree = file.Get("posteriors")
        assert tree.GetEntries() == 3
        for index in range(3):
            tree.GetEntry(index)
            assert tree.GetLeaf("delta_cp").GetValue() == expected[index][-1]["delta_cp"]
        file.Close()
    else:
        assert not output.exists(), label
        text = (fixture / f"{label}.log").read_text()
        assert "burnin_cutoff" in text if "cutoff" in label or "selection" in label else "without confirmed convergence" in text
print("SWEEP TESTS PASSED: selected suffixes, every original scalar branch, no-cutoff regression, one-entry edge, invalid cutoffs, nonconvergence and safe resume")
