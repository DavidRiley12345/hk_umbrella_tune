import argparse
import importlib.util
import json
import os
from pathlib import Path
import resource
import subprocess
import sys

import ROOT

ROOT.gROOT.SetBatch(True)
directory = Path(__file__).resolve().parent
fixture = directory / "tests/fixture"
manifest = fixture / "source_manifest.json"
spec = importlib.util.spec_from_file_location("sweep", directory / "run.py")
sweep = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sweep)
resource.setrlimit(resource.RLIMIT_CORE, (0, 0))

robust = [sys.executable, str(directory / "run.py"), "--source-manifest", str(manifest),
          "--work-dir", str(fixture / "robust_sweep"), "--fractions", "100", "--max-iterations", "1000"]
subprocess.run(robust, check=True)
state = json.loads((fixture / "robust_sweep/run_manifest.json").read_text())
assert state["runs"]["100"]["attempts"][0]["status"] == "complete"
log = Path(state["runs"]["100"]["attempts"][0]["log_file"]).read_text()
assert "Starting robustness check with random perturbation" in log

failure = [sys.executable, str(directory / "run.py"), "--source-manifest", str(manifest),
           "--work-dir", str(fixture / "failed_sweep"), "--fractions", "10", "25",
           "--max-iterations", "1", "--tolerance", "1e-30", "--no-robustness-check"]
for retry in (False, True):
    result = subprocess.run(failure + (["--resume"] if retry else []))
    assert result.returncode != 0
    state = json.loads((fixture / "failed_sweep/run_manifest.json").read_text())
    for run in state["runs"].values():
        assert len(run["attempts"]) == (2 if retry else 1)
        assert all(attempt["status"] == "not_converged" for attempt in run["attempts"])
        assert all(not Path(attempt["output_file"]).exists() for attempt in run["attempts"])

planned, schema, inputs = sweep.preflight(manifest)
output = fixture / "omitted_cutoff.root"
config = fixture / "omitted_cutoff.yaml"
args = argparse.Namespace(max_iterations=1, tolerance=1e6, robustness_check=False)
plan = sweep.selection(planned, 100)
text = sweep.config_text(args, inputs, output, plan, 3)
config.write_text("\n".join(line for line in text.splitlines() if "burnin_cutoff:" not in line) + "\n")
environment = dict(os.environ, OMP_NUM_THREADS="16", OMP_DYNAMIC="FALSE",
                   OMP_PLACES="threads", OMP_PROC_BIND="close")
with (fixture / "omitted_cutoff.log").open("x") as log:
    subprocess.run(["taskset", "--cpu-list", "0-15", str(sweep.SOLVER), str(config)],
                   stdout=log, stderr=subprocess.STDOUT, env=environment, check=True)
assert sweep.validate_output(output, plan, schema)["entries"] == 192
print("RUNNER GUARDS PASSED: actual robustness convergence, failed-fraction continuation, new-attempt resume, and omitted-cutoff compatibility")
