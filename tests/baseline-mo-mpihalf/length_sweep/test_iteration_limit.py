import argparse
import importlib.util
import os
from pathlib import Path
import resource
import subprocess

directory = Path(__file__).resolve().parent
fixture = directory / "tests/fixture"
spec = importlib.util.spec_from_file_location("sweep", directory / "run.py")
sweep = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sweep)
windows, schema, inputs = sweep.preflight(fixture / "source_manifest.json")
plan = sweep.selection(windows, 100)
output = fixture / "last_iteration.root"
config = fixture / "last_iteration.yaml"
args = argparse.Namespace(max_iterations=100, tolerance=1e-10, robustness_check=False)
config.write_text(sweep.config_text(args, inputs, output, plan, 3))
resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
environment = dict(os.environ, OMP_NUM_THREADS="16", OMP_DYNAMIC="FALSE",
                   OMP_PLACES="threads", OMP_PROC_BIND="close")
with (fixture / "last_iteration.log").open("x") as log:
    subprocess.run(["taskset", "--cpu-list", "0-15", str(sweep.SOLVER), str(config)],
                   stdout=log, stderr=subprocess.STDOUT, env=environment, check=True)
assert "Convergence achieved at iteration 99" in (fixture / "last_iteration.log").read_text()
assert sweep.validate_output(output, plan, schema)["entries"] == 192
print("ITERATION CAP CHECK PASSED: convergence tested and accepted on the final allowed iteration")
