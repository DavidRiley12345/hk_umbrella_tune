#!/usr/bin/env python3
"""Prepare three one-off solver jobs without copying or trimming input chains."""

import json
from pathlib import Path

import yaml


WORK = Path(__file__).resolve().parent
CAMPAIGN = WORK.parent
RUNNERS = Path("/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager/runners")
for folder in ("config", "inputs", "results", "status", "flags", "log"):
    (WORK / folder).mkdir(exist_ok=True)
for fit in ("dcp_m1601", "dcp_zero", "dcp_p1601"):
    runner = RUNNERS / f"ordering_dcp_adapt_hk10yr_{fit}_30w_500k_20261129"
    manifest = json.loads((runner / "status/burnin_stage_status.json").read_text())
    if not manifest["passed"] or set(manifest["completed_task_ids"]) != set(range(30)):
        raise RuntimeError(f"Workflow has not validated all inputs: {runner}")
    inputs = WORK / "inputs" / fit
    inputs.mkdir()
    (WORK / "results" / fit).mkdir()
    for window in range(30):
        source = CAMPAIGN / fit / f"output/burnin_window_{window}.root"
        if not source.is_file():
            raise FileNotFoundError(source)
        (inputs / f"window_{window}.root").symlink_to(source)
    config = {"UmbrellaSolver": {
        "max_iterations": 200000, "tolerance": 1e-10, "print_frequency": 500,
        "use_openmp": True, "robustness_check": True, "cache_windows": True,
        "burnin_cutoff": 200000, "dynamic_files": True,
        "dynamic_pattern": str(inputs), "dynamic_n_windows": 30,
        "output_file": str(WORK / "results" / fit / "umbrella_final300k.root"),
        "variable_of_interest": "delta_cp",
    }}
    with (WORK / "config" / f"{fit}.yaml").open("x") as stream:
        yaml.safe_dump(config, stream, sort_keys=False)
    submit = f"""universe = vanilla
executable = {WORK}/worker.sh
arguments = {WORK} {fit}
initialdir = {WORK}
request_cpus = 32
request_memory = 24GB
request_disk = 16GB
output = {WORK}/log/{fit}.out
error = {WORK}/log/{fit}.err
log = {WORK}/log/{fit}.condor.log
batch_name = umbrella_final300k_{fit}_20261201
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
transfer_output_files = ""
notification = Never
queue 1
"""
    with (WORK / f"{fit}.submit").open("x") as stream:
        stream.write(submit)
print("Prepared three independent one-job submit descriptions and 90 read-only input links.")
