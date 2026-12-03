#!/usr/bin/env python3
"""Generate two standard Glasgow runners and configure the four handoff cases."""

import os
import subprocess
from pathlib import Path

import yaml


ROOT = Path(__file__).resolve().parent
WORKSPACE = Path.home() / "Projects/hk_umbrella_window_allocation"
BATCH = WORKSPACE / "MaCh3-batch-manager"
BASE = BATCH / "configs/mpihalf_stat_dcp_adapt_100k/jointfit.yaml"
CENTERS = "-90 0 90"
ADAPTED = {"delta_cp", "sin2th_12", "delm2_12"}
CASES = (
    ("handoff_dcp", ("frozen", "adaptive", "robbins_monro")),
    ("handoff_three_params", ("frozen_three_params",)),
)


def write(path, data, mode="x"):
    with path.open(mode) as stream:
        yaml.safe_dump(data, stream, sort_keys=False)


def prepare(name, cases):
    base = yaml.safe_load(BASE.read_text())
    general = base["General"]
    mcmc = general["MCMC"]
    mcmc["Multicanonical"]["Umbrella"].update(AutoOverlapMode=False, UmbrellaWidth=0.25)
    options = base["AdaptionOptions"]
    # Finish on a matrix-update boundary so the final saved covariance is
    # also the one used for proposals in the tail of burn-in.
    options["Settings"].update(StartUpdate=10000, StartThrow=10101, EndUpdate=19999, UpdateStep=101)
    block = options["Covariance"]["xsec_cov"]
    if name == "handoff_three_params":
        block["ParametersToSkip"] = [p for p in block["ParametersToSkip"] if p not in ADAPTED]
        general["Systematics"]["XsecFix"] = ["sin2th_23", "sin2th_13", "delm2_23", "baseline", "density"]

    base_path = ROOT / f"{name}_base.yaml"
    setup_path = ROOT / f"{name}_setup.yaml"
    runner = BATCH / "runners" / name
    out = ROOT / name
    if runner.exists() or any(out.glob("*.root")):
        raise FileExistsError(f"Refusing to overwrite an existing runner or fit: {name}")
    write(base_path, base, "w")
    write(setup_path, {
        "batch_dir": name, "batch_name": name, "job_description": name,
        "mach3_experiment_dir": str(WORKSPACE / "mach3-hk"),
        "mach3_core_dir": str(WORKSPACE / "mach3-core"),
        "fit_executable": "JointFit", "scheduler": "condor", "condor_glasgow": True,
        "env_type": "conda", "conda_path": str(Path.home() / "miniconda3/envs/mach3_core_batch"),
        "email": "d.riley.1@research.gla.ac.uk", "parallel_jobs": 1,
        "base_config_file": str(base_path), "testing_mode": True,
        "umbrella_enabled": True, "umbrella_centers": CENTERS, "umbrella_overlap": 3.0,
        "umbrella_beta": 1.0, "umbrella_burnin_steps": 20000,
        "umbrella_parallel_per_window": 5 * len(cases), "umbrella_parallel_steps": 10000,
        "umbrella_output_dir": str(out), "copy_option": 1,
        "quick_check_enabled": False, "umbrella_processing_enabled": False,
    }, "w")
    subprocess.run(["bash", str(BATCH / "setup_batch_manager.sh"), "--config", str(setup_path)],
                   cwd=WORKSPACE, check=True, input="\n" * 11 + "y\n", text=True,
                   env={**os.environ, "PYTHONDONTWRITEBYTECODE": "1"})

    # Preserve the workflow's task IDs, output names and stage validation.
    for window in range(3):
        for case_index, case in enumerate(cases):
            for replica in range(5):
                slot = case_index * 5 + replica
                task = window * 5 * len(cases) + slot
                path = runner / "temp_configs" / f"tempConfig_parallel_{task}.yaml"
                config = yaml.safe_load(path.read_text())
                adapt = config["AdaptionOptions"]
                active = case in {"adaptive", "robbins_monro"}
                adapt["Covariance"]["xsec_cov"].update(
                    DoAdaption=active, ExternalMeansName="xsec_cov_mean_vec" if active else "")
                adapt["Settings"].update(
                    UseRobbinsMonro=case == "robbins_monro",
                    EndUpdate=29999,
                    UpdateStep=100,
                    OutputFileName=str(out / f"parallel_matrix_{window}_{slot}.root"),
                )
                write(path, config, "w")


if __name__ == "__main__":
    for name, cases in CASES:
        prepare(name, cases)
