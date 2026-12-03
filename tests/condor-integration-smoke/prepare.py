from pathlib import Path
import subprocess
import sys

import yaml


run = Path(__file__).resolve().parent
workspace = run.parent
build = workspace / "mach3-hk/build"
manager = workspace / "MaCh3-batch-manager"
source = build / "Configs/HK_T2KOA2023/HK1year_HKSyst_1year_postBANFF_Generated_binned_xsecllhtune_umbrella_flip.yaml"
base = yaml.safe_load(source.read_text())
mcmc = base["General"]["MCMC"]
mcmc["Seed"] = base["General"]["Seed"] = 0
mcmc["AutoSave"] = 20
mcmc["Multicanonical"]["Umbrella"]["UmbrellaWidth"] = 0.6
# The production adaptation starts after this smoke chain has already ended.
for covariance in base["AdaptionOptions"]["Covariance"].values():
    covariance["DoAdaption"] = False

(run / "chains").mkdir(exist_ok=True)
(run / "log").mkdir(exist_ok=True)
base_path = run / "base.yaml"
base_path.write_text(yaml.safe_dump(base, sort_keys=False))
subprocess.run(
    [
        sys.executable, str(manager / "scripts/generate_umbrella_configs.py"),
        "--base-config", str(base_path), "--outdir", str(run / "configs"),
        "--batch-path", str(run), "--centers=-120 -90 -60", "--beta", "1",
        "--bsteps", "100", "--psteps", "100", "--ppw", "3",
        "--output-subdir", str(run / "chains"),
    ],
    check=True,
)

(run / "solver.yaml").write_text(yaml.safe_dump({
    "UmbrellaSolver": {
        "max_iterations": 200000,
        "tolerance": 1e-10,
        "print_frequency": 500,
        "use_openmp": True,
        "dynamic_files": True,
        "dynamic_pattern": str(run / "combined"),
        "dynamic_n_windows": 3,
        "output_file": str(run / "solved.root"),
        "variable_of_interest": "delta_cp",
        "burnin_cutoff": 0,
    }
}, sort_keys=False))
