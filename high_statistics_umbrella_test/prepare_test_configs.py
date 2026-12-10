#!/usr/bin/env python3
"""Prepare the authorized stat-only umbrella test configurations."""

from copy import deepcopy
from pathlib import Path
import subprocess
import sys

import yaml


HERE = Path(__file__).resolve().parent
WORKSPACE = HERE.parent
REFERENCE_CONFIG = WORKSPACE.parent / "hk_umbrella/mach3-hk/Configs/HK_T2KOA2023/HK10year_T2KOA2023Syst_postBANFF_Generated_binned_xsecllhtune_umbrella_flip.yaml"
REFERENCE_COVARIANCE = WORKSPACE / "mach3-hk/Configs/CovObjs/HK_T2KOA2023/HK10yr_T2KOA2023_XSecLLHTune_Combined_CovMatrix_MOFuncFlip.yaml"
GENERATOR = WORKSPACE / "MaCh3-batch-manager/scripts/generate_umbrella_configs.py"
OUTPUT = Path("/project/6008045/driley/umbrella_stat_only_adaptive/tests")
SCALES = {
    "sin2th_12": 84.9193077734,
    "sin2th_23": 63.9700348405,
    "sin2th_13": 103.839591126,
    "delm2_12": 90.5997846482,
    "delm2_23": 16.7647456954,
    "delta_cp": 1.89681186825,
}


def mapping_value(node, key):
    matches = [value for name, value in node.value if name.value == key]
    if len(matches) != 1:
        raise ValueError(f"Expected one YAML key {key}, found {len(matches)}")
    return matches[0]


def prepare_covariance():
    text = REFERENCE_COVARIANCE.read_text()
    covariance = yaml.safe_load(text)
    root = yaml.compose(text)
    entries = mapping_value(root, "Systematics").value
    systems = [entry["Systematic"] for entry in covariance["Systematics"]]
    if len(entries) != len(systems):
        raise ValueError("Covariance YAML node and value counts differ")
    modifications = []
    seen = set()
    for node, system in zip(entries, systems):
        name = system["Names"]["FancyName"]
        if name in SCALES:
            if name in seen:
                raise ValueError(f"Duplicate parameter {name}")
            seen.add(name)
            scale = mapping_value(mapping_value(node, "Systematic"), "StepScale")
            modifications.append((scale.start_mark.index, scale.end_mark.index, str(SCALES[name])))
    if seen != set(SCALES):
        raise ValueError(f"Missing oscillation scales: {set(SCALES) - seen}")
    names = [system["Names"]["FancyName"] for system in systems]
    if len(names) != len(set(names)) or names.count("delta_cp") != 1:
        raise ValueError("Covariance parameter names are not unique")
    for start, end, value in sorted(modifications, reverse=True):
        text = text[:start] + value + text[end:]
    derived = yaml.safe_load(text)
    for entry in derived["Systematics"]:
        system = entry["Systematic"]
        name = system["Names"]["FancyName"]
        if name in SCALES:
            if system["StepScale"] != SCALES[name]:
                raise ValueError(f"Failed to set scale for {name}")
            system["StepScale"] = next(s["StepScale"] for s in systems if s["Names"]["FancyName"] == name)
    if derived != covariance:
        raise ValueError("Derived covariance changed more than the six approved step scales")
    path = HERE / "HK10_stat_only_reference_covariance_pilot_osc_scales.yaml"
    with path.open("x") as handle:
        handle.write(text)
    return path, [name for name in names if name != "delta_cp"]


def make_base(reference, covariance, skipped, start_update, start_throw, end_update, update_step, save_every, exclude_flips, steps, autosave):
    config = deepcopy(reference)
    general = config["General"]
    general["StatOnly"] = True
    general["Systematics"]["XsecCovFile"] = [str(covariance)]
    mcmc = general["MCMC"]
    mcmc["NSteps"] = steps
    mcmc["AutoSave"] = autosave
    mcmc["StartParameters"] = list(general["OscillationParameters"])
    mcmc["InitializeCurrentLikelihood"] = True
    mcmc["Multicanonical"]["Umbrella"]["UmbrellaAdjustStepScale"] = False
    settings = config["AdaptionOptions"]["Settings"]
    settings.update({
        "StartUpdate": start_update, "StartThrow": start_throw, "EndUpdate": end_update,
        "UpdateStep": update_step, "SaveNIterations": save_every,
        "UseRobbinsMonro": True, "TargetAcceptance": 0.23,
        "OrderingParameter": "delm2_23", "SharedOrderingScale": True,
        "ExcludeTriggeredFlips": exclude_flips,
        "FlipDiagnosticGroups": ["delm2_23", "sin2th_23"],
        "SaveFinalProposalMatrix": True,
    })
    block = config["AdaptionOptions"]["Covariance"]["xsec_cov"]
    block["ParametersToSkip"] = skipped
    block["ExternalMatrixName"] = "xsec_cov_frozen_matrix"
    block["ExternalMatrixIncludesIndividualScales"] = True
    return config


def generate(label, config, centers, burnin_steps, parallel_steps, seed):
    directory = HERE / label
    directory.mkdir()
    base = directory / "base_jointfit.yaml"
    with base.open("x") as handle:
        yaml.safe_dump(config, handle, sort_keys=False)
    subprocess.run([
        sys.executable, str(GENERATOR), "--base-config", str(base),
        "--outdir", str(directory / "configs"), "--batch-path", str(directory),
        "--centers", " ".join(str(center) for center in centers), "--beta", "1",
        "--bsteps", str(burnin_steps), "--psteps", str(parallel_steps), "--ppw", "5",
        "--seed-base", str(seed), "--preserve-external-proposal-scale",
        "--output-subdir", str(OUTPUT / label),
    ], check=True)


def main():
    reference = yaml.safe_load(REFERENCE_CONFIG.read_text())
    covariance, skipped = prepare_covariance()
    pipeline = make_base(reference, covariance, skipped, 1, 20, 100, 10, 1, True, 100, 10)
    generate("pipeline_60_windows", pipeline, range(-180, 180, 6), 100, 100, 800000)
    for label, exclude, seed in [
        ("policy_exclude_flips", True, 900000),
        ("policy_include_same_order_flips", False, 910000),
    ]:
        config = make_base(reference, covariance, skipped, 3000, 100000, 200000, 100, 10, exclude, 200000, 10000)
        generate(label, config, [-90, 0, 90], 200000, 20000, seed)


if __name__ == "__main__":
    main()
