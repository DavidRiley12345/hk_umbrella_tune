#!/usr/bin/env python3
"""Prepare systematics-enabled versions of the existing policy comparisons."""

from pathlib import Path

import yaml


HERE = Path(__file__).resolve().parent
OSCILLATION_SKIP = [
    "sin2th_12", "sin2th_23", "sin2th_13", "delm2_12", "delm2_23",
    "baseline", "density",
]


def main():
    for policy, seed in (("exclude_flips", 930000), ("include_same_order_flips", 940000)):
        original = HERE / f"policy_{policy}"
        destination = HERE / f"systematics_policy_{policy}"
        destination.mkdir()

        config = yaml.safe_load((original / "base_jointfit.yaml").read_text())
        config["General"]["StatOnly"] = False
        blocks = config["AdaptionOptions"]["Covariance"]
        blocks["xsec_cov"]["ParametersToSkip"] = OSCILLATION_SKIP
        blocks["skd_joint"].update({
            "DoAdaption": True,
            "ExternalMatrixName": "skd_joint_frozen_matrix",
            "ExternalMeansName": "",
            "ExternalMatrixIncludesIndividualScales": True,
            "ParametersToSkip": [],
        })
        base = destination / "base_jointfit.yaml"
        with base.open("x") as handle:
            yaml.safe_dump(config, handle, sort_keys=False)

        setup = yaml.safe_load((original / "setup.yaml").read_text())
        setup["batch_dir"] = f"high_statistics_systematics_policy_{policy}"
        setup["batch_name"] = f"umbrella_syst_{policy}"
        setup["job_description"] = f"Systematics umbrella {policy} policy test"
        setup["base_config_file"] = str(base)
        setup["umbrella_seed_base"] = seed
        setup["umbrella_output_dir"] = (
            f"/project/6008045/driley/umbrella_stat_only_adaptive/tests/systematics_policy_{policy}"
        )
        with (destination / "setup.yaml").open("x") as handle:
            yaml.safe_dump(setup, handle, sort_keys=False)


if __name__ == "__main__":
    main()
