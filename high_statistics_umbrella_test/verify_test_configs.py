#!/usr/bin/env python3
"""Verify every generated umbrella test config against the approved plan."""

import math
from pathlib import Path

import yaml

from prepare_test_configs import HERE, OUTPUT, REFERENCE_CONFIG, REFERENCE_COVARIANCE, SCALES


def require(condition, message):
    if not condition:
        raise ValueError(message)


def main():
    covariance_path = HERE / "HK10_stat_only_reference_covariance_pilot_osc_scales.yaml"
    reference_cov = yaml.safe_load(REFERENCE_COVARIANCE.read_text())
    derived_cov = yaml.safe_load(covariance_path.read_text())
    names = []
    for original, derived in zip(reference_cov["Systematics"], derived_cov["Systematics"]):
        source = original["Systematic"]
        target = derived["Systematic"]
        name = source["Names"]["FancyName"]
        names.append(name)
        if name in SCALES:
            require(target["StepScale"] == SCALES[name], f"Wrong scale: {name}")
            target["StepScale"] = source["StepScale"]
    require(derived_cov == reference_cov, "Derived covariance differs outside approved scales")
    oscillations = {item["Systematic"]["Names"]["FancyName"]: item["Systematic"]
                    for item in reference_cov["Systematics"]}
    flip = oscillations["delm2_23"]["SpecialProposal"]["FunctionalFlip"]
    require(flip["Parameters"] == ["delm2_12", "sin2th_12", "delta_cp", "sin2th_13", "sin2th_23"], "Ordering flip arguments")
    require(flip["Formula"] == "-x - 2 * [0] * ([1] + cos([2]) * sqrt([3]) * tan(asin(sqrt([4]))) * sin(2 * asin(sqrt([1]))))", "Ordering flip formula")
    require(oscillations["sin2th_23"]["SpecialProposal"]["FlipParameter"] == 0.5112, "Octant flip center")
    reference = yaml.safe_load(REFERENCE_CONFIG.read_text())
    seeds = set()
    cases = [
        ("pipeline_60_windows", list(range(-180, 180, 6)), 100, 100, 800000, True, (1, 20, 100, 10, 1)),
        ("policy_exclude_flips", [-90, 0, 90], 200000, 20000, 900000, True, (3000, 100000, 200000, 100, 10)),
        ("policy_include_same_order_flips", [-90, 0, 90], 200000, 20000, 910000, False, (3000, 100000, 200000, 100, 10)),
    ]
    for label, centers, burn_steps, parallel_steps, seed_base, exclude, schedule in cases:
        directory = HERE / label
        files = list((directory / "configs").glob("tempConfig_*.yaml"))
        require(len(files) == len(centers) * 6, f"{label}: wrong config count")
        for window, center in enumerate(centers):
            for chain in range(6):
                filename = f"tempConfig_burnin_{window}.yaml" if chain == 0 else f"tempConfig_parallel_{window * 5 + chain - 1}.yaml"
                fit = yaml.safe_load((directory / "configs" / filename).read_text())
                g = fit["General"]
                m = g["MCMC"]
                settings = fit["AdaptionOptions"]["Settings"]
                block = fit["AdaptionOptions"]["Covariance"]["xsec_cov"]
                umbrella = m["Multicanonical"]["Umbrella"]
                expected_seed = seed_base + window * 6 + chain
                require(expected_seed not in seeds, f"Duplicate seed {expected_seed}")
                seeds.add(expected_seed)
                require(g["Seed"] == expected_seed and m["Seed"] == expected_seed, filename + ": seed")
                require(g["StatOnly"] is True and g["Asimov"] is True and not g["FakeData"] and not g["RealData"], filename + ": data mode")
                require(g["OscillationParameters"] == reference["General"]["OscillationParameters"], filename + ": truth")
                require(m["StartParameters"] == g["OscillationParameters"], filename + ": reference starting parameters")
                require(m["InitializeCurrentLikelihood"] is True, filename + ": initial likelihood")
                require(g["SKSamples"] == reference["General"]["SKSamples"] and m["UseReactorConstraint"] == reference["General"]["MCMC"]["UseReactorConstraint"], filename + ": reference physics")
                for key, value in reference["General"]["Systematics"].items():
                    if key != "XsecCovFile":
                        require(g["Systematics"][key] == value, filename + f": reference setting {key}")
                require(g["Systematics"]["OscFix"] == ["baseline", "density"], filename + ": fixed oscillations")
                require(g["Systematics"]["XsecCovFile"] == [str(covariance_path)], filename + ": covariance")
                require(set(block["ParametersToSkip"]) == set(names) - {"delta_cp"}, filename + ": skipped parameters")
                require(settings["SharedOrderingScale"] is True and settings["ExcludeTriggeredFlips"] is exclude, filename + ": policy")
                require(settings["SaveFinalProposalMatrix"] is True, filename + ": final proposal snapshot")
                require(settings["FlipDiagnosticGroups"] == ["delm2_23", "sin2th_23"], filename + ": flip groups")
                require(settings["OrderingParameter"] == "delm2_23" and settings["TargetAcceptance"] == 0.23, filename + ": RM")
                require(tuple(settings[key] for key in ("StartUpdate", "StartThrow", "EndUpdate", "UpdateStep", "SaveNIterations")) == schedule, filename + ": schedule")
                require(m["Multicanonical"]["Enabled"] is True and m["Multicanonical"]["Beta"] == 1, filename + ": umbrella")
                require(umbrella["UmbrellaBiasFunction"] == "generalisedGaussian" and umbrella["UmbrellaWidth"] == 0.25, filename + ": bias")
                require(umbrella["AutoOverlapMode"] is False and umbrella["UmbrellaAdjustStepScale"] is False, filename + ": umbrella scaling")
                require(umbrella["UmbrellaNumber"] == len(centers) and math.isclose(umbrella["UmbrellaMean"], math.radians(center), abs_tol=1e-12), filename + ": center")
                expected_matrix = str(OUTPUT / label / f"burnin_matrix_{window}.root")
                if chain == 0:
                    require(settings["OutputFileName"] == expected_matrix, filename + ": matrix output")
                    require(g["OutputFile"] == str(OUTPUT / label / f"burnin_window_{window}.root"), filename + ": output")
                    require(m["NSteps"] == burn_steps and m["StartFromPosterior"] is False and block["DoAdaption"] is True, filename + ": burn-in")
                    require(block["UseExternalMatrix"] is False, filename + ": starting matrix")
                else:
                    require(g["OutputFile"] == str(OUTPUT / label / f"parallel_window_{window}_job_{chain - 1}.root"), filename + ": output")
                    require(m["NSteps"] == parallel_steps and m["StartFromPosterior"] is True and block["DoAdaption"] is False, filename + ": continuation")
                    require(block["UseExternalMatrix"] is True and block["ExternalMatrixFileName"] == expected_matrix, filename + ": frozen matrix")
                    require(block["ExternalMatrixName"] == "xsec_cov_frozen_matrix" and block["ExternalMeansName"] == "" and block["ExternalMatrixIncludesIndividualScales"] is True, filename + ": frozen matrix objects")
                    require(m["PosteriorFile"] == str(OUTPUT / label / f"burnin_window_{window}.root"), filename + ": posterior handoff")
        print(f"{label}: validated {len(files)} configurations")
    print(f"Validated {len(seeds)} unique seeds and reference covariance preservation")


if __name__ == "__main__":
    main()
