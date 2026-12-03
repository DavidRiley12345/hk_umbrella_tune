import math
import unittest
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import yaml

from ridge_scan import (
    _global_delta_surfaces,
    _make_config,
    _mr2t2_acceptance_probability,
    _run_llhmap,
    _set_asimov_delta_cp,
    _write_asimov_covariance_override,
    delta_cp_ignored_flip_dm23,
    functional_flip_dm23,
    plain_sign_flip_dm23,
    single_correction_flip_dm23,
)


class LikelihoodScaleTests(unittest.TestCase):
    def test_global_delta_surfaces_share_the_combined_minimum(self):
        minimum, delta_no, delta_io = _global_delta_surfaces(
            [[2.0, 5.0], [1.0, 8.0]],
            [[6.0, 3.0], [2.5, 4.0]],
        )

        self.assertEqual(minimum, 1.0)
        self.assertEqual(delta_no, [[1.0, 4.0], [0.0, 7.0]])
        self.assertEqual(delta_io, [[5.0, 2.0], [1.5, 3.0]])

    def test_mr2t2_acceptance_uses_half_the_delta_2nll(self):
        self.assertEqual(_mr2t2_acceptance_probability(10.0, 9.0), 1.0)
        self.assertEqual(_mr2t2_acceptance_probability(10.0, 10.0), 1.0)
        self.assertAlmostEqual(
            _mr2t2_acceptance_probability(10.0, 12.0),
            math.exp(-1.0),
        )


class FunctionalFlipTests(unittest.TestCase):
    def test_flip_reverses_the_effective_mumu_splitting(self):
        dm23 = 2.509e-3
        delta_cp = -1.601
        args = {
            "dm21": 7.53e-5,
            "sin2_theta12": 0.307,
            "sin2_theta13": 0.0218,
            "sin2_theta23": 0.528,
        }
        flipped = functional_flip_dm23(
            dm23,
            delta_cp,
            **args,
        )
        theta12 = math.asin(math.sqrt(args["sin2_theta12"]))
        theta23 = math.asin(math.sqrt(args["sin2_theta23"]))
        correction = args["dm21"] * (
            args["sin2_theta12"]
            + math.cos(delta_cp)
            * math.sqrt(args["sin2_theta13"])
            * math.tan(theta23)
            * math.sin(2.0 * theta12)
        )
        self.assertAlmostEqual(flipped + correction, -(dm23 + correction))

    def test_flip_is_periodic_in_delta_cp(self):
        args = {
            "dm21": 7.53e-5,
            "sin2_theta12": 0.307,
            "sin2_theta13": 0.0218,
            "sin2_theta23": 0.528,
        }
        positive = functional_flip_dm23(2.509e-3, 0.8, **args)
        negative = functional_flip_dm23(2.509e-3, -0.8, **args)
        self.assertTrue(math.isclose(positive, negative, abs_tol=1e-15))
        self.assertLess(positive, 0.0)

    def test_predicted_flip_variants_apply_the_requested_corrections(self):
        args = {
            "dm21": 7.53e-5,
            "sin2_theta12": 0.307,
            "sin2_theta13": 0.0218,
            "sin2_theta23": 0.528,
        }
        dm23 = 2.509e-3
        delta_cp = -1.601
        standard = functional_flip_dm23(dm23, delta_cp, **args)
        single = single_correction_flip_dm23(dm23, delta_cp, **args)
        plain = plain_sign_flip_dm23(dm23)
        delta_cp_ignored = delta_cp_ignored_flip_dm23(dm23, delta_cp, **args)

        self.assertAlmostEqual(plain, -dm23)
        self.assertAlmostEqual(standard, 2.0 * single - plain)
        self.assertAlmostEqual(
            delta_cp_ignored,
            -dm23 - args["dm21"] * args["sin2_theta12"],
        )
        self.assertAlmostEqual(
            delta_cp_ignored,
            delta_cp_ignored_flip_dm23(dm23, 0.4, **args),
        )


class ScanConfigTests(unittest.TestCase):
    def test_asimov_delta_cp_override_preserves_other_truth_parameters(self):
        parameters = [0.307, 0.528, 0.0218, 7.53e-5, 2.509e-3, -1.601, 295.0, 2.6]
        base_config = {"General": {"OscillationParameters": parameters.copy()}}
        truth = {
            "sin2th_12": 0.307,
            "sin2th_23": 0.528,
            "sin2th_13": 0.0218,
            "delm2_12": 7.53e-5,
            "delm2_23": 2.509e-3,
            "delta_cp": -1.601,
            "baseline": 295.0,
            "density": 2.6,
        }

        _set_asimov_delta_cp(base_config, truth, 0.0)

        self.assertEqual(
            base_config["General"]["OscillationParameters"],
            [0.307, 0.528, 0.0218, 7.53e-5, 2.509e-3, 0.0, 295.0, 2.6],
        )
        self.assertEqual(truth["delta_cp"], 0.0)
        self.assertEqual(truth["delm2_23"], 2.509e-3)

    def test_asimov_override_updates_private_covariance_copy(self):
        with TemporaryDirectory() as temporary_directory:
            temp_path = Path(temporary_directory)
            source_path = temp_path / "active_covariance.yaml"
            source_covariance = {
                "Systematics": [
                    {
                        "Systematic": {
                            "Names": {"ParameterName": "delm2_23"},
                            "ParameterValues": {
                                "Generated": 2.509e-3,
                                "PreFitValue": 2.509e-3,
                            },
                        }
                    },
                    {
                        "Systematic": {
                            "Names": {"ParameterName": "delta_cp"},
                            "ParameterValues": {
                                "Generated": -1.601,
                                "PreFitValue": -1.601,
                            },
                        }
                    },
                ]
            }
            source_path.write_text(
                yaml.safe_dump(source_covariance, sort_keys=False),
                encoding="utf-8",
            )
            config = {
                "General": {
                    "Systematics": {"XsecCovFile": [str(source_path)]}
                }
            }

            _write_asimov_covariance_override(config, temp_path / "scan", 0.0)

            override_path = Path(
                config["General"]["Systematics"]["XsecCovFile"][0]
            )
            self.assertNotEqual(override_path, source_path)
            self.assertEqual(override_path.parent, temp_path / "scan" / "covariances")
            override = yaml.safe_load(override_path.read_text(encoding="utf-8"))
            parameters = {
                item["Systematic"]["Names"]["ParameterName"]:
                item["Systematic"]["ParameterValues"]
                for item in override["Systematics"]
            }
            self.assertEqual(parameters["delta_cp"]["Generated"], 0.0)
            self.assertEqual(parameters["delta_cp"]["PreFitValue"], 0.0)
            self.assertEqual(parameters["delm2_23"]["PreFitValue"], 2.509e-3)
            original = yaml.safe_load(source_path.read_text(encoding="utf-8"))
            self.assertEqual(
                original["Systematics"][1]["Systematic"]["ParameterValues"][
                    "PreFitValue"
                ],
                -1.601,
            )

    def test_retains_covariance_and_fixes_all_nuisance_parameters(self):
        covariance_files = ["Configs/CovObjs/HK_full.yaml"]
        base_config = {
            "General": {
                "Systematics": {"XsecCovFile": covariance_files},
                "MCMC": {"Multicanonical": {"Enabled": True}},
            }
        }

        config = _make_config(
            base_config,
            "NO",
            Path("scan.root"),
            Path("generated.root"),
            points_cp=5,
            points_dm23=7,
        )
        systematics = config["General"]["Systematics"]

        self.assertEqual(systematics["XsecCovFile"], covariance_files)
        self.assertEqual(systematics["XsecFix"], ["All"])
        self.assertEqual(systematics["SKDetFix"], ["All"])
        self.assertEqual(
            config["LLHScan"]["ScanRanges"]["delm2_23"],
            [2.35e-3, 2.65e-3],
        )

        io_config = _make_config(
            base_config,
            "IO",
            Path("io_scan.root"),
            Path("generated.root"),
            points_cp=5,
            points_dm23=7,
        )
        self.assertEqual(
            io_config["LLHScan"]["ScanRanges"]["delm2_23"],
            [-2.7e-3, -2.4e-3],
        )


class ScanProgressTests(unittest.TestCase):
    def test_interactive_terminal_shows_indeterminate_activity_bar(self):
        class TerminalOutput(StringIO):
            def isatty(self):
                return True

        class DelayedProcess:
            def __init__(self):
                self.poll_count = 0

            def poll(self):
                self.poll_count += 1
                return None if self.poll_count == 1 else 0

            def wait(self):
                return 0

        with TemporaryDirectory() as temporary_directory:
            temp_path = Path(temporary_directory)
            output_path = temp_path / "scan.root"
            output_path.write_bytes(b"root")
            stderr = TerminalOutput()
            process = DelayedProcess()

            with (
                patch("ridge_scan.subprocess.Popen", return_value=process),
                patch("ridge_scan.time.monotonic", side_effect=[100.0, 100.25, 100.5]),
                patch("ridge_scan.time.sleep"),
                patch("ridge_scan.sys.stderr", stderr),
            ):
                _run_llhmap(
                    temp_path / "scan.yaml",
                    output_path,
                    temp_path / "scan.log",
                    "NO",
                    expected_points=35,
                )

        progress_output = stderr.getvalue()
        self.assertIn("NO [=====", progress_output)
        self.assertIn("35 pts", progress_output)
        self.assertIn("LLHMap finished", progress_output)
        self.assertNotIn("%", progress_output)


if __name__ == "__main__":
    unittest.main()
