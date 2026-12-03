import json
import itertools
import sys
import tempfile
import types
import unittest
from pathlib import Path
from unittest.mock import patch

from ridge_scan_3d import (
    _grid_index,
    _make_cube_config,
    _profile_cube,
    _read_cube,
    _write_products,
)


class CubeScanTests(unittest.TestCase):
    def test_grid_index_maps_values_and_rejects_off_grid_points(self):
        self.assertEqual(_grid_index(0.5, (0.0, 1.0), 5, "axis"), 2)
        with self.assertRaises(ValueError):
            _grid_index(0.51, (0.0, 1.0), 5, "axis")

    def test_cube_config_scans_theta23_and_keeps_scan_points_separate(self):
        base_config = {
            "General": {
                "Systematics": {"XsecCovFile": ["Configs/CovObjs/HK_full.yaml"]},
                "MCMC": {"Multicanonical": {"Enabled": True}},
            }
        }
        config = _make_cube_config(
            base_config,
            "NO",
            Path("scan.root"),
            Path("generated.root"),
            points_cp=101,
            points_dm23=101,
            points_sin2th23=30,
            sin2th23_range=(0.45, 0.65),
        )

        self.assertEqual(
            config["LLHScan"]["LLHParameters"],
            ["delta_cp", "delm2_23", "sin2th_23"],
        )
        self.assertEqual(
            config["LLHScan"]["ScanPoints"],
            {"delta_cp": 101, "delm2_23": 101, "sin2th_23": 30},
        )
        self.assertEqual(
            config["LLHScan"]["ScanRanges"]["sin2th_23"], [0.45, 0.65]
        )
        self.assertEqual(
            base_config["General"]["Systematics"]["XsecCovFile"],
            ["Configs/CovObjs/HK_full.yaml"],
        )

    def test_reads_anisotropic_grid_into_sin2theta23_slices(self):
        cp_values = [-1.0, 1.0]
        dm_values = [-3.0, -1.5, 0.0]
        sin_values = [0.4, 0.6]
        rows = [
            (cp, dm, sin_value, float(i))
            for i, (sin_value, cp, dm) in enumerate(
                itertools.product(sin_values, cp_values, dm_values)
            )
        ]

        class FakeTree:
            def GetBranch(self, name):
                return object() if name in {
                    "delta_cp", "delm2_23", "sin2th_23", "LogL"
                } else None

            def GetEntries(self):
                return len(rows)

            def GetEntry(self, index):
                self.delta_cp, self.delm2_23, self.sin2th_23, self.LogL = rows[index]

        class FakeFile:
            def IsZombie(self):
                return False

            def Get(self, name):
                return FakeTree() if name == "llhmap" else None

            def Close(self):
                pass

        fake_root = types.SimpleNamespace(TFile=types.SimpleNamespace(Open=lambda *_: FakeFile()))
        with patch.dict(sys.modules, {"ROOT": fake_root}):
            cp, dm, sin2th23, cube = _read_cube(
                Path("fake.root"),
                points_cp=2,
                points_dm23=3,
                points_sin2th23=2,
                cp_range=(-1.0, 1.0),
                dm23_range=(-3.0, 0.0),
                sin2th23_range=(0.4, 0.6),
            )

        self.assertEqual(cp, cp_values)
        self.assertEqual(dm, dm_values)
        self.assertEqual(sin2th23, sin_values)
        self.assertEqual(len(cube), 2)
        self.assertEqual(len(cube[0]), 2)
        self.assertEqual(len(cube[0][0]), 3)
        self.assertEqual(cube[1][1][2], rows[-1][-1])

    def test_profiles_each_sin2theta23_slice_independently(self):
        ridge, log_l = _profile_cube(
            [-2.0, 0.0, 2.0],
            [
                [[4.0, 1.0, 3.0], [2.0, 3.0, 5.0]],
                [[1.0, 2.0, 4.0], [5.0, 1.5, 6.0]],
            ],
        )

        self.assertEqual(ridge, [[0.0, -2.0], [-2.0, 0.0]])
        self.assertEqual(log_l, [[1.0, 2.0], [1.0, 1.5]])

    def test_products_generate_interactive_html_and_profile_rows(self):
        axes = {
            "delta_cp_rad": [-1.0, 1.0],
            "delm2_23": {
                "NO": [0.0024, 0.0025, 0.0026],
                "IO": [-0.0027, -0.00255, -0.0024],
            },
            "sin2th_23": [0.5, 0.55],
        }
        cubes = {
            "NO": [
                [[1.0, 0.0, 2.0], [2.0, 1.0, 3.0]],
                [[2.0, 1.0, 3.0], [3.0, 2.0, 4.0]],
            ],
            "IO": [
                [[60.0, 58.0, 61.0], [62.0, 59.0, 63.0]],
                [[61.0, 59.0, 62.0], [63.0, 60.0, 64.0]],
            ],
        }
        manifest = {
            "run_id": "test",
            "truth": {
                "delta_cp": -1.601,
                "delm2_12": 7.53e-5,
                "sin2th_12": 0.307,
                "sin2th_13": 0.0218,
                "sin2th_23": 0.528,
            },
            "grid": {"delta_cp": 2, "delm2_23": 3, "sin2th_23": 2},
            "ranges": {},
        }

        with tempfile.TemporaryDirectory() as temporary_directory:
            viewer, summary_path, summary = _write_products(
                Path(temporary_directory), manifest, axes, cubes
            )
            html = viewer.read_text(encoding="utf-8")
            self.assertIn("NO / IO likelihood cubes", html)
            self.assertNotIn("__CUBE_DATA_JSON__", html)
            self.assertTrue(summary_path.is_file())
            self.assertEqual(summary["minimum_no_2nll"], 0.0)
            self.assertEqual(summary["minimum_io_2nll"], 58.0)
            self.assertEqual(summary["global_minimum_2nll"], 0.0)

            with (Path(temporary_directory) / "profile_ridges.csv").open() as stream:
                self.assertEqual(len(stream.readlines()), 5)


if __name__ == "__main__":
    unittest.main()
