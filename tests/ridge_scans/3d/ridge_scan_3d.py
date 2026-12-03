#!/usr/bin/env python3
"""Run a 3D NO/IO likelihood scan and build its interactive cabinet viewer."""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import yaml


APP_DIR = Path(__file__).resolve().parent
TWO_D_APP_DIR = APP_DIR.parent / "2d"
RUN_DATA_DIR = Path("/data/neutrino02/driley/hk_umbrella_window_allocation/ridge_scans/3d")
sys.path.insert(0, str(TWO_D_APP_DIR))
import ridge_scan as two_d  # noqa: E402


DEFAULT_POINTS = 5
DEFAULT_SIN2TH23_RANGE = (0.45, 0.65)
COLOR_SCALE_MIN = 0.1
COLOR_SCALE_QUANTILE = 0.99
VIEWER_TEMPLATE = APP_DIR / "viewer_template.html"


def _make_cube_config(
    base_config: dict[str, Any],
    ordering: str,
    output_file: Path,
    generated_tune: Path,
    points_cp: int,
    points_dm23: int,
    points_sin2th23: int,
    sin2th23_range: tuple[float, float],
) -> dict[str, Any]:
    config = two_d._make_config(
        base_config,
        ordering,
        output_file,
        generated_tune,
        points_cp,
        points_dm23,
    )
    llh_scan = config["LLHScan"]
    llh_scan["LLHParameters"].append("sin2th_23")
    llh_scan["ScanPoints"]["sin2th_23"] = points_sin2th23
    llh_scan["ScanRanges"]["sin2th_23"] = list(sin2th23_range)
    return config


def _write_config(config: dict[str, Any], path: Path) -> None:
    with path.open("w", encoding="utf-8") as stream:
        yaml.safe_dump(config, stream, sort_keys=False, allow_unicode=False)


def _grid_index(
    value: float,
    value_range: tuple[float, float],
    points: int,
    name: str,
) -> int:
    step = (value_range[1] - value_range[0]) / (points - 1)
    index = round((value - value_range[0]) / step)
    expected = value_range[0] + index * step
    if index < 0 or index >= points or not math.isclose(
        value,
        expected,
        rel_tol=1.0e-8,
        abs_tol=max(abs(step) * 1.0e-6, 1.0e-12),
    ):
        raise ValueError(f"{name} value {value} is not on the configured scan grid")
    return index


def _read_cube(
    root_path: Path,
    points_cp: int,
    points_dm23: int,
    points_sin2th23: int,
    cp_range: tuple[float, float],
    dm23_range: tuple[float, float],
    sin2th23_range: tuple[float, float],
) -> tuple[list[float], list[float], list[float], list[list[list[float]]]]:
    import ROOT

    root_file = ROOT.TFile.Open(str(root_path), "READ")
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Cannot open LLHMap output ROOT file: {root_path}")
    try:
        tree = root_file.Get("llhmap")
        if not tree:
            raise RuntimeError(f"No 'llhmap' TTree found in {root_path}")
        for branch in ("delta_cp", "delm2_23", "sin2th_23", "LogL"):
            if not tree.GetBranch(branch):
                raise RuntimeError(
                    f"Required branch {branch!r} is missing from {root_path}"
                )
        expected_entries = points_cp * points_dm23 * points_sin2th23
        if int(tree.GetEntries()) != expected_entries:
            raise RuntimeError(
                f"Expected {expected_entries} scan points in {root_path}, "
                f"found {tree.GetEntries()}"
            )

        cp_values = [
            cp_range[0] + i * (cp_range[1] - cp_range[0]) / (points_cp - 1)
            for i in range(points_cp)
        ]
        dm23_values = [
            dm23_range[0]
            + i * (dm23_range[1] - dm23_range[0]) / (points_dm23 - 1)
            for i in range(points_dm23)
        ]
        sin2th23_values = [
            sin2th23_range[0]
            + i
            * (sin2th23_range[1] - sin2th23_range[0])
            / (points_sin2th23 - 1)
            for i in range(points_sin2th23)
        ]
        cube = [
            [
                [math.nan] * points_dm23
                for _ in range(points_cp)
            ]
            for _ in range(points_sin2th23)
        ]

        for entry_index in range(expected_entries):
            tree.GetEntry(entry_index)
            cp = float(tree.delta_cp)
            dm23 = float(tree.delm2_23)
            sin2th23 = float(tree.sin2th_23)
            log_likelihood = float(tree.LogL)
            if not math.isfinite(log_likelihood):
                raise ValueError(
                    f"Non-finite LogL at {root_path}, TTree entry {entry_index}"
                )
            cp_index = _grid_index(cp, cp_range, points_cp, "delta_cp")
            dm23_index = _grid_index(
                dm23, dm23_range, points_dm23, "delm2_23"
            )
            sin2th23_index = _grid_index(
                sin2th23,
                sin2th23_range,
                points_sin2th23,
                "sin2th_23",
            )
            if not math.isnan(cube[sin2th23_index][cp_index][dm23_index]):
                raise ValueError(
                    "Duplicate scan point "
                    f"({cp}, {dm23}, {sin2th23}) in {root_path}"
                )
            cube[sin2th23_index][cp_index][dm23_index] = log_likelihood

        if any(
            math.isnan(value)
            for sin_slice in cube
            for cp_row in sin_slice
            for value in cp_row
        ):
            raise RuntimeError(f"Incomplete 3D likelihood grid in {root_path}")
        return cp_values, dm23_values, sin2th23_values, cube
    finally:
        root_file.Close()


def _profile_cube(
    dm23_values: list[float], cube: list[list[list[float]]]
) -> tuple[list[list[float]], list[list[float]]]:
    ridge_dm23: list[list[float]] = []
    ridge_log_l: list[list[float]] = []
    for sin_slice in cube:
        slice_dm23 = []
        slice_log_l = []
        for row in sin_slice:
            best_index = min(range(len(row)), key=row.__getitem__)
            slice_dm23.append(dm23_values[best_index])
            slice_log_l.append(row[best_index])
        ridge_dm23.append(slice_dm23)
        ridge_log_l.append(slice_log_l)
    return ridge_dm23, ridge_log_l


def _percentile(sorted_values: list[float], quantile: float) -> float:
    index = int(quantile * (len(sorted_values) - 1))
    return sorted_values[index]


def _write_products(
    scan_dir: Path,
    manifest: dict[str, Any],
    axes: dict[str, Any],
    cubes: dict[str, list[list[list[float]]]],
) -> tuple[Path, Path, dict[str, Any]]:
    cp_values = axes["delta_cp_rad"]
    sin2th23_values = axes["sin2th_23"]
    minima = {
        ordering: min(
            value
            for sin_slice in cube
            for cp_row in sin_slice
            for value in cp_row
        )
        for ordering, cube in cubes.items()
    }
    global_minimum = min(minima.values())

    delta_local: dict[str, list[list[list[float]]]] = {}
    delta_global: dict[str, list[list[list[float]]]] = {}
    pooled_global_delta = []
    for ordering, cube in cubes.items():
        delta_local[ordering] = [
            [
                [value - minima[ordering] for value in row]
                for row in sin_slice
            ]
            for sin_slice in cube
        ]
        delta_global[ordering] = [
            [
                [value - global_minimum for value in row]
                for row in sin_slice
            ]
            for sin_slice in cube
        ]
        pooled_global_delta.extend(
            value
            for sin_slice in delta_global[ordering]
            for row in sin_slice
            for value in row
        )
    pooled_global_delta.sort()
    color_max = max(
        COLOR_SCALE_MIN * 10.0,
        _percentile(pooled_global_delta, COLOR_SCALE_QUANTILE),
    )

    ridge_dm23: dict[str, list[list[float]]] = {}
    ridge_log_l: dict[str, list[list[float]]] = {}
    for ordering, cube in cubes.items():
        ridge_dm23[ordering], ridge_log_l[ordering] = _profile_cube(
            axes["delm2_23"][ordering], cube
        )

    truth = manifest["truth"]
    standard_flip = []
    double_flip = []
    for sin2th23 in sin2th23_values:
        standard_row = []
        double_row = []
        for cp, no_ridge in zip(cp_values, ridge_dm23["NO"][len(standard_flip)]):
            arguments = {
                "dm21": truth["delm2_12"],
                "sin2_theta12": truth["sin2th_12"],
                "sin2_theta13": truth["sin2th_13"],
                "sin2_theta23": sin2th23,
            }
            standard_row.append(
                two_d.functional_flip_dm23(no_ridge, cp, **arguments)
            )
            double_row.append(
                two_d.double_correction_flip_dm23(no_ridge, cp, **arguments)
            )
        standard_flip.append(standard_row)
        double_flip.append(double_row)

    points_csv = scan_dir / "scan_points.csv"
    with points_csv.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            [
                "ordering",
                "sin2th_23",
                "delta_cp_rad",
                "delm2_23_eV2",
                "LogL_2NLL",
                "Delta2NLL_from_ordering_min",
                "Delta2NLL_from_global_NO_IO_min",
            ]
        )
        for ordering, cube in cubes.items():
            dm23_values = axes["delm2_23"][ordering]
            for i_sin, sin2th23 in enumerate(sin2th23_values):
                for i_cp, cp in enumerate(cp_values):
                    for i_dm, dm23 in enumerate(dm23_values):
                        value = cube[i_sin][i_cp][i_dm]
                        writer.writerow(
                            [
                                ordering,
                                sin2th23,
                                cp,
                                dm23,
                                value,
                                delta_local[ordering][i_sin][i_cp][i_dm],
                                delta_global[ordering][i_sin][i_cp][i_dm],
                            ]
                        )

    profiles_csv = scan_dir / "profile_ridges.csv"
    with profiles_csv.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            [
                "sin2th_23",
                "delta_cp_rad",
                "NO_ridge_delm2_23_eV2",
                "NO_ridge_LogL_2NLL",
                "IO_ridge_delm2_23_eV2",
                "IO_ridge_LogL_2NLL",
                "functional_flip_delm2_23_eV2",
                "double_correction_flip_delm2_23_eV2",
            ]
        )
        for i_sin, sin2th23 in enumerate(sin2th23_values):
            for i_cp, cp in enumerate(cp_values):
                writer.writerow(
                    [
                        sin2th23,
                        cp,
                        ridge_dm23["NO"][i_sin][i_cp],
                        ridge_log_l["NO"][i_sin][i_cp],
                        ridge_dm23["IO"][i_sin][i_cp],
                        ridge_log_l["IO"][i_sin][i_cp],
                        standard_flip[i_sin][i_cp],
                        double_flip[i_sin][i_cp],
                    ]
                )

    viewer_data = {
        "run_id": manifest["run_id"],
        "truth": truth,
        "axes": axes,
        "minimum_2nll": minima,
        "global_minimum_2nll": global_minimum,
        "color_scale": {
            "floor": COLOR_SCALE_MIN,
            "max": color_max,
            "quantile": COLOR_SCALE_QUANTILE,
        },
        "orderings": {
            ordering: {
                "logl": cubes[ordering],
                "ridge_delm2_23": ridge_dm23[ordering],
            }
            for ordering in ("NO", "IO")
        },
        "predicted_flip_delm2_23": {
            "functional": standard_flip,
            "double_correction": double_flip,
        },
    }
    viewer_path = scan_dir / "viewer.html"
    template = VIEWER_TEMPLATE.read_text(encoding="utf-8")
    safe_json = json.dumps(viewer_data, separators=(",", ":"), ensure_ascii=True)
    safe_json = safe_json.replace("<", "\\u003c").replace(">", "\\u003e")
    viewer_path.write_text(
        template.replace("__CUBE_DATA_JSON__", safe_json),
        encoding="utf-8",
    )

    summary = {
        "run_id": manifest["run_id"],
        "grid": manifest["grid"],
        "ranges": manifest["ranges"],
        "minimum_no_2nll": minima["NO"],
        "minimum_io_2nll": minima["IO"],
        "global_minimum_2nll": global_minimum,
        "io_minus_no_minimum_2nll": minima["IO"] - minima["NO"],
        "global_color_scale": {
            "transform": "logarithmic",
            "minimum": COLOR_SCALE_MIN,
            "maximum": color_max,
            "quantile_cap": COLOR_SCALE_QUANTILE,
        },
        "files": {
            "scan_points": str(points_csv),
            "profile_ridges": str(profiles_csv),
            "interactive_viewer": str(viewer_path),
        },
    }
    summary_path = scan_dir / "summary.json"
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return viewer_path, summary_path, summary


def _parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-id", help="Unique output name; defaults to UTC timestamp")
    parser.add_argument(
        "--points",
        type=int,
        default=DEFAULT_POINTS,
        help="Fallback number of grid points for each axis (default: 5)",
    )
    parser.add_argument("--points-dcp", type=int, help="Grid points along delta_cp")
    parser.add_argument("--points-dm23", type=int, help="Grid points along delm2_23")
    parser.add_argument(
        "--points-sin2th23",
        type=int,
        help="Grid points along sin2th_23",
    )
    parser.add_argument(
        "--sin2th23-range",
        type=float,
        nargs=2,
        default=DEFAULT_SIN2TH23_RANGE,
        metavar=("LOW", "HIGH"),
    )
    parser.add_argument(
        "--asimov-delta-cp",
        type=float,
        help="Override only delta_cp in the NO Asimov truth",
    )
    parser.add_argument(
        "--generated-tune-file",
        type=Path,
        default=two_d.DEFAULT_GENERATED_TUNE,
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Write both 3D scan configs without launching LLHMap",
    )
    parser.add_argument(
        "--plot-only",
        type=Path,
        metavar="SCAN_DIR",
        help="Recreate CSV summaries and the interactive viewer from existing ROOT cubes",
    )
    args = parser.parse_args()
    args.points_cp = args.points_dcp if args.points_dcp is not None else args.points
    args.points_dm23 = (
        args.points_dm23 if args.points_dm23 is not None else args.points
    )
    args.points_sin2th23 = (
        args.points_sin2th23
        if args.points_sin2th23 is not None
        else args.points
    )
    if min(args.points_cp, args.points_dm23, args.points_sin2th23) < 2:
        parser.error("Each scan dimension needs at least two points")
    low, high = args.sin2th23_range
    if not (math.isfinite(low) and math.isfinite(high) and 0.0 <= low < high <= 1.0):
        parser.error("--sin2th23-range must satisfy 0 <= LOW < HIGH <= 1")
    if args.asimov_delta_cp is not None and (
        not math.isfinite(args.asimov_delta_cp)
        or not two_d.CP_RANGE[0] <= args.asimov_delta_cp <= two_d.CP_RANGE[1]
    ):
        parser.error("--asimov-delta-cp must be finite and within [-pi, pi]")
    if args.plot_only and (args.run_id or args.asimov_delta_cp is not None):
        parser.error("--plot-only cannot be combined with --run-id or Asimov overrides")
    return args


def main() -> int:
    args = _parse_args()
    if args.plot_only:
        scan_dir = args.plot_only.resolve()
        manifest_path = scan_dir / "manifest.json"
        if not manifest_path.is_file():
            raise FileNotFoundError(f"Scan manifest is missing: {manifest_path}")
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    else:
        base_config, truth = two_d._load_inputs(args.generated_tune_file.resolve())
        if args.asimov_delta_cp is not None:
            two_d._set_asimov_delta_cp(base_config, truth, args.asimov_delta_cp)
        run_id = args.run_id or datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
        scan_dir = RUN_DATA_DIR / "scan_data" / run_id
        scan_dir.mkdir(parents=True, exist_ok=False)
        if args.asimov_delta_cp is not None:
            two_d._write_asimov_covariance_override(
                base_config, scan_dir, args.asimov_delta_cp
            )
        manifest = {
            "run_id": run_id,
            "truth": truth,
            "grid": {
                "delta_cp": args.points_cp,
                "delm2_23": args.points_dm23,
                "sin2th_23": args.points_sin2th23,
            },
            "ranges": {
                "delta_cp": list(two_d.CP_RANGE),
                "delm2_23": {
                    ordering: list(dm23_range)
                    for ordering, dm23_range in two_d.M23_RANGES.items()
                },
                "sin2th_23": list(args.sin2th23_range),
            },
            "root_files": {
                ordering: str((scan_dir / f"{ordering}.root").resolve())
                for ordering in ("NO", "IO")
            },
        }
        (scan_dir / "manifest.json").write_text(
            json.dumps(manifest, indent=2) + "\n",
            encoding="utf-8",
        )
        config_paths = {}
        for ordering in ("NO", "IO"):
            config = _make_cube_config(
                base_config,
                ordering,
                scan_dir / f"{ordering}.root",
                args.generated_tune_file.resolve(),
                args.points_cp,
                args.points_dm23,
                args.points_sin2th23,
                tuple(args.sin2th23_range),
            )
            config_path = scan_dir / f"{ordering}.yaml"
            _write_config(config, config_path)
            config_paths[ordering] = config_path
        if args.dry_run:
            for ordering, config_path in config_paths.items():
                print(f"{two_d.LLHMAP} {config_path}")
            print(f"3D configs and manifest: {scan_dir}")
            return 0

        log_dir = RUN_DATA_DIR / "log"
        log_dir.mkdir(parents=True, exist_ok=True)
        expected_points = (
            args.points_cp * args.points_dm23 * args.points_sin2th23
        )
        for ordering, config_path in config_paths.items():
            two_d._run_llhmap(
                config_path,
                scan_dir / f"{ordering}.root",
                log_dir / f"{run_id}_{ordering}.log",
                ordering,
                expected_points=expected_points,
            )

    points_cp = int(manifest["grid"]["delta_cp"])
    points_dm23 = int(manifest["grid"]["delm2_23"])
    points_sin2th23 = int(manifest["grid"]["sin2th_23"])
    axes = {
        "delta_cp_rad": [
            two_d.CP_RANGE[0]
            + i * (two_d.CP_RANGE[1] - two_d.CP_RANGE[0]) / (points_cp - 1)
            for i in range(points_cp)
        ],
        "delm2_23": {
            ordering: [
                manifest["ranges"]["delm2_23"][ordering][0]
                + i
                * (
                    manifest["ranges"]["delm2_23"][ordering][1]
                    - manifest["ranges"]["delm2_23"][ordering][0]
                )
                / (points_dm23 - 1)
                for i in range(points_dm23)
            ]
            for ordering in ("NO", "IO")
        },
        "sin2th_23": [
            manifest["ranges"]["sin2th_23"][0]
            + i
            * (
                manifest["ranges"]["sin2th_23"][1]
                - manifest["ranges"]["sin2th_23"][0]
            )
            / (points_sin2th23 - 1)
            for i in range(points_sin2th23)
        ],
    }
    cubes = {}
    for ordering in ("NO", "IO"):
        _, _, _, cubes[ordering] = _read_cube(
            scan_dir / f"{ordering}.root",
            points_cp,
            points_dm23,
            points_sin2th23,
            tuple(manifest["ranges"]["delta_cp"]),
            tuple(manifest["ranges"]["delm2_23"][ordering]),
            tuple(manifest["ranges"]["sin2th_23"]),
        )
    viewer_path, summary_path, summary = _write_products(
        scan_dir, manifest, axes, cubes
    )
    print(f"NO minimum 2NLL: {summary['minimum_no_2nll']:.8g}")
    print(f"IO minimum 2NLL: {summary['minimum_io_2nll']:.8g}")
    print(f"IO - NO minimum 2NLL: {summary['io_minus_no_minimum_2nll']:.8g}")
    print(f"Interactive cabinet viewer: {viewer_path}")
    print(f"Summary: {summary_path}")
    print(f"Scan data: {scan_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
