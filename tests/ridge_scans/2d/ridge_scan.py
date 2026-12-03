#!/usr/bin/env python3
"""Run and plot a stats-only NO/IO oscillation likelihood comparison."""

from __future__ import annotations

import argparse
import bisect
import csv
import json
import math
import os
import subprocess
import sys
import time
from array import array
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import yaml


APP_DIR = Path(__file__).resolve().parent
WORKSPACE_DIR = APP_DIR.parents[2]
RUN_DATA_DIR = Path("/data/neutrino02/driley/hk_umbrella_window_allocation/ridge_scans/2d")
HK_DIR = WORKSPACE_DIR / "mach3-hk"
BASE_CONFIG = HK_DIR / "Configs/HK_T2KOA2023/HK10year_HKSyst_10year_postBANFF_Generated_binned_xsecllhtune_umbrella_flip.yaml"
OSC_COVARIANCE = HK_DIR / "Configs/CovObjs/OscCov_HK_SPAsimov_v1.yaml"
DEFAULT_GENERATED_TUNE = Path(
    "/data/neutrino02/MaCh3_inputs/HK_inputs/"
    "xsec_2021a_flux_21bv2_Run11_v23_AlphaQ3.root"
)
LLHMAP = HK_DIR / "build/bin/LLHMap"

CP_RANGE = (-math.pi, math.pi)
M23_RANGES = {
    "NO": (2.35e-3, 2.65e-3),
    "IO": (-2.7e-3, -2.4e-3),
}
COLOR_SCALE_MIN = 0.1
COLOR_SCALE_QUANTILE = 0.99
OSC_PARAMETER_NAMES = (
    "sin2th_12",
    "sin2th_23",
    "sin2th_13",
    "delm2_12",
    "delm2_23",
    "delta_cp",
    "baseline",
    "density",
)
FUNCTIONAL_FLIP_FORMULA = (
    "-x - 2 * [0] * ([1] + cos([2]) * sqrt([3]) * "
    "tan(asin(sqrt([4]))) * sin(2 * asin(sqrt([1]))))"
)
SINGLE_CORRECTION_FLIP_FORMULA = (
    "-x - [0] * ([1] + cos([2]) * sqrt([3]) * "
    "tan(asin(sqrt([4]))) * sin(2 * asin(sqrt([1]))))"
)
PLAIN_SIGN_FLIP_FORMULA = "-x"
DELTA_CP_IGNORED_FLIP_FORMULA = "-x - [0] * [1]"
PREDICTED_RIDGE_FORMULAS = {
    "functional_flip": FUNCTIONAL_FLIP_FORMULA,
    "single_correction": SINGLE_CORRECTION_FLIP_FORMULA,
    "plain_sign_flip": PLAIN_SIGN_FLIP_FORMULA,
    "delta_cp_ignored": DELTA_CP_IGNORED_FLIP_FORMULA,
}


def _read_yaml(path: Path) -> dict[str, Any]:
    with path.open(encoding="utf-8") as stream:
        contents = yaml.safe_load(stream)
    if not isinstance(contents, dict):
        raise ValueError(f"Expected a YAML mapping in {path}")
    return contents


def _functional_flip_formula(covariance_path: Path) -> str | None:
    covariance = _read_yaml(covariance_path)
    for entry in covariance.get("Systematics", []):
        systematic = entry.get("Systematic", entry)
        names = systematic.get("Names", {})
        if names.get("ParameterName") != "delm2_23":
            continue
        proposal = systematic.get("SpecialProposal", {})
        functional_flip = proposal.get("FunctionalFlip", {})
        formula = functional_flip.get("Formula")
        if formula is not None:
            return " ".join(str(formula).split())
    return None


def _flip_correction_terms(
    delta_cp: float,
    *,
    dm21: float,
    sin2_theta12: float,
    sin2_theta13: float,
    sin2_theta23: float,
) -> tuple[float, float]:
    theta12 = math.asin(math.sqrt(sin2_theta12))
    theta23 = math.asin(math.sqrt(sin2_theta23))
    cp_term = (
        math.cos(delta_cp)
        * math.sqrt(sin2_theta13)
        * math.tan(theta23)
        * math.sin(2.0 * theta12)
    )
    return (
        dm21 * (sin2_theta12 + cp_term),
        dm21 * sin2_theta12,
    )


def functional_flip_dm23(
    dm23: float,
    delta_cp: float,
    *,
    dm21: float,
    sin2_theta12: float,
    sin2_theta13: float,
    sin2_theta23: float,
) -> float:
    correction, _ = _flip_correction_terms(
        delta_cp,
        dm21=dm21,
        sin2_theta12=sin2_theta12,
        sin2_theta13=sin2_theta13,
        sin2_theta23=sin2_theta23,
    )
    return -dm23 - 2.0 * correction


def single_correction_flip_dm23(
    dm23: float,
    delta_cp: float,
    *,
    dm21: float,
    sin2_theta12: float,
    sin2_theta13: float,
    sin2_theta23: float,
) -> float:
    correction, _ = _flip_correction_terms(
        delta_cp,
        dm21=dm21,
        sin2_theta12=sin2_theta12,
        sin2_theta13=sin2_theta13,
        sin2_theta23=sin2_theta23,
    )
    return -dm23 - correction


def plain_sign_flip_dm23(dm23: float) -> float:
    return -dm23


def delta_cp_ignored_flip_dm23(
    dm23: float,
    delta_cp: float,
    *,
    dm21: float,
    sin2_theta12: float,
    sin2_theta13: float,
    sin2_theta23: float,
) -> float:
    _, solar_correction = _flip_correction_terms(
        delta_cp,
        dm21=dm21,
        sin2_theta12=sin2_theta12,
        sin2_theta13=sin2_theta13,
        sin2_theta23=sin2_theta23,
    )
    return -dm23 - solar_correction


def _load_inputs(generated_tune: Path) -> tuple[dict[str, Any], dict[str, float]]:
    config = _read_yaml(BASE_CONFIG)
    general = config["General"]
    values = general["OscillationParameters"]
    if len(values) != len(OSC_PARAMETER_NAMES):
        raise ValueError(
            f"Expected {len(OSC_PARAMETER_NAMES)} oscillation values in "
            f"{BASE_CONFIG}, found {len(values)}"
        )
    truth = {
        name: float(value) for name, value in zip(OSC_PARAMETER_NAMES, values)
    }
    if truth["delm2_23"] <= 0.0:
        raise ValueError(
            "The base config must generate normal-ordering Asimov data "
            "(delm2_23 > 0)."
        )

    covariance_paths = [
        HK_DIR / path
        for path in general["Systematics"]["XsecCovFile"]
    ]
    active_formulas = []
    for path in covariance_paths:
        formula = _functional_flip_formula(path)
        if formula is not None:
            active_formulas.append(formula)
    oscillation_formula = _functional_flip_formula(OSC_COVARIANCE)
    expected_formula = " ".join(FUNCTIONAL_FLIP_FORMULA.split())
    if oscillation_formula != expected_formula:
        raise ValueError(
            f"The oscillation covariance formula is not implemented by this "
            f"plotter: {oscillation_formula!r}"
        )
    if not active_formulas or any(
        formula != oscillation_formula for formula in active_formulas
    ):
        raise ValueError(
            "The active HK config and OscCov_HK_SPAsimov_v1.yaml do not "
            "contain the same delm2_23 functional-flip formula."
        )

    required_paths = [
        BASE_CONFIG,
        OSC_COVARIANCE,
        LLHMAP,
        generated_tune,
        HK_DIR / general["SKSamples"][0],
        HK_DIR / general["Systematics"]["FDCovFile"],
    ]
    for path in required_paths:
        if not path.exists():
            raise FileNotFoundError(f"Required scan input is missing: {path}")
    if not (HK_DIR / "Inputs").is_dir():
        raise FileNotFoundError(f"MaCh3 input directory is missing: {HK_DIR / 'Inputs'}")
    return config, truth


def _set_asimov_delta_cp(
    config: dict[str, Any], truth: dict[str, float], delta_cp: float
) -> None:
    parameter_index = OSC_PARAMETER_NAMES.index("delta_cp")
    config["General"]["OscillationParameters"][parameter_index] = delta_cp
    truth["delta_cp"] = delta_cp


def _write_asimov_covariance_override(
    config: dict[str, Any], scan_dir: Path, delta_cp: float
) -> None:
    systematics = config["General"]["Systematics"]
    covariance_paths = systematics["XsecCovFile"]
    if isinstance(covariance_paths, str):
        covariance_paths = [covariance_paths]

    updated_paths = []
    updated_parameters = 0
    covariance_dir = scan_dir / "covariances"
    for index, configured_path in enumerate(covariance_paths):
        source_path = Path(configured_path)
        if not source_path.is_absolute():
            source_path = HK_DIR / source_path
        covariance = _read_yaml(source_path)
        file_updated_parameters = 0
        for entry in covariance.get("Systematics", []):
            systematic = entry.get("Systematic", entry)
            if systematic.get("Names", {}).get("ParameterName") != "delta_cp":
                continue
            parameter_values = systematic.get("ParameterValues")
            if not isinstance(parameter_values, dict) or any(
                key not in parameter_values for key in ("Generated", "PreFitValue")
            ):
                raise ValueError(
                    f"Expected Generated and PreFitValue for delta_cp in "
                    f"{source_path}"
                )
            parameter_values["Generated"] = delta_cp
            parameter_values["PreFitValue"] = delta_cp
            file_updated_parameters += 1

        if not file_updated_parameters:
            updated_paths.append(str(configured_path))
            continue

        covariance_dir.mkdir(parents=True, exist_ok=True)
        override_path = covariance_dir / f"{index}_{source_path.name}"
        with override_path.open("w", encoding="utf-8") as stream:
            yaml.safe_dump(covariance, stream, sort_keys=False, allow_unicode=False)
        updated_paths.append(str(override_path.resolve()))
        updated_parameters += file_updated_parameters

    if not updated_parameters:
        raise ValueError(
            "No delta_cp parameter was found in the active XsecCovFile entries"
        )
    systematics["XsecCovFile"] = updated_paths


def _make_config(
    base_config: dict[str, Any],
    ordering: str,
    output_file: Path,
    generated_tune: Path,
    points_cp: int,
    points_dm23: int,
) -> dict[str, Any]:
    config = json.loads(json.dumps(base_config))
    general = config["General"]
    systematics = general["Systematics"]

    general["Asimov"] = True
    general["FakeData"] = False
    general["RealData"] = False
    general["StatOnly"] = True
    general["OutputFile"] = str(output_file.resolve())
    general["MCMC"]["Multicanonical"]["Enabled"] = False

    systematics["GeneratedTuneFile"] = str(generated_tune.resolve())
    systematics["XsecFix"] = ["All"]
    systematics["SKDetFix"] = ["All"]

    llh_scan = config.setdefault("LLHScan", {})
    llh_scan["LLHParameters"] = ["delta_cp", "delm2_23"]
    llh_scan["LLHScanPoints"] = max(points_cp, points_dm23)
    llh_scan["ScanPoints"] = {
        "delta_cp": points_cp,
        "delm2_23": points_dm23,
    }
    llh_scan["ScanRanges"] = {
        "delta_cp": list(CP_RANGE),
        "delm2_23": list(M23_RANGES[ordering]),
    }
    llh_scan["CheckRunTime"] = False
    return config


def _write_config(config: dict[str, Any], path: Path) -> None:
    with path.open("w", encoding="utf-8") as stream:
        yaml.safe_dump(config, stream, sort_keys=False, allow_unicode=False)


def _activity_bar(frame: int, width: int = 24, block_width: int = 5) -> str:
    travel = width - block_width
    phase = frame % (2 * travel)
    position = phase if phase <= travel else 2 * travel - phase
    return (
        " " * position
        + "=" * block_width
        + " " * (width - block_width - position)
    )


def _format_elapsed(seconds: float) -> str:
    total_seconds = int(seconds)
    hours, remainder = divmod(total_seconds, 3600)
    minutes, seconds = divmod(remainder, 60)
    if hours:
        return f"{hours}:{minutes:02d}:{seconds:02d}"
    return f"{minutes:02d}:{seconds:02d}"


def _run_llhmap(
    config_path: Path,
    output_path: Path,
    log_path: Path,
    ordering: str,
    expected_points: int,
) -> None:
    interactive = sys.stderr.isatty()
    start_time = time.monotonic()
    with log_path.open("w", encoding="utf-8") as log:
        process = subprocess.Popen(
            [str(LLHMAP), str(config_path)],
            cwd=HK_DIR,
            stdout=log,
            stderr=subprocess.STDOUT,
            text=True,
        )
        if not interactive:
            print(
                f"Running {ordering} LLHMap ({expected_points:,} points; "
                f"point-level progress is unavailable; log: {log_path})",
                file=sys.stderr,
                flush=True,
            )
        try:
            frame = 0
            while process.poll() is None:
                if interactive:
                    elapsed = _format_elapsed(time.monotonic() - start_time)
                    bar = _activity_bar(frame)
                    sys.stderr.write(
                        f"\r{ordering} [{bar}] {expected_points:,} pts | "
                        f"{elapsed} elapsed"
                    )
                    sys.stderr.flush()
                time.sleep(0.25)
                frame += 1
            return_code = process.wait()
        except KeyboardInterrupt:
            process.terminate()
            process.wait()
            if interactive:
                sys.stderr.write("\n")
                sys.stderr.flush()
            raise

    elapsed = _format_elapsed(time.monotonic() - start_time)
    if interactive:
        if return_code == 0:
            sys.stderr.write(
                f"\r\033[K{ordering} [{'=' * 24}] LLHMap finished | {elapsed}\n"
            )
        else:
            sys.stderr.write("\r\033[K\n")
        sys.stderr.flush()
    else:
        print(
            f"{ordering}: LLHMap finished in {elapsed}"
            if return_code == 0
            else f"{ordering}: LLHMap failed with exit code {return_code}",
            file=sys.stderr,
            flush=True,
        )

    if return_code != 0:
        tail = "\n".join(
            log_path.read_text(encoding="utf-8", errors="replace").splitlines()[-40:]
        )
        raise RuntimeError(
            f"LLHMap failed with exit code {return_code}; "
            f"see {log_path}\n{tail}"
        )
    if not output_path.is_file() or output_path.stat().st_size == 0:
        raise RuntimeError(
            f"LLHMap returned success but did not create its output: {output_path}. "
            f"See {log_path}"
        )


def _grid_index(value: float, limits: tuple[float, float], count: int, name: str) -> int:
    lower, upper = limits
    position = (value - lower) * (count - 1) / (upper - lower)
    index = round(position)
    if index < 0 or index >= count:
        raise ValueError(f"{name} value {value} is outside scan range {limits}")
    expected = lower + index * (upper - lower) / (count - 1)
    if not math.isclose(value, expected, rel_tol=0.0, abs_tol=1e-9):
        raise ValueError(
            f"{name} value {value} does not match an expected scan-grid point "
            f"({expected})"
        )
    return index


def _read_surface(
    root_path: Path,
    cp_range: tuple[float, float],
    dm23_range: tuple[float, float],
    points_cp: int,
    points_dm23: int,
) -> tuple[list[float], list[float], list[list[float]]]:
    import ROOT

    root_file = ROOT.TFile.Open(str(root_path), "READ")
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Cannot open LLHMap output ROOT file: {root_path}")
    try:
        tree = root_file.Get("llhmap")
        if not tree:
            raise RuntimeError(f"No 'llhmap' TTree found in {root_path}")
        for branch in ("delta_cp", "delm2_23", "LogL"):
            if not tree.GetBranch(branch):
                raise RuntimeError(
                    f"Required branch {branch!r} is missing from {root_path}"
                )
        expected_entries = points_cp * points_dm23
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
        surface = [[math.nan] * points_dm23 for _ in range(points_cp)]
        for entry_index in range(expected_entries):
            tree.GetEntry(entry_index)
            cp = float(tree.delta_cp)
            dm23 = float(tree.delm2_23)
            log_likelihood = float(tree.LogL)
            if not math.isfinite(log_likelihood):
                raise ValueError(
                    f"Non-finite LogL at {root_path}, TTree entry {entry_index}"
                )
            cp_index = _grid_index(cp, cp_range, points_cp, "delta_cp")
            dm23_index = _grid_index(dm23, dm23_range, points_dm23, "delm2_23")
            if not math.isnan(surface[cp_index][dm23_index]):
                raise ValueError(
                    f"Duplicate scan point ({cp}, {dm23}) in {root_path}"
                )
            surface[cp_index][dm23_index] = log_likelihood
        if any(math.isnan(value) for row in surface for value in row):
            raise RuntimeError(f"Incomplete likelihood grid in {root_path}")
        return cp_values, dm23_values, surface
    finally:
        root_file.Close()


def _profile(
    dm23_values: list[float], surface: list[list[float]]
) -> tuple[list[float], list[float]]:
    ridge_dm23: list[float] = []
    ridge_log_l: list[float] = []
    for row in surface:
        best_index = min(range(len(row)), key=row.__getitem__)
        ridge_dm23.append(dm23_values[best_index])
        ridge_log_l.append(row[best_index])
    return ridge_dm23, ridge_log_l


def _global_delta_surfaces(
    surface_no: list[list[float]], surface_io: list[list[float]]
) -> tuple[float, list[list[float]], list[list[float]]]:
    global_minimum = min(
        min(min(row) for row in surface_no),
        min(min(row) for row in surface_io),
    )
    delta_no = [
        [value - global_minimum for value in row] for row in surface_no
    ]
    delta_io = [
        [value - global_minimum for value in row] for row in surface_io
    ]
    return global_minimum, delta_no, delta_io


def _mr2t2_acceptance_probability(
    current_2nll: float, proposed_2nll: float
) -> float:
    delta_2nll = proposed_2nll - current_2nll
    if delta_2nll <= 0.0:
        return 1.0
    return math.exp(-0.5 * delta_2nll)


def _interpolate(x_values: list[float], y_values: list[float], x: float) -> float:
    if x < x_values[0] or x > x_values[-1]:
        raise ValueError(
            f"Functional-flip value {x} is outside the IO scan range "
            f"[{x_values[0]}, {x_values[-1]}]"
        )
    right = bisect.bisect_right(x_values, x)
    if right == 0:
        return y_values[0]
    if right == len(x_values):
        return y_values[-1]
    left = right - 1
    fraction = (x - x_values[left]) / (x_values[right] - x_values[left])
    return y_values[left] + fraction * (y_values[right] - y_values[left])


def _write_csvs(
    scan_dir: Path,
    cp_values: list[float],
    dm23_no: list[float],
    surface_no: list[list[float]],
    dm23_io: list[float],
    surface_io: list[list[float]],
    ridge_no: list[float],
    log_l_no: list[float],
    ridge_io: list[float],
    log_l_io: list[float],
    flipped_ridge: list[float],
    single_correction_ridge: list[float],
    plain_sign_flip_ridge: list[float],
    delta_cp_ignored_ridge: list[float],
    log_l_io_at_flip: list[float],
    log_l_io_at_single_correction: list[float],
    standard_flip_acceptance: list[float],
    single_correction_acceptance: list[float],
    minimum_no: float,
    minimum_io: float,
    global_minimum: float,
) -> list[float]:
    gaps = [
        flipped - profile
        for flipped, profile in zip(log_l_io_at_flip, log_l_io)
    ]
    scan_csv = scan_dir / "scan_points.csv"
    with scan_csv.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            [
                "ordering",
                "delta_cp_rad",
                "delm2_23_eV2",
                "LogL_2NLL",
                "Delta2NLL_from_ordering_min",
                "Delta2NLL_from_global_NO_IO_min",
            ]
        )
        for ordering, dm23_values, surface, ordering_minimum in (
            ("NO", dm23_no, surface_no, minimum_no),
            ("IO", dm23_io, surface_io, minimum_io),
        ):
            for i_cp, cp in enumerate(cp_values):
                for i_dm, dm23 in enumerate(dm23_values):
                    value = surface[i_cp][i_dm]
                    writer.writerow(
                        [
                            ordering,
                            cp,
                            dm23,
                            value,
                            value - ordering_minimum,
                            value - global_minimum,
                        ]
                    )

    ridge_csv = scan_dir / "profile_ridges.csv"
    with ridge_csv.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            [
                "delta_cp_rad",
                "NO_ridge_delm2_23_eV2",
                "NO_ridge_LogL_2NLL",
                "functional_flip_delm2_23_eV2",
                "single_correction_flip_delm2_23_eV2",
                "plain_sign_flip_delm2_23_eV2",
                "delta_cp_ignored_flip_delm2_23_eV2",
                "IO_ridge_delm2_23_eV2",
                "IO_ridge_LogL_2NLL",
                "IO_LogL_at_flip_2NLL",
                "flip_minus_IO_profile_Delta2NLL",
                "IO_LogL_at_single_correction_2NLL",
                "standard_flip_delta2NLL_from_NO_ridge",
                "single_correction_delta2NLL_from_NO_ridge",
                "standard_flip_MR2T2_acceptance_probability",
                "single_correction_MR2T2_acceptance_probability",
            ]
        )
        for values in zip(
            cp_values,
            ridge_no,
            log_l_no,
            flipped_ridge,
            single_correction_ridge,
            plain_sign_flip_ridge,
            delta_cp_ignored_ridge,
            ridge_io,
            log_l_io,
            log_l_io_at_flip,
            gaps,
            log_l_io_at_single_correction,
            standard_flip_acceptance,
            single_correction_acceptance,
        ):
            (
                cp,
                no_ridge,
                no_ridge_log_l,
                standard_flip,
                single_flip,
                plain_flip,
                cp_ignored_flip,
                io_ridge,
                io_ridge_log_l,
                standard_flip_log_l,
                flip_penalty,
                single_flip_log_l,
                standard_acceptance,
                single_acceptance,
            ) = values
            standard_flip_delta = standard_flip_log_l - no_ridge_log_l
            single_flip_delta = single_flip_log_l - no_ridge_log_l
            writer.writerow(
                [
                    cp,
                    no_ridge,
                    no_ridge_log_l,
                    standard_flip,
                    single_flip,
                    plain_flip,
                    cp_ignored_flip,
                    io_ridge,
                    io_ridge_log_l,
                    standard_flip_log_l,
                    flip_penalty,
                    single_flip_log_l,
                    standard_flip_delta,
                    single_flip_delta,
                    standard_acceptance,
                    single_acceptance,
                ]
            )
    return gaps


def _histogram_edges(values: list[float]) -> array:
    step = (values[-1] - values[0]) / (len(values) - 1)
    edges = [values[0] - step / 2.0]
    edges.extend((left + right) / 2.0 for left, right in zip(values, values[1:]))
    edges.append(values[-1] + step / 2.0)
    return array("d", edges)


def _graph(ROOT: Any, x_values: list[float], y_values: list[float]) -> Any:
    x_array = array("d", x_values)
    y_array = array("d", y_values)
    return ROOT.TGraph(len(x_values), x_array, y_array)


def _plot(
    scan_dir: Path,
    run_id: str,
    cp_values: list[float],
    dm23_no: list[float],
    delta_no: list[list[float]],
    ridge_no: list[float],
    dm23_io: list[float],
    delta_io: list[list[float]],
    ridge_io: list[float],
    flipped_ridge: list[float],
    single_correction_ridge: list[float],
    plain_sign_flip_ridge: list[float],
    delta_cp_ignored_ridge: list[float],
    plot_dir: Path,
    *,
    filename_suffix: str = "",
    reference_label_no: str = "NO minimum",
    reference_label_io: str = "IO minimum",
) -> tuple[Path, Path, float, float]:
    import ROOT

    ROOT.gROOT.SetBatch(True)
    ROOT.gStyle.SetOptStat(0)
    ROOT.gStyle.SetPalette(ROOT.kBird)
    ROOT.gStyle.SetNumberContours(80)

    all_delta = sorted(
        [value for row in delta_no for value in row]
        + [value for row in delta_io for value in row]
    )
    color_max = max(
        COLOR_SCALE_MIN * 10.0,
        all_delta[int(COLOR_SCALE_QUANTILE * (len(all_delta) - 1))],
    )
    saturated_fraction = sum(value > color_max for value in all_delta) / len(all_delta)
    plot_tag = filename_suffix.lstrip("_") or "ordering_minimum"
    h_no = ROOT.TH2D(
        f"no_likelihood_{plot_tag}",
        "NO scan (NO-Asimov data; HK 10-year)",
        len(cp_values),
        _histogram_edges(cp_values),
        len(dm23_no),
        _histogram_edges([value * 1.0e3 for value in dm23_no]),
    )
    h_io = ROOT.TH2D(
        f"io_likelihood_{plot_tag}",
        "IO scan (same NO-Asimov data)",
        len(cp_values),
        _histogram_edges(cp_values),
        len(dm23_io),
        _histogram_edges([value * 1.0e3 for value in dm23_io]),
    )
    h_no.SetTitle(
        f"NO (HK 10-year OA2023): #Delta(-2 ln L) from {reference_label_no} "
        f"(log colour scale {COLOR_SCALE_MIN:g} to {color_max:.4g})"
    )
    h_io.SetTitle(
        f"IO (same NO Asimov): #Delta(-2 ln L) from {reference_label_io} "
        f"(log colour scale {COLOR_SCALE_MIN:g} to {color_max:.4g})"
    )
    for i_cp in range(len(cp_values)):
        for i_dm in range(len(dm23_no)):
            h_no.SetBinContent(
                i_cp + 1,
                i_dm + 1,
                max(COLOR_SCALE_MIN, delta_no[i_cp][i_dm]),
            )
        for i_dm in range(len(dm23_io)):
            h_io.SetBinContent(
                i_cp + 1,
                i_dm + 1,
                max(COLOR_SCALE_MIN, delta_io[i_cp][i_dm]),
            )
    for hist in (h_no, h_io):
        hist.SetMinimum(COLOR_SCALE_MIN)
        hist.SetMaximum(color_max)
        hist.GetXaxis().SetTitle("#delta_{CP} [rad]")
        hist.GetYaxis().SetTitle("#Delta m^{2}_{23} [10^{-3} eV^{2}]")
        hist.GetZaxis().SetTitle("")
        hist.GetXaxis().SetRangeUser(CP_RANGE[0], CP_RANGE[1])
        hist.GetXaxis().SetNdivisions(506)
        hist.GetYaxis().SetNdivisions(506)
        hist.GetZaxis().SetTitleOffset(1.25)
        hist.GetXaxis().SetTitleOffset(1.15)
        hist.GetYaxis().SetTitleOffset(1.25)

    cp_array = list(cp_values)
    g_no = _graph(
        ROOT,
        cp_array,
        [value * 1.0e3 for value in ridge_no],
    )
    g_io = _graph(
        ROOT,
        cp_array,
        [value * 1.0e3 for value in ridge_io],
    )
    g_flip = _graph(
        ROOT,
        cp_array,
        [value * 1.0e3 for value in flipped_ridge],
    )
    g_flip_single = _graph(
        ROOT,
        cp_array,
        [value * 1.0e3 for value in single_correction_ridge],
    )
    g_plain_flip = _graph(
        ROOT,
        cp_array,
        [value * 1.0e3 for value in plain_sign_flip_ridge],
    )
    g_delta_cp_ignored = _graph(
        ROOT,
        cp_array,
        [value * 1.0e3 for value in delta_cp_ignored_ridge],
    )
    g_no.SetLineColor(ROOT.kBlack)
    g_no.SetLineWidth(3)
    g_no.SetMarkerColor(ROOT.kBlack)
    g_no.SetMarkerStyle(20)
    g_no.SetMarkerSize(0.45)
    g_io.SetLineColor(ROOT.kBlack)
    g_io.SetLineStyle(2)
    g_io.SetLineWidth(3)
    g_io.SetMarkerColor(ROOT.kBlack)
    g_io.SetMarkerStyle(24)
    g_io.SetMarkerSize(0.45)
    g_flip.SetLineColor(ROOT.kOrange + 7)
    g_flip.SetLineWidth(3)
    g_flip.SetMarkerColor(ROOT.kOrange + 7)
    g_flip.SetMarkerStyle(21)
    g_flip.SetMarkerSize(0.45)
    g_flip_single.SetLineColor(ROOT.kMagenta + 2)
    g_flip_single.SetLineStyle(2)
    g_flip_single.SetLineWidth(3)
    g_plain_flip.SetLineColor(ROOT.kAzure + 2)
    g_plain_flip.SetLineStyle(7)
    g_plain_flip.SetLineWidth(3)
    g_delta_cp_ignored.SetLineColor(ROOT.kGreen + 2)
    g_delta_cp_ignored.SetLineStyle(3)
    g_delta_cp_ignored.SetLineWidth(3)

    canvas = ROOT.TCanvas(f"mass_ordering_ridges_{plot_tag}", "", 1900, 950)
    canvas.Divide(2, 1, 0.01, 0.01)
    pad_no = canvas.cd(1)
    pad_no.SetLeftMargin(0.17)
    pad_no.SetRightMargin(0.19)
    pad_no.SetBottomMargin(0.16)
    pad_no.SetLogz()
    h_no.Draw("COLZ")
    g_no.Draw("LP SAME")
    legend_no = ROOT.TLegend(0.15, 0.83, 0.49, 0.93)
    legend_no.SetBorderSize(0)
    legend_no.SetFillStyle(0)
    legend_no.AddEntry(g_no, "Profiled NO ridge", "lp")
    legend_no.Draw()

    pad_io = canvas.cd(2)
    pad_io.SetLeftMargin(0.17)
    pad_io.SetRightMargin(0.19)
    pad_io.SetBottomMargin(0.16)
    pad_io.SetLogz()
    h_io.Draw("COLZ")
    g_io.Draw("LP SAME")
    g_flip.Draw("LP SAME")
    g_flip_single.Draw("L SAME")
    g_plain_flip.Draw("L SAME")
    g_delta_cp_ignored.Draw("L SAME")
    legend_io = ROOT.TLegend(0.15, 0.72, 0.62, 0.94)
    legend_io.SetBorderSize(0)
    legend_io.SetFillStyle(0)
    legend_io.SetTextSize(0.025)
    legend_io.AddEntry(g_flip, "NO ridge: standard functional flip", "lp")
    legend_io.AddEntry(g_flip_single, "NO ridge: legacy single correction", "l")
    legend_io.AddEntry(g_plain_flip, "NO ridge: sign inversion only", "l")
    legend_io.AddEntry(g_delta_cp_ignored, "NO ridge: #delta_{CP} term omitted", "l")
    legend_io.AddEntry(g_io, "Profiled IO ridge", "lp")
    legend_io.Draw()

    plot_dir.mkdir(parents=True, exist_ok=True)
    pdf_path = plot_dir / f"mass_ordering_ridge_{run_id}{filename_suffix}.pdf"
    png_path = plot_dir / f"mass_ordering_ridge_{run_id}{filename_suffix}.png"
    canvas.SaveAs(str(pdf_path))
    canvas.SaveAs(str(png_path))
    if not pdf_path.is_file() or pdf_path.stat().st_size == 0:
        raise RuntimeError(f"ROOT did not produce the expected plot: {pdf_path}")
    if not png_path.is_file() or png_path.stat().st_size == 0:
        raise RuntimeError(f"ROOT did not produce the expected plot: {png_path}")
    return pdf_path, png_path, color_max, saturated_fraction


def _plot_mr2t2_acceptance(
    run_id: str,
    cp_values: list[float],
    standard_flip_acceptance: list[float],
    single_correction_acceptance: list[float],
    plot_dir: Path,
) -> tuple[Path, Path]:
    import ROOT

    ROOT.gROOT.SetBatch(True)
    ROOT.gStyle.SetOptStat(0)
    positive_probabilities = [
        value
        for value in standard_flip_acceptance + single_correction_acceptance
        if value > 0.0 and math.isfinite(value)
    ]
    if not positive_probabilities:
        raise ValueError("No positive MR2T2 flip-acceptance probabilities to plot")

    probability_min = max(min(positive_probabilities) * 0.1, 1.0e-300)
    probability_max = min(max(positive_probabilities) * 10.0, 1.05)
    if probability_max <= probability_min:
        probability_max = min(probability_min * 10.0, 1.05)

    graph_standard = _graph(ROOT, cp_values, standard_flip_acceptance)
    graph_single = _graph(ROOT, cp_values, single_correction_acceptance)
    graph_standard.SetLineColor(ROOT.kOrange + 7)
    graph_standard.SetLineWidth(3)
    graph_standard.SetMarkerColor(ROOT.kOrange + 7)
    graph_standard.SetMarkerStyle(20)
    graph_standard.SetMarkerSize(0.55)
    graph_standard.SetTitle(
        "MR2T2 conditional ordering-flip acceptance;"
        "#delta_{CP} [rad];P(accept | flip proposed)"
    )
    graph_standard.SetMinimum(probability_min)
    graph_standard.SetMaximum(probability_max)
    graph_standard.GetXaxis().SetLimits(CP_RANGE[0], CP_RANGE[1])
    graph_standard.GetXaxis().SetNdivisions(506)
    graph_standard.GetYaxis().SetTitleOffset(1.35)

    graph_single.SetLineColor(ROOT.kMagenta + 2)
    graph_single.SetLineStyle(2)
    graph_single.SetLineWidth(3)
    graph_single.SetMarkerColor(ROOT.kMagenta + 2)
    graph_single.SetMarkerStyle(24)
    graph_single.SetMarkerSize(0.55)

    canvas = ROOT.TCanvas(f"mr2t2_flip_acceptance_{run_id}", "", 1400, 950)
    canvas.SetLeftMargin(0.14)
    canvas.SetRightMargin(0.06)
    canvas.SetBottomMargin(0.14)
    canvas.SetTopMargin(0.10)
    canvas.SetLogy()
    canvas.SetGrid(1, 0)
    graph_standard.Draw("ALP")
    graph_single.Draw("LP SAME")

    legend = ROOT.TLegend(0.52, 0.82, 0.92, 0.92)
    legend.SetBorderSize(0)
    legend.SetFillStyle(0)
    legend.AddEntry(graph_standard, "Current functional correction x2", "lp")
    legend.AddEntry(graph_single, "Legacy single correction x1", "lp")
    legend.Draw()

    plot_dir.mkdir(parents=True, exist_ok=True)
    pdf_path = plot_dir / f"mass_ordering_flip_acceptance_{run_id}.pdf"
    png_path = plot_dir / f"mass_ordering_flip_acceptance_{run_id}.png"
    canvas.SaveAs(str(pdf_path))
    canvas.SaveAs(str(png_path))
    if not pdf_path.is_file() or pdf_path.stat().st_size == 0:
        raise RuntimeError(f"ROOT did not produce the expected plot: {pdf_path}")
    if not png_path.is_file() or png_path.stat().st_size == 0:
        raise RuntimeError(f"ROOT did not produce the expected plot: {png_path}")
    return pdf_path, png_path


def _process_results(scan_dir: Path, manifest: dict[str, Any]) -> tuple[Path, Path]:
    points_cp = int(manifest["grid"]["delta_cp"])
    points_dm23 = int(manifest["grid"]["delm2_23"])
    cp_range = tuple(manifest["ranges"]["NO"]["delta_cp"])
    range_no = tuple(manifest["ranges"]["NO"]["delm2_23"])
    range_io = tuple(manifest["ranges"]["IO"]["delm2_23"])
    cp_values, dm23_no, surface_no = _read_surface(
        scan_dir / "NO.root", cp_range, range_no, points_cp, points_dm23
    )
    cp_values_io, dm23_io, surface_io = _read_surface(
        scan_dir / "IO.root", cp_range, range_io, points_cp, points_dm23
    )
    if cp_values != cp_values_io:
        raise RuntimeError("NO and IO scans do not use identical delta_cp grid points")

    ridge_no, log_l_no = _profile(dm23_no, surface_no)
    ridge_io, log_l_io = _profile(dm23_io, surface_io)
    truth = manifest["truth"]
    flipped_ridge = [
        functional_flip_dm23(
            dm23,
            cp,
            dm21=truth["delm2_12"],
            sin2_theta12=truth["sin2th_12"],
            sin2_theta13=truth["sin2th_13"],
            sin2_theta23=truth["sin2th_23"],
        )
        for cp, dm23 in zip(cp_values, ridge_no)
    ]
    single_correction_ridge = [
        single_correction_flip_dm23(
            dm23,
            cp,
            dm21=truth["delm2_12"],
            sin2_theta12=truth["sin2th_12"],
            sin2_theta13=truth["sin2th_13"],
            sin2_theta23=truth["sin2th_23"],
        )
        for cp, dm23 in zip(cp_values, ridge_no)
    ]
    plain_sign_flip_ridge = [
        plain_sign_flip_dm23(dm23) for dm23 in ridge_no
    ]
    delta_cp_ignored_ridge = [
        delta_cp_ignored_flip_dm23(
            dm23,
            cp,
            dm21=truth["delm2_12"],
            sin2_theta12=truth["sin2th_12"],
            sin2_theta13=truth["sin2th_13"],
            sin2_theta23=truth["sin2th_23"],
        )
        for cp, dm23 in zip(cp_values, ridge_no)
    ]
    log_l_io_at_flip = [
        _interpolate(dm23_io, row, flipped)
        for row, flipped in zip(surface_io, flipped_ridge)
    ]
    log_l_io_at_single_correction = [
        _interpolate(dm23_io, row, flipped)
        for row, flipped in zip(surface_io, single_correction_ridge)
    ]
    standard_flip_acceptance = [
        _mr2t2_acceptance_probability(current, proposed)
        for current, proposed in zip(log_l_no, log_l_io_at_flip)
    ]
    single_correction_acceptance = [
        _mr2t2_acceptance_probability(current, proposed)
        for current, proposed in zip(log_l_no, log_l_io_at_single_correction)
    ]
    minimum_no = min(min(row) for row in surface_no)
    minimum_io = min(min(row) for row in surface_io)
    delta_no = [
        [value - minimum_no for value in row] for row in surface_no
    ]
    delta_io = [
        [value - minimum_io for value in row] for row in surface_io
    ]
    global_minimum, global_delta_no, global_delta_io = _global_delta_surfaces(
        surface_no, surface_io
    )
    gaps = _write_csvs(
        scan_dir,
        cp_values,
        dm23_no,
        surface_no,
        dm23_io,
        surface_io,
        ridge_no,
        log_l_no,
        ridge_io,
        log_l_io,
        flipped_ridge,
        single_correction_ridge,
        plain_sign_flip_ridge,
        delta_cp_ignored_ridge,
        log_l_io_at_flip,
        log_l_io_at_single_correction,
        standard_flip_acceptance,
        single_correction_acceptance,
        minimum_no,
        minimum_io,
        global_minimum,
    )
    pdf_path, png_path, color_max, saturated_fraction = _plot(
        scan_dir,
        manifest["run_id"],
        cp_values,
        dm23_no,
        delta_no,
        ridge_no,
        dm23_io,
        delta_io,
        ridge_io,
        flipped_ridge,
        single_correction_ridge,
        plain_sign_flip_ridge,
        delta_cp_ignored_ridge,
        APP_DIR / "plots",
    )
    global_pdf_path, global_png_path, global_color_max, global_saturated_fraction = (
        _plot(
            scan_dir,
            manifest["run_id"],
            cp_values,
            dm23_no,
            global_delta_no,
            ridge_no,
            dm23_io,
            global_delta_io,
            ridge_io,
            flipped_ridge,
            single_correction_ridge,
            plain_sign_flip_ridge,
            delta_cp_ignored_ridge,
            APP_DIR / "plots",
            filename_suffix="_global_minimum",
            reference_label_no="combined NO/IO minimum",
            reference_label_io="combined NO/IO minimum",
        )
    )
    acceptance_pdf_path, acceptance_png_path = _plot_mr2t2_acceptance(
        manifest["run_id"],
        cp_values,
        standard_flip_acceptance,
        single_correction_acceptance,
        APP_DIR / "plots",
    )
    manifest["predicted_ridge_formulas"] = PREDICTED_RIDGE_FORMULAS
    with (scan_dir / "manifest.json").open("w", encoding="utf-8") as stream:
        json.dump(manifest, stream, indent=2)
        stream.write("\n")
    standard_acceptance_sorted = sorted(standard_flip_acceptance)
    single_acceptance_sorted = sorted(single_correction_acceptance)
    summary = {
        "minimum_no_2nll": minimum_no,
        "minimum_io_2nll": minimum_io,
        "global_minimum_2nll": global_minimum,
        "io_minus_no_minimum_2nll": minimum_io - minimum_no,
        "flip_minus_io_profile_delta2nll_median": sorted(gaps)[len(gaps) // 2],
        "predicted_ridge_formulas": PREDICTED_RIDGE_FORMULAS,
        "color_scale_transform": "logarithmic",
        "color_scale_min_delta2nll_from_each_ordering_minimum": COLOR_SCALE_MIN,
        "color_scale_max_delta2nll_from_each_ordering_minimum": color_max,
        "fraction_of_map_cells_saturated": saturated_fraction,
        "global_minimum_color_scale_min_delta2nll": COLOR_SCALE_MIN,
        "global_minimum_color_scale_max_delta2nll": global_color_max,
        "global_minimum_fraction_of_map_cells_saturated": global_saturated_fraction,
        "plots": [str(pdf_path), str(png_path)],
        "global_minimum_plots": [str(global_pdf_path), str(global_png_path)],
        "mr2t2_flip_acceptance": {
            "formula": "min(1, exp(-delta_2nll / 2))",
            "conditional_on_flip_being_proposed": True,
            "flip_group_proposal_probability": 0.5,
            "multicanonical_bias_included": False,
            "standard_correction": {
                "minimum": standard_acceptance_sorted[0],
                "median": standard_acceptance_sorted[
                    len(standard_acceptance_sorted) // 2
                ],
                "maximum": standard_acceptance_sorted[-1],
            },
            "legacy_single_correction": {
                "minimum": single_acceptance_sorted[0],
                "median": single_acceptance_sorted[
                    len(single_acceptance_sorted) // 2
                ],
                "maximum": single_acceptance_sorted[-1],
            },
        },
        "mr2t2_acceptance_plots": [
            str(acceptance_pdf_path),
            str(acceptance_png_path),
        ],
    }
    with (scan_dir / "summary.json").open("w", encoding="utf-8") as stream:
        json.dump(summary, stream, indent=2)
        stream.write("\n")
    print(f"NO minimum 2NLL: {minimum_no:.8g}")
    print(f"IO minimum 2NLL: {minimum_io:.8g}")
    print(f"Combined NO/IO minimum 2NLL: {global_minimum:.8g}")
    print(f"IO - NO minimum 2NLL: {minimum_io - minimum_no:.8g}")
    print(
        "Median 2ΔNLL penalty of flipped NO ridge relative to IO profile: "
        f"{summary['flip_minus_io_profile_delta2nll_median']:.6g}"
    )
    print(
        "Map colour scale: logarithmic Δ2NLL from each ordering's minimum, "
        f"common range {COLOR_SCALE_MIN:g}–{color_max:.6g} "
        "(upper tail saturated at the pooled 99th percentile)"
    )
    print(
        "Global-reference map colour scale: logarithmic Δ2NLL from the "
        f"combined NO/IO minimum, common range {COLOR_SCALE_MIN:g}–"
        f"{global_color_max:.6g} "
        "(upper tail saturated at the pooled 99th percentile)"
    )
    print(f"PDF: {pdf_path}")
    print(f"PNG: {png_path}")
    print(f"Global-minimum PDF: {global_pdf_path}")
    print(f"Global-minimum PNG: {global_png_path}")
    print(
        "MR2T2 conditional acceptance (correction x1), min/median/max: "
        f"{standard_acceptance_sorted[0]:.6g}/"
        f"{standard_acceptance_sorted[len(standard_acceptance_sorted) // 2]:.6g}/"
        f"{standard_acceptance_sorted[-1]:.6g}"
    )
    print(
        "MR2T2 conditional acceptance (correction x2), min/median/max: "
        f"{double_acceptance_sorted[0]:.6g}/"
        f"{double_acceptance_sorted[len(double_acceptance_sorted) // 2]:.6g}/"
        f"{double_acceptance_sorted[-1]:.6g}"
    )
    print(f"MR2T2 acceptance PDF: {acceptance_pdf_path}")
    print(f"MR2T2 acceptance PNG: {acceptance_png_path}")
    print(f"Scan data: {scan_dir}")
    return pdf_path, png_path


def _parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-id", help="Unique output name; defaults to UTC timestamp")
    parser.add_argument("--points-dcp", type=int, default=101)
    parser.add_argument("--points-dm23", type=int, default=101)
    parser.add_argument(
        "--asimov-delta-cp",
        type=float,
        help="Override only delta_cp in the normal-ordering Asimov truth",
    )
    parser.add_argument(
        "--generated-tune-file",
        type=Path,
        default=DEFAULT_GENERATED_TUNE,
        help="Path to the generated-tune ROOT file used by the base HK config",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Write both scan configs and print commands without running LLHMap",
    )
    parser.add_argument(
        "--plot-only",
        type=Path,
        metavar="SCAN_DIR",
        help="Recreate CSV summaries and plots from an existing scan directory",
    )
    args = parser.parse_args()
    if args.points_dcp < 2 or args.points_dm23 < 2:
        parser.error("Both scan dimensions need at least two points")
    if args.asimov_delta_cp is not None and (
        not math.isfinite(args.asimov_delta_cp)
        or not CP_RANGE[0] <= args.asimov_delta_cp <= CP_RANGE[1]
    ):
        parser.error("--asimov-delta-cp must be finite and within [-pi, pi]")
    if args.plot_only and args.run_id:
        parser.error("--run-id cannot be combined with --plot-only")
    return args


def main() -> int:
    args = _parse_args()
    if args.plot_only:
        scan_dir = args.plot_only.resolve()
        manifest_path = scan_dir / "manifest.json"
        if not manifest_path.is_file():
            raise FileNotFoundError(f"Scan manifest is missing: {manifest_path}")
        with manifest_path.open(encoding="utf-8") as stream:
            manifest = json.load(stream)
        _process_results(scan_dir, manifest)
        return 0

    base_config, truth = _load_inputs(args.generated_tune_file.resolve())
    if args.asimov_delta_cp is not None:
        _set_asimov_delta_cp(base_config, truth, args.asimov_delta_cp)
    run_id = args.run_id or datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    scan_dir = RUN_DATA_DIR / "scan_data" / run_id
    scan_dir.mkdir(parents=True, exist_ok=False)
    if args.asimov_delta_cp is not None:
        _write_asimov_covariance_override(
            base_config, scan_dir, args.asimov_delta_cp
        )
    log_dir = RUN_DATA_DIR / "log"
    log_dir.mkdir(parents=True, exist_ok=True)

    manifest = {
        "run_id": run_id,
        "truth": truth,
        "grid": {
            "delta_cp": args.points_dcp,
            "delm2_23": args.points_dm23,
        },
        "ranges": {
            ordering: {
                "delta_cp": list(CP_RANGE),
                "delm2_23": list(dm23_range),
            }
            for ordering, dm23_range in M23_RANGES.items()
        },
        "root_files": {
            "NO": str(scan_dir / "NO.root"),
            "IO": str(scan_dir / "IO.root"),
        },
        "generated_tune_file": str(args.generated_tune_file.resolve()),
        "functional_flip_formula": FUNCTIONAL_FLIP_FORMULA,
    }
    with (scan_dir / "manifest.json").open("w", encoding="utf-8") as stream:
        json.dump(manifest, stream, indent=2)
        stream.write("\n")

    config_paths: dict[str, Path] = {}
    for ordering in ("NO", "IO"):
        output_path = scan_dir / f"{ordering}.root"
        config_path = scan_dir / f"{ordering}.yaml"
        config = _make_config(
            base_config,
            ordering,
            output_path,
            args.generated_tune_file.resolve(),
            args.points_dcp,
            args.points_dm23,
        )
        _write_config(config, config_path)
        config_paths[ordering] = config_path

    if args.dry_run:
        for ordering, config_path in config_paths.items():
            print(f"{LLHMAP} {config_path}")
        print(f"Configs and manifest: {scan_dir}")
        return 0

    for ordering, config_path in config_paths.items():
        _run_llhmap(
            config_path,
            scan_dir / f"{ordering}.root",
            log_dir / f"{run_id}_{ordering}.log",
            ordering,
            args.points_dcp * args.points_dm23,
        )
    _process_results(scan_dir, manifest)
    return 0


if __name__ == "__main__":
    sys.exit(main())
