import argparse
import csv
import fcntl
import hashlib
import json
import logging
import math
import os
from pathlib import Path
import re
import resource
import subprocess
import sys
import time

import ROOT

ROOT.gROOT.SetBatch(True)
BASE = Path(__file__).resolve().parent.parent
CORE = Path("/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/mach3-core")
SOLVER = CORE / "build/bin/UmbrellaSolver"
FRACTIONS = (10, 25, 50, 75, 90, 100)
CPUS = set(range(16))
LOG = logging.getLogger("length-sweep")


def save(path, value):
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    temporary.replace(path)


def open_root(path):
    file = ROOT.TFile.Open(str(path), "READ")
    if not file or file.IsZombie() or file.TestBit(ROOT.TFile.kRecovered):
        raise RuntimeError(f"Invalid or recovered ROOT file: {path}")
    return file


def preflight(source_manifest):
    source = json.loads(source_manifest.read_text())
    windows = []
    schema = None
    for window in source["windows"]:
        path = Path(window["combined_path"]).resolve()
        file = open_root(path)
        try:
            tree = file.Get("posteriors")
            macro = file.Get("MaCh3_Config")
            if not tree or not macro or tree.GetEntries() != window["entries"]:
                raise RuntimeError(f"Input entries/configuration mismatch: {path}")
            actual_schema = [(b.GetName(), b.GetTitle()) for b in tree.GetListOfBranches()]
            if schema is not None and actual_schema != schema:
                raise RuntimeError(f"Input schema mismatch: {path}")
            schema = actual_schema
            for name in ("delta_cp", "step", "LogL"):
                if not tree.GetBranch(name):
                    raise RuntimeError(f"Missing {name}: {path}")
            if tree.GetBranch("umbrella_weight") or tree.GetBranch("window_id"):
                raise RuntimeError(f"Input already contains solver output branches: {path}")
            text = "\n".join(str(line.GetString()) for line in macro.GetListOfLines())
            match = re.search(r"^\s*UmbrellaMean:\s*(\S+)", text, re.MULTILINE)
            if not match:
                raise RuntimeError(f"Missing umbrella center: {path}")
            center = float(match.group(1))
            if not math.isfinite(center) or center != window["parts"][0]["center"]:
                raise RuntimeError(f"Input center mismatch: {path}")
            stat = path.stat()
            windows.append(dict(window, combined_path=str(path), center=center,
                                size_bytes=stat.st_size, mtime_ns=stat.st_mtime_ns))
        finally:
            file.Close()
    if not windows or len({w["center"] for w in windows}) != len(windows):
        raise RuntimeError("Require non-empty, distinct umbrella windows")
    if len({w["entries"] for w in windows}) != 1:
        raise RuntimeError("This suffix sweep requires equal-length combined window files")
    if sum(w["entries"] for w in windows) != source["total_entries"]:
        raise RuntimeError("Source manifest total does not match combined entries")
    directories = {Path(w["combined_path"]).parent for w in windows}
    if len(directories) != 1:
        raise RuntimeError("Combined windows must share one input directory")
    directory = next(iter(directories))
    discovered = {p.resolve() for p in directory.iterdir() if ".root" in p.name}
    if discovered != {Path(w["combined_path"]) for w in windows}:
        raise RuntimeError("Unexpected ROOT files in solver input directory")
    return sorted(windows, key=lambda w: w["center"]), schema, directory


def selection(windows, percent):
    entries = windows[0]["entries"]
    retained = entries * percent // 100
    if retained <= 0:
        raise RuntimeError(f"{percent}% leaves no samples")
    cutoff = entries - retained
    selected = []
    for index, window in enumerate(windows):
        parts = []
        for part in window["parts"]:
            start = max(cutoff, part["combined_entry_start"])
            stop = part["combined_entry_stop"]
            if start < stop:
                parts.append({"path": part["path"], "combined_entry_start": start,
                              "combined_entry_stop": stop, "entries": stop - start})
        if sum(part["entries"] for part in parts) != retained:
            raise RuntimeError("Original-chain provenance does not cover selected suffix")
        selected.append({"window_id": index, "source_window": window["window"],
                         "input_file": window["combined_path"], "center": window["center"],
                         "input_entry_start": cutoff, "input_entry_stop": entries,
                         "output_entry_start": index * retained,
                         "output_entry_stop": (index + 1) * retained, "parts": parts})
    return {"percent": percent, "burnin_cutoff": cutoff, "entries_per_window": retained,
            "total_entries": retained * len(windows), "windows": selected}


def config_text(args, inputs, output, plan, n_windows):
    return (
        "UmbrellaSolver:\n"
        f"  max_iterations: {args.max_iterations}\n"
        f"  tolerance: {args.tolerance}\n"
        "  print_frequency: 100\n"
        "  use_openmp: true\n"
        f"  robustness_check: {str(args.robustness_check).lower()}\n"
        "  cache_windows: false\n"
        f"  burnin_cutoff: {plan['burnin_cutoff']}\n"
        "  dynamic_files: true\n"
        f"  dynamic_pattern: {json.dumps(str(inputs))}\n"
        f"  dynamic_n_windows: {n_windows}\n"
        f"  output_file: {json.dumps(str(output))}\n"
        '  variable_of_interest: "delta_cp"\n'
    )


def validate_output(path, plan, schema):
    file = open_root(path)
    try:
        tree = file.Get("posteriors")
        if not tree or tree.GetEntries() != plan["total_entries"]:
            raise RuntimeError(f"Output entry count mismatch: {path}")
        actual = {b.GetName(): b.GetTitle() for b in tree.GetListOfBranches()}
        if any(actual.get(name) != title for name, title in schema):
            raise RuntimeError("Output lost or changed original branches")
        for name in ("umbrella_weight", "window_id"):
            if not tree.GetBranch(name):
                raise RuntimeError(f"Missing output branch: {name}")
        if not file.Get("Umbrella_Config") or not file.Get("Umbrealla/h_delta_cp_weighted"):
            raise RuntimeError("Missing solver configuration or weighted histogram")
        for window in plan["windows"]:
            original = open_root(window["input_file"])
            try:
                source_tree = original.Get("posteriors")
                for source_entry, output_entry in (
                    (window["input_entry_start"], window["output_entry_start"]),
                    (window["input_entry_stop"] - 1, window["output_entry_stop"] - 1),
                ):
                    if source_tree.GetEntry(source_entry) <= 0 or tree.GetEntry(output_entry) <= 0:
                        raise RuntimeError("Cannot read selected-suffix boundary")
                    for name in ("delta_cp", "step", "LogL"):
                        if source_tree.GetLeaf(name).GetValue() != tree.GetLeaf(name).GetValue():
                            raise RuntimeError(f"Output suffix boundary mismatch: window {window['window_id']}, {name}")
                    if tree.GetLeaf("window_id").GetValue() != window["window_id"]:
                        raise RuntimeError("Output window ordering mismatch")
            finally:
                original.Close()
        frame = ROOT.RDataFrame(tree)
        invalid = frame.Filter(
            "!std::isfinite(delta_cp) || !std::isfinite(umbrella_weight) || umbrella_weight <= 0"
            f" || window_id < 0 || window_id >= {len(plan['windows'])}").Count()
        total_weight = frame.Sum("umbrella_weight")
        sum_squares = frame.Define("sweep_weight_square", "umbrella_weight * umbrella_weight").Sum("sweep_weight_square")
        counts = frame.Histo1D(("sweep_window_counts", "", len(plan["windows"]),
                               -0.5, len(plan["windows"]) - 0.5), "window_id")
        invalid_count = int(invalid.GetValue())
        weight = float(total_weight.GetValue())
        squared = float(sum_squares.GetValue())
        if invalid_count or not math.isfinite(weight) or weight <= 0 or not math.isfinite(squared) or squared <= 0:
            raise RuntimeError("Invalid output weights/observable/window IDs")
        if any(counts.GetBinContent(i + 1) != plan["entries_per_window"] for i in range(len(plan["windows"]))):
            raise RuntimeError("Output per-window counts mismatch")
        return {"entries": plan["total_entries"], "invalid_rows": invalid_count,
                "sum_weights": weight, "sum_squared_weights": squared,
                "suffix_boundaries_checked": True, "original_schema_preserved": True}
    finally:
        file.Close()


def run_solver(config, log_path, percent, environment):
    started = time.monotonic()
    with log_path.open("x") as output:
        process = subprocess.Popen(
            ["taskset", "--cpu-list", "0-15", str(SOLVER), str(config)],
            stdout=output, stderr=subprocess.STDOUT, env=environment)
        try:
            while True:
                try:
                    returncode = process.wait(timeout=30)
                    break
                except subprocess.TimeoutExpired:
                    with log_path.open("rb") as log:
                        log.seek(max(0, log_path.stat().st_size - 65536))
                        tail = log.read().decode(errors="replace")
                    iterations = re.findall(r"Iteration\s+(\d+)", tail)
                    last = iterations[-1] if iterations else "loading/initializing"
                    elapsed = (time.monotonic() - started) / 3600
                    LOG.info("%3d%% | elapsed %.2f h | last reported iteration %s | log %s",
                             percent, elapsed, last, log_path.name)
        finally:
            if process.poll() is None:
                process.terminate()
                try:
                    process.wait(timeout=30)
                except subprocess.TimeoutExpired:
                    process.kill()
                    process.wait()
    text = log_path.read_text(errors="replace")
    convergence = re.search(r"Convergence achieved at iteration (\d+)", text)
    if "without confirmed convergence" in text:
        return {"status": "not_converged", "returncode": returncode,
                "elapsed_seconds": time.monotonic() - started}
    if returncode or not convergence:
        raise RuntimeError(f"Solver failed or did not confirm convergence; inspect {log_path}")
    if "Actual threads in parallel region: 16" not in text:
        raise RuntimeError(f"Solver did not confirm 16 OpenMP threads; inspect {log_path}")
    return {"status": "validating", "returncode": returncode,
            "convergence_iteration": int(convergence.group(1)),
            "elapsed_seconds": time.monotonic() - started}


def main():
    parser = argparse.ArgumentParser(description="Nested-suffix umbrella solves; never overwrites an earlier attempt.")
    parser.add_argument("--check", action="store_true", help="Read-only preflight and selection plan; no solves.")
    parser.add_argument("--resume", action="store_true", help="Skip verified complete runs; retry others in new attempt directories.")
    parser.add_argument("--work-dir", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument("--source-manifest", type=Path, default=BASE / "manifest.json")
    parser.add_argument("--fractions", type=int, nargs="+", choices=FRACTIONS, default=list(FRACTIONS))
    parser.add_argument("--max-iterations", type=int, default=10000)
    parser.add_argument("--tolerance", type=float, default=1e-10)
    parser.add_argument("--robustness-check", action=argparse.BooleanOptionalAction, default=True)
    args = parser.parse_args()
    if args.max_iterations <= 0 or not math.isfinite(args.tolerance) or args.tolerance <= 0:
        raise RuntimeError("Require a positive iteration cap and positive finite tolerance")
    if len(set(args.fractions)) != len(args.fractions) or args.fractions != sorted(args.fractions):
        raise RuntimeError("Fractions must be distinct and ascending")
    if not CPUS <= os.sched_getaffinity(0):
        raise RuntimeError("CPUs 0-15 are not all available")
    windows, schema, inputs = preflight(args.source_manifest)
    plans = [selection(windows, percent) for percent in args.fractions]
    for plan in plans:
        LOG.info("PLAN %3d%% | skip %s, keep %s entries/window | %s entries total",
                 plan["percent"], plan["burnin_cutoff"], plan["entries_per_window"], plan["total_entries"])
    estimate = sum(p["total_entries"] for p in plans) / 120000000 * 2000 * 5.2905598909 / 3600
    LOG.info("Iteration-only estimate at 2,000 iterations/solve: %.2f hours; convergence, diagnostics and I/O can extend this", estimate)
    if not SOLVER.is_file():
        raise RuntimeError(f"Solver executable missing: {SOLVER}")
    if args.check:
        LOG.info("Read-only preflight passed. No solves started.")
        return
    work = args.work_dir.resolve()
    work.mkdir(parents=True, exist_ok=True)
    for folder in ("log", "config", "results", "provenance"):
        (work / folder).mkdir(exist_ok=True)
    with (work / "run.lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as error:
            raise RuntimeError("Another sweep runner holds this work directory's lock") from error
        handler = logging.FileHandler(work / "log/runner.log")
        handler.setFormatter(logging.Formatter("%(asctime)s | %(levelname)s | %(message)s"))
        LOG.addHandler(handler)
        signature = {"inputs": [{"path": w["combined_path"], "entries": w["entries"],
                                 "size_bytes": w["size_bytes"], "mtime_ns": w["mtime_ns"]} for w in windows],
                     "solver_sha256": hashlib.sha256(SOLVER.read_bytes()).hexdigest(),
                     "fractions": args.fractions, "max_iterations": args.max_iterations,
                     "tolerance": args.tolerance, "robustness_check": args.robustness_check,
                     "threads": 16, "cpus": sorted(CPUS), "cache_windows": False}
        manifest_path = work / "run_manifest.json"
        if manifest_path.exists():
            if not args.resume:
                raise RuntimeError("Sweep manifest exists; use --resume or a new --work-dir")
            manifest = json.loads(manifest_path.read_text())
            if manifest["signature"] != signature:
                raise RuntimeError("Inputs, solver executable or settings changed; use a new --work-dir")
        else:
            manifest = {"signature": signature, "source_manifest": str(args.source_manifest.resolve()),
                        "runs": {str(p["percent"]): {"selection": p, "attempts": []} for p in plans}}
            diff = subprocess.check_output(
                ["git", "-C", str(CORE), "diff", "--", "CLI/Diagnostics/UmbrellaSampling/UmbrellaSolver.cpp"], text=True)
            (work / "provenance/solver.diff").write_text(diff)
            save(manifest_path, manifest)
        environment = dict(os.environ, OMP_NUM_THREADS="16", OMP_DYNAMIC="FALSE",
                           OMP_PLACES="threads", OMP_PROC_BIND="close", OMP_DISPLAY_ENV="VERBOSE")
        resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
        failed = []
        for plan in plans:
            if hashlib.sha256(SOLVER.read_bytes()).hexdigest() != signature["solver_sha256"]:
                raise RuntimeError("Solver executable changed during the sweep; stopping to avoid mixing implementations")
            for window in windows:
                stat = Path(window["combined_path"]).stat()
                if stat.st_size != window["size_bytes"] or stat.st_mtime_ns != window["mtime_ns"]:
                    raise RuntimeError("Combined input changed during the sweep; stopping")
            percent = plan["percent"]
            run = manifest["runs"][str(percent)]
            complete = [a for a in run["attempts"] if a["status"] == "complete"]
            if complete:
                validate_output(Path(complete[-1]["output_file"]), plan, schema)
                LOG.info("SKIP %d%%: existing converged solution revalidated", percent)
                continue
            number = len(run["attempts"]) + 1
            directory = work / "results" / f"fraction_{percent:03d}" / f"attempt_{number:02d}"
            directory.mkdir(parents=True, exist_ok=False)
            output = directory / "umbrella.root"
            config = work / "config" / f"fraction_{percent:03d}_attempt_{number:02d}.yaml"
            log_path = work / "log" / f"fraction_{percent:03d}_attempt_{number:02d}.log"
            with config.open("x") as file:
                file.write(config_text(args, inputs, output, plan, len(windows)))
            attempt = {"status": "running", "output_file": str(output), "config_file": str(config),
                       "log_file": str(log_path), "started_at": time.strftime("%Y-%m-%dT%H:%M:%S%z")}
            run["attempts"].append(attempt)
            save(manifest_path, manifest)
            LOG.info("START %d%% | attempt %d | %s", percent, number, output)
            try:
                attempt.update(run_solver(config, log_path, percent, environment))
                save(manifest_path, manifest)
                if attempt["status"] == "not_converged":
                    failed.append(percent)
                    LOG.error("%d%% did not converge; retained diagnostics/logs, continuing other fractions", percent)
                    continue
                attempt["validation"] = validate_output(output, plan, schema)
                matrix = output.with_name("umbrella_matrix_evolution.root")
                matrix_file = open_root(matrix)
                try:
                    if not matrix_file.Get("F_matrix_initial"):
                        raise RuntimeError("Missing initial matrix diagnostic")
                finally:
                    matrix_file.Close()
                attempt.update(status="complete", matrix_file=str(matrix),
                               finished_at=time.strftime("%Y-%m-%dT%H:%M:%S%z"))
                save(manifest_path, manifest)
                LOG.info("COMPLETE %d%% | convergence iteration %d | validated %s entries",
                         percent, attempt["convergence_iteration"], plan["total_entries"])
            except KeyboardInterrupt:
                attempt.update(status="interrupted", error="Runner interrupted; solver process stopped")
                save(manifest_path, manifest)
                raise
            except (RuntimeError, OSError, ValueError) as error:
                attempt.update(status="failed", error=str(error))
                save(manifest_path, manifest)
                raise
        summary = work / "results/summary.csv"
        with summary.open("w") as file:
            writer = csv.writer(file)
            writer.writerow(("percent", "samples", "burnin_cutoff", "status", "iterations", "elapsed_seconds", "output_file"))
            for plan in plans:
                attempt = manifest["runs"][str(plan["percent"])]["attempts"][-1]
                writer.writerow((plan["percent"], plan["total_entries"], plan["burnin_cutoff"], attempt["status"],
                                 attempt.get("convergence_iteration", ""), attempt.get("elapsed_seconds", ""), attempt["output_file"]))
        if failed:
            raise RuntimeError(f"Unconverged fractions: {failed}; rerun --resume to retry in new attempt directories")
        LOG.info("ALL SOLUTIONS COMPLETE: %s", summary)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(asctime)s | %(levelname)s | %(message)s")
    try:
        main()
    except (RuntimeError, OSError, ValueError) as error:
        LOG.exception("Sweep failed: %s", error)
        sys.exit(1)
