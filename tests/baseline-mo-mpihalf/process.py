import json
import math
import os
from pathlib import Path
import re
import resource
import subprocess
import time

import ROOT


ROOT.gROOT.SetBatch(True)
SOURCE = Path("/data/neutrino02/driley/CC_backups/stat_only/MO_mpihalf")
OUTPUT = Path(__file__).resolve().parent
CORE = Path("/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/mach3-core")
THREADS = 8
MEMORY_LIMIT = 20 * 1024**3


def save(name, value):
    (OUTPUT / name).write_text(json.dumps(value, indent=2) + "\n")


def inspect(path):
    file = ROOT.TFile.Open(str(path), "READ")
    if not file or file.IsZombie() or file.TestBit(ROOT.TFile.kRecovered):
        raise RuntimeError(f"Invalid or recovered ROOT file: {path}")
    try:
        tree = file.Get("posteriors")
        macro = file.Get("MaCh3_Config")
        if not tree or not macro or tree.GetEntries() <= 0:
            raise RuntimeError(f"Missing posterior entries or configuration: {path}")
        for branch in ("delta_cp", "LogL", "step"):
            if not tree.GetBranch(branch):
                raise RuntimeError(f"Missing {branch}: {path}")
        text = "\n".join(str(line.GetString()) for line in macro.GetListOfLines())

        def field(name):
            match = re.search(rf"^\s*{name}:\s*(.*?)\s*$", text, re.MULTILINE)
            if not match:
                raise RuntimeError(f"Missing config key {name}: {path}")
            return match.group(1)

        return {
            "path": str(path),
            "entries": int(tree.GetEntries()),
            "schema": [(b.GetName(), b.GetTitle()) for b in tree.GetListOfBranches()],
            "center": float(field("UmbrellaMean")),
            "width": float(field("UmbrellaWidth")),
            "bias": field("UmbrellaBiasFunction"),
            "beta": float(field("Beta")),
            "stat_only": field("StatOnly").lower(),
            "configured_steps": int(field("NSteps")),
        }
    finally:
        file.Close()


def solver_limit():
    resource.setrlimit(resource.RLIMIT_AS, (MEMORY_LIMIT, MEMORY_LIMIT))
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))


def main():
    for folder in ("combined", "log", "cached", "on_demand"):
        (OUTPUT / folder).mkdir(exist_ok=True)
    if (OUTPUT / "manifest.json").exists():
        raise RuntimeError("Manifest already exists; refusing to overwrite an existing run")
    expected = {
        SOURCE / f"parallel_window_{window}_job_{job}.root"
        for window in range(60) for job in range(5)
    }
    actual = set(SOURCE.glob("parallel*.root"))
    if expected != actual:
        raise RuntimeError(f"Unexpected parallel file set: missing={expected-actual}, extra={actual-expected}")
    manifest = {
        "source": str(SOURCE), "burnin_included": False, "thinning": 1,
        "threads": THREADS, "solver_address_space_limit_bytes": MEMORY_LIMIT,
        "windows": [], "stage": "preflight",
    }
    for window in range(60):
        parts = [inspect(SOURCE / f"parallel_window_{window}_job_{job}.root") for job in range(5)]
        for part in parts:
            if part["entries"] != part["configured_steps"] or part["entries"] != 400000:
                raise RuntimeError(f"Unexpected chain length: {part}")
            if part["beta"] != 1.0 or part["stat_only"] != "true":
                raise RuntimeError(f"Not a beta=1 stat-only chain: {part['path']}")
            for key in ("schema", "center", "width", "bias"):
                if part[key] != parts[0][key]:
                    raise RuntimeError(f"Inconsistent {key} in window {window}")
        if not math.isclose(parts[0]["center"], -math.pi + window * math.pi / 30, abs_tol=1e-10):
            raise RuntimeError(f"Unexpected center in window {window}")
        offset = 0
        for part in parts:
            part["combined_entry_start"] = offset
            offset += part["entries"]
            part["combined_entry_stop"] = offset
            del part["schema"]
        manifest["windows"].append({"window": window, "parts": parts, "entries": offset})
    manifest["total_entries"] = sum(w["entries"] for w in manifest["windows"])
    manifest["stage"] = "combining"
    save("manifest.json", manifest)
    print(f"Preflight passed: {manifest['total_entries']} entries in 300 files", flush=True)

    for window in manifest["windows"]:
        number = window["window"]
        destination = OUTPUT / "combined" / f"window_{number}.root"
        if destination.exists():
            raise RuntimeError(f"Refusing to overwrite {destination}")
        with (OUTPUT / "log" / f"combine_window_{number}.log").open("x") as log:
            subprocess.run(
                [str(CORE / "build/bin/CombineMaCh3Chains"), "-o", str(destination)]
                + [p["path"] for p in window["parts"]],
                stdout=log, stderr=subprocess.STDOUT, check=True,
            )
        combined = inspect(destination)
        if combined["entries"] != window["entries"] or combined["center"] != window["parts"][0]["center"]:
            raise RuntimeError(f"Combined file validation failed: {destination}")
        window["combined_path"] = str(destination)
        save("manifest.json", manifest)
        print(f"Combined window {number}: {combined['entries']} entries", flush=True)

    environment = dict(os.environ, OMP_NUM_THREADS=str(THREADS), OMP_DYNAMIC="FALSE",
                       OMP_PLACES="cores", OMP_PROC_BIND="close")
    for mode, cached in (("cached", True), ("on_demand", False)):
        manifest["stage"] = f"solving_{mode}"
        save("manifest.json", manifest)
        result_path = OUTPUT / mode / "umbrella.root"
        config = OUTPUT / mode / "solver.yaml"
        config.write_text(
            "UmbrellaSolver:\n"
            "  max_iterations: 200000\n"
            "  tolerance: 1e-10\n"
            "  print_frequency: 100\n"
            "  use_openmp: true\n"
            "  robustness_check: true\n"
            f"  cache_windows: {str(cached).lower()}\n"
            "  dynamic_files: true\n"
            f'  dynamic_pattern: "{OUTPUT / "combined"}"\n'
            "  dynamic_n_windows: 60\n"
            f'  output_file: "{result_path}"\n'
            '  variable_of_interest: "delta_cp"\n'
        )
        log_path = OUTPUT / "log" / f"solve_{mode}.log"
        print(f"Starting {mode} solver with {THREADS} threads and 20-GiB address-space cap", flush=True)
        started = time.time()
        with log_path.open("x") as log:
            result = subprocess.run(
                ["/usr/bin/time", "-v", str(CORE / "build/bin/UmbrellaSolver"), str(config)],
                stdout=log, stderr=subprocess.STDOUT, env=environment,
                preexec_fn=solver_limit,
            )
        text = log_path.read_text()
        manifest[mode] = {"returncode": result.returncode, "elapsed_seconds": time.time() - started}
        save("manifest.json", manifest)
        if result.returncode:
            if cached and any(s in text for s in ("bad_alloc", "Cannot allocate memory", "bad allocation")):
                print("Cached allocation failed within the memory cap; retrying on demand", flush=True)
                continue
            raise RuntimeError(f"{mode} solver failed: inspect {log_path}")
        if not re.search(r"Convergence achieved at iteration \d+", text):
            raise RuntimeError(f"Solver did not confirm convergence: inspect {log_path}")
        file = ROOT.TFile.Open(str(result_path), "READ")
        if not file or file.IsZombie() or file.TestBit(ROOT.TFile.kRecovered):
            raise RuntimeError(f"Invalid solver output: {result_path}")
        try:
            tree = file.Get("posteriors")
            if not tree or tree.GetEntries() != manifest["total_entries"]:
                raise RuntimeError("Solver output entry count mismatch")
            for name in ("umbrella_weight", "window_id"):
                if not tree.GetBranch(name):
                    raise RuntimeError(f"Missing output branch {name}")
            frame = ROOT.RDataFrame(tree)
            invalid = int(frame.Filter("!std::isfinite(umbrella_weight) || umbrella_weight < 0 || window_id < 0 || window_id >= 60").Count().GetValue())
            total_weight = float(frame.Sum("umbrella_weight").GetValue())
            if invalid or not math.isfinite(total_weight) or total_weight <= 0:
                raise RuntimeError("Invalid solver weights or window IDs")
            manifest["validation"] = {"invalid_rows": invalid, "total_weight": total_weight}
        finally:
            file.Close()
        manifest.update(stage="complete", successful_mode=mode, output_file=str(result_path))
        save("manifest.json", manifest)
        print(f"Complete and validated: {result_path}", flush=True)
        return
    raise RuntimeError("Neither solver mode completed")


if __name__ == "__main__":
    main()
