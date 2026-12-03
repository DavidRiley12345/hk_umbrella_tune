#!/usr/bin/env python3
"""Submit and validate one 2D LLHMap scan on Glasgow HTCondor."""

from __future__ import annotations

import argparse
import re
import shlex
import subprocess
import time
from datetime import datetime, timezone
from pathlib import Path

import yaml


RUNNER_DIR = Path(__file__).resolve().parent
WORKSPACE_DIR = RUNNER_DIR.parent
SCAN_APP_DIR = WORKSPACE_DIR / "mass_ordering_ridge_scan"
SCAN_DATA_DIR = SCAN_APP_DIR / "scan_data"
CORE_BUILD = WORKSPACE_DIR / "mach3-core" / "build"
HK_BUILD = WORKSPACE_DIR / "mach3-hk" / "build"
LLHMAP = HK_BUILD / "bin" / "LLHMap"
SSH_SOCKET = Path.home() / ".ssh" / "condor-control" / "hex-gpu"
ORDERINGS = ("NO", "IO")


def _read_config() -> dict:
    with (RUNNER_DIR / "config.yaml").open(encoding="utf-8") as stream:
        config = yaml.safe_load(stream)
    if not isinstance(config, dict):
        raise ValueError("The workflow config must contain a YAML mapping")
    return config


def _paths(run_id: str, ordering: str, config: dict) -> tuple[Path, Path, Path]:
    if run_id not in config["runs"].values():
        raise ValueError(f"Unknown scan run ID: {run_id}")
    if ordering not in ORDERINGS:
        raise ValueError(f"Unknown ordering: {ordering}")

    scan_dir = SCAN_DATA_DIR / run_id
    scan_config = scan_dir / f"{ordering}.yaml"
    output_root = scan_dir / f"{ordering}.root"
    if not scan_config.is_file():
        raise FileNotFoundError(f"Scan config is missing: {scan_config}")
    if not LLHMAP.is_file():
        raise FileNotFoundError(f"LLHMap executable is missing: {LLHMAP}")
    return scan_dir, scan_config, output_root


def _remote(config: dict, *args: str) -> str:
    command = shlex.join(args)
    result = subprocess.run(
        [
            "ssh",
            "-o",
            "BatchMode=yes",
            "-S",
            str(SSH_SOCKET),
            config["condor"]["host"],
            command,
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    return result.stdout.strip()


def _write_submit_file(
    submit_path: Path,
    attempt_dir: Path,
    run_id: str,
    ordering: str,
    scan_config: Path,
    output_root: Path,
    config: dict,
) -> Path:
    attempt_dir.mkdir(parents=True, exist_ok=True)
    if output_root.exists():
        raise FileExistsError(
            f"Refusing to overwrite an existing scan map: {output_root}"
        )

    resources = config["condor"]
    worker = RUNNER_DIR / "worker.sh"
    event_log = attempt_dir / "events.log"
    stdout_log = attempt_dir / "stdout.log"
    stderr_log = attempt_dir / "stderr.log"
    values = (
        worker,
        WORKSPACE_DIR,
        CORE_BUILD,
        HK_BUILD,
        LLHMAP,
        scan_config,
        output_root,
        attempt_dir,
    )
    if any(any(character.isspace() for character in str(value)) for value in values):
        raise ValueError("Condor paths containing whitespace are not supported")

    job_name = re.sub(r"[^A-Za-z0-9_-]", "_", f"ridge_{run_id}_{ordering}")
    submit_path.write_text(
        "\n".join(
            [
                "universe = vanilla",
                f"executable = {worker}",
                "arguments = "
                f"{WORKSPACE_DIR} {CORE_BUILD} {HK_BUILD} {LLHMAP} "
                f"{scan_config.name} {output_root.name} {resources['cpus']}",
                "should_transfer_files = YES",
                "when_to_transfer_output = ON_EXIT",
                f"transfer_input_files = {scan_config}",
                f"transfer_output_files = {output_root.name}",
                f'transfer_output_remaps = "{output_root.name}={output_root}"',
                f"request_cpus = {resources['cpus']}",
                f"request_memory = {resources['memory']}",
                f"request_disk = {resources['disk']}",
                f'+JobFlavour = "{resources["job_flavour"]}"',
                f"batch_name = {job_name}",
                "notification = Never",
                f"output = {stdout_log}",
                f"error = {stderr_log}",
                f"log = {event_log}",
                "queue 1",
                "",
            ]
        ),
        encoding="utf-8",
    )
    return event_log


def _prepare(run_id: str, ordering: str, config: dict, *, validate: bool) -> None:
    scan_dir, scan_config, output_root = _paths(run_id, ordering, config)
    label = f"{run_id}_{ordering}"
    log_root = RUNNER_DIR / "log" / label
    if validate:
        attempt_dir = log_root / "dry_run"
    else:
        stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
        attempt_dir = log_root / f"attempt_{stamp}"

    submit_path = attempt_dir / "job.sub"
    event_log = _write_submit_file(
        submit_path,
        attempt_dir,
        run_id,
        ordering,
        scan_config,
        output_root,
        config,
    )

    if validate:
        ads_file = attempt_dir / "job.ads"
        if ads_file.exists():
            raise FileExistsError(f"Refusing to overwrite dry-run ClassAds: {ads_file}")
        result = _remote(
            config,
            "condor_submit",
            "-dry-run",
            str(ads_file),
            str(submit_path),
        )
        print(f"Condor submit dry-run for {run_id} {ordering}: {result}")
        print(f"Submit description: {submit_path}")
        return

    attempts_root = log_root
    if list(attempts_root.glob("attempt_*/cluster_id")):
        raise RuntimeError(
            f"A prior Condor attempt exists for {run_id} {ordering}; "
            f"inspect {attempts_root} before retrying to avoid duplicate jobs"
        )

    result = _remote(
        config,
        "condor_submit",
        "-terse",
        "-maxjobs",
        "1",
        str(submit_path),
    )
    match = re.search(r"(\d+)\.0", result)
    if not match:
        raise RuntimeError(f"Could not parse Condor job ID from: {result!r}")
    job_id = match.group(1)
    (attempt_dir / "cluster_id").write_text(job_id + "\n", encoding="utf-8")
    print(f"{run_id} {ordering}: submitted Condor job {job_id}", flush=True)

    _remote(config, "condor_wait", "-wait", "86400", str(event_log), job_id)
    if not event_log.is_file():
        raise RuntimeError(f"Condor event log is missing: {event_log}")
    terminations = re.findall(
        r"\(\d+\) Normal termination \(return value (-?\d+)\)",
        event_log.read_text(encoding="utf-8", errors="replace"),
    )
    if not terminations or terminations[-1] != "0":
        raise RuntimeError(
            f"Condor job {job_id} did not terminate successfully; "
            f"inspect {attempt_dir}"
        )

    deadline = time.monotonic() + 180
    while time.monotonic() < deadline:
        if output_root.is_file() and output_root.stat().st_size > 0:
            print(f"{run_id} {ordering}: map transferred to {output_root}")
            return
        time.sleep(5)
    raise RuntimeError(
        f"Condor job {job_id} completed but its output did not become visible: "
        f"{output_root}; inspect {attempt_dir}"
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("validate", "run"))
    parser.add_argument("run_id")
    parser.add_argument("ordering", choices=ORDERINGS)
    args = parser.parse_args()
    _prepare(
        args.run_id,
        args.ordering,
        _read_config(),
        validate=args.action == "validate",
    )


if __name__ == "__main__":
    main()
