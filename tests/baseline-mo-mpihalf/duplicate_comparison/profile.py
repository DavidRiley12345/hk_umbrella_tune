import os
from pathlib import Path
import subprocess
import time

experiment = Path(__file__).resolve().parent
base = experiment.parent
directory = experiment / "profile"
perf = base / "profile/tools/usr/bin/perf"
logs = base / "log"
if directory.exists():
    raise RuntimeError(f"Refusing to overwrite existing profile: {directory}")
environment = dict(os.environ, OMP_PROC_BIND="FALSE", OMP_NUM_THREADS="16", OMP_DYNAMIC="FALSE")
environment.pop("OMP_PLACES", None)
with (logs / "duplicate_profile_iterations.log").open("x") as output:
    target = subprocess.Popen([str(experiment / "compare"), "--method", "profile"],
                              stdout=output, stderr=subprocess.STDOUT, env=environment)
    record = None
    stats = None
    try:
        while not (directory / "ready.flag").exists():
            if target.poll() is not None:
                raise RuntimeError(f"Profile target exited before ready: {target.returncode}")
            print("Preparing duplicate-reuse profile: loading samples / one warm-up iteration", flush=True)
            time.sleep(10)
        with (logs / "duplicate_perf_record.log").open("x") as record_log, (logs / "duplicate_perf_stat.log").open("x") as stat_log:
            record = subprocess.Popen(
                [str(perf), "record", "-e", "cpu-clock:u", "-F", "99",
                 "--call-graph", "dwarf,8192", "-p", str(target.pid),
                 "-o", str(directory / "perf.data")],
                stdout=record_log, stderr=subprocess.STDOUT,
            )
            stats = subprocess.Popen(
                [str(perf), "stat", "-p", str(target.pid),
                 "-e", "task-clock,cpu_core/cycles/u,cpu_core/instructions/u,cpu_core/cache-misses/u,cpu_core/branches/u,cpu_core/branch-misses/u"],
                stdout=stat_log, stderr=subprocess.STDOUT,
            )
            time.sleep(2)
            if record.poll() is not None or stats.poll() is not None:
                raise RuntimeError("Profiler failed to attach; inspect duplicate perf logs")
            (directory / "go.flag").touch()
            print(f"Sampling ten duplicate-reuse iterations on 16 P-core threads, PID {target.pid}", flush=True)
            while target.poll() is None:
                try:
                    target.wait(timeout=15)
                except subprocess.TimeoutExpired:
                    lines = (logs / "duplicate_profile_iterations.log").read_text().splitlines()
                    print(lines[-1], flush=True)
            if target.returncode:
                raise RuntimeError(f"Target failed with exit code {target.returncode}")
            if record.wait(timeout=60) or stats.wait(timeout=60):
                raise RuntimeError("perf reported failure")
        for name, options in (
            ("flat.txt", ["--no-children", "--call-graph", "none"]),
            ("callers.txt", ["--children", "--call-graph", "graph,0.5,caller"]),
        ):
            with (directory / name).open("x") as report:
                subprocess.run(
                    [str(perf), "report", "--stdio", "--percent-limit", "0.5",
                     "-i", str(directory / "perf.data"), *options],
                    stdout=report, stderr=subprocess.STDOUT, check=True,
                )
        print(f"Profile complete: {directory}", flush=True)
    finally:
        for process in (record, stats, target):
            if process is not None and process.poll() is None:
                process.terminate()
                process.wait(timeout=30)
