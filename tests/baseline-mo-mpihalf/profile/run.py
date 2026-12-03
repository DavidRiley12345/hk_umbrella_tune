import os
from pathlib import Path
import subprocess
import time

directory = Path(__file__).resolve().parent
base = directory.parent
perf = directory / "tools/usr/bin/perf"
logs = base / "log"
for name in ("ready.flag", "go.flag", "perf.data"):
    if (directory / name).exists():
        raise RuntimeError(f"Existing profile state: {name}")
environment = dict(os.environ, MACH3_PROFILE="1", OMP_PROC_BIND="FALSE",
                   OMP_NUM_THREADS="16", OMP_DYNAMIC="FALSE")
environment.pop("OMP_PLACES", None)
with (logs / "profile_iterations.log").open("x") as output:
    target = subprocess.Popen([str(base / "benchmark/benchmark")], stdout=output,
                              stderr=subprocess.STDOUT, env=environment)
    record = None
    stats = None
    try:
        while not (directory / "ready.flag").exists():
            if target.poll() is not None:
                raise RuntimeError(f"Profile target exited before ready: {target.returncode}")
            print("Preparing profile: loading samples / one warm-up iteration", flush=True)
            time.sleep(15)
        with (logs / "perf_record.log").open("x") as record_log, (logs / "perf_stat.log").open("x") as stat_log:
            record = subprocess.Popen(
                [str(perf), "record", "-e", "cpu-clock:u", "-F", "49",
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
                raise RuntimeError("Profiler failed to attach; inspect perf logs")
            (directory / "go.flag").touch()
            print(f"Sampling five iterations on 16 P-core threads, PID {target.pid}", flush=True)
            while target.poll() is None:
                try:
                    target.wait(timeout=30)
                except subprocess.TimeoutExpired:
                    lines = (logs / "profile_iterations.log").read_text().splitlines()
                    print(lines[-1], flush=True)
            if target.returncode:
                raise RuntimeError(f"Target failed with exit code {target.returncode}")
            if record.wait(timeout=60) or stats.wait(timeout=60):
                raise RuntimeError("perf reported failure")
        for name, options in (
            ("flat.txt", ["--no-children"]),
            ("callers.txt", ["--children"]),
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
