from datetime import datetime
import os
from pathlib import Path
import subprocess
import time

directory = Path(__file__).resolve().parent
logs = directory.parent / "log"
raw = logs / "benchmark_progress.log"
live = logs / "benchmark.log"
if raw.exists() or live.exists():
    raise RuntimeError("Benchmark logs already exist; refusing to overwrite")
environment = dict(os.environ, OMP_NUM_THREADS="28", OMP_DYNAMIC="FALSE",
                   OMP_PROC_BIND="FALSE")
environment.pop("OMP_PLACES", None)
with raw.open("x") as output, live.open("x") as human:
    process = subprocess.Popen([str(directory / "benchmark")], stdout=output,
                               stderr=subprocess.STDOUT, env=environment)
    position = 0
    latest = "Starting benchmark"
    started = time.monotonic()
    while True:
        try:
            process.wait(timeout=30)
        except subprocess.TimeoutExpired:
            pass
        with raw.open() as stream:
            stream.seek(position)
            new = stream.read()
            position = stream.tell()
        if new:
            print(new, end="", flush=True)
            human.write(new)
            latest = new.strip().splitlines()[-1]
        if process.poll() is not None:
            human.flush()
            if process.returncode:
                raise RuntimeError(f"Benchmark failed with exit code {process.returncode}; see {raw}")
            break
        stamp = datetime.now().strftime("%F %T")
        status = Path(f"/proc/{process.pid}/status").read_text()
        rss = next(line.split(":", 1)[1].strip() for line in status.splitlines()
                   if line.startswith("VmRSS:"))
        message = (
            f"{stamp} | RUNNING pid={process.pid} | elapsed "
            f"{(time.monotonic() - started) / 60:.1f} min | RSS {rss} | latest: {latest}\n"
        )
        print(message, end="", flush=True)
        human.write(message)
        human.flush()
