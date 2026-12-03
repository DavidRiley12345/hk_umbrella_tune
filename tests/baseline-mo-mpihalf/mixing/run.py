import csv
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import resource
import subprocess

BASE = Path(__file__).resolve().parent
SOURCE = Path("/data/neutrino02/driley/CC_backups/stat_only/MO_mpihalf")


def partition(cpu):
    results = []
    for index in range(cpu - 16, 300, 2):
        window, job = divmod(index, 5)
        name = f"window_{window:03d}_job_{job}"
        local = BASE / "diagnostics" / (name + ".root")
        source = SOURCE / f"parallel_window_{window}_job_{job}.root"
        if not source.is_file():
            raise RuntimeError(f"Missing input: {source}")
        if not local.exists():
            local.symlink_to(source)
        if local.resolve() != source.resolve():
            raise RuntimeError(f"Unexpected symlink: {local}")
        summary = BASE / "diagnostics" / (name + ".csv")
        output = BASE / "diagnostics" / (name + "_Mixing.root")
        if not (summary.is_file() and output.is_file()):
            if summary.exists() or output.exists():
                raise RuntimeError(f"Partial output requires inspection: {name}")
            with (BASE / "log" / (name + ".log")).open("x") as stream:
                subprocess.run(["taskset", "-c", str(cpu), str(BASE / "diagnose"),
                                str(local), str(summary)],
                               env=dict(os.environ, OMP_NUM_THREADS="1"),
                               stdout=stream, stderr=subprocess.STDOUT, check=True)
        with summary.open() as stream:
            rows = list(csv.DictReader(stream))
        if len(rows) != 6 or any(int(r["n"]) != 400000 for r in rows):
            raise RuntimeError(f"Unexpected output: {name}")
        results.extend(dict(window=window, job=job, **row) for row in rows)
        if index % 20 < 2:
            print(f"CPU {cpu}: completed index {index}/300", flush=True)
    return results


def main():
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    os.sched_setaffinity(0, {16, 17})
    (BASE / "results").mkdir(exist_ok=True)
    destination = BASE / "results/job_metrics.csv"
    if destination.exists():
        raise RuntimeError("Refusing to overwrite job metrics")
    with ThreadPoolExecutor(max_workers=2) as pool:
        rows = [r for part in pool.map(partition, [16, 17]) for r in part]
    rows.sort(key=lambda r: (r["window"], r["job"], r["parameter"]))
    with destination.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Saved {len(rows)} parameter/job rows", flush=True)


if __name__ == "__main__":
    main()
