import argparse
import json
import math
from pathlib import Path
import time

import numpy as np
import ROOT

HERE = Path(__file__).resolve().parent
DEFAULT_MANIFEST = Path("/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/length_sweep/run_manifest.json")


def extract(manifest, directory, windows=60):
    directory = Path(directory)
    runs = json.loads(manifest.read_text())
    run = runs["runs"]["100"]
    attempt = next(a for a in reversed(run["attempts"]) if a["status"] == "complete")
    if run["selection"]["total_entries"] != 120000000:
        raise RuntimeError("Expected 120M full-data solution")
    source = Path(attempt["output_file"])
    metadata = directory / "metadata.json"
    if metadata.exists():
        saved = json.loads(metadata.read_text())
        if Path(saved["input"]).resolve() != source.resolve() or saved["windows"] != windows:
            raise RuntimeError("Requested input differs from cached summary")
        stat = Path(saved["input"]).stat()
        if (saved["input_bytes"], saved["input_mtime_ns"]) != (stat.st_size, stat.st_mtime_ns):
            raise RuntimeError("Cached summary's input changed")
        print("Reusing completed immutable summary", metadata, flush=True)
        return
    if directory.exists() and any(directory.iterdir()):
        raise RuntimeError("Partial cache exists: inspect it before choosing a new directory")
    ROOT.gROOT.SetBatch(True)
    with ROOT.TFile.Open(str(source)) as file:
        if file.IsZombie() or file.TestBit(ROOT.TFile.kRecovered):
            raise RuntimeError("Invalid source ROOT file")
        z = []
        for i in range(60):
            graph = file.Get(f"Umbrealla/z_evolution_window_{i}")
            if not graph or graph.GetN() < 1:
                raise RuntimeError("Missing full-precision final normalization")
            z.append(float(graph.GetPointY(graph.GetN()-1)))
        config = file.Get("Umbrella_Config")
        config_text = "\n".join(str(line.GetString()) for line in config.GetListOfLines())
    if not np.all(np.isfinite(z)) or min(z) <= 0:
        raise RuntimeError("Invalid saved normalizations")
    centers = [w["center"] for w in run["selection"]["windows"]]
    if not np.allclose(centers, np.linspace(-math.pi, math.pi, 60, endpoint=False), atol=1e-12):
        raise RuntimeError("Unexpected window centers")
    directory.mkdir(parents=True, exist_ok=True)
    delta_edges = np.linspace(-math.pi, math.pi, 4097)
    endpoint = np.geomspace(2e-15, .02, 384)
    sin_edges = np.unique(np.r_[-1., -1+endpoint, np.linspace(-.98,.98,3329), 1-endpoint[::-1], 1.])
    jmax = 1/(6*math.sqrt(3))
    j_edges = np.linspace(-jmax, jmax, 4097)
    np.savez(directory / "axes.npz", delta_cp=delta_edges, sin_delta_cp=sin_edges, jarlskog=j_edges)
    ROOT.gInterpreter.AddIncludePath(str(HERE))
    ROOT.gInterpreter.Declare('#include "scan.cpp"')
    vectors = [ROOT.std.vector("double")(e.tolist()) for e in [delta_edges, sin_edges, j_edges]]
    start = time.monotonic()
    ROOT.precision.scan(str(source), str(directory), *vectors,
                        ROOT.std.vector("double")(z), ROOT.std.vector("double")(centers), windows)
    stat = source.stat()
    metadata.write_text(json.dumps(dict(
        input=str(source), input_bytes=stat.st_size, input_mtime_ns=stat.st_mtime_ns,
        manifest=str(manifest), entries=windows*2000000, windows=windows,
        base_block_entries=10000, job_entries=400000, jobs_per_window=5,
        entries_per_window=2000000, z=z, centers=centers, width=.25, beta=1,
        saved_umbrella_config=config_text, scan_seconds=time.monotonic()-start,
        jarlskog="sqrt(s12*(1-s12)*s23*(1-s23)*s13)*(1-s13)*sin(delta_cp); s_ij = sin(theta_ij)^2",
    ), indent=2))
    print("Completed summary", metadata, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--cache", type=Path, default=HERE / "cache")
    args = parser.parse_args()
    extract(args.manifest, args.cache)
