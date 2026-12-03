#!/usr/bin/env python3
"""Build the existing solver feature source using the configured target flags."""

import hashlib
import json
import shlex
import subprocess
from pathlib import Path


HERE = Path(__file__).resolve().parent
CORE = Path("/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/mach3-core")
TARGET = CORE / "build/CLI/Diagnostics/UmbrellaSampling"
SOURCE = "CLI/Diagnostics/UmbrellaSampling/UmbrellaSolver.cpp"
BUILD = HERE / "build"


def main():
    BUILD.mkdir(exist_ok=True)
    binary = BUILD / "UmbrellaSolver"
    if binary.exists():
        raise FileExistsError(binary)
    commit = subprocess.check_output(
        ["git", "-C", str(CORE), "rev-parse", "feature-solver-memory"], text=True
    ).strip()
    source = BUILD / "UmbrellaSolver.cpp"
    source.write_bytes(subprocess.check_output(
        ["git", "-C", str(CORE), "show", f"{commit}:{SOURCE}"]
    ))
    flags = {}
    for line in (TARGET / "CMakeFiles/UmbrellaSolver.dir/flags.make").read_text().splitlines():
        if line.startswith(("CXX_DEFINES =", "CXX_INCLUDES =", "CXX_FLAGS =")):
            name, value = line.split("=", 1)
            flags[name.strip()] = shlex.split(value)
    link = shlex.split((TARGET / "CMakeFiles/UmbrellaSolver.dir/link.txt").read_text())
    obj = BUILD / "UmbrellaSolver.cpp.o"
    compile_cmd = [link[0], *flags["CXX_DEFINES"], *flags["CXX_INCLUDES"],
                   *flags["CXX_FLAGS"], "-c", str(source), "-o", str(obj)]
    link = [str(obj) if arg == "CMakeFiles/UmbrellaSolver.dir/UmbrellaSolver.cpp.o"
            else str(binary) if arg == "UmbrellaSolver"
            else str((TARGET / arg).resolve()) if arg.startswith("../../../")
            else arg for arg in link]
    for cmd in (compile_cmd, link):
        print(shlex.join(cmd), flush=True)
        subprocess.run(cmd, check=True)
    (BUILD / "provenance.json").write_text(json.dumps({
        "source_commit": commit, "source_branch": "feature-solver-memory",
        "source_path": SOURCE, "source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
        "binary_sha256": hashlib.sha256(binary.read_bytes()).hexdigest(),
        "compile": compile_cmd, "link": link,
        "note": "Unmodified feature-branch solver source; existing configured headers and libraries reused read-only.",
    }, indent=2) + "\n")


if __name__ == "__main__":
    main()
