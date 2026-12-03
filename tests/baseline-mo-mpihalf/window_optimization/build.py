import json
import re
from pathlib import Path
import shlex
import subprocess

core = Path("/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/mach3-core")
destination = Path(__file__).resolve().parent
source = destination.parent / "benchmark/benchmark.cpp"
baseline = (destination / "UmbrellaSolver.baseline.cpp").read_text()
scalars = baseline[baseline.index("double gaussianWindow("):baseline.index("// A sub calculation")]
kernels = baseline[baseline.index("std::vector<std::vector<double>> calcFmatrixOnDemand("):baseline.index("/// A few different convergence checks")]
kernel = re.sub(r"\b(evaluateWindow|calcFmatrixOnDemand|calcFmatrix)\b",
                lambda match: "baseline_" + match.group(0), scalars + kernels)
(destination / "baseline_kernel.inc").write_text("namespace baseline {\n" + kernel + "\n}\n")
commands = json.loads((core / "build/compile_commands.json").read_text())
entry = next(e for e in commands if e["file"].endswith("/UmbrellaSolver.cpp"))
arguments = shlex.split(entry["command"])
arguments[arguments.index(entry["file"])] = str(source)
arguments[arguments.index("-o") + 1] = str(destination / "compare.o")
arguments.insert(1, "-DMACH3_WINDOW_COMPARE")
subprocess.run(arguments, cwd=entry["directory"], check=True)
build = core / "build/CLI/Diagnostics/UmbrellaSampling"
link = shlex.split((build / "CMakeFiles/UmbrellaSolver.dir/link.txt").read_text())
link[link.index("CMakeFiles/UmbrellaSolver.dir/UmbrellaSolver.cpp.o")] = str(destination / "compare.o")
link[link.index("-o") + 1] = str(destination / "compare")
subprocess.run(link, cwd=build, check=True)
