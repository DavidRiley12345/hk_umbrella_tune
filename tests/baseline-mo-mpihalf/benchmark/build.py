import json
from pathlib import Path
import shlex
import subprocess

core = Path("/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/mach3-core")
destination = Path(__file__).resolve().parent
commands = json.loads((core / "build/compile_commands.json").read_text())
entry = next(e for e in commands if e["file"].endswith("/UmbrellaSolver.cpp"))
arguments = shlex.split(entry["command"])
arguments[arguments.index(entry["file"])] = str(destination / "benchmark.cpp")
arguments[arguments.index("-o") + 1] = str(destination / "benchmark.o")
subprocess.run(arguments, cwd=entry["directory"], check=True)
build = core / "build/CLI/Diagnostics/UmbrellaSampling"
link = shlex.split((build / "CMakeFiles/UmbrellaSolver.dir/link.txt").read_text())
link[link.index("CMakeFiles/UmbrellaSolver.dir/UmbrellaSolver.cpp.o")] = str(destination / "benchmark.o")
link[link.index("-o") + 1] = str(destination / "benchmark")
subprocess.run(link, cwd=build, check=True)
