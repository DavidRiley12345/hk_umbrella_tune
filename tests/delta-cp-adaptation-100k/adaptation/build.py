import json
from pathlib import Path
import shlex
import subprocess

core = Path("/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/mach3-core")
directory = Path(__file__).resolve().parent
entry = next(e for e in json.loads((core / "build/compile_commands.json").read_text())
             if e["file"].endswith("/CLI/Diagnostics/DiagMCMC.cpp"))
arguments = shlex.split(entry["command"])
arguments[arguments.index(entry["file"])] = str(directory / "diagnose.cpp")
arguments[arguments.index("-o") + 1] = str(directory / "diagnose.o")
subprocess.run(arguments, cwd=entry["directory"], check=True)
build = core / "build/CLI/Diagnostics"
link = shlex.split((build / "CMakeFiles/DiagMCMC.dir/link.txt").read_text())
link[link.index("CMakeFiles/DiagMCMC.dir/DiagMCMC.cpp.o")] = str(directory / "diagnose.o")
link[link.index("-o") + 1] = str(directory / "diagnose")
subprocess.run(link, cwd=build, check=True)
