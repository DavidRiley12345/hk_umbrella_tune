import json
from pathlib import Path
import re
import shlex
import subprocess

core = Path("/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/mach3-core")
destination = Path(__file__).resolve().parent
snapshot = destination / "UmbrellaSolver.baseline.cpp"
if not snapshot.exists():
    snapshot.write_text((core / "CLI/Diagnostics/UmbrellaSampling/UmbrellaSolver.cpp").read_text())
original = snapshot.read_text()
harness = (destination.parent / "benchmark/benchmark.cpp").read_text()
prefix = harness[:harness.index("int main()")]
prefix = prefix.replace(str(core / "CLI/Diagnostics/UmbrellaSampling/UmbrellaSolver.cpp"), str(snapshot))
loader = harness[harness.index('    progress("Loading 60'):harness.index('    progress("Full cache requires')]
kernels = original[original.index("std::vector<std::vector<double>> calcFmatrixOnDemand("):original.index("/// A few different convergence checks")]
before = """    std::vector<double> values(n_windows);
    for (size_t s = 0; s < samples[i].size(); ++s) {
      double denominator = 0.0;
      for (size_t j = 0; j < n_windows; ++j) {
        values[j] = evaluateWindow(samples[i][s], windows[j]);
        denominator += values[j] * z_inv[j];
      }
      if (!std::isfinite(denominator) || denominator <= 0.0 ||
          !std::isfinite(1.0 / denominator)) {
        invalid_sample[i] = s;
        break;
      }
      const double inverse_denominator = 1.0 / denominator;"""
after = """    std::vector<double> values(n_windows);
    double inverse_denominator = 0.0;
    for (size_t s = 0; s < samples[i].size(); ++s) {
      if (s == 0 || samples[i][s] != samples[i][s - 1]) {
        double denominator = 0.0;
        for (size_t j = 0; j < n_windows; ++j) {
          values[j] = evaluateWindow(samples[i][s], windows[j]);
          denominator += values[j] * z_inv[j];
        }
        if (!std::isfinite(denominator) || denominator <= 0.0 ||
            !std::isfinite(1.0 / denominator)) {
          invalid_sample[i] = s;
          break;
        }
        inverse_denominator = 1.0 / denominator;
      }"""
if kernels.count(before) != 1:
    raise RuntimeError("Baseline loop changed; cannot apply the isolated duplicate-reuse experiment")
kernels = kernels.replace(before, after)
kernels = kernels.replace(
    "// Recompute each sample's window values instead of retaining the sample-by-window cache.",
    "// Reuse only the immediately preceding sample's window evaluations.")
kernels = re.sub(r"\b(calcFmatrixOnDemand|calcFmatrix)\b",
                 lambda match: "reuse_" + match.group(0), kernels)
(destination / "candidate_kernel.inc").write_text("namespace duplicate_candidate {\n" + kernels + "\n}\n")
source = destination / "compare.cpp"
source.write_text(prefix + '#include "candidate_kernel.inc"\n' +
                  "\nauto load_samples() {\n" + loader +
                  "\nreturn std::make_pair(std::move(windows), std::move(samples));\n}\n" +
                  '#include "experiment.inc"\n')
commands = json.loads((core / "build/compile_commands.json").read_text())
entry = next(e for e in commands if e["file"].endswith("/UmbrellaSolver.cpp"))
arguments = shlex.split(entry["command"])
arguments[arguments.index(entry["file"])] = str(source)
arguments[arguments.index("-o") + 1] = str(destination / "compare.o")
subprocess.run(arguments, cwd=entry["directory"], check=True)
build = core / "build/CLI/Diagnostics/UmbrellaSampling"
link = shlex.split((build / "CMakeFiles/UmbrellaSolver.dir/link.txt").read_text())
link[link.index("CMakeFiles/UmbrellaSolver.dir/UmbrellaSolver.cpp.o")] = str(destination / "compare.o")
link[link.index("-o") + 1] = str(destination / "compare")
subprocess.run(link, cwd=build, check=True)
