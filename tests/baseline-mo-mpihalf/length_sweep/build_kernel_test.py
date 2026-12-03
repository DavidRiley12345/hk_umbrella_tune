import json
from pathlib import Path
import re
import shlex
import subprocess

directory = Path(__file__).resolve().parent
base = directory.parent
core = Path("/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/mach3-core")
tests = directory / "tests"
tests.mkdir(exist_ok=True)
harness = (base / "benchmark/benchmark.cpp").read_text()
prefix = harness[:harness.index("int main()")]
loader = harness[harness.index('    progress("Loading 60'):harness.index('    progress("Full cache requires')]
original = (base / "duplicate_comparison/UmbrellaSolver.baseline.cpp").read_text()
reference = original[original.index("std::vector<std::vector<double>> calcFmatrixOnDemand("):original.index("/// A few different convergence checks")]
reference = re.sub(r"\b(calcFmatrixOnDemand|calcFmatrix)\b",
                   lambda match: "reference_" + match.group(0), reference)
checks = (base / "duplicate_comparison/experiment.inc").read_text().split("int main(")[0]
checks = checks.replace("duplicate_candidate::reuse_calcFmatrixOnDemand", "reference::reference_calcFmatrixOnDemand")
checks = checks.replace("duplicate_candidate::zSolver", "reference::zSolver")
main = r'''
int main() {
  try {
    const Setting setting{"production-16-P-threads", {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15}, 0};
    pin(setting);
    std::ofstream checks(base + "/length_sweep/tests/kernel_checks.csv");
    checkCases(checks);
    auto [windows, samples] = load_samples();
    std::ofstream csv(base + "/length_sweep/tests/kernel_timings.csv");
    csv << "setting,iterations,iteration,seconds,elapsed_seconds\n";
    std::vector<double> result;
    run(setting, 5, windows, samples, csv, result);
    std::ifstream saved(base + "/window_optimization/z_optimized-A.csv");
    std::vector<double> expected;
    size_t index;
    char separator;
    double value;
    while (saved >> index >> separator >> value) {
      if (separator != ',' || index != expected.size()) throw std::runtime_error("Invalid reference vector");
      expected.push_back(value);
    }
    if (expected.size() != windows.size()) throw std::runtime_error("Missing reference vector");
    requireEqual(expected, result, "promoted production kernel versus original five-step result");
    checks << "production-full-data-z-after-5,60,bitwise-equal\n";
    progress("PRODUCTION KERNEL VERIFIED: focused cases and full 120M-sample z vector match bitwise");
    return 0;
  } catch (const std::exception& error) {
    progress(std::string("FAILED: ") + error.what());
    return 1;
  }
}
'''
source = tests / "kernel_test.cpp"
source.write_text(prefix + "\nnamespace reference {\n" + reference + "\n}\n" + checks +
                  "\nauto load_samples() {\n" + loader +
                  "\nreturn std::make_pair(std::move(windows), std::move(samples));\n}\n" + main)
entry = next(e for e in json.loads((core / "build/compile_commands.json").read_text())
             if e["file"].endswith("/UmbrellaSolver.cpp"))
arguments = shlex.split(entry["command"])
arguments[arguments.index(entry["file"])] = str(source)
arguments[arguments.index("-o") + 1] = str(tests / "kernel_test.o")
subprocess.run(arguments, cwd=entry["directory"], check=True)
build = core / "build/CLI/Diagnostics/UmbrellaSampling"
link = shlex.split((build / "CMakeFiles/UmbrellaSolver.dir/link.txt").read_text())
link[link.index("CMakeFiles/UmbrellaSolver.dir/UmbrellaSolver.cpp.o")] = str(tests / "kernel_test.o")
link[link.index("-o") + 1] = str(tests / "kernel_test")
subprocess.run(link, cwd=build, check=True)
