#define main production_solver_main
#include "/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/duplicate_comparison/UmbrellaSolver.baseline.cpp"
#undef main

#include <fstream>
#include <sched.h>
#include <sys/resource.h>
#include <thread>
#include <unistd.h>
#include <random>
#include "TLeaf.h"

#ifdef MACH3_WINDOW_COMPARE
#include "/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/window_optimization/baseline_kernel.inc"
#endif

namespace {
using Clock = std::chrono::steady_clock;
const std::string base = "/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf";

double seconds(Clock::time_point start) {
  return std::chrono::duration<double>(Clock::now() - start).count();
}

void progress(const std::string& message) {
  const auto now = std::chrono::system_clock::to_time_t(std::chrono::system_clock::now());
  std::cout << std::put_time(std::localtime(&now), "%F %T") << " | " << message << std::endl;
}

struct Setting {
  std::string name;
  std::vector<int> cpus;
  double screen_time = 0;
};

void pin(const Setting& setting) {
  omp_set_dynamic(0);
  omp_set_num_threads(static_cast<int>(setting.cpus.size()));
  int failed = 0;
  #pragma omp parallel reduction(+:failed)
  {
    cpu_set_t mask;
    CPU_ZERO(&mask);
    CPU_SET(setting.cpus.at(static_cast<size_t>(omp_get_thread_num())), &mask);
    if (sched_setaffinity(0, sizeof(mask), &mask) != 0) ++failed;
  }
  if (failed) throw std::runtime_error("CPU pinning failed for " + setting.name);
}

double run(const Setting& setting, int iterations,
           const std::vector<WindowConfig>& windows,
           const std::vector<std::vector<double>>& samples,
           std::ofstream& csv, std::vector<double>& final_z,
           decltype(&zSolver) step = &zSolver) {
  pin(setting);
  const std::vector<std::vector<std::vector<double>>> empty_cache;
  std::vector<double> z(windows.size(), 1.0);
  const auto start = Clock::now();
  auto last_update = start;
  double timed = 0;
  progress("START " + setting.name + ": " + std::to_string(iterations) + " iterations");
  for (int iteration = 0; iteration < iterations; ++iteration) {
    const auto tick = Clock::now();
    z = step(z, windows, samples, empty_cache, true, false, nullptr, false);
    const double duration = seconds(tick);
    timed += duration;
    csv << setting.name << ',' << iterations << ',' << iteration + 1 << ','
        << std::setprecision(12) << duration << ',' << seconds(start) << '\n';
    csv.flush();
    if (iteration == 0 || seconds(last_update) >= 30 || iteration + 1 == iterations) {
      std::ostringstream line;
      line << setting.name << " | " << iteration + 1 << '/' << iterations
           << " | " << std::fixed << std::setprecision(2) << timed / (iteration + 1)
           << " s/iteration | elapsed " << timed / 60 << " min | ETA "
           << (iterations - iteration - 1) * timed / (iteration + 1) / 60 << " min";
      progress(line.str());
      last_update = Clock::now();
    }
    for (double value : z) {
      if (!std::isfinite(value) || value <= 0) throw std::runtime_error("Invalid z");
    }
  }
  final_z = z;
  return timed / iterations;
}
}

#include "candidate_kernel.inc"

auto load_samples() {
    progress("Loading 60 combined windows, all 120M samples; no burn-in or thinning");
    const auto load_start = Clock::now();
    std::vector<WindowConfig> windows;
    std::vector<std::vector<double>> samples;
    for (int i = 0; i < 60; ++i) {
      const auto path = base + "/combined/window_" + std::to_string(i) + ".root";
      std::unique_ptr<TFile> file(TFile::Open(path.c_str(), "READ"));
      if (!file || file->IsZombie()) throw std::runtime_error("Cannot open " + path);
      auto* tree = file->Get<TTree>("posteriors");
      auto* macro = file->Get<TMacro>("MaCh3_Config");
      if (!tree || !macro || tree->GetEntries() != 2000000) {
        throw std::runtime_error("Invalid combined input " + path);
      }
      std::stringstream text;
      for (auto* object : *macro->GetListOfLines()) {
        text << static_cast<TObjString*>(object)->GetString().Data() << '\n';
      }
      const auto node = YAML::Load(text.str())["General"]["MCMC"]["Multicanonical"]["Umbrella"];
      WindowConfig window{};
      window.name = "window_" + std::to_string(i);
      window.center = node["UmbrellaMean"].as<double>();
      window.width = node["UmbrellaWidth"].as<double>();
      if (node["UmbrellaBiasFunction"].as<std::string>() != "generalisedGaussian") {
        throw std::runtime_error("Unexpected bias");
      }
      window.umbrellaBiasFunction = M3::BiasFunction::kGeneralisedGaussian;
      window.vonMises_kappa = -1;
      windows.push_back(window);
      samples.emplace_back(static_cast<size_t>(tree->GetEntries()));
      double value = 0;
      tree->SetBranchStatus("*", false);
      tree->SetBranchStatus("delta_cp", true);
      if (tree->SetBranchAddress("delta_cp", &value) < 0) throw std::runtime_error("Missing delta_cp");
      for (Long64_t entry = 0; entry < tree->GetEntries(); ++entry) {
        if (tree->GetEntry(entry) <= 0 || !std::isfinite(value)) {
          throw std::runtime_error("Unreadable sample");
        }
        if (entry == 0 && value != tree->GetLeaf("delta_cp")->GetValue()) {
          throw std::runtime_error("Observable branch address was not bound");
        }
        samples.back()[static_cast<size_t>(entry)] = value;
      }
      const auto bounds = std::minmax_element(samples.back().begin(), samples.back().end());
      if (*bounds.first == *bounds.second) throw std::runtime_error("Constant observable sample buffer");
      if ((i + 1) % 10 == 0) progress("Loaded " + std::to_string(i + 1) + "/60 windows");
    }
    progress("Loading finished in " + std::to_string(seconds(load_start)) + " seconds");

return std::make_pair(std::move(windows), std::move(samples));
}
#include "experiment.inc"
