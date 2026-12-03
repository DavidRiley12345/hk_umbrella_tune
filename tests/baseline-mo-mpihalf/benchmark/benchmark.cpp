#define main production_solver_main
#include "/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/mach3-core/CLI/Diagnostics/UmbrellaSampling/UmbrellaSolver.cpp"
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

int main() {
  try {
#ifdef MACH3_WINDOW_COMPARE
    std::mt19937_64 random(12345);
    std::uniform_real_distribution<double> angle(-TMath::Pi(), TMath::Pi());
    std::uniform_real_distribution<double> log_width(-4, 1);
    size_t comparisons = 0;
    for (size_t i = 0; i < 1000000; ++i) {
      const double x = angle(random);
      const double mean = angle(random);
      const double width = std::exp(log_width(random));
      const double before = baseline::GetMulticanonicalWeightGenGaussian(x, mean, width);
      const double after = GetMulticanonicalWeightGenGaussian(x, mean, width);
      if (before != after) throw std::runtime_error("Window output changed in random scalar check");
      ++comparisons;
    }
    for (double width : {0.01, 0.1, 0.25, 0.5, 1.0, 3.0}) {
      for (double mean : {-TMath::Pi(), 0.0, TMath::Pi()}) {
        for (double offset : {-2 * TMath::Pi(), -1.0, 0.0, 1.0, 2 * TMath::Pi()}) {
          const double x = mean + offset;
          if (baseline::GetMulticanonicalWeightGenGaussian(x, mean, width) !=
              GetMulticanonicalWeightGenGaussian(x, mean, width)) {
            throw std::runtime_error("Window output changed at center/wrap boundary");
          }
          ++comparisons;
        }
      }
    }
    progress("Scalar checks passed: " + std::to_string(comparisons) + " bitwise-equal finite outputs");
#endif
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
    progress("Full cache requires 53.64 GiB plus overhead: skipped, exceeds physical RAM");
#ifdef MACH3_WINDOW_COMPARE
    {
    const Setting setting{"16-P-threads", {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15}, 0};
    std::ofstream csv(base + "/window_optimization/timings.csv");
    if (!csv) throw std::runtime_error("Cannot create comparison timings");
    csv << "setting,iterations,iteration,seconds,elapsed_seconds\n";
    std::vector<double> reference;
    std::vector<double> candidate;
    auto label = setting;
    label.name = "baseline-warmup";
    run(label, 1, windows, samples, csv, reference, &baseline::zSolver);
    label.name = "optimized-warmup";
    run(label, 1, windows, samples, csv, candidate);
    if (reference != candidate) throw std::runtime_error("Warmup z differs");
    for (const std::string mode : {"baseline-A", "optimized-A", "optimized-B", "baseline-B"}) {
      label.name = mode;
      std::vector<double> z;
      const bool original = mode.find("baseline") == 0;
      run(label, 5, windows, samples, csv, z, original ? &baseline::zSolver : &zSolver);
      if (mode == "baseline-A") reference = z;
      if (reference != z) throw std::runtime_error("Five-iteration z vector differs");
      std::ofstream saved(base + "/window_optimization/z_" + mode + ".csv");
      saved << std::setprecision(17);
      for (size_t i = 0; i < z.size(); ++i) saved << i << ',' << z[i] << '\n';
    }
    progress("WINDOW COMPARISON COMPLETE: scalar outputs and full-data z vectors match exactly");
    return 0;
    }
#endif
    if (std::getenv("MACH3_PROFILE") != nullptr) {
      const Setting setting{"16-P-threads", {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15}, 0};
      std::ofstream csv(base + "/profile/timings.csv");
      if (!csv) throw std::runtime_error("Cannot create profile timings");
      csv << "setting,iterations,iteration,seconds,elapsed_seconds\n";
      std::vector<double> z;
      run(setting, 1, windows, samples, csv, z);
      std::ofstream(base + "/profile/ready.flag") << getpid() << '\n';
      progress("PROFILE READY: waiting for sampling profiler attachment");
      while (!std::filesystem::exists(base + "/profile/go.flag")) {
        std::this_thread::sleep_for(std::chrono::milliseconds(100));
      }
      run(setting, 5, windows, samples, csv, z);
      progress("PROFILE COMPLETE: five timed iterations, no solved output");
      return 0;
    }
    std::ofstream csv(base + "/benchmark/timings.csv");
    if (!csv) throw std::runtime_error("Cannot create timings.csv");
    csv << "setting,iterations,iteration,seconds,elapsed_seconds\n";
    std::vector<Setting> settings{
      {"1-P-core", {0}, 0},
      {"4-P-cores", {0, 2, 4, 6}, 0},
      {"8-P-cores", {0, 2, 4, 6, 8, 10, 12, 14}, 0},
      {"16-P-threads", {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15}, 0},
      {"20-physical-cores", {0, 2, 4, 6, 8, 10, 12, 14, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27}, 0},
      {"28-all-threads", {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27}, 0},
    };
    std::vector<double> reference;
    for (auto& setting : settings) {
      std::vector<double> z;
      setting.screen_time = run(setting, 3, windows, samples, csv, z);
      if (reference.empty()) reference = z;
      if (z != reference) throw std::runtime_error("Thread settings changed the numerical solution");
    }
    std::stable_sort(settings.begin(), settings.end(),
                     [](const Setting& a, const Setting& b) { return a.screen_time < b.screen_time; });
    progress("Screening complete; running 200 iterations on the two fastest settings");
    std::ofstream summary(base + "/benchmark/results.csv");
    if (!summary) throw std::runtime_error("Cannot create results.csv");
    summary << "setting,screen_seconds_per_iteration,full_seconds_per_iteration,iterations\n";
    reference.clear();
    std::string best;
    double best_time = std::numeric_limits<double>::max();
    for (size_t i = 0; i < 2; ++i) {
      std::vector<double> z;
      const double duration = run(settings[i], 200, windows, samples, csv, z);
      if (reference.empty()) reference = z;
      if (z != reference) throw std::runtime_error("Finalists changed the numerical solution");
      summary << settings[i].name << ',' << settings[i].screen_time << ',' << duration << ",200\n";
      summary.flush();
      std::ofstream saved(base + "/benchmark/z_" + settings[i].name + ".csv");
      saved << std::setprecision(17);
      for (size_t j = 0; j < z.size(); ++j) saved << j << ',' << z[j] << '\n';
      if (duration < best_time) { best_time = duration; best = settings[i].name; }
    }
    rusage usage{};
    getrusage(RUSAGE_SELF, &usage);
    progress("COMPLETE: fastest tested setting " + best + ", " + std::to_string(best_time) +
             " s/iteration; peak RSS " + std::to_string(usage.ru_maxrss / 1024) + " MiB");
    return 0;
  } catch (const std::exception& error) {
    progress(std::string("FAILED: ") + error.what());
    return 1;
  }
}
