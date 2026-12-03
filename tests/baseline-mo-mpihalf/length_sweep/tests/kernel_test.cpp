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


namespace reference {
std::vector<std::vector<double>> reference_calcFmatrixOnDemand(
    const std::vector<double> &z_current,
    const std::vector<WindowConfig> &windows,
    const std::vector<std::vector<double>> &samples,
    bool use_openmp) {
  const size_t n_windows = windows.size();
  if (n_windows == 0 || z_current.size() != n_windows || samples.size() != n_windows) {
    MACH3LOG_ERROR("On-demand F matrix requires matching, non-empty window, sample and z containers.");
    throw MaCh3Exception(__FILE__, __LINE__);
  }
  std::vector<double> z_inv(n_windows);
  for (size_t i = 0; i < n_windows; ++i) {
    if (!std::isfinite(z_current[i]) || z_current[i] <= 0.0 ||
        !std::isfinite(1.0 / z_current[i]) || samples[i].empty()) {
      MACH3LOG_ERROR("On-demand F matrix requires positive finite z and non-empty samples in window {}.", i);
      throw MaCh3Exception(__FILE__, __LINE__);
    }
    z_inv[i] = 1.0 / z_current[i];
    // Validate the bias type before entering the OpenMP region.
    evaluateWindow(windows[i].center, windows[i]);
  }

  std::vector<std::vector<double>> F(n_windows, std::vector<double>(n_windows, 0.0));
  std::vector<size_t> invalid_sample(n_windows);
  for (size_t i = 0; i < n_windows; ++i) invalid_sample[i] = samples[i].size();
  #ifndef MULTITHREAD
  (void)use_openmp;
  #endif
  #ifdef MULTITHREAD
  #pragma omp parallel for schedule(dynamic) if(use_openmp)
  #endif
  // Recompute each sample's window values instead of retaining the sample-by-window cache.
  for (size_t i = 0; i < n_windows; ++i) {
    std::vector<double> values(n_windows);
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
      const double inverse_denominator = 1.0 / denominator;
      // Accumulate this sample's normalized contribution to each F-matrix column.
      for (size_t j = 0; j < n_windows; ++j) {
        F[i][j] += (values[j] * z_inv[i]) * inverse_denominator;
      }
    }
    for (size_t j = 0; j < n_windows; ++j) {
      F[i][j] /= static_cast<double>(samples[i].size());
    }
  }
  // Exceptions must be raised outside the OpenMP region.
  for (size_t i = 0; i < n_windows; ++i) {
    if (invalid_sample[i] != samples[i].size()) {
      MACH3LOG_ERROR("Invalid on-demand F matrix denominator in window {}, sample {}.", i, invalid_sample[i]);
      throw MaCh3Exception(__FILE__, __LINE__);
    }
    for (size_t j = 0; j < n_windows; ++j) {
      if (!std::isfinite(F[i][j])) {
        MACH3LOG_ERROR("Non-finite on-demand F matrix element [{}, {}].", i, j);
        throw MaCh3Exception(__FILE__, __LINE__);
      }
    }
  }
  return F;
}

// Main function to calculate the F matrix from a given set of samples plus weights
std::vector<std::vector<double>> reference_calcFmatrix(std::vector<double> &z_current,
            const std::vector<WindowConfig> &windows,
            const std::vector<std::vector<double>> &samples,
            const std::vector<std::vector<std::vector<double>>> &window_cache,
            bool cache_windows = true, bool use_openmp = true) {
  if (!cache_windows) {
    return reference_calcFmatrixOnDemand(z_current, windows, samples, use_openmp);
  }
  int n_windows = static_cast<int>(windows.size());
  std::vector<std::vector<double>> F(n_windows, std::vector<double>(n_windows, 0.0));

  std::vector<double> z_inv = z_current; // make a copy to avoid modifying the original z_current
  for (size_t i = 0; i < z_current.size(); i++) {
    if (z_current[i] > 0) {
      z_inv[i] = 1.0 / z_current[i];
    } else {
      z_inv[i] = 0.0; // Handle zero or negative z values gracefully
      if (debug_mode) {
        MACH3LOG_WARN("Warning: z_current[{}] is non-positive ({}). Setting its inverse to 0 in F matrix calculation.", i, z_current[i]);
      }
    }
  }
  #ifdef MULTITHREAD
  #pragma omp parallel for schedule(dynamic)
  #endif
  for (int i = 0; i < n_windows; i++) {
    std::vector<double> denominator_cache(samples[i].size(), 0.0);
    for (size_t s = 0; s < samples[i].size(); s++) {
      double denominator = 0.0;
      for (int k = 0; k < n_windows; k++) {
        denominator += window_cache[i][k][s] * z_inv[k];
      }
      denominator_cache[s] = 1 / denominator;
    }

    for (int j = 0; j < n_windows; j++) {
      double sum = 0.0;
      int count = 0;

      for (size_t s = 0; s < samples[i].size(); s++) {
        double sample = samples[i][s];
        double window_j = window_cache[i][j][s];
        double denominator = denominator_cache[s];

        if (denominator > 0) {
          double integrand = (window_j * z_inv[i]) * denominator;
          sum += integrand;
          count++;
        } else if (debug_mode) {
          MACH3LOG_WARN("Denominator is zero for sample {} in window {}, skipping...", sample, i);
        }
      }

      if (debug_mode) {
        MACH3LOG_INFO("F[{}][{}] sum: {}, count: {}", i, j, sum, count);
      }

      if (count > 0) {
        F[i][j] = sum / count;
      }
    }
  }

  return F;
}

// Z-solver function implementing the fixed point matrix iteration algorithm
std::vector<double> zSolver(const std::vector<double> &z_current,
        const std::vector<WindowConfig> &windows,
        const std::vector<std::vector<double>> &samples,
        const std::vector<std::vector<std::vector<double>>> &window_cache,
        bool use_openmp = true, bool verbose = false,
        [[maybe_unused]] int *total_lines = nullptr, bool cache_windows = true) {
  int n_windows = static_cast<int>(windows.size());
  if (verbose && !use_openmp) {
    MACH3LOG_INFO("Using single-threaded computation for F matrix...");
  }

  // F matrix and update z values
  std::vector<double> z_working = z_current;
  std::vector<std::vector<double>> F = reference_calcFmatrix(z_working, windows, samples, window_cache, cache_windows, use_openmp);

  // if (verbose) {
  //     if (total_lines) *total_lines = 1; // Start counting from F matrix
  //     header std::cout << "F matrix:" << std::endl; for (int i = 0; i <
  //     n_windows; i++) {
  //         if (total_lines) (*total_lines)++; // Count each row
  //         std::cout << "[";
  //         for (int j = 0; j < n_windows; j++) {
  //             std::cout << std::setw(10) << std::fixed <<
  //             std::setprecision(5) << F[i][j]; if (j < n_windows - 1)
  //             std::cout << ", ";
  //         }
  //         std::cout << "]" << std::endl;
  //     }
  //     std::cout << std::flush;
  // }

  // Compute z_new = z_current * F
  // could do faster matrix multiplication here?
  std::vector<double> z_new(n_windows, 0.0);
  for (int i = 0; i < n_windows; i++) {
    for (int j = 0; j < n_windows; j++) {
      z_new[i] += z_current[j] * F[j][i];
    }
  }

  /// Normalize z to prevent scale drift and maintain sum(z)=1
  /// @todo: try this with magnitude = 1, the absolute scale doesn't matter but
  /// maybee this condition is preventing elements meeting their required
  /// values? also just try completely disabled
  /// double z_sum = 0.0;
  /// for (int i = 0; i < n_windows; i++) {
  ///    z_sum += z_new[i];
  ///}
  /// if (z_sum > 0) {
  ///   for (int i = 0; i < n_windows; i++) {
  ///        z_new[i] /= z_sum;
  ///    }
  //}

  // normalise the z values so that magnitude of the vector is 1
  double z_magnitude = 0.0;
  for (int i = 0; i < n_windows; i++) {
    z_magnitude += z_new[i] * z_new[i];
  }
  z_magnitude = sqrt(z_magnitude);
  if (z_magnitude > 0) {
    for (int i = 0; i < n_windows; i++) {
      z_new[i] /= z_magnitude;
    }
  }

  return z_new;
}


}
#include <cstring>

void requireEqual(const std::vector<double>& expected, const std::vector<double>& actual,
                  const std::string& context) {
  if (expected.size() != actual.size() ||
      std::memcmp(expected.data(), actual.data(), expected.size() * sizeof(double)) != 0) {
    throw std::runtime_error("Bitwise equality failed: " + context);
  }
}

void requireEqual(const std::vector<std::vector<double>>& expected,
                  const std::vector<std::vector<double>>& actual,
                  const std::string& context) {
  if (expected.size() != actual.size()) throw std::runtime_error("Matrix size changed: " + context);
  for (size_t i = 0; i < expected.size(); ++i) {
    requireEqual(expected[i], actual[i], context + " row " + std::to_string(i));
  }
}

void checkCases(std::ostream& checks) {
  const double next = std::nextafter(0.5, 1.0);
  const std::vector<std::pair<std::string, std::vector<std::vector<double>>>> cases{
    {"single-sample", {{0.1}, {0.1}, {0.1}}},
    {"all-identical", {{-0.5, -0.5, -0.5, -0.5}, {0, 0, 0}, {0.6, 0.6}}},
    {"no-duplicates", {{-0.5, 0, 0.5}, {0.6, -0.3}, {0.2, 0.4, -0.6, 0.8}}},
    {"mixed-runs", {{0.1, 0.1, 0.3, 0.3, 0.3, 0.1}, {0.1, 0.2, 0.2}, {0.2, 0.2, 0.1}}},
    {"nonconsecutive-repeats", {{0.1, 0.3, 0.1}, {0.4, 0.6, 0.4}, {0.7, 0.2, 0.7}}},
    {"adjacent-distinct-doubles", {{0.5, next, next, 0.5}, {next, 0.5}, {0.5, 0.5, next}}},
    {"signed-zero", {{0.0, -0.0, 0.0}, {-0.0, -0.0}, {0.0, -0.0}}},
    {"periodic-boundaries", {{-TMath::Pi(), -TMath::Pi(), TMath::Pi()},
                              {TMath::Pi(), TMath::Pi()}, {-TMath::Pi(), TMath::Pi()}}}
  };
  const std::vector<std::vector<double>> zCases{{0.25, 1.5, 2.0}, {0.9, 0.2, 0.5}};
  const std::vector<std::vector<std::vector<double>>> emptyCache;
  size_t tested = 0;
  for (auto bias : {M3::BiasFunction::kGaussian, M3::BiasFunction::kVonMises,
                    M3::BiasFunction::kGeneralisedGaussian}) {
    std::vector<WindowConfig> windows(3);
    for (size_t i = 0; i < windows.size(); ++i) {
      windows[i].center = (static_cast<double>(i) - 1) * 0.7;
      windows[i].width = 0.6;
      windows[i].vonMises_kappa = 2;
      windows[i].umbrellaBiasFunction = bias;
    }
    for (bool parallel : {false, true}) {
      for (const auto& test : cases) {
        for (const auto& z : zCases) {
          requireEqual(calcFmatrixOnDemand(z, windows, test.second, parallel),
                       reference::reference_calcFmatrixOnDemand(z, windows, test.second, parallel),
                       test.first + " F");
          requireEqual(zSolver(z, windows, test.second, emptyCache, parallel, false, nullptr, false),
                       reference::zSolver(z, windows, test.second, emptyCache, parallel, false, nullptr, false),
                       test.first + " z");
          ++tested;
        }
      }
    }
  }
  checks << "focused-F-and-z-cases," << tested << ",bitwise-equal\n";
  progress("Focused checks passed: " + std::to_string(tested) +
           " cases across all bias functions, serial/OpenMP, and changing z");

  std::vector<WindowConfig> windows(1);
  windows[0].center = 0;
  windows[0].width = 0.25;
  windows[0].umbrellaBiasFunction = M3::BiasFunction::kGeneralisedGaussian;
  const std::vector<double> z{1};
  for (double invalid : {std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity()}) {
    const std::vector<std::vector<double>> samples{{0.0, 0.0, invalid, invalid}};
    bool originalRejected = false;
    bool candidateRejected = false;
    try {
      calcFmatrixOnDemand(z, windows, samples, false);
    } catch (const MaCh3Exception&) {
      originalRejected = true;
    }
    try {
      reference::reference_calcFmatrixOnDemand(z, windows, samples, false);
    } catch (const MaCh3Exception&) {
      candidateRejected = true;
    }
    if (!originalRejected || !candidateRejected) {
      throw std::runtime_error("Non-finite samples must not bypass denominator validation");
    }
  }
  checks << "nonfinite-sample-rejection,2,matching-errors\n";
  progress("Non-finite samples rejected by both implementations as expected");
}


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
