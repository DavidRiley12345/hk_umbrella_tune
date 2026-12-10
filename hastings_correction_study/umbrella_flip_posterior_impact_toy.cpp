#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <string>
#include <vector>

namespace {
constexpr double pi = 3.14159265358979323846;
constexpr double centre = 0.5112;
constexpr double dm12 = 7.53e-5;
constexpr double sin12 = 0.307;
constexpr double sin13 = 0.0218;
constexpr double mass0 = 0.002509;
constexpr double theta0 = 0.528;
constexpr double theta_width = 0.03;
constexpr double mass_width = 3e-5;
constexpr double delta_truth = -1.601;
constexpr double delta_kappa = 1.5;
constexpr double proposal_mass = 0.01 * 16.7647456954 * 0.000034;
constexpr double proposal_theta = 0.01 * 63.9700348405 * 0.021;
constexpr double proposal_delta = 0.15;
double ordering_preference_strength = 0;

struct State {
  double mass;
  double theta;
  double delta;
};

double wrap(double x) {
  return std::remainder(x, 2 * pi);
}

double correction(double theta, double delta) {
  return 2 * dm12 * (sin12 + std::cos(delta) * std::sqrt(sin13) *
      std::sqrt(theta / (1 - theta)) * 2 * std::sqrt(sin12 * (1 - sin12)));
}

double log_target(const State& x) {
  if (x.theta <= 0.25 || x.theta >= 0.75) {
    return -std::numeric_limits<double>::infinity();
  }
  const double mass_mean = x.mass > 0 ? mass0 : -mass0 - correction(x.theta, x.delta);
  const double m = (x.mass - mass_mean) / mass_width;
  const double t = (x.theta - theta0) / theta_width;
  const double ordering_log_odds = ordering_preference_strength * std::sin(x.delta - delta_truth);
  const double ordering_log_weight = x.mass < 0
      ? -std::log1p(std::exp(-ordering_log_odds))
      : -std::log1p(std::exp(ordering_log_odds));
  return -0.5 * (m * m + t * t) + delta_kappa * std::cos(x.delta - delta_truth)
      + ordering_log_weight;
}

// Sum the four equally likely inverse-flip paths, including wrapped delta.
double log_proposal(const State& to, const State& from) {
  std::array<double, 4> log_terms;
  int index = 0;
  for (int ordering = 0; ordering < 2; ++ordering) {
    for (int octant = 0; octant < 2; ++octant) {
      const double theta = octant ? 2 * centre - to.theta : to.theta;
      double mass = to.mass;
      if (ordering && (theta <= 0 || theta >= 1)) {
        log_terms[index++] = -std::numeric_limits<double>::infinity();
        continue;
      }
      if (ordering) mass = -mass - correction(theta, to.delta);
      const double m = (mass - from.mass) / proposal_mass;
      const double t = (theta - from.theta) / proposal_theta;
      const double d = wrap(to.delta - from.delta) / proposal_delta;
      log_terms[index++] = -0.5 * (m * m + t * t + d * d);
    }
  }
  const double largest = *std::max_element(log_terms.begin(), log_terms.end());
  if (!std::isfinite(largest)) return largest;
  double sum = 0;
  for (double value : log_terms) sum += std::exp(value - largest);
  return largest + std::log(sum);
}

State propose(const State& x, double n_mass, double n_theta, double n_delta,
              bool ordering, bool octant) {
  State y{x.mass + proposal_mass * n_mass, x.theta + proposal_theta * n_theta,
          wrap(x.delta + proposal_delta * n_delta)};
  if (ordering) {
    if (y.theta <= 0 || y.theta >= 1) {
      y.theta = std::numeric_limits<double>::quiet_NaN();
      return y;
    }
    y.mass = -y.mass - correction(y.theta, y.delta);
  }
  if (octant) y.theta = 2 * centre - y.theta;
  return y;
}

constexpr int n_observables = 10;
using Values = std::array<double, n_observables>;

Values observables(const State& x) {
  return {x.mass < 0 ? 1.0 : 0.0, x.theta, std::cos(x.delta),
          std::sin(x.delta), x.delta > 0 ? 1.0 : 0.0,
          x.mass < 0 && x.delta > 0 ? 1.0 : 0.0,
          x.delta < -pi / 2 ? 1.0 : 0.0,
          x.delta >= -pi / 2 && x.delta < 0 ? 1.0 : 0.0,
          x.delta >= 0 && x.delta < pi / 2 ? 1.0 : 0.0,
          x.delta >= pi / 2 ? 1.0 : 0.0};
}

struct ChainResult {
  Values means{};
  double acceptance = 0;
  long transitions = 0;
};

void step(State& x, double& logp, const State& y, double log_uniform, bool corrected,
          ChainResult& result, bool sample) {
  if (!std::isfinite(y.theta)) return;
  const double next_logp = log_target(y);
  if (!std::isfinite(next_logp)) return;
  double ratio = next_logp - logp;
  if (corrected) ratio += log_proposal(x, y) - log_proposal(y, x);
  if (log_uniform < std::min(0.0, ratio)) {
    if (sample && (x.mass < 0) != (y.mass < 0)) ++result.transitions;
    x = y;
    logp = next_logp;
    if (sample) result.acceptance += 1;
  }
}

}  // namespace

int main(int argc, char** argv) {
  if (argc != 5) {
    std::cerr << "usage: toy replicas burnin recorded_steps ordering_preference_strength\n";
    return 2;
  }
  const int replicas = std::stoi(argv[1]);
  const int burnin = std::stoi(argv[2]);
  const int recorded = std::stoi(argv[3]);
  ordering_preference_strength = std::stod(argv[4]);
  if (replicas < 2 || burnin < 0 || recorded < 1 ||
      !std::isfinite(ordering_preference_strength) || std::abs(ordering_preference_strength) > 10) return 2;
  std::vector<std::array<ChainResult, 3>> results(replicas);
  const auto start = std::chrono::steady_clock::now();
  for (int replica = 0; replica < replicas; ++replica) {
    std::mt19937_64 rng(20261209001ULL + replica);
    std::normal_distribution<double> normal(0, 1);
    std::uniform_real_distribution<double> uniform(0, 1);
    std::array<State, 3> states{{{mass0, theta0, delta_truth}, {mass0, theta0, delta_truth},
                                 {mass0, theta0, delta_truth}}};
    std::array<double, 3> logp{{log_target(states[0]), log_target(states[1]), log_target(states[2])}};
    for (int iteration = 0; iteration < burnin + recorded; ++iteration) {
      const double nm = normal(rng), nt = normal(rng), nd = normal(rng);
      const bool ordering = uniform(rng) < 0.5, octant = uniform(rng) < 0.5;
      const double lu = std::log(uniform(rng));
      const bool sample = iteration >= burnin;
      for (int algorithm = 0; algorithm < 3; ++algorithm) {
        State y;
        if (algorithm == 2 && ordering) {
          y = states[algorithm];
          y.mass = -y.mass - correction(y.theta, y.delta);
        } else {
          y = propose(states[algorithm], nm, nt, nd, algorithm != 2 && ordering,
                      algorithm != 2 && octant);
        }
        step(states[algorithm], logp[algorithm], y, lu, algorithm == 1,
             results[replica][algorithm], sample);
        if (sample) {
          const Values values = observables(states[algorithm]);
          for (int i = 0; i < n_observables; ++i) results[replica][algorithm].means[i] += values[i];
        }
      }
    }
    for (auto& result : results[replica]) {
      for (double& value : result.means) value /= recorded;
      result.acceptance /= recorded;
    }
    if ((replica + 1) % 16 == 0) {
      const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
      std::cerr << "Completed " << replica + 1 << "/" << replicas << " replicas in " << seconds << " s\n";
    }
  }
  const char* names[n_observables] = {"P(IO)", "mean(theta23)", "mean(cos(delta))",
      "mean(sin(delta))", "P(delta>0)", "P(IO and delta>0)",
      "P(delta in [-180,-90))", "P(delta in [-90,0))",
      "P(delta in [0,90))", "P(delta in [90,180))"};
  std::cout << std::setprecision(9);
  std::cout << "replicas=" << replicas << " burnin=" << burnin << " recorded=" << recorded
            << " seed_first=20261209001 ordering_preference_strength=" << ordering_preference_strength << '\n';
  constexpr int integration_bins = 100000;
  double norm = 0, positive = 0, io_positive = 0;
  std::array<double, 4> quadrants{};
  for (int i = 0; i < integration_bins; ++i) {
    const double delta = -pi + (i + 0.5) * 2 * pi / integration_bins;
    const double weight = std::exp(delta_kappa * std::cos(delta - delta_truth));
    norm += weight;
    const int quadrant = std::min(3, static_cast<int>((delta + pi) * 2 / pi));
    quadrants[quadrant] += weight;
    if (delta > 0) {
      positive += weight;
      io_positive += weight / (1 + std::exp(-ordering_preference_strength * std::sin(delta - delta_truth)));
    }
  }
  const double resultant = std::cyl_bessel_i(1.0, delta_kappa) / std::cyl_bessel_i(0.0, delta_kappa);
  const Values truth = {0.5, theta0, resultant * std::cos(delta_truth),
                        resultant * std::sin(delta_truth), positive / norm, io_positive / norm,
                        quadrants[0] / norm, quadrants[1] / norm,
                        quadrants[2] / norm, quadrants[3] / norm};
  std::cout << "observable,truth,original,original_se,corrected,corrected_se,original_minus_corrected,paired_se\n";
  for (int j = 0; j < n_observables; ++j) {
    double a = 0, b = 0, a2 = 0, b2 = 0, diff2 = 0;
    for (const auto& pair : results) {
      a += pair[0].means[j];
      b += pair[1].means[j];
    }
    a /= replicas;
    b /= replicas;
    for (const auto& pair : results) {
      a2 += (pair[0].means[j] - a) * (pair[0].means[j] - a);
      b2 += (pair[1].means[j] - b) * (pair[1].means[j] - b);
      const double diff = pair[0].means[j] - pair[1].means[j] - (a - b);
      diff2 += diff * diff;
    }
    std::cout << names[j] << ',' << truth[j] << ',' << a << ','
              << std::sqrt(a2 / (replicas * (replicas - 1.0))) << ',' << b << ','
              << std::sqrt(b2 / (replicas * (replicas - 1.0))) << ',' << a - b << ','
              << std::sqrt(diff2 / (replicas * (replicas - 1.0))) << '\n';
  }
  for (int algorithm = 0; algorithm < 2; ++algorithm) {
    double accepts = 0, transitions = 0;
    for (const auto& pair : results) {
      accepts += pair[algorithm].acceptance;
      transitions += pair[algorithm].transitions;
    }
    std::cout << (algorithm ? "corrected" : "original") << " acceptance=" << accepts / replicas
              << " mean_transitions=" << transitions / replicas << '\n';
  }
  const double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
  std::cout << "elapsed_seconds=" << elapsed << '\n';
  std::cout << "standalone_observable,truth,standalone,standalone_se,standalone_minus_corrected,paired_se,standalone_minus_original,original_paired_se\n";
  for (int j = 0; j < n_observables; ++j) {
    double mean = 0, corrected_difference = 0, original_difference = 0;
    for (const auto& pair : results) {
      mean += pair[2].means[j];
      corrected_difference += pair[2].means[j] - pair[1].means[j];
      original_difference += pair[2].means[j] - pair[0].means[j];
    }
    mean /= replicas;
    corrected_difference /= replicas;
    original_difference /= replicas;
    double variance = 0, corrected_variance = 0, original_variance = 0;
    for (const auto& pair : results) {
      variance += std::pow(pair[2].means[j] - mean, 2);
      corrected_variance += std::pow(pair[2].means[j] - pair[1].means[j] - corrected_difference, 2);
      original_variance += std::pow(pair[2].means[j] - pair[0].means[j] - original_difference, 2);
    }
    const double denominator = replicas * (replicas - 1.0);
    std::cout << names[j] << ',' << truth[j] << ',' << mean << ','
              << std::sqrt(variance / denominator) << ',' << corrected_difference << ','
              << std::sqrt(corrected_variance / denominator) << ',' << original_difference << ','
              << std::sqrt(original_variance / denominator) << '\n';
  }
  double accepts = 0, transitions = 0;
  for (const auto& pair : results) {
    accepts += pair[2].acceptance;
    transitions += pair[2].transitions;
  }
  std::cout << "standalone acceptance=" << accepts / replicas
            << " mean_transitions=" << transitions / replicas << '\n';
}
