#include "Parameters/AdaptiveMCMCHandler.h"

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
class AdaptationFixture {
 public:
  explicit AdaptationFixture(bool shared, bool exclude_flips) : matrix(2) {
    YAML::Node config = YAML::Load(R"(
AdaptionOptions:
  Settings:
    OutputFileName: unused.root
    UseRobbinsMonro: true
    TargetAcceptance: 0.23
    StartThrow: 0
    StartUpdate: 0
    EndUpdate: 1000
    UpdateStep: 10
  Covariance:
    test:
      DoAdaption: true
      MatrixBlocks: []
)");
    config["AdaptionOptions"]["Settings"]["SharedOrderingScale"] = shared;
    config["AdaptionOptions"]["Settings"]["ExcludeTriggeredFlips"] = exclude_flips;
    matrix.UnitMatrix();
    if (!handler.InitFromConfig(config, "test", &names, &values, &fixed, &skipped, &matrix, 1.0)) {
      throw std::runtime_error("Failed to initialize adaptive handler");
    }
    handler.SetTotalSteps(100);
  }

  std::vector<std::string> names{"delta_cp", "delm2_23"};
  std::vector<double> values{0.0, 0.0025};
  std::vector<double> fixed{1.0, 1.0};
  std::vector<bool> skipped{false, true};
  TMatrixDSym matrix;
  AdaptiveMCMCHandler handler;
};

void Require(bool condition, const std::string& message) {
  if (!condition) {
    throw std::runtime_error(message);
  }
}
}

int main() {
  try {
    for (int ordering = 0; ordering < 2; ++ordering) {
      AdaptationFixture accepted(true, false);
      const double initial = accepted.handler.GetAdaptionScale();
      accepted.handler.IncrementAcceptedSteps();
      accepted.handler.UpdateRobbinsMonroScale(ordering, ordering, ordering, true);
      const double updated = accepted.handler.GetAdaptionScale();
      Require(updated > initial, "Accepted same-order flip did not increase shared scale");
      accepted.handler.SelectOrderingScale(1 - ordering);
      Require(accepted.handler.GetAdaptionScale() == updated, "Shared scale changed when selecting ordering");

      AdaptationFixture rejected(true, false);
      const double rejected_initial = rejected.handler.GetAdaptionScale();
      rejected.handler.UpdateRobbinsMonroScale(ordering, ordering, ordering, false);
      Require(rejected.handler.GetAdaptionScale() < rejected_initial, "Rejected same-order proposal did not decrease scale");

      AdaptationFixture cross_ordering(true, false);
      const double cross_initial = cross_ordering.handler.GetAdaptionScale();
      cross_ordering.handler.IncrementAcceptedSteps();
      cross_ordering.handler.UpdateRobbinsMonroScale(ordering, 1 - ordering, 1 - ordering, true);
      Require(cross_ordering.handler.GetAdaptionScale() == cross_initial, "Cross-order proposal changed shared scale");

      AdaptationFixture excluded(true, true);
      const double excluded_initial = excluded.handler.GetAdaptionScale();
      excluded.handler.IncrementAcceptedSteps();
      excluded.handler.UpdateRobbinsMonroScale(ordering, ordering, ordering, true);
      Require(excluded.handler.GetAdaptionScale() == excluded_initial, "Excluded flip changed shared scale");
    }

    AdaptationFixture separate(false, true);
    const double separate_initial = separate.handler.GetAdaptionScale();
    separate.handler.IncrementAcceptedSteps();
    separate.handler.UpdateRobbinsMonroScale(0, 0, 0, false);
    Require(separate.handler.GetAdaptionScale() > separate_initial, "Accepted proposal did not update its ordering scale");
    separate.handler.SelectOrderingScale(1);
    Require(separate.handler.GetAdaptionScale() == separate_initial, "Other ordering scale changed");
    std::cout << "Ordering-aware Robbins-Monro regression checks passed\n";
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}