#include "Algorithms/MR2T2.h"
#include "Manager/Manager.h"
#include "Parameters/ParameterHandlerGeneric.h"

#include "TFile.h"
#include "TLeaf.h"
#include "TMatrixDSym.h"
#include "TTree.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
void require(bool condition, const std::string& message) {
  if (!condition) throw std::runtime_error(message);
}

std::vector<double> effective_covariance(const ParameterHandlerGeneric& cov) {
  std::vector<double> result;
  for (int i = 0; i < cov.GetNumParams(); ++i) {
    if (!cov.IsParFromGroup(i, "Osc") || cov.IsParameterFixed(i)) continue;
    for (int j = 0; j < cov.GetNumParams(); ++j) {
      if (!cov.IsParFromGroup(j, "Osc") || cov.IsParameterFixed(j)) continue;
      result.push_back((*cov.GetThrowMatrix())(i, j) *
                       cov.GetGlobalStepScale() * cov.GetGlobalStepScale() *
                       cov.GetIndivStepScale(i) * cov.GetIndivStepScale(j));
    }
  }
  return result;
}

class RecordingMR2T2 : public MR2T2 {
 public:
  RecordingMR2T2(Manager* manager, ParameterHandlerGeneric& covariance)
      : MR2T2(manager), covariance_(covariance) {}
  const std::vector<double>& LastProposalCovariance() const { return last_proposal_; }

 protected:
  void DoStep() override {
    if (step == stepStart) {
      const auto proposed = covariance_.GetProposed();
      std::vector<double> current;
      double delta_cp = 0., ordering = 0.;
      for (int i = 0; i < covariance_.GetNumParams(); ++i) {
        current.push_back(covariance_.GetParCurr(i));
        if (covariance_.GetParName(i) == "delta_cp") delta_cp = current.back();
        if (covariance_.GetParName(i) == "delm2_23") ordering = current.back();
      }
      covariance_.SetParameters(current);
      double expected = covariance_.GetLikelihood();
      if (multicanonical) {
        expected += multicanonicalHandler->GetMulticanonicalWeight(delta_cp, ordering);
      }
      covariance_.SetParameters(proposed);
      std::cout << "Initial likelihood cached " << logLCurr << " actual " << expected << "\n";
      require(std::isfinite(logLCurr) && std::abs(logLCurr - expected) < 1.e-9,
              "Initial likelihood does not match the starting state");
    }
    last_proposal_ = effective_covariance(covariance_);
    MR2T2::DoStep();
  }

 private:
  ParameterHandlerGeneric& covariance_;
  std::vector<double> last_proposal_;
};

void check_tree(const std::string& path, int expected_entries) {
  TFile file(path.c_str(), "READ");
  require(!file.IsZombie(), "Cannot open " + path);
  auto* tree = file.Get<TTree>("posteriors");
  require(tree && tree->GetEntries() == expected_entries, "Incorrect posterior entries in " + path);
  for (const char* name : {"proposal_source_ordering", "proposal_target_ordering",
                           "proposal_flip_mask", "proposal_accepted", "delm2_23"}) {
    require(tree->GetBranch(name), "Missing branch " + std::string(name));
  }
  int source = -1, target = -1;
  unsigned mask = 0;
  bool accepted = false;
  double ordering = 0.;
  tree->SetBranchAddress("proposal_source_ordering", &source);
  tree->SetBranchAddress("proposal_target_ordering", &target);
  tree->SetBranchAddress("proposal_flip_mask", &mask);
  tree->SetBranchAddress("proposal_accepted", &accepted);
  tree->SetBranchAddress("delm2_23", &ordering);
  unsigned counts[4] = {0, 0, 0, 0};
  int accepted_count = 0, rejected_count = 0;
  int previous = -1;
  for (int row = 0; row < expected_entries; ++row) {
    tree->GetEntry(row);
    require(source >= 0 && source <= 1 && target >= 0 && target <= 1 && mask < 4,
            "Invalid proposal diagnostics");
    const int current = ordering > 0. ? 0 : 1;
    require(current == (accepted ? target : source), "Accepted/rejected ordering mismatch");
    if (row > 0) require(source == previous, "Source ordering does not match previous state");
    previous = current;
    ++counts[mask];
    accepted ? ++accepted_count : ++rejected_count;
  }
  for (unsigned count : counts) require(count > 0, "A flip-mask category was not observed");
  require(accepted_count && rejected_count, "Accepted and rejected proposals were not both observed");
  std::cout << path << ": masks " << counts[0] << " " << counts[1] << " " << counts[2]
            << " " << counts[3] << "; accepted " << accepted_count << ", rejected "
            << rejected_count << "\n";
}

bool run(const std::string& config_path, const std::string& directory, bool exclude, int steps,
         bool umbrella = true, bool invalid = false) {
  const std::string tag = std::string(exclude ? "exclude" : "include_same_order") + "_" +
                          std::to_string(steps) + (umbrella ? "" : "_no_umbrella") +
                          (invalid ? "_invalid" : "");
  const std::string burn = directory + "/" + tag + "_burnin.root";
  const std::string matrix = directory + "/" + tag + "_matrix.root";
  const std::string continuation = directory + "/" + tag + "_continuation.root";
  const YAML::Node initial = YAML::LoadFile(config_path);
  std::vector<double> final_burn_cov;
  std::vector<double> initial_burn_cov;
  bool same_covariance = true;
  for (int phase = 0; phase < 2; ++phase) {
    YAML::Node config = YAML::Clone(initial);
    auto general = config["General"];
    auto mcmc = general["MCMC"];
    auto settings = config["AdaptionOptions"]["Settings"];
    auto block = config["AdaptionOptions"]["Covariance"]["xsec_cov"];
    general["OutputFile"] = phase ? continuation : burn;
    general["Seed"] = (exclude ? 42100 : 42300) + phase;
    mcmc["Seed"] = general["Seed"];
    mcmc["NSteps"] = steps;
    mcmc["InitializeCurrentLikelihood"] = true;
    mcmc["Multicanonical"]["Enabled"] = umbrella;
    settings["ExcludeTriggeredFlips"] = exclude;
    settings["OutputFileName"] = matrix;
    settings["SaveFinalProposalMatrix"] = true;
    block["DoAdaption"] = phase == 0;
    block["UseExternalMatrix"] = phase != 0;
    block["ExternalMatrixFileName"] = matrix;
    block["ExternalMatrixName"] = "xsec_cov_frozen_matrix";
    block["ExternalMeansName"] = "";
    block["ExternalMatrixIncludesIndividualScales"] = true;
    Manager manager(config);
    ParameterHandlerGeneric cov(general["Systematics"]["XsecCovFile"].as<std::vector<std::string>>(), "xsec_cov");
    for (const auto& name : general["Systematics"]["XsecFix"].as<std::vector<std::string>>()) cov.SetFixParameter(name);
    for (const auto& name : general["Systematics"]["OscFix"].as<std::vector<std::string>>()) cov.SetFixParameter(name);
    cov.SetStepScale(mcmc["XsecStepScale"].as<double>());
    cov.SetParameters();
    cov.InitialiseAdaption(config);
    cov.SetParameters();
    RecordingMR2T2 fitter(&manager, cov);
    fitter.AddSystObj(&cov);
    for (int i = 0; i < cov.GetNumParams(); ++i) {
      if (!cov.IsParFromGroup(i, "Osc")) cov.SetFixParameter(i);
    }
    if (phase) {
      require(!cov.GetDoAdaption(), "Continuation unexpectedly adapts");
      fitter.StartFromPreviousFit(burn);
      TFile prior(burn.c_str(), "READ");
      auto* posterior = prior.Get<TTree>("posteriors");
      require(posterior && posterior->GetEntries() > 0, "Missing burn-in posterior");
      posterior->GetEntry(posterior->GetEntries() - 1);
      for (int i = 0; i < cov.GetNumParams(); ++i) {
        auto* leaf = posterior->GetLeaf(cov.GetParName(i).c_str());
        require(leaf && std::abs(leaf->GetValue() - cov.GetParCurr(i)) < 1.e-10,
                "Continuation parameter differs from final burn-in state: " + cov.GetParName(i));
      }
      const auto frozen_cov = effective_covariance(cov);
      require(frozen_cov.size() == final_burn_cov.size(), "Effective covariance size changed");
      for (int i = 0; i < cov.GetNumParams(); ++i) {
        if (cov.IsParFromGroup(i, "Osc") && !cov.IsParameterFixed(i)) {
          std::cout << "Frozen " << cov.GetParName(i) << " matrix " << (*cov.GetThrowMatrix())(i, i)
                    << " global " << cov.GetGlobalStepScale() << " individual " << cov.GetIndivStepScale(i) << "\n";
        }
      }
      for (std::size_t i = 0; i < frozen_cov.size(); ++i) {
        const double scale = std::max({std::abs(frozen_cov[i]), std::abs(final_burn_cov[i]), 1.e-30});
        if (std::abs(frozen_cov[i] - final_burn_cov[i]) > 1.e-8 * scale) {
          std::cerr << "Frozen effective covariance differs at element " << i << ": "
                    << final_burn_cov[i] << " vs " << frozen_cov[i] << "\n";
          same_covariance = false;
        }
      }
    } else {
      require(cov.GetDoAdaption(), "Burn-in is not adaptive");
      cov.RandomConfiguration();
      auto starts = mcmc["StartParameters"].as<std::vector<double>>();
      if (invalid) starts[0] = -1.;
      cov.SetGroupOnlyParameters("Osc", starts);
      std::size_t start_index = 0;
      for (int i = 0; i < cov.GetNumParams(); ++i) {
        if (cov.IsParFromGroup(i, "Osc")) {
          cov.SetParCurrProp(i, cov.GetParProp(i));
          require(start_index < starts.size() && cov.GetParCurr(i) == starts[start_index++],
                  "Reference starting parameter not applied: " + cov.GetParName(i));
        }
      }
      require(start_index == starts.size(), "Unexpected number of oscillation starting parameters");
      initial_burn_cov = effective_covariance(cov);
    }
    if (invalid) {
      try {
        fitter.RunMCMC();
      } catch (const MaCh3Exception& error) {
        require(std::string(error.what()) == "Invalid initial MCMC likelihood",
                "Unexpected exception for invalid initial state");
        std::cout << "Invalid initial state correctly rejected\n";
        return true;
      }
      throw std::runtime_error("Invalid initial state was not rejected");
    }
    fitter.RunMCMC();
    if (phase) require(!cov.GetDoAdaption(), "Continuation enabled adaptation during the fit");
    if (!phase) {
      require(cov.GetAdaptiveHandler()->GetTotalSteps() == steps, "Unexpected adaptation step counter");
      final_burn_cov = fitter.LastProposalCovariance();
      require(initial_burn_cov.size() == 36 && final_burn_cov.size() == 36, "Expected six free oscillation parameters");
      for (std::size_t row = 0; row < 5; ++row) {
        for (std::size_t col = 0; col < 5; ++col) {
          const auto index = row * 6 + col;
          const double scale = std::max({std::abs(initial_burn_cov[index]), std::abs(final_burn_cov[index]), 1.e-30});
          require(std::abs(initial_burn_cov[index] - final_burn_cov[index]) <= 1.e-8 * scale,
                  "Skipped-parameter proposal changed during burn-in");
        }
      }
      for (int i = 0; i < cov.GetNumParams(); ++i) {
        if (cov.IsParFromGroup(i, "Osc") && !cov.IsParameterFixed(i)) {
          std::cout << "Burn " << cov.GetParName(i) << " matrix " << (*cov.GetThrowMatrix())(i, i)
                    << " global " << cov.GetGlobalStepScale() << " individual " << cov.GetIndivStepScale(i) << "\n";
        }
      }
    }
  }
  check_tree(burn, steps);
  check_tree(continuation, steps);
  return same_covariance;
}
}

int main(int argc, char** argv) {
  try {
    require(argc == 3, "Usage: check_frozen_handoff generated-burnin-config output-directory");
    bool passed = true;
    for (int steps : {100, 101}) {
      for (bool exclude : {true, false}) {
        passed = run(argv[1], argv[2], exclude, steps) && passed;
      }
    }
    passed = run(argv[1], argv[2], true, 100, false) && passed;
    passed = run(argv[1], argv[2], true, 100, false, true) && passed;
    require(passed, "Frozen proposal did not exactly match the last burn-in state");
    std::cout << "Both policies passed frozen handoff checks\n";
    return 0;
  } catch (const std::exception& error) {
    std::cerr << "Handoff validation failed: " << error.what() << "\n";
    return 1;
  }
}
