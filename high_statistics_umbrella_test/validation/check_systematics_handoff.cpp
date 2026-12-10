#include "Algorithms/MR2T2.h"
#include "Manager/Manager.h"
#include "Parameters/ParameterHandlerGeneric.h"
#include "ParametersT2K/ParHandlerSkDet_joint.h"

#include "TFile.h"
#include "TLeaf.h"
#include "TTree.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
void require(bool condition, const std::string& message) {
  if (!condition) throw std::runtime_error(message);
}

std::vector<double> effective(const ParameterHandlerBase& cov) {
  std::vector<double> result;
  for (int i = 0; i < cov.GetNumParams(); ++i) {
    for (int j = 0; j < cov.GetNumParams(); ++j) {
      result.push_back((*cov.GetThrowMatrix())(i, j) *
                       cov.GetGlobalStepScale() * cov.GetGlobalStepScale() *
                       cov.GetIndivStepScale(i) * cov.GetIndivStepScale(j));
    }
  }
  return result;
}

class RecordingMR2T2 : public MR2T2 {
 public:
  RecordingMR2T2(Manager* manager, ParameterHandlerBase& xsec, ParameterHandlerBase& skd)
      : MR2T2(manager), xsec_(xsec), skd_(skd) {}
  std::vector<double> last_xsec, last_skd;
 protected:
  void DoStep() override {
    last_xsec = effective(xsec_);
    last_skd = effective(skd_);
    MR2T2::DoStep();
  }
 private:
  ParameterHandlerBase& xsec_;
  ParameterHandlerBase& skd_;
};

void compare(const std::vector<double>& expected, const std::vector<double>& actual,
             const std::string& name) {
  require(expected.size() == actual.size(), name + " matrix size mismatch");
  for (std::size_t i = 0; i < expected.size(); ++i) {
    const double scale = std::max({std::abs(expected[i]), std::abs(actual[i]), 1.e-30});
    require(std::abs(expected[i] - actual[i]) <= 1.e-8 * scale,
            name + " effective covariance mismatch at " + std::to_string(i));
  }
}

void run(const std::string& config_path, const std::string& directory, bool exclude) {
  const std::string tag = exclude ? "exclude" : "include";
  const std::string burn = directory + "/systematics_" + tag + "_burnin.root";
  const std::string matrix = directory + "/systematics_" + tag + "_matrix.root";
  const std::string continuation = directory + "/systematics_" + tag + "_continuation.root";
  std::vector<double> expected_xsec, expected_skd, initial_xsec, initial_skd;
  for (int phase = 0; phase < 2; ++phase) {
    YAML::Node config = YAML::LoadFile(config_path);
    auto general = config["General"];
    auto mcmc = general["MCMC"];
    auto settings = config["AdaptionOptions"]["Settings"];
    general["OutputFile"] = phase ? continuation : burn;
    general["Seed"] = (exclude ? 95300 : 95400) + phase;
    mcmc["Seed"] = general["Seed"];
    mcmc["NSteps"] = 3601;
    mcmc["AutoSave"] = 100;
    settings["StartUpdate"] = 3000;
    settings["StartThrow"] = 3500;
    settings["EndUpdate"] = 3601;
    settings["UpdateStep"] = 100;
    settings["SaveNIterations"] = -1;
    settings["OutputFileName"] = matrix;
    settings["ExcludeTriggeredFlips"] = exclude;
    for (const auto& name : {"xsec_cov", "skd_joint"}) {
      auto block = config["AdaptionOptions"]["Covariance"][name];
      block["DoAdaption"] = phase == 0;
      block["UseExternalMatrix"] = phase != 0;
      block["ExternalMatrixFileName"] = matrix;
      block["ExternalMatrixName"] = std::string(name) + "_frozen_matrix";
      block["ExternalMeansName"] = "";
      block["ExternalMatrixIncludesIndividualScales"] = true;
    }
    Manager manager(config);
    auto systems = general["Systematics"];
    ParameterHandlerGeneric xsec(systems["XsecCovFile"].as<std::vector<std::string>>(), "xsec_cov");
    for (const auto& name : systems["XsecFix"].as<std::vector<std::string>>()) xsec.SetFixParameter(name);
    for (const auto& name : systems["OscFix"].as<std::vector<std::string>>()) xsec.SetFixParameter(name);
    xsec.SetStepScale(mcmc["XsecStepScale"].as<double>());
    xsec.SetParameters();
    xsec.InitialiseAdaption(config);
    xsec.SetParameters();
    ParHandlerSkDet_joint skd(systems["FDCovName"].as<std::string>(), systems["FDCovFile"].as<std::string>());
    skd.SetName("skd_joint");
    skd.SetStepScale(mcmc["SKDetStepScale"].as<double>());
    skd.SetParameters();
    skd.InitialiseAdaption(config);
    skd.SetParameters();
    require(xsec.GetDoAdaption() == !phase && skd.GetDoAdaption() == !phase,
            "Unexpected adaptation state");
    RecordingMR2T2 fitter(&manager, xsec, skd);
    fitter.AddSystObj(&xsec);
    fitter.AddSystObj(&skd);
    if (phase) {
      compare(expected_xsec, effective(xsec), "xsec_cov");
      compare(expected_skd, effective(skd), "skd_joint");
      fitter.StartFromPreviousFit(burn);
      TFile file(burn.c_str(), "READ");
      auto* tree = file.Get<TTree>("posteriors");
      require(tree && tree->GetEntries() == 3601, "Missing burn-in posterior");
      tree->GetEntry(tree->GetEntries() - 1);
      for (const auto* cov : {static_cast<ParameterHandlerBase*>(&xsec), static_cast<ParameterHandlerBase*>(&skd)}) {
        for (int i = 0; i < cov->GetNumParams(); ++i) {
          auto* leaf = tree->GetLeaf(cov->GetParName(i).c_str());
          require(leaf && std::abs(leaf->GetValue() - cov->GetParCurr(i)) < 1.e-10,
                  "Posterior handoff failed for " + cov->GetParName(i));
        }
      }
    } else {
      xsec.RandomConfiguration();
      xsec.SetGroupOnlyParameters("Osc", mcmc["StartParameters"].as<std::vector<double>>());
      for (int i = 0; i < xsec.GetNumParams(); ++i) {
        if (xsec.IsParFromGroup(i, "Osc")) xsec.SetParCurrProp(i, xsec.GetParProp(i));
      }
      initial_xsec = effective(xsec);
      initial_skd = effective(skd);
    }
    fitter.RunMCMC();
    if (!phase) {
      expected_xsec = fitter.last_xsec;
      expected_skd = fitter.last_skd;
      int adapted_xsec = 0, adapted_skd = 0, skipped_osc = 0;
      for (int i = 0; i < xsec.GetNumParams(); ++i) {
        if (xsec.IsParameterFixed(i)) continue;
        const auto index = static_cast<std::size_t>(i) * xsec.GetNumParams() + i;
        const double scale = std::max(std::abs(initial_xsec[index]), 1.e-30);
        const bool changed = std::abs(initial_xsec[index] - expected_xsec[index]) > 1.e-8 * scale;
        if (xsec.IsParFromGroup(i, "Osc") && xsec.GetParName(i) != "delta_cp") {
          std::cout << std::setprecision(12) << "Skipped " << xsec.GetParName(i)
                    << " variance " << initial_xsec[index] << " -> " << expected_xsec[index]
                    << ", relative change " << (expected_xsec[index] - initial_xsec[index]) / scale << "\n";
          ++skipped_osc;
        } else {
          require(changed, "Adaptive xsec/osc width did not change: " + xsec.GetParName(i));
          ++adapted_xsec;
        }
      }
      for (int i = 0; i < skd.GetNumParams(); ++i) {
        if (skd.IsParameterFixed(i)) continue;
        const auto index = static_cast<std::size_t>(i) * skd.GetNumParams() + i;
        const double scale = std::max(std::abs(initial_skd[index]), 1.e-30);
        require(std::abs(initial_skd[index] - expected_skd[index]) > 1.e-8 * scale,
                "Adaptive SK width did not change: " + skd.GetParName(i));
        ++adapted_skd;
      }
      require(skipped_osc == 5, "Expected five skipped free oscillation parameters");
      std::cout << "Changed adaptive widths: xsec/osc " << adapted_xsec << ", SK "
                << adapted_skd << "; skipped oscillation widths " << skipped_osc << "\n";
      TFile file(matrix.c_str(), "READ");
      require(file.Get("xsec_cov_frozen_matrix") && file.Get("skd_joint_frozen_matrix"),
              "Both frozen matrices must coexist");
      std::cout << "Matrices saved: xsec " << xsec.GetNumParams() << ", SK " << skd.GetNumParams() << "\n";
    }
  }
  std::cout << tag << " two-block effective-matrix and posterior handoff passed\n";
}
}

int main(int argc, char** argv) {
  try {
    require(argc == 3, "Usage: check_systematics_handoff config output-directory");
    run(argv[1], argv[2], true);
    run(argv[1], argv[2], false);
    return 0;
  } catch (const std::exception& error) {
    std::cerr << "Systematics handoff failed: " << error.what() << "\n";
    return 1;
  }
}
