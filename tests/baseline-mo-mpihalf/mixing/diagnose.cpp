#include "Fitters/Processing/MCMCProcessor.h"
#include <fstream>
#include <iomanip>

class MixingProcessor : public MCMCProcessor {
public:
  explicit MixingProcessor(const std::string& path) : MCMCProcessor(path) {}

  void Run(const std::string& csv) {
    PrepareDiagMCMC();
    AutoCorrelation_FFT();
    std::ofstream out(csv);
    if (!out) throw std::runtime_error("Cannot create mixing summary");
    out << "parameter,n,mean,sd,mean_accProb,state_change_fraction,dcp_change_fraction,"
           "half_mean_shift_sd,block_mean_sd_over_sd,rms_jump_over_sd,corr_with_dcp\n";
    out << std::setprecision(17);
    int dcp = -1;
    for (int j = 0; j < nDraw; ++j) if (BranchNames[j] == "delta_cp") dcp = j;
    if (nDraw != 6 || dcp < 0) throw std::runtime_error("Expected six oscillation parameters");
    long long changes = 0, dcpChanges = 0;
    double acc = 0;
    for (int i = 0; i < nEntries; ++i) {
      if (!std::isfinite(AccProbValues[i]) || AccProbValues[i] < 0 || AccProbValues[i] > 1)
        throw std::runtime_error("Invalid acceptance probability");
      acc += AccProbValues[i];
      if (i == 0) continue;
      bool changed = false;
      for (int j = 0; j < nDraw; ++j) changed = changed || ParStep[j][i] != ParStep[j][i-1];
      changes += changed;
      dcpChanges += ParStep[dcp][i] != ParStep[dcp][i-1];
    }
    for (int j = 0; j < nDraw; ++j) {
      double mean=0, meanDcp=0;
      for (int i = 0; i < nEntries; ++i) {
        if (!std::isfinite(ParStep[j][i])) throw std::runtime_error("Nonfinite parameter");
        mean += ParStep[j][i];
        meanDcp += ParStep[dcp][i];
      }
      mean /= nEntries; meanDcp /= nEntries;
      double var=0, varDcp=0, cov=0, jumps=0, first=0, last=0;
      for (int i = 0; i < nEntries; ++i) {
        const double a=ParStep[j][i]-mean, b=ParStep[dcp][i]-meanDcp;
        var+=a*a; varDcp+=b*b; cov+=a*b;
        if(i) {const double jump=ParStep[j][i]-ParStep[j][i-1]; jumps+=jump*jump;}
        if(i<nEntries/2) first+=ParStep[j][i]; else last+=ParStep[j][i];
      }
      const double sd=std::sqrt(var/nEntries);
      if (!(sd>0)) throw std::runtime_error("Fixed requested oscillation parameter");
      double blocks=0;
      for(int block=0;block<20;++block) {
        const int start=block*nEntries/20, stop=(block+1)*nEntries/20;
        double bm=0;
        for(int i=start;i<stop;++i) bm+=ParStep[j][i];
        bm/=stop-start;
        blocks+=(bm-mean)*(bm-mean);
      }
      out << BranchNames[j] << ',' << nEntries << ',' << mean << ',' << sd << ','
          << acc/nEntries << ',' << double(changes)/(nEntries-1) << ',' << double(dcpChanges)/(nEntries-1) << ','
          << (last/(nEntries-nEntries/2)-first/(nEntries/2))/sd << ','
          << std::sqrt(blocks/19)/sd << ',' << std::sqrt(jumps/(nEntries-1))/sd << ','
          << cov/std::sqrt(var*varDcp) << '\n';
    }
    out.close();
    if (!out) throw std::runtime_error("Cannot persist summary");
  }
};

int main(int argc, char** argv) {
  if(argc != 3) throw std::runtime_error("Usage: diagnose input.root summary.csv");
  gROOT->SetBatch(true);
  MixingProcessor processor(argv[1]);
  processor.SetOutputSuffix("_Mixing");
  processor.SetExcludedGroups({"Flux","XSec"});
  processor.SetExcludedNames({"baseline","density"});
  processor.SetPrintToPDF(false);
  processor.SetnBatches(20);
  processor.SetnLags(25000);
  processor.SetUseFFTAutoCorrelation(true);
  processor.Initialise();
  processor.Run(argv[2]);
}
