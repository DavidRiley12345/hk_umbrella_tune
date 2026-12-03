#include <TFile.h>
#include <TTree.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace precision {
template<class T>
void save(const std::string& path, const std::vector<T>& values) {
  std::ofstream out(path, std::ios::binary | std::ios::out);
  if (!out) throw std::runtime_error("Cannot open summary " + path);
  out.write(reinterpret_cast<const char*>(values.data()), values.size()*sizeof(T));
  out.close();
  if (!out) throw std::runtime_error("Failed writing summary " + path);
}

int bin(const std::vector<double>& edges, double value) {
  if (!std::isfinite(value) || value < edges.front() || value > edges.back())
    throw std::runtime_error("Observable outside declared support");
  return std::min(int(edges.size())-2,
                  int(std::upper_bound(edges.begin(), edges.end(), value)-edges.begin())-1);
}

double jarlskog(double s12, double s13, double s23, double delta) {
  if (!(s12>=0 && s12<=1 && s13>=0 && s13<=1 && s23>=0 && s23<=1))
    throw std::runtime_error("Mixing parameters must be sin-squared angles in [0,1]");
  return std::sqrt(s12*(1-s12)*s23*(1-s23)*s13)*(1-s13)*std::sin(delta);
}

void scan(const std::string& input, const std::string& directory,
          const std::vector<double>& deltaEdges, const std::vector<double>& sinEdges,
          const std::vector<double>& jEdges, const std::vector<double>& z,
          const std::vector<double>& centers, int maxWindows=60) {
  constexpr long long perWindow=2000000, perJob=400000, perBlock=10000;
  const int nd=int(deltaEdges.size())-1;
  const std::array<std::vector<double>,3> edges{{deltaEdges,sinEdges,jEdges}};
  const int nb=maxWindows*int(perWindow/perBlock);
  std::vector<uint32_t> counts(size_t(nb)*nd,0);
  std::array<std::vector<double>,3> hist, joint, squares, moments;
  std::array<std::vector<uint64_t>,3> raw;
  for(int o=0;o<3;++o) {
    const size_t ny=edges[o].size()-1;
    hist[o].resize(size_t(nb)*ny,0);
    if(o) joint[o].resize(size_t(nd)*ny,0);
    squares[o].resize(ny,0);
    raw[o].resize(ny,0);
    moments[o].resize(size_t(nb)*3,0);
  }
  std::vector<double> weight(nb,0), weight2(nb,0);
  TFile file(input.c_str(),"READ");
  auto* tree=file.Get<TTree>("posteriors");
  if(file.IsZombie() || !tree || tree->GetEntries()!=60*perWindow)
    throw std::runtime_error("Expected the complete 120M weighted tree");
  double delta=0, s12=0, s13=0, s23=0, w=0;
  int window=-1;
  unsigned int step=0;
  tree->SetBranchStatus("*",false);
  auto bind=[&](const char* name, auto* address) {
    tree->SetBranchStatus(name,true);
    if(tree->SetBranchAddress(name,address)<0) throw std::runtime_error(std::string("Bad branch: ")+name);
  };
  bind("delta_cp",&delta); bind("sin2th_12",&s12); bind("sin2th_13",&s13);
  bind("sin2th_23",&s23); bind("umbrella_weight",&w); bind("window_id",&window); bind("step",&step);
  for(long long entry=0;entry<maxWindows*perWindow;++entry) {
    if(tree->GetEntry(entry)<=0) throw std::runtime_error("Unreadable posterior row");
    if(window!=entry/perWindow || step!=999999+(entry%perJob))
      throw std::runtime_error("Window/job ordering differs from the original combined-file provenance");
    if(!std::isfinite(w) || w<=0) throw std::runtime_error("Invalid posterior weight");
    if(entry%perBlock==0) {
      double denominator=0;
      constexpr double pi=3.14159265358979323846, width=.25;
      const double norm=1/(.906402477055*2*std::sqrt(2.)*width);
      for(int k=0;k<60;++k) {
        double bias=0;
        for(int image=-1;image<=1;++image) {
          const double dx=delta-centers[k]-image*2*pi;
          const double q=dx*dx/(2*width*width);
          bias+=norm*std::exp(-q*q);
        }
        denominator+=bias/z[k];
      }
      if(std::abs(w*denominator-1)>1e-10)
        throw std::runtime_error("Saved weights inconsistent with the assumed bias and saved final z");
    }
    const int block=int(entry/perBlock), d=bin(deltaEdges,delta);
    const std::array<double,3> values{{delta,std::sin(delta),jarlskog(s12,s13,s23,delta)}};
    ++counts[size_t(block)*nd+d];
    weight[block]+=w; weight2[block]+=w*w;
    for(int o=0;o<3;++o) {
      const size_t ny=edges[o].size()-1;
      const int y=bin(edges[o],values[o]);
      hist[o][size_t(block)*ny+y]+=w;
      if(o) joint[o][size_t(d)*ny+y]+=w;
      squares[o][y]+=w*w;
      ++raw[o][y];
      moments[o][size_t(block)*3]+=w*values[o];
      moments[o][size_t(block)*3+1]+=w*values[o]*values[o];
      moments[o][size_t(block)*3+2]+=w*(values[o]>0);
    }
    if(entry%perWindow==perWindow-1)
      std::cout << "Scanned " << entry+1 << " rows" << std::endl;
  }
  save(directory+"/delta_counts.bin",counts);
  save(directory+"/block_weight.bin",weight);
  save(directory+"/block_weight2.bin",weight2);
  for(int o=0;o<3;++o) {
    const auto prefix=directory+"/observable_"+std::to_string(o);
    save(prefix+"_hist.bin",hist[o]);
    if(o) save(prefix+"_joint.bin",joint[o]);
    save(prefix+"_weight2.bin",squares[o]);
    save(prefix+"_raw.bin",raw[o]);
    save(prefix+"_moments.bin",moments[o]);
  }
}
}
