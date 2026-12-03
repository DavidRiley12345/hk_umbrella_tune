#include <TFile.h>
#include <TSystem.h>
#include <TTree.h>
#include <iostream>

void check_chain(const char *path, Long64_t expected) {
    TFile file(path, "READ");
    TTree *tree = nullptr;
    file.GetObject("posteriors", tree);
    if (file.IsZombie() || file.TestBit(TFile::kRecovered) || !tree ||
        tree->GetEntries() != expected) {
        std::cerr << path << ": expected " << expected << " entries, got "
                  << (tree ? tree->GetEntries() : -1) << '\n';
        gSystem->Exit(1);
    }
    std::cout << path << ": validated " << expected << " entries\n";
}
