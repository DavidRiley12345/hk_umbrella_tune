import csv
from concurrent.futures import ThreadPoolExecutor
import json
import math
import os
from pathlib import Path
import resource
import subprocess

import ROOT

BASE = Path(__file__).resolve().parent
SOURCE = Path("/data/neutrino02/driley/CC_backups/stat_only/MO_mpihalf")
EXE = Path("/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/mach3-core/build/bin/RHat")
PARAMETERS = ("sin2th_13", "sin2th_23", "delta_cp", "delm2_23", "delm2_12", "sin2th_12")
ROOT.gROOT.SetBatch(True)
ROOT.gInterpreter.Declare(r"""
#include <array>
#include <stdexcept>
std::vector<double> stable_job_moments(const char* path) {
  TFile file(path, "READ");
  auto* tree = file.Get<TTree>("posteriors");
  if(file.IsZombie() || !tree) throw std::runtime_error("Invalid posterior input");
  const std::array<const char*,6> names{{"sin2th_13","sin2th_23","delta_cp","delm2_23","delm2_12","sin2th_12"}};
  std::array<double,6> values{}, means{}, m2{}, low{}, high{};
  low.fill(std::numeric_limits<double>::infinity());
  high.fill(-std::numeric_limits<double>::infinity());
  unsigned int step = 0;
  tree->SetBranchStatus("*",false);
  tree->SetBranchStatus("step",true);
  if(tree->SetBranchAddress("step",&step)<0) throw std::runtime_error("Missing step");
  for(size_t j=0;j<names.size();++j) {
    tree->SetBranchStatus(names[j],true);
    if(tree->SetBranchAddress(names[j],&values[j])<0) throw std::runtime_error("Missing oscillation branch");
  }
  const auto entries=tree->GetEntries();
  const auto cutoff=entries/5;
  long long count=0;
  unsigned int minstep=std::numeric_limits<unsigned int>::max(),maxstep=0;
  for(long long i=0;i<entries;++i) {
    if(tree->GetEntry(i)<=0) throw std::runtime_error("Unreadable entry");
    minstep=std::min(minstep,step); maxstep=std::max(maxstep,step);
    if(step<cutoff) continue;
    ++count;
    for(size_t j=0;j<names.size();++j) {
      if(!std::isfinite(values[j])) throw std::runtime_error("Nonfinite parameter");
      const auto delta=values[j]-means[j];
      means[j]+=delta/static_cast<double>(count);
      m2[j]+=delta*(values[j]-means[j]);
      low[j]=std::min(low[j],values[j]); high[j]=std::max(high[j],values[j]);
    }
  }
  if(count<2) throw std::runtime_error("Insufficient selected entries");
  std::vector<double> result{static_cast<double>(entries),static_cast<double>(count),
    static_cast<double>(cutoff),static_cast<double>(minstep),static_cast<double>(maxstep)};
  for(size_t j=0;j<names.size();++j) {
    result.insert(result.end(),{means[j],m2[j]/static_cast<double>(count),low[j],high[j]});
  }
  tree->ResetBranchAddresses();
  return result;
}
""")


def macro(window):
    directory = BASE / "results" / f"window_{window:03d}"
    directory.mkdir(parents=True, exist_ok=True)
    paths = []
    for job in range(5):
        source = SOURCE / f"parallel_window_{window}_job_{job}.root"
        if not source.is_file():
            raise RuntimeError(f"Missing original chain: {source}")
        local = directory / source.name
        if not local.exists():
            local.symlink_to(source)
        paths.append(str(local))
    output = directory / "5Chains_diag.root"
    if output.exists():
        return window, paths, output
    environment = dict(os.environ, OMP_NUM_THREADS="1", OMP_DYNAMIC="FALSE")
    log = BASE / "log" / f"window_{window:03d}_macro.log"
    with log.open("x") as stream:
        subprocess.run(["taskset", "-c", str(16 + window % 2), str(EXE), "1", *paths],
                       cwd=directory, env=environment, stdout=stream, stderr=subprocess.STDOUT, check=True)
    if not output.is_file():
        raise RuntimeError(f"Macro produced no output for window {window}")
    print(f"Existing RHat macro completed window {window + 1}/60", flush=True)
    return window, paths, output


def main():
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    if not {16, 17} <= os.sched_getaffinity(0):
        raise RuntimeError("Required E-core CPUs 16 and 17 unavailable")
    (BASE / "log").mkdir(exist_ok=True)
    (BASE / "results").mkdir(exist_ok=True)
    summary = BASE / "results/oscillation_rhat.csv"
    jobs = BASE / "results/job_moments.csv"
    if summary.exists() or jobs.exists():
        raise RuntimeError("Refusing to overwrite previous summary")
    # Keep analysis and ROOT worker processes off the active solve's P cores.
    os.sched_setaffinity(0, {16, 17})
    rows = []
    jobrows = []
    with ThreadPoolExecutor(max_workers=2) as pool:
        for window, paths, output in pool.map(macro, range(60)):
            moments = [list(ROOT.stable_job_moments(path)) for path in paths]
            counts = [int(m[1]) for m in moments]
            if len(set(counts)) != 1:
                raise RuntimeError("Need equal retained job lengths for cross-check")
            n = counts[0]
            file = ROOT.TFile.Open(str(output))
            if not file or file.IsZombie() or file.TestBit(ROOT.TFile.kRecovered):
                raise RuntimeError(f"Invalid macro output: {output}")
            try:
                within = file.Get("StandardDeviationGlobalPlot")
                marginal = file.Get("MarginalPosteriorVariancePlot")
                if not within or not marginal:
                    raise RuntimeError("Macro variance histograms missing")
                # The input has 125 xsec parameters, followed by oscillation
                # branches in this order; validate each macro variance below.
                order = ("sin2th_12", "sin2th_23", "sin2th_13", "delm2_12", "delm2_23", "delta_cp")
                for j, name in enumerate(PARAMETERS):
                    means = [m[5 + 4*j] for m in moments]
                    variances = [m[6 + 4*j] for m in moments]
                    mean = sum(means)/5
                    w = sum(variances)/5
                    between = n * sum((value-mean)**2 for value in means)/4
                    if w > 0:
                        rhat = math.sqrt((n-1)/n + between/(n*w))
                        state = "finite"
                    else:
                        rhat = None
                        state = "fixed" if between == 0 else "different_constants"
                    index = 126 + order.index(name)
                    macro_w = within.GetBinContent(index)
                    macro_v = marginal.GetBinContent(index)
                    macro_rhat = math.sqrt(macro_v/macro_w) if macro_w > 0 and macro_v >= 0 else None
                    if w > 0 and (not math.isclose(w, macro_w, rel_tol=1e-4, abs_tol=1e-25) or
                                  macro_rhat is None or not math.isclose(rhat, macro_rhat, rel_tol=1e-5)):
                        raise RuntimeError(f"Macro/stable cross-check failed: window {window}, {name}")
                    rows.append(dict(window=window, parameter=name, jobs=5, retained_per_job=n,
                                     rhat=rhat, macro_rhat=macro_rhat, status=state))
                    for job, m in enumerate(moments):
                        jobrows.append(dict(window=window, job=job, parameter=name,
                                            entries=int(m[0]), retained=int(m[1]), step_cutoff=int(m[2]),
                                            step_min=int(m[3]), step_max=int(m[4]), mean=means[job],
                                            population_variance=variances[job],
                                            minimum=m[7+4*j], maximum=m[8+4*j]))
            finally:
                file.Close()
            print(f"Stable oscillation cross-check passed: window {window + 1}/60; kept {n:,} per job", flush=True)
    for path, data in ((summary, rows), (jobs, jobrows)):
        with path.open("x") as file:
            writer = csv.DictWriter(file, fieldnames=list(data[0]))
            writer.writeheader()
            writer.writerows(data)
    save = {"method": "ordinary unsplit Rhat, raw parameters, no rank normalization or folding",
            "existing_executable": str(EXE), "thinning": 1,
            "selection": "step >= floor(tree_entries / 5), macro default; unweighted original parallel jobs",
            "windows": 60, "jobs_per_window": 5,
            "note": "Macro uses population within-chain variance; stable Welford cross-check uses the same convention. Rhat for angular delta_cp is coordinate-dependent."}
    (BASE / "results/method.json").write_text(json.dumps(save, indent=2) + "\n")
    for name in PARAMETERS:
        finite = [r for r in rows if r["parameter"] == name and r["rhat"] is not None]
        worst = max(finite, key=lambda r: r["rhat"]) if finite else None
        print(name, "max", worst, ">1.01", sum(r["rhat"]>1.01 for r in finite),
              ">1.1", sum(r["rhat"]>1.1 for r in finite), flush=True)


if __name__ == "__main__":
    main()
