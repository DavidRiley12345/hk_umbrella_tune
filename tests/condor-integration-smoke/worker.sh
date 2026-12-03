#!/bin/bash
set -euo pipefail

run=$1
stage=$2
shift 2
scratch=$PWD
workspace=$(dirname "$run")
core="$workspace/mach3-core/build"
hk="$workspace/mach3-hk/build"
export ROOTSYS=/cvmfs/sft.cern.ch/lcg/views/LCG_104/x86_64-el9-gcc11-opt
gcc=/cvmfs/sft.cern.ch/lcg/releases/gcc/11.3.0-de683/x86_64-el9
export PATH="$ROOTSYS/bin:$gcc/bin:$core/bin:$hk/bin:$PATH"
export LD_LIBRARY_PATH="$core/lib:$hk/lib:$ROOTSYS/lib"
export CLING_PREBUILT_MODULE_PATH="$ROOTSYS/lib"
export ROOT_INCLUDE_PATH="$ROOTSYS/include"
export OMP_NUM_THREADS=8
export PYTHONPATH="${PYTHONPATH:-}"
export HOME="$run"
ulimit -c 0
source "$core/bin/setup.MaCh3.sh"
source "$hk/bin/setup.MaCh3T2K.sh"
cd "$run"

check_chain() {
    root -l -b -q "$run/check_chain.C(\"$1\", $2)"
}

case "$stage" in
    fit)
        cd "$hk"
        JointFit "$run/$1" "General:OutputFile:$scratch/chain.root"
        check_chain "$scratch/chain.root" 100
        ;;
    combine)
        python3 "$workspace/MaCh3-batch-manager/templates/scripts/combine_parallel_outputs.py" "$run/chains" "$run/combined"
        for window in 0 1 2; do
            check_chain "$run/combined/window_$window.root" 300
        done
        ;;
    solve)
        UmbrellaSolver "$run/solver.yaml"
        test -s "$run/solved.root"
        ;;
    plot)
        mkdir -p "$run/plots"
        UmbrellaPlotting "$run/solved.root" "$run/plots/"
        test -s "$run/plots/1D_histograms_weighted.png"
        ;;
    *)
        printf 'Unknown stage: %s\n' "$stage" >&2
        exit 2
        ;;
esac
