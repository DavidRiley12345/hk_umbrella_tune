#!/usr/bin/env bash
source /cvmfs/sft.cern.ch/lcg/views/LCG_104/x86_64-el9-gcc11-opt/setup.sh
source /home/ppe/d/driley/Projects/hk_umbrella_window_allocation/mach3-core/build/bin/setup.MaCh3.sh
export OMP_NUM_THREADS=32
export OMP_PLACES=cores
export OMP_PROC_BIND=close
ulimit -c 0
