#!/usr/bin/env bash
set -euo pipefail
exec bash -ic 'sweep_args=("$@"); set --; conda activate mach3_core && setupATLAS && startroota9 && source /home/ppe/d/driley/Projects/hk_umbrella_window_allocation/mach3-core/build/bin/setup.MaCh3.sh && exec python3 /data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/length_sweep/run.py "${sweep_args[@]}"' bash "$@"
