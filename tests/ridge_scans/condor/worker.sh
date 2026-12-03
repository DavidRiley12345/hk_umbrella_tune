#!/bin/bash
set -euo pipefail

workspace=$1
core_build=$2
hk_build=$3
llhmap=$4
config_name=$5
output_name=$6
omp_threads=$7
scratch=$PWD

export ROOTSYS=/cvmfs/sft.cern.ch/lcg/views/LCG_104/x86_64-el9-gcc11-opt
gcc=/cvmfs/sft.cern.ch/lcg/releases/gcc/11.3.0-de683/x86_64-el9
export PATH="$ROOTSYS/bin:$gcc/bin:$core_build/bin:$hk_build/bin:$PATH"
export LD_LIBRARY_PATH="$core_build/lib:$hk_build/lib:$ROOTSYS/lib"
export CLING_PREBUILT_MODULE_PATH="$ROOTSYS/lib"
export ROOT_INCLUDE_PATH="$ROOTSYS/include"
export OMP_NUM_THREADS="$omp_threads"
export HOME="$workspace"
ulimit -c 0

source "$core_build/bin/setup.MaCh3.sh"
source "$hk_build/bin/setup.MaCh3T2K.sh"

config_path="$scratch/$config_name"
worker_config="$scratch/worker_$config_name"
output_path="$scratch/$output_name"
test -s "$config_path"

python3 - "$config_path" "$worker_config" "$output_path" <<'PY'
from pathlib import Path
import re
import sys

source = Path(sys.argv[1])
destination = Path(sys.argv[2])
output_path = Path(sys.argv[3]).resolve()
contents = source.read_text(encoding="utf-8")
contents, count = re.subn(
    r"(?m)^  OutputFile:.*$",
    f"  OutputFile: {output_path}",
    contents,
    count=1,
)
if count != 1:
    raise SystemExit(f"Could not uniquely update General.OutputFile in {source}")
destination.write_text(contents, encoding="utf-8")
PY

cd "$hk_build"
"$llhmap" "$worker_config"
test -s "$output_path"
