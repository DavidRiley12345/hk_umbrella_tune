#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
if ! python3 -c 'import ROOT, numpy, scipy, matplotlib' >/dev/null 2>&1; then
    echo "Load the PPE ROOT/Python environment first (see README.md)." >&2
    exit 1
fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p "$HERE/log"
taskset -c 16 python3 "$HERE/extract.py" >> "$HERE/log/extract.log" 2>&1
taskset -c 16 python3 "$HERE/analyse.py" --replace > "$HERE/log/analyse.log" 2>&1
if [[ ! -f "$HERE/results/nonlinear_delta_bootstrap.csv" ]]; then
    taskset -c 16 python3 "$HERE/nonlinear_check.py" > "$HERE/log/nonlinear_check.log" 2>&1
fi
taskset -c 16 python3 "$HERE/analyse.py" --replace > "$HERE/log/analyse.log" 2>&1
