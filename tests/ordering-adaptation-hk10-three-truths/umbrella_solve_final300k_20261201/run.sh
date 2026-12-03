#!/usr/bin/env bash
set -euo pipefail
cd /data/neutrino02/driley/hk_umbrella_window_allocation/ordering_specific_delta_cp_adaptation_hk10yr_three_truths_20261129/umbrella_solve_final300k_20261201
/home/ppe/d/driley/miniconda3/bin/conda run --no-capture-output -n mach3_core_batch \
    snakemake --profile snake_profiles --cores 3 "$@" 2>&1 | tee -a log/workflow.log
