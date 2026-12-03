> Historical copy from [data_script_inventory_2026-12-03.md](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/data_script_inventory_2026-12-03.md); original retained. Commands and relative paths may refer to the original location.

# Run-data script inventory: 2026-12-03

69 files under [`/data/neutrino02/driley/hk_umbrella_window_allocation/`](/data/neutrino02/driley/hk_umbrella_window_allocation), grouped by directory. Snapshot, not a usage or deletion assessment.

Includes Python (`.py`), Bash/shell (`.sh`, `.bash`), C++ (`.cpp`, `.cc`, `.cxx`, ROOT `.C`), shell/Slurm templates and `.sbatch` files, plus other files with a shell or Python shebang. Python modules and tests are included, even when not executable.

Symlinks and linked directories are not followed. Excludes `.git/`, C++ headers, binaries and Snakemake workflow files. Similar filenames do not establish identical content. The separate [workspace script inventory](script_inventory_2026-12-03.md) excludes the three source repositories.

## Counts

| Run-data area | Files |
|---|---:|
| MO_mpihalf | 30 |
| adaptive_matrix_handoff | 9 |
| asimov_peak_hk1yr_ordering_adaptation_pilot_20261127 | 1 |
| mpihalf_stat_dcp_adapt_100k | 8 |
| ordering_specific_adaptation_feature_test_hk1yr_pm90_20261127 | 1 |
| ordering_specific_adaptation_hk10yr_dcp_scan_30w_40k_4x200k_20261127 | 7 |
| ordering_specific_adaptation_pilot_startthrow50k_endupdate100k_20261127 | 1 |
| ordering_specific_delta_cp_adaptation_hk10yr_three_truths_20261129 | 12 |

## Files

### adaptive_matrix_handoff

- [compare.py](../tests/adaptive-matrix-handoff/compare.py)
- [prepare.py](../tests/adaptive-matrix-handoff/prepare.py)

### adaptive_matrix_handoff/first_results

- [plot_handoff.py](../tests/adaptive-matrix-handoff/first_results/plot_handoff.py)
- [plot_increment_ratios.py](../tests/adaptive-matrix-handoff/first_results/plot_increment_ratios.py)
- [review_first_three.py](../tests/adaptive-matrix-handoff/first_results/review_first_three.py)

### adaptive_matrix_handoff/oscillation_all_adapt_3x20k/analysis

- [plot_oscillation_diagnostics.py](../scripts/core-scripts/plot_oscillation_diagnostics.py)
- [suggest_oscillation_scales.py](../tests/adaptive-matrix-handoff/oscillation_all_adapt_3x20k/analysis/suggest_oscillation_scales.py)

### adaptive_matrix_handoff/oscillation_step_scale_derived_vs_nominal_3x20k/analysis

- [compare_step_scales.py](../tests/adaptive-matrix-handoff/oscillation_step_scale_derived_vs_nominal_3x20k/analysis/compare_step_scales.py)

### adaptive_matrix_handoff/stepsize_compare_6_vs_170_6x20k/analysis

- [plot_oscillation_diagnostics.py](../scripts/core-scripts/plot_oscillation_diagnostics_stepscale_6_vs_170.py)

### asimov_peak_hk1yr_ordering_adaptation_pilot_20261127/analysis

- [analyze_asimov_peak_hk1yr_pilot.py](../tests/ordering-adaptation-hk1-asimov-peak/analysis/analyze_asimov_peak_hk1yr_pilot.py)

### MO_mpihalf

- [process.py](../tests/baseline-mo-mpihalf/process.py)

### MO_mpihalf/benchmark

- [benchmark.cpp](../tests/baseline-mo-mpihalf/benchmark/benchmark.cpp)
- [build.py](../tests/baseline-mo-mpihalf/benchmark/build.py)
- [run.py](../tests/baseline-mo-mpihalf/benchmark/run.py)

### MO_mpihalf/duplicate_comparison

- [build.py](../tests/baseline-mo-mpihalf/duplicate_comparison/build.py)
- [compare.cpp](../tests/baseline-mo-mpihalf/duplicate_comparison/compare.cpp)
- [profile.py](../tests/baseline-mo-mpihalf/duplicate_comparison/profile.py)
- [UmbrellaSolver.baseline.cpp](../tests/baseline-mo-mpihalf/duplicate_comparison/UmbrellaSolver.baseline.cpp)

### MO_mpihalf/length_sweep

- [build_kernel_test.py](../tests/baseline-mo-mpihalf/length_sweep/build_kernel_test.py)
- [plot_dcp.py](../tests/baseline-mo-mpihalf/length_sweep/plot_dcp.py)
- [plot_triangle.py](../tests/baseline-mo-mpihalf/length_sweep/plot_triangle.py)
- [run.py](../tests/baseline-mo-mpihalf/length_sweep/run.py)
- [run.sh](../tests/baseline-mo-mpihalf/length_sweep/run.sh)
- [test_iteration_limit.py](../tests/baseline-mo-mpihalf/length_sweep/test_iteration_limit.py)
- [test_runner_guards.py](../tests/baseline-mo-mpihalf/length_sweep/test_runner_guards.py)
- [test_sweep.py](../tests/baseline-mo-mpihalf/length_sweep/test_sweep.py)

### MO_mpihalf/length_sweep/tests

- [kernel_test.cpp](../tests/baseline-mo-mpihalf/length_sweep/tests/kernel_test.cpp)

### MO_mpihalf/mixing

- [analyse.py](../tests/baseline-mo-mpihalf/mixing/analyse.py)
- [build.py](../tests/baseline-mo-mpihalf/mixing/build.py)
- [check_configuration.py](../tests/baseline-mo-mpihalf/mixing/check_configuration.py)
- [check_pilot.py](../tests/baseline-mo-mpihalf/mixing/check_pilot.py)
- [diagnose.cpp](../tests/baseline-mo-mpihalf/mixing/diagnose.cpp)
- [run.py](../tests/baseline-mo-mpihalf/mixing/run.py)
- [toy_overlap.py](../tests/baseline-mo-mpihalf/mixing/toy_overlap.py)

### MO_mpihalf/profile

- [check_repeats.py](../tests/baseline-mo-mpihalf/profile/check_repeats.py)
- [run.py](../tests/baseline-mo-mpihalf/profile/run.py)

### MO_mpihalf/rhat

- [plot.py](../tests/baseline-mo-mpihalf/rhat/plot.py)
- [run.py](../tests/baseline-mo-mpihalf/rhat/run.py)

### MO_mpihalf/window_optimization

- [build.py](../tests/baseline-mo-mpihalf/window_optimization/build.py)
- [UmbrellaSolver.baseline.cpp](../tests/baseline-mo-mpihalf/window_optimization/UmbrellaSolver.baseline.cpp)

### mpihalf_stat_dcp_adapt_100k/adaptation

- [analyse.py](../tests/delta-cp-adaptation-100k/adaptation/analyse.py)
- [build.py](../tests/delta-cp-adaptation-100k/adaptation/build.py)
- [burnin_traces.py](../tests/delta-cp-adaptation-100k/adaptation/burnin_traces.py)
- [check_handoff.py](../tests/delta-cp-adaptation-100k/adaptation/check_handoff.py)
- [diagnose.cpp](../tests/delta-cp-adaptation-100k/adaptation/diagnose.cpp)

### mpihalf_stat_dcp_adapt_100k/raw_dcp

- [plot.py](../tests/delta-cp-adaptation-100k/raw_dcp/plot.py)

### mpihalf_stat_dcp_adapt_100k/rhat

- [plot.py](../tests/delta-cp-adaptation-100k/rhat/plot.py)
- [run.py](../tests/delta-cp-adaptation-100k/rhat/run.py)

### ordering_specific_adaptation_feature_test_hk1yr_pm90_20261127/analysis

- [analyze_hk1yr_ordering_feature.py](../tests/ordering-adaptation-hk1-feature-test/analysis/analyze_hk1yr_ordering_feature.py)

### ordering_specific_adaptation_hk10yr_dcp_scan_30w_40k_4x200k_20261127/runs/dcp_zero/analysis

- [parallel_window_diagnostics.py](../tests/ordering-adaptation-hk10-superseded/runs/dcp_zero/analysis/parallel_window_diagnostics.py)

### ordering_specific_adaptation_hk10yr_dcp_scan_30w_40k_4x200k_20261127/runs/dcp_zero/analysis/ordering_specific_acceptance

- [analyze_accprob_by_source_ordering.py](../tests/ordering-adaptation-hk10-superseded/runs/dcp_zero/analysis/ordering_specific_acceptance/analyze_accprob_by_source_ordering.py)
- [analyze_accprob_by_window.py](../tests/ordering-adaptation-hk10-superseded/runs/dcp_zero/analysis/ordering_specific_acceptance/analyze_accprob_by_window.py)
- [plot_final_sector_scale_by_window.py](../tests/ordering-adaptation-hk10-superseded/runs/dcp_zero/analysis/ordering_specific_acceptance/plot_final_sector_scale_by_window.py)
- [plot_global_step_scale.py](../tests/ordering-adaptation-hk10-superseded/runs/dcp_zero/analysis/ordering_specific_acceptance/plot_global_step_scale.py)
- [summarize_accprob_on_rm_updates.py](../tests/ordering-adaptation-hk10-superseded/runs/dcp_zero/analysis/ordering_specific_acceptance/summarize_accprob_on_rm_updates.py)

### ordering_specific_adaptation_hk10yr_dcp_scan_30w_40k_4x200k_20261127/runs/dcp_zero/analysis/rhat_preview

- [run_rhat_preview.py](../tests/ordering-adaptation-hk10-superseded/runs/dcp_zero/analysis/rhat_preview/run_rhat_preview.py)

### ordering_specific_adaptation_pilot_startthrow50k_endupdate100k_20261127/analysis

- [plot_ordering_specific_adaptation_pilot.py](../tests/ordering-adaptation-150k-pilot/analysis/plot_ordering_specific_adaptation_pilot.py)

### ordering_specific_delta_cp_adaptation_hk10yr_three_truths_20261129/analysis/acceptance_rates_20261201

- [analyze_acceptance_rates.py](../tests/ordering-adaptation-hk10-three-truths/analysis/acceptance_rates_20261201/analyze_acceptance_rates.py)

### ordering_specific_delta_cp_adaptation_hk10yr_three_truths_20261129/analysis/global_step_scale_20261201

- [plot_global_step_scale.py](../tests/ordering-adaptation-hk10-three-truths/analysis/global_step_scale_20261201/plot_global_step_scale.py)

### ordering_specific_delta_cp_adaptation_hk10yr_three_truths_20261129/dcp_m1601/analysis/oscillation_diagnostics_20261130

- [plot_burnin_oscillation_diagnostics.py](../tests/ordering-adaptation-hk10-three-truths/dcp_m1601/analysis/oscillation_diagnostics_20261130/plot_burnin_oscillation_diagnostics.py)

### ordering_specific_delta_cp_adaptation_hk10yr_three_truths_20261129/umbrella_solve_final300k_20261201

- [build_solver.py](../tests/ordering-adaptation-hk10-three-truths/umbrella_solve_final300k_20261201/build_solver.py)
- [plot_results.py](../tests/ordering-adaptation-hk10-three-truths/umbrella_solve_final300k_20261201/plot_results.py)
- [plot_split_ordering_triangles.py](../tests/ordering-adaptation-hk10-three-truths/umbrella_solve_final300k_20261201/plot_split_ordering_triangles.py)
- [prepare.py](../tests/ordering-adaptation-hk10-three-truths/umbrella_solve_final300k_20261201/prepare.py)
- [run.sh](../tests/ordering-adaptation-hk10-three-truths/umbrella_solve_final300k_20261201/run.sh)
- [setup_runtime.sh](../tests/ordering-adaptation-hk10-three-truths/umbrella_solve_final300k_20261201/setup_runtime.sh)
- [validate_output.py](../tests/ordering-adaptation-hk10-three-truths/umbrella_solve_final300k_20261201/validate_output.py)
- [worker.sh](../tests/ordering-adaptation-hk10-three-truths/umbrella_solve_final300k_20261201/worker.sh)

### ordering_specific_delta_cp_adaptation_hk10yr_three_truths_20261129/umbrella_solve_final300k_20261201/build

- [UmbrellaSolver.cpp](../tests/ordering-adaptation-hk10-three-truths/umbrella_solve_final300k_20261201/build/UmbrellaSolver.cpp)
