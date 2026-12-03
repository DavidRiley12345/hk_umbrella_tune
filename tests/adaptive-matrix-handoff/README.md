# adaptive matrix handoff

Original data, configurations and logs: [adaptive_matrix_handoff](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/).

Scripts and plots here are historical copies. See [the origin manifest](../copied-file-origins.csv) for each exact source. Script defaults may depend on their original locations; do not assume the copies are ready to rerun or overwrite existing outputs. Existing original scripts remain in place.

## Find the data

- [Handoff comparison report](../2026-11-19-adaptive-matrix-handoff/README.md)
  identifies the runner, window selections and source outputs.
- [Oscillation pilot configuration and results](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/oscillation_fit_config_report.md)
  identifies each short scale/flip comparison and its input configs.
- The all-adapt pilot's exact chain inputs are
  [window 0](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/oscillation_all_adapt_3x20k/burnin_window_0.root),
  [window 1](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/oscillation_all_adapt_3x20k/burnin_window_1.root),
  and [window 2](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/oscillation_all_adapt_3x20k/burnin_window_2.root).
  Its [runner manifest](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager/runners/oscillation_all_adapt_3x20k/status/burnin_stage_status.json)
  and [derived scales](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/oscillation_all_adapt_3x20k/results/step_scale_recommendation_summary.csv)
  document that pilot, not a full covariance transfer.
