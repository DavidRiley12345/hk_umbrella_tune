# Fixed-proposal StepScale 6 vs 170

Collected 2026-11-20. This report is a snapshot of the completed comparison;
it does not refresh automatically. Links to the original run data require
access to the shared `/data` and workspace locations.

## Question and selection

Does the StepScale-170 proposal improve exploration of `sin2th_12` and
`delm2_12` relative to the StepScale-6 proposal in short umbrella-window
chains?

The collection includes all six completed, independent 20,000-step burn-in
jobs from HTCondor cluster `55857`: two proposal scales at each delta-CP
centre (-90°, 0°, +90°). These are six of six expected jobs (120,000
posterior entries total), with no parallel continuations. All six output
files were checked by the plotting adapter for 20,000 consecutive entries.
The Snakemake burn-in manifest reports all tasks complete and passing. Its
workflow summary records an initial SSH wait failure, followed by a successful
wait and validation; no task failures remained.

The comparison uses fixed proposals with adaptation disabled. All six
oscillation parameters vary; the proposal input differs between the two
StepScale settings. The chains are short diagnostics, not convergence runs.
No burn-in was discarded from these 20,000 entries.

## Collected plots

Each PDF contains a 6-by-3 grid: trace, marginal histogram, and
autocorrelation for `sin2th_13`, `sin2th_23`, `delta_cp`, `delm2_23`,
`delm2_12`, and `sin2th_12`. Delta-CP is displayed as an offset from its
window centre, with a circular autocorrelation estimate.

### Earlier target-parameter overview

[Open the overview PDF](plots/stepsize_compare_traces.pdf) ·
[PNG preview](support/previews/stepsize_compare_traces.png)

### Per-fit six-parameter grids

#### Fit 0 — centre -90°, StepScale 6

[Open PDF](plots/fit_0_center_m90_scale_6_oscillation_diagnostics.pdf)

[![Fit 0 preview](support/previews/fit_0_center_m90_scale_6_oscillation_diagnostics.png)](plots/fit_0_center_m90_scale_6_oscillation_diagnostics.pdf)

#### Fit 1 — centre -90°, StepScale 170

[Open PDF](plots/fit_1_center_m90_scale_170_oscillation_diagnostics.pdf)

[![Fit 1 preview](support/previews/fit_1_center_m90_scale_170_oscillation_diagnostics.png)](plots/fit_1_center_m90_scale_170_oscillation_diagnostics.pdf)

#### Fit 2 — centre 0°, StepScale 6

[Open PDF](plots/fit_2_center_p0_scale_6_oscillation_diagnostics.pdf)

[![Fit 2 preview](support/previews/fit_2_center_p0_scale_6_oscillation_diagnostics.png)](plots/fit_2_center_p0_scale_6_oscillation_diagnostics.pdf)

#### Fit 3 — centre 0°, StepScale 170

[Open PDF](plots/fit_3_center_p0_scale_170_oscillation_diagnostics.pdf)

[![Fit 3 preview](support/previews/fit_3_center_p0_scale_170_oscillation_diagnostics.png)](plots/fit_3_center_p0_scale_170_oscillation_diagnostics.pdf)

#### Fit 4 — centre +90°, StepScale 6

[Open PDF](plots/fit_4_center_p90_scale_6_oscillation_diagnostics.pdf)

[![Fit 4 preview](support/previews/fit_4_center_p90_scale_6_oscillation_diagnostics.png)](plots/fit_4_center_p90_scale_6_oscillation_diagnostics.pdf)

#### Fit 5 — centre +90°, StepScale 170

[Open PDF](plots/fit_5_center_p90_scale_170_oscillation_diagnostics.pdf)

[![Fit 5 preview](support/previews/fit_5_center_p90_scale_170_oscillation_diagnostics.png)](plots/fit_5_center_p90_scale_170_oscillation_diagnostics.pdf)

## Measured results

The diagnostic table below gives approximate effective sample sizes (ESS) from
the integrated autocorrelation estimates. Values are listed as `StepScale 6 /
StepScale 170`, and are descriptive for these individual chains.

| Delta-CP centre | `sin2th_12` ESS | `delm2_12` ESS | `delta_cp` ESS |
|---|---:|---:|---:|
| -90° | 6.5 / 869.1 | 10.5 / 691.8 | 5.8 / 2.9 |
| 0° | 6.6 / 796.2 | 5.1 / 249.1 | 3.4 / 2.9 |
| +90° | 4.3 / 541.7 | 5.5 / 502.8 | 5.1 / 7.5 |

Across all three centres, the StepScale-170 runs have much larger estimated
ESS for both targeted parameters. The acceptance fractions move in the
opposite direction:

| Centre | StepScale 6 accepted | StepScale 170 accepted |
|---|---:|---:|
| -90° | 5,292 / 20,000 (26.46%) | 2,269 / 20,000 (11.35%) |
| 0° | 5,146 / 20,000 (25.73%) | 2,110 / 20,000 (10.55%) |
| +90° | 3,944 / 20,000 (19.72%) | 1,664 / 20,000 (8.32%) |

Delta-CP remains highly autocorrelated in both settings (estimated ESS about
3–8 per chain). The observed improvement is therefore specific to exploration
of the two targeted parameters in this comparison; it does not show that the
whole chain has converged or that the proposal minimizes uncertainty in a
reweighted observable.

The ESS values are single-chain estimates from all 20,000 entries, with no
burn-in removal or between-chain convergence assessment. They are not
convergence certificates, and no uncertainty on the ESS estimates was
computed. Acceptance counts and other per-parameter summaries are available
in the [diagnostic CSV](support/oscillation_parameter_diagnostics.csv) and
[original chain-metrics CSV](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/stepsize_compare_6_vs_170_6x20k/results/stepsize_compare_chain_metrics.csv).

Worker stderr contains recurring ROOT `unknown branch -> iep` messages, and
some logs contain broken-pipe messages. The jobs exited successfully and the
workflow manifest passed, but the effect of those messages was not
independently assessed.

## Reproduction and source files

- Original run outputs: [all six ROOT files](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/stepsize_compare_6_vs_170_6x20k/).
  Direct files:
  [fit 0](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/stepsize_compare_6_vs_170_6x20k/burnin_window_0.root),
  [fit 1](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/stepsize_compare_6_vs_170_6x20k/burnin_window_1.root),
  [fit 2](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/stepsize_compare_6_vs_170_6x20k/burnin_window_2.root),
  [fit 3](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/stepsize_compare_6_vs_170_6x20k/burnin_window_3.root),
  [fit 4](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/stepsize_compare_6_vs_170_6x20k/burnin_window_4.root),
  [fit 5](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/stepsize_compare_6_vs_170_6x20k/burnin_window_5.root).
- Original diagnostic outputs: [plots](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/stepsize_compare_6_vs_170_6x20k/plots/) and [results tables](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/stepsize_compare_6_vs_170_6x20k/results/).
- Plot-generation adapter:
  [plot_oscillation_diagnostics.py](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/stepsize_compare_6_vs_170_6x20k/analysis/plot_oscillation_diagnostics.py).
  It validates the six-task manifest and ROOT branch/entry counts, makes all
  six grids, and writes the metrics CSV. To reproduce in the existing
  matplotlib-capable `matplot` environment, use a fresh output directory:

  ```bash
  conda activate matplot
  python3 /data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/stepsize_compare_6_vs_170_6x20k/analysis/plot_oscillation_diagnostics.py \
    --runner /home/ppe/d/driley/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager/runners/stepsize_compare_6_vs_170_6x20k \
    --out /data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/stepsize_compare_6_vs_170_6x20k/plots_reproduced
  ```

  The adapter starts an interactive shell with `mach3_core`, `setupATLAS`, and
  `startroota9` for ROOT extraction; its plotting stage needs Matplotlib and
  NumPy in the invoking Python environment. It refuses to overwrite existing
  plot and CSV outputs.
- Job configuration and completion records:
  [runner config](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager/runners/stepsize_compare_6_vs_170_6x20k/config.yaml),
  [generated per-job configs](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager/runners/stepsize_compare_6_vs_170_6x20k/temp_configs/),
  [umbrella centres](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager/runners/stepsize_compare_6_vs_170_6x20k/umbrella_centers.txt),
  [stage manifest](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager/runners/stepsize_compare_6_vs_170_6x20k/status/burnin_stage_status.json),
  and [workflow summary](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager/runners/stepsize_compare_6_vs_170_6x20k/workflow_stage_summary.txt).
- Proposal inputs:
  [base fit config](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/stepsize_compare_6_vs_170/stepsize_compare_base.yaml),
  [StepScale-170 covariance](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/stepsize_compare_6_vs_170/OscCov_PDG2021_v2_step170.yaml),
  and [baseline covariance](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/mach3-hk/Configs/CovObjs/OscCov_PDG2021_v2.yaml).
- Scheduler and worker logs:
  [Condor job log](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager/runners/stepsize_compare_6_vs_170_6x20k/logs/job_burnin.log),
  [worker stderr](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager/runners/stepsize_compare_6_vs_170_6x20k/errors/),
  [worker screen output](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager/runners/stepsize_compare_6_vs_170_6x20k/screen_output/),
  and [Snakemake log](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager/runners/stepsize_compare_6_vs_170_6x20k/.snakemake/log/2026-11-20T124458.368442.snakemake.log).

## Snapshot integrity

All seven copied PDFs and seven PNG previews were SHA-256 checked against
their originals and matched byte-for-byte. The
[plot source manifest](support/plot_sources.csv) records each copied plot's
relative path, original path, and checksum. This verifies copying only; it is
not an independent scientific validation. No outputs are pending for the
six-job burn-in-only comparison, and no stale plot was identified.
