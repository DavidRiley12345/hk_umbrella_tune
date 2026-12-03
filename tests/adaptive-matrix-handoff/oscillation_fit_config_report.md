> Historical copy from [oscillation_fit_config_report.md](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/oscillation_fit_config_report.md); original retained. Commands and relative paths may refer to the original location.

# Oscillation step-scale fit configs and results

Prepared 2026-11-24. This report covers four completed, burn-in-only pilot
runs. Each chain has 20,000 recorded steps; these short diagnostics are not
production posterior samples or convergence claims. The runner manifests
report all expected jobs passed.

## Shared fit setup

- `MR2T2`, SK enabled, ND280 disabled, Asimov and stat-only enabled.
- The six oscillation parameters vary; baseline and density are fixed.
- Generalized-Gaussian umbrella bias, beta 1.0, width 0.25 rad, with centres
  at -90, 0 and +90 degrees.
- Fixed-proposal fits have adaptation and Robbins-Monro disabled, and do not
  rescale delta-CP's StepScale for the umbrella width.
- Actual settings were checked in each ROOT file's embedded `MaCh3_Config`.
  The nominal-vs-derived runner has six jobs (two proposals per centre) and
  records `UmbrellaNumber: 6`; the other three runners have one job per centre
  and record `UmbrellaNumber: 3`. All are burn-in-only, with no continuations.

## Where the derived StepScales came from

The source is [oscillation_all_adapt_3x20k](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/oscillation_all_adapt_3x20k).
It ran one 20,000-step adaptive chain at each of -90, 0 and +90 degrees,
without flips. Its starting StepScales were 170 for `sin2th_12` and
`delm2_12`, 30 for `sin2th_13`, and 6 for `sin2th_23`, `delm2_23` and
`delta_cp`.

Adaptive settings: `xsec_cov.DoAdaption: true`; Robbins-Monro enabled with
target acceptance 0.234; `StartThrow: 500`, `StartUpdate: 0`,
`EndUpdate: 20000`, `UpdateStep: 100`, and `SaveNIterations: 10`.
`XsecStepScale` was 0.01. Umbrella step-scale adjustment was enabled for this
adaptive run (factor 1); the fixed-proposal runs turn it off.

The recommendation script derives each parameter's scale from the final
adaptive matrix diagonal,
`sqrt(final matrix variance) / (proposal error * XsecStepScale)`, then takes
the median of the three window estimates. Those medians are the values used
in the derived and both flip-enabled covariance YAMLs:

| Parameter | Nominal input scale before updates | -90° window | 0° window | +90° window | Median used |
|---|---:|---:|---:|---:|---:|
| `delta_cp` | 6.0 | 3.1 | 1.4 | 1.9 | 1.9 |
| `sin2th_13` | 30.0 | 135.9 | 103.8 | 67.4 | 103.8 |
| `sin2th_23` | 6.0 | 85.5 | 64.0 | 28.7 | 64.0 |
| `delm2_23` | 6.0 | 22.1 | 16.8 | 14.2 | 16.8 |
| `sin2th_12` | 6.0 | 108.4 | 84.9 | 80.0 | 84.9 |
| `delm2_12` | 6.0 | 106.3 | 90.6 | 80.5 | 90.6 |

The adaptive source run itself started `sin2th_12` and `delm2_12` at 170.0;
the table shows their nominal pre-update value of 6.0 for comparison.

These are per-parameter scale recommendations, not a transfer of the full
learned covariance matrix. The adaptive matrices show a strong
`sin2th_23`-`sin2th_13` correlation (maximum absolute correlation 0.826),
so the scalar scales do not capture all learned parameter correlations.

Sources: [adaptive base config](oscillation_all_adapt_3x20k/oscillation_all_adapt_base.yaml),
[input covariance](oscillation_all_adapt_3x20k/OscCov_PDG2021_v2_step170_no_flips.yaml),
[scale derivation script](oscillation_all_adapt_3x20k/analysis/suggest_oscillation_scales.py),
[per-window estimates](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/oscillation_all_adapt_3x20k/results/step_scale_suggestions_by_center.csv),
[scale summary](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/oscillation_all_adapt_3x20k/results/step_scale_recommendation_summary.csv),
and [completion manifest](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager/runners/oscillation_all_adapt_3x20k/status/burnin_stage_status.json).

## Fixed-fit proposals and flips

All three derived fixed-proposal fits use the same six StepScales from the
table above. The distinction between them is the flip configuration.
`CircularBounds` on `delta_cp` is present in all four covariance configs; it
wraps delta-CP and is not an oscillation flip.

| Fit set | Covariance/config | Flip setup |
|---|---|---|
| Nominal, no flips | `OscCov_PDG2021_v2_nominal_no_flips.yaml` | No flips |
| Derived, no flips | `OscCov_PDG2021_v2_derived_no_flips.yaml` | No flips |
| Derived, flips re-enabled | `OscCov_PDG2021_v2_derived.yaml` | `sin2th_23` flip about 0.5112 and functional `delm2_23` flip; no `sin2th_13` flip |
| Derived, coupled flips | `OscCov_PDG2021_v2_derived_coupled_s23_s13.yaml` | `sin2th_23` about 0.5112 and `sin2th_13` about 0.0225 in shared `theta23_theta13` group, plus functional `delm2_23` flip |

The nominal StepScales for the six parameters are 6, except `sin2th_13` at
30. The fixed-fit configuration sources are [nominal-vs-derived](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/oscillation_step_scale_derived_vs_nominal_3x20k),
[re-enabled flips](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/oscillation_step_scale_derived_reenabled_flips_3x20k),
and [coupled flips](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/oscillation_step_scale_derived_coupled_s23_s13_3x20k).

Observed accepted fractions from the 20,000-step chains:

| Fit set | -90 deg | 0 deg | +90 deg |
|---|---:|---:|---:|
| Adaptive scale source, no flips | 24.08% | 24.37% | 24.33% |
| Nominal scales, no flips | 42.93% | 15.41% | 14.29% |
| Derived scales, no flips | 24.30% | 14.94% | 12.32% |
| Derived, flips re-enabled | 10.10% | 6.24% | 3.14% |
| Derived, coupled flips | 11.89% | 5.90% | 3.05% |

The fixed-proposal results are short-chain comparisons; acceptance alone is
not a measure of sampling efficiency or convergence.

## Embedded diagnostic plots

Each PNG shows trace, marginal histogram and autocorrelation panels for all
six oscillation parameters. Click a preview to open its PDF.

### Adaptive scale source

| -90 deg | 0 deg | +90 deg |
|---|---|---|
| [![Adaptive fit 0](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/oscillation_all_adapt_3x20k/support/previews/fit_0_center_m90_oscillation_diagnostics.png)](oscillation_all_adapt_3x20k/plots/fit_0_center_m90_oscillation_diagnostics.pdf) | [![Adaptive fit 1](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/oscillation_all_adapt_3x20k/support/previews/fit_1_center_p0_oscillation_diagnostics.png)](oscillation_all_adapt_3x20k/plots/fit_1_center_p0_oscillation_diagnostics.pdf) | [![Adaptive fit 2](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/oscillation_all_adapt_3x20k/support/previews/fit_2_center_p90_oscillation_diagnostics.png)](oscillation_all_adapt_3x20k/plots/fit_2_center_p90_oscillation_diagnostics.pdf) |

### Nominal vs derived, no flips

| Centre | Nominal | Derived |
|---|---|---|
| -90 deg | [![Nominal fit 0](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/oscillation_step_scale_derived_vs_nominal_3x20k/support/previews/fit_0_nominal_center_m90_oscillation_diagnostics.png)](oscillation_step_scale_derived_vs_nominal_3x20k/plots/fit_0_nominal_center_m90_oscillation_diagnostics.pdf) | [![Derived fit 1](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/oscillation_step_scale_derived_vs_nominal_3x20k/support/previews/fit_1_derived_center_m90_oscillation_diagnostics.png)](oscillation_step_scale_derived_vs_nominal_3x20k/plots/fit_1_derived_center_m90_oscillation_diagnostics.pdf) |
| 0 deg | [![Nominal fit 2](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/oscillation_step_scale_derived_vs_nominal_3x20k/support/previews/fit_2_nominal_center_p0_oscillation_diagnostics.png)](oscillation_step_scale_derived_vs_nominal_3x20k/plots/fit_2_nominal_center_p0_oscillation_diagnostics.pdf) | [![Derived fit 3](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/oscillation_step_scale_derived_vs_nominal_3x20k/support/previews/fit_3_derived_center_p0_oscillation_diagnostics.png)](oscillation_step_scale_derived_vs_nominal_3x20k/plots/fit_3_derived_center_p0_oscillation_diagnostics.pdf) |
| +90 deg | [![Nominal fit 4](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/oscillation_step_scale_derived_vs_nominal_3x20k/support/previews/fit_4_nominal_center_p90_oscillation_diagnostics.png)](oscillation_step_scale_derived_vs_nominal_3x20k/plots/fit_4_nominal_center_p90_oscillation_diagnostics.pdf) | [![Derived fit 5](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/oscillation_step_scale_derived_vs_nominal_3x20k/support/previews/fit_5_derived_center_p90_oscillation_diagnostics.png)](oscillation_step_scale_derived_vs_nominal_3x20k/plots/fit_5_derived_center_p90_oscillation_diagnostics.pdf) |

### Derived scales, flips re-enabled

| -90 deg | 0 deg | +90 deg |
|---|---|---|
| [![Re-enabled flips fit 0](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/oscillation_step_scale_derived_reenabled_flips_3x20k/support/previews/fit_0_derived-flips_center_m90_oscillation_diagnostics.png)](oscillation_step_scale_derived_reenabled_flips_3x20k/plots/fit_0_derived-flips_center_m90_oscillation_diagnostics.pdf) | [![Re-enabled flips fit 1](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/oscillation_step_scale_derived_reenabled_flips_3x20k/support/previews/fit_1_derived-flips_center_p0_oscillation_diagnostics.png)](oscillation_step_scale_derived_reenabled_flips_3x20k/plots/fit_1_derived-flips_center_p0_oscillation_diagnostics.pdf) | [![Re-enabled flips fit 2](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/oscillation_step_scale_derived_reenabled_flips_3x20k/support/previews/fit_2_derived-flips_center_p90_oscillation_diagnostics.png)](oscillation_step_scale_derived_reenabled_flips_3x20k/plots/fit_2_derived-flips_center_p90_oscillation_diagnostics.pdf) |

### Derived scales, coupled sin2th_23-sin2th_13 flips

| -90 deg | 0 deg | +90 deg |
|---|---|---|
| [![Coupled flips fit 0](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/oscillation_step_scale_derived_coupled_s23_s13_3x20k/support/previews/fit_0_derived-coupled-s23-s13-flips_center_m90_oscillation_diagnostics.png)](oscillation_step_scale_derived_coupled_s23_s13_3x20k/plots/fit_0_derived-coupled-s23-s13-flips_center_m90_oscillation_diagnostics.pdf) | [![Coupled flips fit 1](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/oscillation_step_scale_derived_coupled_s23_s13_3x20k/support/previews/fit_1_derived-coupled-s23-s13-flips_center_p0_oscillation_diagnostics.png)](oscillation_step_scale_derived_coupled_s23_s13_3x20k/plots/fit_1_derived-coupled-s23-s13-flips_center_p0_oscillation_diagnostics.pdf) | [![Coupled flips fit 2](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/oscillation_step_scale_derived_coupled_s23_s13_3x20k/support/previews/fit_2_derived-coupled-s23-s13-flips_center_p90_oscillation_diagnostics.png)](oscillation_step_scale_derived_coupled_s23_s13_3x20k/plots/fit_2_derived-coupled-s23-s13-flips_center_p90_oscillation_diagnostics.pdf) |

## Notes from prior reports

- The [StepScale 6-vs-170 report](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/tests/2026-11-20-step-scale-6-vs-170/README.md)
  found improved estimated ESS for `sin2th_12` and `delm2_12` at scale 170,
  alongside lower acceptance; `delta_cp` remained highly autocorrelated.
  Those were separate fixed-proposal chains, not these adaptive-scale fits.
- The [adaptive-matrix handoff report](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/tests/2026-11-19-adaptive-matrix-handoff/README.md)
  concerns different continuation/reload tests. It cautions that accepted
  increments are not direct proposal widths and that a direct loaded-vs-saved
  matrix check remained outstanding; those tests are not the source of the
  StepScales documented here.
- The broader [project status](../../notes/status.md)
  records those same cautions and the earlier fixed-scale comparison.
