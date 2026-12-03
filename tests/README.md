# Tests and analyses

Start here to find a question, its plots and the scripts used. Original data,
configs and logs are linked from each test's README and from
[copied-file-origins.csv](copied-file-origins.csv). Data-storage links work
only where that filesystem is available.

## Find a script

- [Core scripts](../scripts/core-scripts/README.md): trace, histogram and autocorrelation
  plotters; burn-in/parallel trace comparison.
- [One-off scripts](../scripts/one-off-scripts/README.md): standalone experiments.
  Scripts specific to a named test are also kept with that test.
- [2D and 3D ridge scans](ridge_scans/README.md): scan and processing code.
- [Latest three-truth solve and plotting scripts](ordering-adaptation-hk10-three-truths/umbrella_solve_final300k_20261201/).

## Current results

- [HK10 ordering-aware, three truths](ordering-adaptation-hk10-three-truths/README.md):
  90 validated chains and three final-300k solves. Open the
  [linear delta-CP plots](ordering-adaptation-hk10-three-truths/umbrella_solve_final300k_20261201/plots/reweighted_delta_cp_three_asimovs.pdf)
  or [log plots](ordering-adaptation-hk10-three-truths/umbrella_solve_final300k_20261201/plots/reweighted_delta_cp_three_asimovs_log.pdf).
  These include adaptive samples; workflow success is not scientific
  convergence or validation of extreme tails.
- [Posterior precision and allocation baseline](posterior-precision/README.md):
  [report](posterior-precision/REPORT.md), uncertainty and window contributions.
- [Likelihood ridge scans](ridge_scans/README.md): fixed-nuisance 2D and 3D
  scans, not fully profiled likelihoods.

## Comparisons and pilots

- [Adaptive matrix handoff](2026-11-19-adaptive-matrix-handoff/README.md):
  gathered report; [additional source scripts and plots](adaptive-matrix-handoff/README.md).
- [StepScale 6 versus 170](2026-11-20-step-scale-6-vs-170/README.md):
  six short-chain comparisons.
- [Delta-CP mixing and R-hat](2026-11-18-dcp-window-mixing/README.md):
  baseline investigation; [other baseline processing](baseline-mo-mpihalf/README.md).
- [10k delta-CP adaptation pilot](delta-cp-adaptation-pilot-10k/README.md)
  and [100k adaptation/continuations](delta-cp-adaptation-100k/README.md).
- Ordering-aware pilots: [150k](ordering-adaptation-150k-pilot/README.md),
  [HK1 Asimov peak](ordering-adaptation-hk1-asimov-peak/README.md) and
  [HK1 feature test](ordering-adaptation-hk1-feature-test/README.md).
- [Superseded HK10 campaign](ordering-adaptation-hk10-superseded/README.md):
  historical, misconfigured for the intended delta-CP test; not the current
  feature result.
- [Interrupted early ordering pilot](ordering-adaptation-interrupted-pilot/README.md)
  and [Condor integration smoke](condor-integration-smoke/README.md).

The three dated gathered reports are snapshots and retain their original
selections. Results and source scripts are not automatically refreshed.
Historical copies can contain machine-specific paths or write beside their
original run. Check each script before running it and choose fresh output
paths. No jobs were submitted during this reorganization.
