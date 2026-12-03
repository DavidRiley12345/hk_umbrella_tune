> Historical copy from [REPORT.md](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/posterior_precision/REPORT.md); original retained. Commands and relative paths may refer to the original location.

# Full-data umbrella posterior precision: first pass

120 million weighted rows; no new sampler or production job. Credible regions below are central equal-tailed marginal intervals, not HPD sets, likelihood thresholds, or discovery significance.

## Central results and conditional Monte Carlo error

Default MCSE uses 100,000-entry non-overlapping batches, stratified by window. It propagates both empirical fluctuations and first-order fitted-normalization uncertainty. This is conditional on adequate stationary exploration; see the block-length study.

| Observable | Mean | MCSE(mean), 100k | Posterior SD | P(observable > 0) |
| --- | ---: | ---: | ---: | ---: |
| delta_cp | -1.5510469 | 0.0173 | 0.252635 | 2.73652e-29 |
| sin_delta_cp | -0.96832064 | 0.00124 | 0.0385353 | 2.73652e-29 |
| jarlskog | -0.032761657 | 4e-05 | 0.00142753 | 2.73652e-29 |

## Credible-boundary locations

| Observable | Mass label | Lower | MCSE(lower) | Upper | MCSE(upper) |
| --- | --- | ---: | ---: | ---: | ---: |
| delta_cp | 1 sigma | -1.82331675 | 0.0205 | -1.28935524 | 0.0153 |
| delta_cp | 3 sigma | -2.23842518 | 0.00789 | -0.927646994 | 0.00788 |
| delta_cp | 5 sigma | -2.5128524 | 0.0051 | -0.665202254 | 0.00481 |
| sin_delta_cp | 1 sigma | -1 + 0.00132 | 0.00017 | -0.93414873 | 0.00254 |
| sin_delta_cp | 3 sigma | -1 + 9.06e-08 | 1.25e-08 | -0.772289451 | 0.00323 |
| sin_delta_cp | 5 sigma | -1 + 2e-14 (unresolved) | 6.78e-16 | -0.584963797 | 0.0033 |
| jarlskog | 1 sigma | -0.0340495479 | 2.11e-05 | -0.0314904651 | 7.19e-05 |
| jarlskog | 3 sigma | -0.0355343591 | 1.67e-05 | -0.0262192027 | 9.7e-05 |
| jarlskog | 5 sigma | -0.0363649292 | 3.27e-06 | -0.0200023344 | 0.00011 |

**Do not interpret the displayed digits or a small nominal MCSE as established 5-sigma accuracy.** Every 5-sigma entry is explicitly marked unvalidated. Bin brackets, MCSE/tail-mass ratios and boundary/support warnings are in the CSV.

The lower 5-sigma sine boundary is concentrated in the first occupied endpoint bin: its tiny numerical MCSE is not evidence that a 1e-15-scale location is measured. The lower 5-sigma J boundary has 4 raw rows strictly beyond its boundary bin (repeated rows are not independent). Both are fragile.

Umbrella sampling deliberately oversamples rare delta-CP regions, so raw tail counts must not be interpreted as 120M times the target tail probability. Conversely, a delta-only bias does not guarantee efficient exploration of rare Jarlskog tails involving the mixing angles.

## Block-length sensitivity

| Observable / statistic | 50k MCSE | 100k MCSE | 200k MCSE | 400k MCSE (whole jobs) |
| --- | ---: | ---: | ---: | ---: |
| delta_cp / mean | 0.0149 | 0.0173 | 0.0196 | 0.0201 |
| delta_cp / probability_positive | 8.47e-30 | 8.36e-30 | 7.95e-30 | 8.14e-30 |
| sin_delta_cp / mean | 0.0012 | 0.00124 | 0.00119 | 0.00123 |
| sin_delta_cp / probability_positive | 8.47e-30 | 8.36e-30 | 7.95e-30 | 8.14e-30 |
| jarlskog / mean | 3.86e-05 | 4e-05 | 3.93e-05 | 4.11e-05 |
| jarlskog / probability_positive | 8.47e-30 | 8.36e-30 | 7.95e-30 | 8.14e-30 |

Increasing MCSE with block length means the shorter-block estimate is not a demonstrated plateau. Whole-job batches retain between-job disagreement, but there are only five jobs/window, and shared starts do not establish independently equilibrated replicas.

## Which windows matter?

Whole-job variance attribution puts about **76.6% of the delta-CP mean variance in windows 14-17**. The important windows depend on the observable: delta-CP lower 3/5-sigma boundaries receive substantial contributions from windows 2-12, not only the visibly problematic peak. The fragile lower 5-sigma J estimate is dominated by window 11; this is a support warning, not a robust allocation prescription. See the per-observable contribution tables/plot.

## Nonlinear delta-CP bootstrap cross-check

The compact 4096-bin estimating equations were re-solved in every replicate: 100 replicates each for 100k and 200k batches, around one minute locally. This resamples observed batches without generating new MCMC samples. It validates the delta-CP calculation only, not the exceptionally close-to-support sin(delta_CP) boundary or the full joint Jarlskog estimator.

- [Bootstrap versus linearized errors](plots/nonlinear_delta_bootstrap.pdf)
- [Numerical comparison](results/nonlinear_delta_validation.csv)
- [All 200 bootstrap reconstructions](results/nonlinear_delta_bootstrap.csv)
- [Bootstrap method, seed and timing](results/nonlinear_bootstrap_method.json)

## Checks

- Scan validates every row's window and stored step against the five-job ordering.
- Stored weights are checked against the exact triple-image quartic bias and saved full-precision normalizations at every 10k-entry block start.
- Jarlskog is calculated from all three sampled mixing angles on each row, not fixed angles.
- Every marginal histogram reproduces the exact total weighted mass.
- Exact scalar means use row-level values; quantiles are histogram-interpolated with explicit bin brackets and a coarsened-grid check.
- Fixed-gauge normalization Hessian condition number: 669.25.
- Finite-perturbation normalization derivative relative error: 4.95e-06.
- Five job-set delta-CP reconstructions are actually re-solved on a compact grid; other observable job-set boundaries are first-order reconstructions, explicitly labeled.
- Bootstrap replicates resample complete linearized batches, including normalization response; they are not full nonlinear bootstrap solves.

## Files

- [Plots: densities/CDFs and block-size sensitivity](plots/posterior_precision.pdf)
- [Credible boundaries, MCSEs and warnings](results/credible_boundaries.csv)
- [Means, moments and sign probabilities](results/moments.csv)
- [Fine versus coarsened quantile bins](results/bin_resolution.csv)
- [Five job-set boundaries](results/job_set_boundaries.csv)
- [Independently re-solved job-set delta-CP densities](plots/job_set_delta_cp.pdf)
- [CDF MCSE curves](results/cdf_mcse.csv)
- [Observable-specific window variance contributions](results/window_variance_contributions.csv)
- [Window contribution plots](plots/window_variance_contributions.pdf)
- [Machine-readable summary and limitations](results/summary.json)
- [Input provenance and exact saved normalization constants](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/posterior_precision/cache/metadata.json)
- [Analysis log](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/posterior_precision/log/analyse.log) and [scan log](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/posterior_precision/log/extract.log)

## What would need jobs?

No cluster jobs were launched. Recommended follow-ups, in order:

1. Validate nonlinear resampling for Jarlskog and endpoint-sensitive sin(delta_CP), not just delta_CP. The current compact nonlinear bootstrap already re-solves delta_CP for 100 replicates each at 100k and 200k block lengths in about one minute; no jobs are needed for that check. Extending joint-observable resampling needs a different summary or additional scans; benchmark before submitting anything.
2. Longer independent continuations for windows contributing most to the chosen tail/interval variance. Use frozen proposals, independent seeds and enough length to demonstrate stable batch estimates.
3. Independent overdispersed full-ensemble replication to test common-start and hidden-mode bias, especially before relying on 5-sigma tail boundaries.

A width study or restricted LLH scan is a separate robustness check, not a replacement for Monte Carlo error propagation.
