> Historical copy from [README.md](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/posterior_precision/README.md); original retained. Commands and relative paths may refer to the original location.

> Historical [logs](/data/neutrino02/driley/hk_umbrella_window_allocation/posterior-precision/log/) and the [extraction cache](/data/neutrino02/driley/hk_umbrella_window_allocation/posterior-precision/cache/) were copied to data storage; their originals remain in the workspace. Check paths before rerunning the copied scripts.

# Umbrella posterior precision

Self-contained first-pass analysis of the existing **120-million-row,
stat-only MO_mpihalf weighted posterior**. No sampling jobs are submitted.
Start with [the results report](REPORT.md).

## What this measures

- Marginal distributions, exact weighted means, second moments and sign
  probabilities for delta_CP, sin(delta_CP) and the Jarlskog invariant.
- Central **equal-tailed** intervals containing the standard-normal
  1/3/5-sigma masses: approximately 0.6826895, 0.9973002 and 0.9999994267.
  Each 5-sigma tail therefore has mass approximately 2.8665e-7.
  These are not HPD intervals, likelihood-ratio thresholds or discovery
  significances. A different credible-set convention would give different
  boundaries, especially for the bounded sine distribution.
- Conditional Monte Carlo standard errors (MCSEs), including first-order
  uncertainty in fitted umbrella normalizations, with batch sizes 50k,
  100k, 200k and 400k. A 400k batch is one complete original job.
- A 1,000-replicate bootstrap of linearized batch influences for all three
  observables. This is explicitly **not** 1,000 nonlinear umbrella solves.
- Five genuinely re-solved delta_CP job-set reconstructions, and
  100 nonlinear delta_CP block-bootstrap reconstructions at each of two
  batch sizes, using compact histograms rather than rereading ROOT chains.
- Window-by-window contributions to the estimated variance of each
  observable/boundary: a first ingredient for later allocation work.

The Jarlskog definition uses each row's sampled squared mixing angles:

```text
s12 = sin(theta12)^2, s13 = sin(theta13)^2, s23 = sin(theta23)^2
J = sqrt(s12*(1-s12)*s23*(1-s23)*s13) * (1-s13) * sin(delta_CP)
```

Angles are not fixed to their nominal values. The absolute mathematical
bound is `|J| <= 1/(6*sqrt(3))`. Systematics fixed in this stat-only dataset
remain fixed: this analysis does not manufacture their marginalized effect.

## Running

Use the existing PPE ROOT/numerical environment. From an interactive Bash
with the user's shell helpers:

```bash
conda activate mach3_core
setupATLAS
startroota9
lsetup "views LCG_104 x86_64-el9-gcc11-opt"
bash /home/ppe/d/driley/Projects/hk_umbrella_window_allocation/posterior_precision/run.sh
```

`run.sh` uses one E-core CPU (16), one numerical thread, and existing
installed dependencies. It reuses a complete extraction cache, regenerates
derived analysis outputs, and preserves an existing nonlinear-bootstrap
result. It never writes to the original ROOT file or launches scheduler jobs.
It is a sequential runner, not safe for concurrent invocations in this folder.

Individual commands, from this folder:

```bash
python3 test_estimators.py
python3 extract.py
python3 analyse.py --replace
python3 nonlinear_check.py --replicates 100
# Refresh the report to incorporate the nonlinear validation:
python3 analyse.py --replace
```

The extractor refuses to overwrite a partial cache. The nonlinear checker
refuses to overwrite its existing sample. Preserve/inspect partial results
before restarting; do not silently reuse a different input. `extract.py`
also accepts `--manifest` and `--cache` for explicit extraction experiments,
but inference here deliberately requires the original balanced 60-window,
five-job, 400k/job layout. It is not a general unequal-allocation solver.

## Implementation and approximations

### Single full-data scan

[extract.py](extract.py) loads [scan.cpp](scan.cpp) with ROOT's interpreter.
Only the required branches are read. It validates **every** row's window
and stored step against the known numeric concatenation order. Temporal
blocks never cross job boundaries. We retain all rows, including repeated
states; no additional burn-in or thinning is applied.

The cache holds 10k-entry block summaries:

- Unweighted 4096-bin delta_CP counts for normalization equations.
- Exact saved-weight marginal histograms for the three observables.
- Exact row-level weighted first/second/sign moments.
- Global weighted joint histograms of delta_CP with the other observables,
  used for their normalization sensitivity.

The sine axis has geometrically spaced bins near +/-1. This avoids
automatically rounding all extreme lower boundaries to -1, but cannot
create samples that are not present. The J axis covers its mathematical
support. Quantile interpolation assumes constant density **within a bin**;
bin brackets and a coarsened-grid check are always retained.

Extraction checks the saved weights at every block start against the
triple-image quartic bias with width 0.25, beta 1 and full-precision final
`z` values read from the solution's evolution graphs. A mismatch fails
explicitly. This validates the assumed dataset/bias configuration rather
than silently applying it to arbitrary runs.

The binary arrays are native-endian, uncompressed NumPy-compatible files
with shapes fixed by [cache/metadata.json](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/posterior_precision/cache/metadata.json),
[cache/axes.npz](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/posterior_precision/cache/axes.npz) and the extractor/reader source. They are
reproducible intermediate summaries, not a second copy of the full chain.
Expect roughly 1.7 GiB of logical cache arrays; filesystem compression may
make physical usage much smaller.

### Normalization uncertainty

For these **equal-population windows**, write

```text
f_i = -log(z_i)
D(x) = sum_i psi_i(x) exp(f_i)
r_i(x) = psi_i(x) exp(f_i) / D(x)
w(x) = 1 / D(x)
```

The solver's fixed-point solution obeys `sum_rows r_i = N/60`. We solve
the corresponding convex objective on the delta_CP grid with a fixed
free-energy gauge. The shared bias normalization cancels. Its Hessian is
the empirical mean of `diag(r) - r r^T`.

For a normalized weighted expectation `mu`, the fixed-normalization
contribution of batch `b` is

```text
d_b = sum_b w(x) * (g(x) - mu) / sum_all w(x)
```

Let `s_b = sum_b r(x) / N`, `H` be the Hessian above, and

```text
Q_i = sum_all w(x) * (g(x)-mu) * r_i(x) / sum_all w(x).
```

The complete first-order influence is

```text
I_b = d_b + s_b^T H^-1 Q.
```

For admissible resampling, coefficients sum to zero within each window.
Consequently window-constant offsets cancel. Batch-variance estimates
center influences within each window; the job-set reconstruction does the
same explicitly. The gauge choice has no effect on a normalized observable.
CDF indicators give boundary errors via the quantile delta method
`delta_q = -delta_CDF(q)/density(q)`. This can fail in sparse/endpoint bins,
which are flagged rather than presented as validated precision.

[estimators.py](estimators.py) contains the small numerical implementation;
[analyse.py](analyse.py) handles the observable summaries and outputs.
Normalization sensitivity is integrated on histogram centres, not evaluated
with 60 exponentials on every original row. The original saved-weight
central moments/histograms are kept as the central answer; compressed
re-solves are separate approximation/uncertainty checks.

### Correlated trajectories and bootstrap

Batch means treat sufficiently long, non-overlapping batches as
approximately independent. The variance contribution of a window with
`m` batches is `m/(m-1) * sum_b (I_b - mean_window(I))^2`.
Their sum gives the pooled estimator variance. **No plateau is assumed.**
The whole-job result provides a between-job check, with only five jobs per
window and no guarantee of independent equilibration from shared starts.

The linearized bootstrap resamples batches independently within each
window, pooling that window's five jobs. The nonlinear checker follows
the same stratification but actually re-solves the compact equations for
each sampled delta_CP histogram. It retains all 60 windows with equal
sample counts. It does not evaluate sin/J nonlinear bootstrap boundaries:
the global joint summaries are insufficient to do that exactly for a
resampled collection of blocks.

## What not to conclude

- A converged normalization solve does not establish MCMC convergence.
- These errors cannot detect regions absent from every chain or correct
  shared non-equilibration bias.
- Weight-only Kish ESS is saved as a diagnostic, **not** used as a
  temporal-correlation-aware ESS.
- Huge raw counts from strongly biased windows need not imply high
  precision for a target tail; nor is the target tail limited to
  `120 million * target_probability` raw entries, since umbrellas deliberately
  oversample rare target regions.
- A lower sine boundary essentially equal to -1 can have a tiny numerical
  delta-method error while being supported by only one occupied bin.
- MCSE bands are conditional Monte Carlo errors, not additional posterior
  credible regions. Plot bands are pointwise, not simultaneous.
- Delta_CP intervals use the [-pi,pi] coordinate. The present peak is away
  from the seam; do not reuse this as a shortest-circular-arc implementation.
- Window variance fractions are preliminary; fragile tail contributions
  should not be turned directly into production allocation decisions.

## Validation and sources

The local regression tests cover Gaussian 1/3/5-sigma quantiles, the
implicit-normalization derivative and gauge invariance, no mutation of
count inputs, and quantile/batch-variance response. Full-data validation
also checks total marginal mass, probability conservation, a finite
perturbation of normalization equations, histogram-grid sensitivity and
agreement with independently solved job sets.

Related standard methods:

- [Thiede et al., EMUS error analysis](https://arxiv.org/abs/1603.04505):
  asymptotic variance and observable-specific window contributions.
- [Li et al., correlated MBAR error analysis (2023)](https://pmc.ncbi.nlm.nih.gov/articles/PMC10845960/):
  propagation of normalization and correlated-trajectory uncertainty.
- [Zhu and Hummer, WHAM convergence/error estimation](https://pmc.ncbi.nlm.nih.gov/articles/PMC3271861/):
  normalization uncertainty and incomplete-exploration diagnostics.

This folder implements the equal-population estimating-equation
linearization explicitly; it does not claim to call or reproduce an EMUS
package implementation.

See [REPORT.md](REPORT.md) for the numerical results and prioritized
follow-up work. All scripts, cache, logs, plots and derived outputs for
this first pass are contained in this folder; only the original scientific
input and existing environment are external dependencies.
