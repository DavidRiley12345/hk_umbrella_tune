# Coupled theta13 and octant flip: pilot findings

**Date:** 2026-12-10  
**Status:** Encouraging exploratory result; not yet validated for production.

## Recommendation for future agents

The user wants to move forward with the coupled flip. Consider using the
paired `sin2th_23` and `sin2th_13` reflection in future octant-flip studies,
and compare it with the original proposal. Do not treat this pilot as proof
that the complete proposal kernel samples the intended posterior: establish
proposal reversibility and any necessary Hastings correction before using it
for production inference.

## Proposal and motivation

Let `y = sin2th_23` and `x = sin2th_13`. The original octant group reflects
`y` about 0.5112. The coupled pilot adds an `x` reflection to that same
50% gate:

```text
y' = 2 * 0.5112 - y
x' = 2 * 0.02256 - x
```

The theta13 midpoint is an approximate first guess. The leading appearance
amplitude is proportional to `y * x * (1 - x)`. At the starting point
`(y, x) = (0.528, 0.0218)`, the existing theta23 reflection gives
`y' = 0.4944`; equating that leading amplitude gives `x' = 0.0233177`.
The midpoint of the two x values is approximately 0.02256. A fixed paired
reflection does not preserve this amplitude exactly at every point.

The paired reflection is its own inverse and has absolute Jacobian
determinant one. That alone does not establish detailed balance for its
composition with the continuous proposal, parameter bounds, other
parameters, and the separately gated functional ordering flip.

## Test configuration

Two 1,000-step stat-only pilots used the same `-90` degree umbrella window,
starting state, seed 900000, fixed proposal scales, and both flip gates.
Adaptation was disabled, reactor constraint was disabled, and proposed values
were saved. The only intentional proposal change was adding the theta13
reflection to the existing `sin2th_23` group. The ordering-flip group remained
unchanged. Both workflows completed and their output manifests passed.

- [Original pilot configuration](../octant_flipping_tests/proposal_logging_1000_steps/base_jointfit.yaml)
  and [output](../octant_flipping_tests/proposal_logging_1000_steps/output/burnin_window_0.root).
- [Coupled pilot configuration](../octant_flipping_tests/coupled_theta13_midpoint_0p02256_1000_steps/base_jointfit.yaml),
  [covariance configuration](../octant_flipping_tests/coupled_theta13_midpoint_0p02256_1000_steps/coupled_covariance.yaml),
  and [output](../octant_flipping_tests/coupled_theta13_midpoint_0p02256_1000_steps/output/burnin_window_0.root).
- The worker log confirmed that both `sin2th_23` and `sin2th_13` used the
  `sin2th_23` group, with midpoints 0.5112 and 0.02256 respectively.

## Results

The categories identify which gates fired, not necessarily whether an
octant or ordering actually changed.

| Triggered gates | Original acceptance | Coupled acceptance |
|---|---:|---:|
| Neither | 62/268 (23.1%) | 61/268 (22.8%) |
| Ordering only | 0/223 (0%) | 0/223 (0%) |
| Octant only | 32/256 (12.5%) | 67/256 (26.2%) |
| Both | 0/253 (0%) | 0/253 (0%) |
| All proposals | 94/1000 (9.4%) | 128/1000 (12.8%) |

Within octant-only proposals, 10 of 181 proposed crossings of
`sin2th_23 = 0.5` were accepted in the original run, compared with 39 of
165 in the coupled run. The crossing calculation compares the previous
saved current state to the final proposal and excludes step 0. It includes
the continuous throw, not just the reflection.

For octant-only proposals after step 0, the median
`LogLProp - previous current LogL` decreased from 7.48 to 2.97. The coupled
traces also show more frequent movement between theta23 and theta13 regions.
These observations support the proposed mechanism, but do not by themselves
establish its effect on long-run mixing or posterior accuracy. No
ordering-changing proposals were accepted in either pilot.

## Plots and tables

- [Acceptance and likelihood comparison](../octant_flipping_tests/baseline_vs_coupled_theta13/plots/acceptance_and_likelihood_comparison.pdf)
- [All oscillation-parameter trace comparisons](../octant_flipping_tests/baseline_vs_coupled_theta13/plots/all_oscillation_parameter_trace_comparison.pdf)
- [Theta23 and theta13 traces](../octant_flipping_tests/baseline_vs_coupled_theta13/plots/theta23_theta13_trace_comparison.pdf)
- [Octant proposal endpoints](../octant_flipping_tests/baseline_vs_coupled_theta13/plots/octant_proposal_endpoints_comparison.pdf)
- [Original category summary](../octant_flipping_tests/proposal_logging_1000_steps/results/flip_category_summary.csv)
  and [coupled category summary](../octant_flipping_tests/coupled_theta13_midpoint_0p02256_1000_steps/results/flip_category_summary.csv).

## Limitations and next steps

- One short chain per method, one window, one starting point and the same
  seed are not independent replications or a convergence test. The chains
  diverge after different accept/reject decisions; the common seed does not
  make subsequent states identical. Repeat longer comparisons with multiple
  independent seeds and starting states, including different windows.
- The test is stat-only, without a reactor constraint. Effects with floating
  systematics or other likelihood configurations are not established.
- Check detailed balance and proposal ratios for the full composed kernel,
  including the continuous covariance and separately gated ordering flip.
  The [non-finite functional ordering-flip bug](bug_report_nonfinite_functional_ordering_flip.md)
  is a separate unresolved issue; neither pilot observed non-finite ordering
  proposals, which does not establish that the bug cannot occur in real fits.
- Compare actual octant transitions, autocorrelation, effective sample sizes,
  posterior consistency and acceptance, not acceptance alone. Validate any
  production configuration separately; the isolated pilot did not alter
  production settings or the running systematics workflows.
