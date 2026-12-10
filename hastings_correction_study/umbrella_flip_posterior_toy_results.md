# Flip-kernel posterior impact toy

**9 December 2026**

## Summary

This toy asks whether omitting the Hastings correction for the ordering and
octant flip proposals can change a sampled posterior. It compares three algorithms
on the **same synthetic target**, whose posterior probabilities are known:

1. **Likelihood ratio only:** Gaussian proposal, followed by ordering and octant
   flips, accepted using only the target-density ratio.
2. **Hastings corrected:** the same proposal, accepted using the target-density
   ratio multiplied by the reverse/forward proposal-density ratio.
3. **Standalone ordering flip:** choose either a Gaussian step or a
   parameter-dependent ordering flip as a separate move, with probability 50%
   each. The flip leaves the other parameters fixed. There are no octant-flip
   moves in this test. Each move uses the target-density ratio for acceptance.

The corrected and standalone-flip chains agree with the known target to within
Monte Carlo uncertainty. The combined likelihood-only chains show differences
that increase in these examples when the relative ordering preference depends
more strongly on δCP.

**This is not an HK fit or a prediction of the bias in HK posteriors.** The
target, ordering preference and several proposal settings were chosen for the
toy. Real correlations, nuisance parameters, umbrella windows and likelihoods
could change the size or direction of the effect.

[Open the two-page PDF](plots/umbrella_flip_posterior_toy_comparison.pdf)

Each coloured point below is a **probability estimated by that method**, not a
difference. The same colours identify the methods in all three panels; the
dashed line is the known target probability. Each group on the horizontal axis
is a different toy scenario. The bottom two panels show the probabilities in
the two negative-δCP intervals. Their vertical axes are zoomed to make the
comparisons visible. Error bars are one standard error of each estimate. The
second PDF page shows all four δCP intervals.

![Toy impact on ordering probability and binned delta-CP posterior](plots/previews/umbrella_flip_posterior_toy_summary.png)

## Results

The three cases differ in the strength `a` of the toy's δCP-dependent IO/NO
preference. The true integrated IO probability is 50% in all three cases.

| Ordering preference | Known IO probability | Combined, likelihood only | Combined, corrected | Standalone ordering flip |
|---|---:|---:|---:|---:|
| Constant, `a = 0` | 50% | 50.077% | 49.994% | 49.994% |
| Moderate, `a = 1` | 50% | 50.402% | 50.008% | 49.974% |
| Strong, `a = 2` | 50% | 50.954% | 50.056% | 50.013% |

| Ordering preference | Combined likelihood-only minus corrected | Standalone minus corrected |
|---|---:|---:|
| Constant, `a = 0` | +0.083 ± 0.016 percentage points | −0.0004 ± 0.0135 percentage points |
| Moderate, `a = 1` | +0.394 ± 0.030 percentage points | −0.034 ± 0.037 percentage points |
| Strong, `a = 2` | +0.898 ± 0.049 percentage points | −0.043 ± 0.064 percentage points |

Quoted uncertainties are one standard error of the paired difference; they
are not posterior credible intervals. A percentage point is an absolute
difference: for example, 51% minus 50% is one percentage point.

For the strongest case, the change in probability in each δCP interval is:

| δCP interval | Known target | Combined, likelihood only | Combined, corrected | Standalone ordering flip |
|---|---:|---:|---:|---:|
| −180° to −90° | 44.473% | 43.118% | 44.441% | 44.418% |
| −90° to 0° | 42.441% | 43.662% | 42.498% | 42.514% |
| 0° to 90° | 6.316% | 6.638% | 6.349% | 6.289% |
| 90° to 180° | 6.770% | 6.582% | 6.713% | 6.779% |

These are **90-degree bin probabilities**, not a resolved continuous posterior
or credible-interval comparison. For the first interval, likelihood-only minus
corrected is −1.324 ± 0.074 percentage points, while standalone minus corrected
is −0.023 ± 0.095 percentage points. The differences across intervals
approximately sum to zero because the four bins partition the δCP domain. In
the strong case the likelihood-only minus corrected difference in the mean of
sin²θ23 was +0.000015 ± 0.000015, consistent with zero at this precision.
This does not establish that its full posterior is unaffected.

![Binned delta-CP posterior for each toy scenario](plots/previews/umbrella_flip_posterior_toy_delta_bins.png)

## How the toy was constructed

The sampled parameters are Δm²23, sin²θ23 and δCP. The other oscillation
parameters in the flip formula are held fixed. The target is constructed from:

- A Gaussian sin²θ23 distribution with mean 0.528 and width 0.03, truncated to
  0.25–0.75.
- A periodic δCP distribution proportional to `exp(1.5*cos(delta + 1.601))`,
  where δCP is in radians.
- A Δm²23 Gaussian of width `3e-5` in each ordering, with the NO mean at
  `0.002509` and the IO mean obtained by applying the corrected
  parameter-dependent ordering flip to that NO mean.
- An IO/NO **conditional odds** ratio, at a given δCP, of
  `exp(a*sin(delta + 1.601))`. Thus `a = 0` gives constant equal odds;
  for `a = 1` and `a = 2` the odds range from `exp(-a)` to `exp(a)`.
  The construction gives equal integrated ordering probabilities, apart from
  negligible Gaussian tails across the ordering boundary.

### Plots of the model

[Open the two-page target-model PDF](plots/umbrella_flip_posterior_toy_target_model.pdf).
The toy directly specifies an unnormalized **target posterior density**; it
does not define a separate likelihood and prior or use an HK likelihood.

The upper row shows the known δCP density split into its NO and IO
contributions; the black curve is their sum. Each ordering contribution
integrates to approximately 50%, while the total integrates to 100%. The lower
row shows the conditional probability of each ordering at each δCP. In the
constant case the NO and IO curves overlap. The dotted line marks −1.601 rad.

![Toy target model showing delta-CP density and conditional ordering probabilities](plots/previews/umbrella_flip_posterior_toy_delta_model.png)

The next figure shows the toy's Δm²23 and sin²θ23 density for two fixed δCP
values in the strong-dependence case. All panels use the same colour scale,
so their relative brightness reflects the conditional ordering weights as
well as the Gaussian shapes. The white lines are the mass-mode centres.
These are conditional slices, not marginals over δCP; their relative brightness
between rows does not show how probable those δCP values themselves are.

![Toy conditional mass and mixing angle target slices](plots/previews/umbrella_flip_posterior_toy_mass_theta_model.png)

The proposal adds independent Gaussian increments with widths approximately
`5.70e-6` in Δm²23, `0.01343` in sin²θ23, and `0.15` radians in δCP. The
first two are representative values from the earlier proposal calculation;
the δCP width is a toy choice. δCP is wrapped to [−π, π]. After the Gaussian
step, independent 50% gates apply the ordering flip and then the octant flip
about 0.5112, in that order. The ordering flip uses the factor-of-two formula
in the reference covariance.

For the corrected algorithm, the proposal density sums the four possible
flip-gate paths, using their inverse transformations in reverse order. The
transformations have unit absolute Jacobians. The code uses the nearest wrapped
Gaussian δCP displacement rather than an infinite image sum; with the chosen
0.15-radian width, omitted images matter relatively only for displacements
near ±π, which have negligible proposal probability in this toy.

For the standalone test, the Gaussian move uses the same fixed independent
widths and wraps δCP, but does not apply either flip. The ordering move changes
only Δm²23 and leaves sin²θ23 and δCP fixed. At fixed auxiliary parameters
the ordering map is its own inverse and has unit absolute Jacobian, so its
likelihood-only acceptance is valid for this toy. The symmetric Gaussian move
is also accepted with the target ratio; the 50/50 choice is state-independent.
This does not establish correctness for state-dependent move probabilities,
other flip formulas, correlated or adaptive Gaussian steps, or combinations
with octant moves in the actual fitter.

## Sampling and uncertainty

Each case used 128 independently seeded replicas, with 40,000 burn-in steps and
400,000 recorded steps per replica and algorithm. The three algorithms in each
replica share random numbers, so the uncertainty on their difference is
calculated from the **128 paired replica differences**, not by treating
individual MCMC steps as independent. Replica seeds start at 20261209001.

For the strong case the mean acceptance was 57.40% for likelihood-only and
56.30% for corrected, and 67.56% for standalone; each replica had approximately
90,804, 86,339 and 106,695 accepted ordering transitions, respectively. The
move mixtures differ, so acceptance alone is not a fair efficiency comparison.
Agreement of the corrected and standalone algorithms with this known toy target
and the replica errors are useful checks,
but do not validate the full MaCh3 proposal kernel or establish convergence of
any actual HK chain.

## Files and reproduction

- [Toy source](umbrella_flip_posterior_impact_toy.cpp)
- [Plotting script](plot_umbrella_flip_posterior_impact_toy.py)
- Updated paired results: [constant](results/umbrella_flip_toy_standalone_equal_ordering_results.txt),
  [moderate](results/umbrella_flip_toy_standalone_moderate_ordering_results.txt),
  [strong](results/umbrella_flip_toy_standalone_variable_ordering_results.txt).
  They also retain the original and corrected results for the same seeds.
- The [results directory](results/) also retains the original two-algorithm
  summaries from before the standalone-flip test.
- [Associated run plan](../notes/high_statistics_umbrella_run_plan.md)

Continue development for this study within this folder. To regenerate the
summaries from the existing source (this overwrites the three updated results):

```bash
cd ~/Projects-HK-MaCh3/hk_umbrella_tune/hastings_correction_study
g++ -O3 -std=c++17 -Wall -Wextra -pedantic \
  umbrella_flip_posterior_impact_toy.cpp -o umbrella_flip_posterior_impact_toy
./umbrella_flip_posterior_impact_toy 128 40000 400000 0 \
  > results/umbrella_flip_toy_standalone_equal_ordering_results.txt
./umbrella_flip_posterior_impact_toy 128 40000 400000 1 \
  > results/umbrella_flip_toy_standalone_moderate_ordering_results.txt
./umbrella_flip_posterior_impact_toy 128 40000 400000 2 \
  > results/umbrella_flip_toy_standalone_variable_ordering_results.txt
```

The runs took roughly half a minute per case in the tested environment. To
regenerate both PDFs and their previews from those summaries:

```bash
module load root/6.28.06
python3 plot_umbrella_flip_posterior_impact_toy.py
```
