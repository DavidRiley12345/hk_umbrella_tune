> Historical copy from [README.md](/data/neutrino02/driley/hk_umbrella_window_allocation/ordering_specific_delta_cp_adaptation_hk10yr_three_truths_20261129/umbrella_solve_final300k_20261201/README.md); original retained. Commands and relative paths may refer to the original location.

# Umbrella solves: final 300k steps, three Asimov points

## Selection and implementation

Three one-off Glasgow HTCondor jobs, coordinated by the local
[Snakefile](Snakefile), one per truth: -1.601, 0, +1.601 radians.
This runner is separate from the completed MCMC runners and does not
submit any new chains.

Each solve uses all 30 completed burn-in chains for its truth. Input
directories contain only symbolic links to the original ROOT files.
`burnin_cutoff: 200000` discards the first 200,000 tree entries in the
solver itself, during both fitting and weighted-output writing.
The chains have consecutive steps 0-499999, so each solve retains
steps 200000-499999: 300,000 per window, 9,000,000 total, without thinning.
No trimmed chain copies are made.

**This intentionally includes 200k adaptive steps and 100k frozen steps,**
as confirmed by the user. It is not a frozen-only posterior selection.

The existing batch-manager runner's `umbrella_solver` rule is the reference:
200,000 maximum iterations, tolerance 1e-10, print frequency 500,
delta_cp as the variable, and 32 CPUs / 24 GB RAM per job.
OpenMP, the convergence robustness check, and window caching are enabled.
The double cache for 30 x 30 x 300,000 values alone is about 2.01 GiB.
Each job requests 16 GB scratch disk; outputs go directly to shared storage.
Convergence time is data-dependent; initially budget tens of minutes to
hours, not a guaranteed wall time.

The original runner's post-processing rules are Slurm-only and expect
parallel outputs. This user-approved one-off runner instead submits
exactly three Condor jobs through Snakemake, preserving the original
run settings and state. No source repositories or shared builds were
modified.

## Solver and runtime

[Isolated solver](/data/neutrino02/driley/hk_umbrella_window_allocation/ordering_specific_delta_cp_adaptation_hk10yr_three_truths_20261129/umbrella_solve_final300k_20261201/build/UmbrellaSolver), built from the unmodified solver
source at `feature-solver-memory` commit
`48431731b603909994479a8326a4d6872929a8ca`.
This includes the existing burn-in cutoff and solver optimizations.
[Build provenance](/data/neutrino02/driley/hk_umbrella_window_allocation/ordering_specific_delta_cp_adaptation_hk10yr_three_truths_20261129/umbrella_solve_final300k_20261201/build/provenance.json) records source and binary
hashes and the exact compile/link commands.
The [build script](build_solver.py) reuses the existing configured target's
compiler flags, headers, and libraries read-only; it does not switch
the source checkout's branch or configure a shared build directory.

[Runtime setup](setup_runtime.sh) loads LCG_104 ROOT 6.28/04 and the matching
configured MaCh3 libraries. These shared libraries and inputs must remain
available for the lifetime of the jobs.

## Configuration and outputs

| Truth | Config | Weighted solution | Worker log |
|---|---|---|---|
| -1.601 | [config](config/dcp_m1601.yaml) | [ROOT](/data/neutrino02/driley/hk_umbrella_window_allocation/ordering_specific_delta_cp_adaptation_hk10yr_three_truths_20261129/umbrella_solve_final300k_20261201/results/dcp_m1601/umbrella_final300k.root) | [stdout](/data/neutrino02/driley/hk_umbrella_window_allocation/ordering_specific_delta_cp_adaptation_hk10yr_three_truths_20261129/umbrella_solve_final300k_20261201/log/dcp_m1601.out) |
| 0 | [config](config/dcp_zero.yaml) | [ROOT](/data/neutrino02/driley/hk_umbrella_window_allocation/ordering_specific_delta_cp_adaptation_hk10yr_three_truths_20261129/umbrella_solve_final300k_20261201/results/dcp_zero/umbrella_final300k.root) | [stdout](/data/neutrino02/driley/hk_umbrella_window_allocation/ordering_specific_delta_cp_adaptation_hk10yr_three_truths_20261129/umbrella_solve_final300k_20261201/log/dcp_zero.out) |
| +1.601 | [config](config/dcp_p1601.yaml) | [ROOT](/data/neutrino02/driley/hk_umbrella_window_allocation/ordering_specific_delta_cp_adaptation_hk10yr_three_truths_20261129/umbrella_solve_final300k_20261201/results/dcp_p1601/umbrella_final300k.root) | [stdout](/data/neutrino02/driley/hk_umbrella_window_allocation/ordering_specific_delta_cp_adaptation_hk10yr_three_truths_20261129/umbrella_solve_final300k_20261201/log/dcp_p1601.out) |

Output links exist only after the solver writes them. Matrix-evolution
diagnostics are written beside each weighted solution.
[Logs](/data/neutrino02/driley/hk_umbrella_window_allocation/ordering_specific_delta_cp_adaptation_hk10yr_three_truths_20261129/umbrella_solve_final300k_20261201/log) include worker stderr, Condor event logs, submit-description
dry-runs, the build log, and coordinator output.

Completion requires the solver to return success after convergence and
the workflow's [output validation](validate_output.py) to confirm a readable
9-million-row ROOT tree, positive finite weights, and exactly steps
200000-499999 for each of the 30 output windows.
Per-fit JSON results are written under [status](/data/neutrino02/driley/hk_umbrella_window_allocation/ordering_specific_delta_cp_adaptation_hk10yr_three_truths_20261129/umbrella_solve_final300k_20261201/status); Snakemake writes
the final per-fit completion flags only after these checks pass.
Jobs are not retried automatically on failure.

## Commands

From this directory:

```bash
bash run.sh --dry-run
bash run.sh
```

Resume with the same command, preserving the cluster trackers, statuses,
flags and outputs. A failed stage requires investigation before recovery;
do not remove a tracker or resubmit an existing job.
The coordinator uses a seven-day `condor_wait` timeout, rather than the
24-hour wait that interrupted the MCMC workflows.

## Status

Submitted on 2026-12-01 at 14:17 UTC. The isolated solver built successfully, and the
Snakemake dry-run planned exactly three submissions and three waits.
All three Condor submit-description dry-runs passed. The full runtime
preflight passed locally and on the submit host; the first submit-host
Python/ROOT import spent several minutes blocked in filesystem I/O before
completing.

| Fit | Condor job | Last scheduler state |
|---|---|---|
| dcp_m1601 | 56448.0 | Validated complete, 15:05 UTC |
| dcp_zero | 56449.0 | Validated complete, 14:36 UTC |
| dcp_p1601 | 56447.0 | Validated complete, 14:41 UTC |

Coordinator: tmux session `umbrella_final300k_three_truths_20261201`.
All three workflow completion flags and successful validation JSON files
are present. The coordinator completed all seven workflow steps at 15:05 UTC.

## Result plots

- [Reweighted delta-CP, linear density](plots/reweighted_delta_cp_three_asimovs.pdf)
- [Reweighted delta-CP, logarithmic density](plots/reweighted_delta_cp_three_asimovs_log.pdf)
- [Negative-truth oscillation triangle](plots/reweighted_oscillation_triangle_dcp_m1601.pdf)
- [Zero-truth oscillation triangle](plots/reweighted_oscillation_triangle_dcp_zero.pdf)
- [Positive-truth oscillation triangle](plots/reweighted_oscillation_triangle_dcp_p1601.pdf)

[Plot script](plot_results.py) reuses the existing length-sweep density and
triangle histogram helpers. Delta-CP overlays use the solver's saved
weighted histogram normalized to unit density integral. Triangle plots
use all 9 million retained samples per truth, 50 bins, shared parameter
ranges, and unit probability per panel; color scales are independent per
panel. All 63 triangle histograms were checked for retained entries and
total weight. Histogram support files and method metadata are under
[support/plot_histograms](/data/neutrino02/driley/hk_umbrella_window_allocation/ordering_specific_delta_cp_adaptation_hk10yr_three_truths_20261129/umbrella_solve_final300k_20261201/support/plot_histograms); previews are under
[support/previews](/data/neutrino02/driley/hk_umbrella_window_allocation/ordering_specific_delta_cp_adaptation_hk10yr_three_truths_20261129/umbrella_solve_final300k_20261201/support/previews), and the plotting log is under
[log](/data/neutrino02/driley/hk_umbrella_window_allocation/ordering_specific_delta_cp_adaptation_hk10yr_three_truths_20261129/umbrella_solve_final300k_20261201/log/plotting.log).

Each delta-CP PDF contains the combined plot followed by the negative, zero
and positive truth plots. Matching colored dotted lines mark Asimov values.
Below each individual density, overlapping bands show the 1D HPD bins at the Gaussian
1σ, 3σ and 5σ probability thresholds (68.268949%, 99.730020% and
99.999943%), with 1σ darkest and 5σ lightest. Dashed vertical lines mark
each interval boundary on the histogram. Bins are ranked by density and included whole until their
probability mass reaches each threshold, so actual coverage can exceed it.
Disconnected bands are separate intervals; the plotted histogram binning
sets their precision. Regenerate only these PDFs with
`plot_results.py --delta-cp-only --replace`; triangles remain unchanged.

Solver convergence and correct output selection do not establish MCMC
convergence. These plots retain the intentionally selected adaptive samples.

### Validation and sharing status, 2026-12-01

The two delta-CP PDFs each have four pages. Individual pages now overlay
same-color HPD bands (1σ darkest, 3σ intermediate, 5σ lightest) and show
dashed interval-boundary lines on the density itself. The HPD probability
selection is unchanged between linear and logarithmic views.

The source/config/branch inventory and suggested commit boundaries are in the
[workspace handoff](../../../notes/handoff_2026-12-01.md).
The isolated solver's provenance does not version the separate, uncommitted
ordering-adaptation changes used to generate the chains.

Before scientific validation claims, compare a frozen-only final-100k solve,
independent ordering/octant starts, window overlap and weight concentration,
autocorrelation-aware effective samples and normalization uncertainty, and
HPD bin/tail sensitivity. None of these additional checks was run for this
handoff. Existing ridge scans fix nuisance parameters; a multi-start profile
scan would be complementary, not equivalent to this marginalized posterior.

### Triangles with the empty mass-ordering gap removed

- [Negative truth, NO only](plots/reweighted_oscillation_triangle_split_ordering_dcp_m1601.pdf)
- [Zero truth, split IO/NO](plots/reweighted_oscillation_triangle_split_ordering_dcp_zero.pdf)
- [Positive truth, split IO/NO](plots/reweighted_oscillation_triangle_split_ordering_dcp_p1601.pdf)

The six-by-six layout and 15-by-14-inch page size are preserved. Only
delta-m-squared-23 cells change: NO above IO for vertical axes, IO left
of NO for horizontal axes, including the diagonal histogram. Axis breaks
mark the omitted gap. The negative-truth solution contains no IO samples,
so those cells show only NO. Occupancies (unweighted retained entries) are:

| Truth | IO | NO |
|---|---:|---:|
| -1.601 | 0 | 9,000,000 |
| 0 | 3,529,707 | 5,470,293 |
| +1.601 | 6,130,655 | 2,869,345 |

Sector ranges cover all observed samples with padding, shared across truths.
Each sector has 50 bins; sector histograms share the full-fit normalization,
not independent unit normalization. IO and NO halves of each 2D panel use
the same color scale. Other panels reuse the original histograms unchanged.
Empty 2D bins are white; every positive-weight bin retains its color, so
white indicates no retained samples in that bin, not a probability threshold.
Axis titles and numeric tick labels appear only on the bottom and left edges, with tighter spacing
and larger panels on the same-sized page.
Asimov values from each fit's base configuration are marked by dotted
vertical black lines on 1D histograms and small red dots on 2D panels.
The truths are NO, so mass-ordering markers occur only in NO regions.
[Script](plot_split_ordering_triangles.py) and
[histograms and method](/data/neutrino02/driley/hk_umbrella_window_allocation/ordering_specific_delta_cp_adaptation_hk10yr_three_truths_20261129/umbrella_solve_final300k_20261201/support/split_ordering_triangles) record the checks.
