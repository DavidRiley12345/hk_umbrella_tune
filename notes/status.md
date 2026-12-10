## Current update: coupled octant flip, 2026-12-10

**For future agents:** the user wants to move forward with the coupled
`sin2th_23`-`sin2th_13` flip; consider it for future octant-flip studies.
In matched 1,000-step stat-only pilots, octant-only gate acceptance rose
from 32/256 (12.5%) to 67/256 (26.2%); accepted crossings of
`sin2th_23 = 0.5` rose from 10/181 proposed crossings to 39/165. Ordering
flips remained unaccepted. See the [pilot report](coupled_theta13_octant_flip_pilot_report.md)
for the midpoint estimate, configurations, plots, and limitations.

This is not a convergence or production-validity test. Check reversibility
and any required Hastings correction for the complete proposal kernel,
then repeat longer comparisons with independent seeds and starting points.
The [non-finite ordering-flip bug](bug_report_nonfinite_functional_ordering_flip.md)
remains separate and unresolved.

> The following is a historical copy of the root-level `status.md`, preserved
> in commit `52d5fd3`. Commands and relative paths may refer to the original location.

# Umbrella Sampling Allocation

## Latest handoff: 2026-12-01

The authoritative current inventory is
[Workspace handoff and commit inventory](handoff_2026-12-01.md).
The older dated entries below are historical, including entries describing
jobs as pending which have since completed or failed.

- **Corrected HK10 three-truth campaign complete:** all 90 independent
  500k-step chains passed workflow validation. Only delta-CP adapts, using
  ordering-specific RM at target 0.230; larger pilot-derived individual
  StepScales are applied to the other oscillation parameters. No parallel
  continuations and no independent-chain R-hat for this campaign.
- **Three final-300k solves complete:** each contains 9M weighted rows,
  steps 200000-499999 across 30 windows. This intentionally includes 200k
  adaptive plus 100k frozen steps/window. See the
  [campaign README](../tests/ordering-adaptation-hk10-three-truths/README.md)
  and [solve README](../tests/ordering-adaptation-hk10-three-truths/umbrella_solve_final300k_20261201/README.md).
- **Plots ready for exploratory sharing:** 90 trace/histogram/ACF PDFs,
  global-scale overlays and acceptance tables; split-ordering triangles;
  [linear delta-CP PDF](../tests/ordering-adaptation-hk10-three-truths/umbrella_solve_final300k_20261201/plots/reweighted_delta_cp_three_asimovs.pdf)
  and [log delta-CP PDF](../tests/ordering-adaptation-hk10-three-truths/umbrella_solve_final300k_20261201/plots/reweighted_delta_cp_three_asimovs_log.pdf),
  each four pages with combined/individual fits, configured truth markers
  and individual 1/3/5-sigma bin-based HPD ranges/boundaries.
- **Validity still to establish:** frozen-only re-solves, independent-chain
  stability, overlap/weight ESS and normalization-aware uncertainty, HPD
  bin/tail sensitivity. No new profile scan or validation run has been
  launched. Solver success is not MCMC convergence or 5-sigma precision.
- **Earlier HK10 Nov 27 campaign is not the requested feature test:** all
  six oscillation parameters were skipped and the larger individual scales
  were missing. Its zero-truth continuation manifest passed only 118/120.
  Other older failures and unvalidated runs are enumerated in the handoff.
- **Code publication:** core `feature/ordering-specific-adaptation` is
  local-only at `cd0c13fa`, with seven dirty source files mixing the feature
  and earlier covariance-resume work. Solver changes are committed on
  `feature-solver-memory`; frozen reload fix on `feature-adaptive-umbrella`.
  HK and batch-manager changes remain dirty. Nothing was staged, committed
  or pushed for this handoff. The workspace itself has no Git repository.
- **Allocation project:** baseline variance analysis exists; the allocation
  optimizer and equal-budget comparison remain unimplemented.

## Goal

Develop a method to allocate umbrella-sampling steps across windows to reduce
the MCMC variance of a selected observable, using information from a pilot run.
The method will be evaluated against the current uniform-sampling approach.

## Plan

1. Analyze the variance of several observables using existing uniform sampling.
   Establish baseline measurements and identify the observables to target.
2. After a pilot run, develop a tool that estimates how additional sampling
   steps should be distributed across windows to reduce variance.
3. Compare the resulting allocation with uniform sampling at a comparable
   sampling budget and assess its effect on observable variance.

## Current status

- 2026-11-20 fixed-proposal StepScale 6-vs-170 comparison completed: all six
  independent 20k-step burn-in jobs passed. StepScale 170 increased estimated
  ESS for `sin2th_12` and `delm2_12` across the three centres, with lower
  acceptance; `delta_cp` remains highly autocorrelated. The plots, metrics,
  caveats and source links are collected in
  [the comparison report](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/tests/2026-11-20-step-scale-6-vs-170/README.md).
- 2026-11-19: the first full-data observable-uncertainty analysis is complete
  and self-contained in [posterior_precision](../tests/posterior-precision/README.md).
  Its [report](../tests/posterior-precision/REPORT.md) covers delta_cp,
  sin(delta_cp), and row-wise Jarlskog, with equal-tailed 1/3/5-sigma
  credible boundaries, normalization-aware block MCSEs, five job-set
  reconstructions, 200 compact nonlinear delta_cp bootstrap re-solves,
  resolution/support warnings, and per-window variance attribution.
  The 120M-row scan took about 160 seconds; the nonlinear bootstrap about
  61 seconds, on one E core. No production/source changes or cluster jobs.
  Delta_cp mean is -1.55105 rad, with conditional MCSE 0.015-0.020 rad
  across 50k-400k batches; short batches do not establish a variance plateau.
  Its 3-sigma equal-tailed interval is about [-2.23843, -0.92765] rad,
  with approximately 0.008 rad boundary MCSEs at 100k batch length.
  Fixing umbrella normalizations would underestimate those errors by
  roughly a factor of five. Lower 5-sigma sine/J tails are sparsely
  supported and explicitly not validated. About 77% of the estimated
  delta_cp mean variance comes from windows 14-17 using whole-job batches.
- 2026-11-19: all six original MO_mpihalf suffix solves
  (10/25/50/75/90/100%) are complete, with convergence iterations
  5900/7200/7100/7400/6900/7000 respectively. The existing plotting tools
  produced the full comparison PDFs:
  [delta-CP overlay](../tests/baseline-mo-mpihalf/length_sweep/plots/reweighted_dcp_010_025_050_075_090_100.pdf)
  and [six-page oscillation triangles](../tests/baseline-mo-mpihalf/length_sweep/plots/reweighted_triangle_010_025_050_075_090_100.pdf).
  All six densities have unit area, and all 21 weighted triangle histograms
  per suffix passed entry-count and total-weight checks, without thinning.
  Logs are in `length_sweep/log/plot_dcp_all.log` and
  `length_sweep/log/plot_triangle_all.log` under the external MO_mpihalf
  processing directory. Earlier PDFs and the gathered test snapshot remain
  unchanged.
- The all-suffix delta-CP overlay was subsequently regenerated with more
  headroom and a two-column legend above the curves. The reusable plotter
  now supports `--log-y` (default filename ends `_log.pdf`) and explicit
  `--replace`. The
  [log-density view](../tests/baseline-mo-mpihalf/length_sweep/plots/reweighted_dcp_010_025_050_075_090_100_log.pdf)
  displays down to six decades below the peak; lower bins are clipped only
  for display, without changing density normalization. Both plots were
  visually checked for legend clearance; unit-area checks still pass.
- 2026-11-19 adaptive-run diagnostics are complete: 60 burn-in scale histories,
  final scales versus window, and stacked parallel delta_cp trace/histogram/
  ACF pages for windows 0, 10, 20, 30, 40 and 50. See the latest section below.
- Key scientific plots are collected in
  [tests/2026-11-18-dcp-window-mixing](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/tests/2026-11-18-dcp-window-mixing/README.md):
  seven copied PDFs, an explanatory report with original data/output links,
  and a SHA-256 source manifest. This is a snapshot; its reweighted plots
  cover 10/25/50%, not the newly completed 75%.
  The workspace [gather skill](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/.github/skills/gather/SKILL.md) defines
  `/gather` for repeating this collection workflow in `tests/<test-name>/`.
- This repository has been started as a focused project for umbrella-sampling
  allocation.
- The existing `hk_umbrella` backup is the source of project context:
  `/data/neutrino02/driley/CC_backups/home/Projects-HK-MaCh3/hk_umbrella`.
- [MaCh3-batch-manager](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager),
  [mach3-core](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/mach3-core), and [mach3-hk](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/mach3-hk) have been copied
  from the backup, including their Git histories and local changes.
- Observable-variance baseline analysis has begun with the full-data first
  pass above. The allocation tool itself is not implemented.

### Latest handoff: 2026-11-18 18:44 UTC, Glasgow adaptive run submitted

- **100k burn-in submitted by the user at 18:42 UTC.** HTCondor cluster
  `55809` contains 60 jobs (`55809.0`–`55809.59`). Snakemake is waiting for
  burn-in completion; the continuation stage has not yet been submitted.
  The standard Snakemake
  [runner](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager/runners/mpihalf_stat_dcp_adapt_100k) and
  [setup inputs](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager/configs/mpihalf_stat_dcp_adapt_100k)
  are ready. Outputs go to
  `/data/neutrino02/driley/hk_umbrella_window_allocation/mpihalf_stat_dcp_adapt_100k`.
  The fit is stat-only at the −π/2 Asimov point, with only oscillation
  parameters floating and only delta_cp adapting.
- **Schedule:** 60 centres, spaced 6° from −180° to +174°. Each 100,000-step
  burn-in collects adaptation samples from 5,000, switches to learned
  proposals at 30,000, refreshes the matrix every 100 steps through 80,000,
  then runs another 20,000 steps with the proposal frozen. Robbins–Monro
  targets 0.234 joint acceptance. Five 5,000-step continuations per centre
  each load the same window's last posterior position and final
  `xsec_cov_posfit_matrix`, with independent auto-seeding, no adaptation,
  and no additional umbrella step rescaling.
- **Preflight passed:** nine regression tests, Snakemake dry-run and local
  pre-submission rules, Condor dry-runs for 60 and 300 jobs, and all 300
  position/matrix mappings. The adaptive restart has not been exercised on
  live workers. The opt-in Glasgow workflow submits and validates both stages
  through `hex-gpu`; the Compute Canada Slurm path remains separate. No
  automated combine, solve, or convergence analysis is enabled for this run.
- **10k pilot complete:** cluster `55808` finished all 60 windows in 78 min
  at roughly 15.5 concurrent jobs. Pilot
  [diagnostics](/data/neutrino02/driley/hk_umbrella_window_allocation/mpihalf_stat_dcp_adapt_10k/pilot_diagnostics/plots)
  include traces, histograms, circular ACF/IAT, proposal widths, acceptance,
  and LogL with adaptation markers. Median observed acceptance was 23.01%;
  median circular IAT was about 475 steps during adaptation. This does not
  establish convergence. The new run is estimated at about 14½ hours at the
  same effective queue share, excluding post-processing.
- **QuickCheck:** the legacy path is missing on `ppepc88`, but the
  [macro is upstream](https://github.com/DavidRiley12345/mcm_utils/blob/08c5a282ba42639f3d4bd5aa686de700770cd1eb/umbrella_output_quick_check.C).
  It is disabled for this runner; built-in task and output validation remains
  enabled.

Command used to launch from tmux on `ppepc88` (do not relaunch while the
driver is active):

```bash
hex-gpu-tunnel
cd ~/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager/runners/mpihalf_stat_dcp_adapt_100k
conda activate mach3_core_batch
snakemake --cores 1
```

`--cores 1` is for the local workflow driver; each Condor fit requests eight
CPU cores and no GPU. Check `workflow_stage_summary.txt` and
`logs/job_{burnin,parallel}.log` for progress. If SSH drops, reconnect with
`hex-gpu-tunnel` and check queue state and the submitted flags before resuming
the same runner; do not force a submission rule that already queued jobs.
Once the continuations finish, compare per-window delta_cp R-hat, traces and
autocorrelation with the baseline before treating adaptation as a fix.

### Earlier handoff: 2026-11-18, mixing diagnosis and PDF toy complete

- The length-sweep manifest now marks **10%, 25%, 50% and 75% complete**,
  **90% running**, and **100% pending**. The active `UmbrellaSolver` was
  verified as PID 511505; the former 75% process has exited. Existing
  reweighted comparison PDFs still cover 10%, 25% and 50%; they have not
  been regenerated to include the newly finished 75% solution.
- Five-job Rhat diagnostics and acceptance/autocorrelation comparisons are
  complete for all 60 windows (300 jobs). The evidence points to slow
  delta_cp exploration near windows 10-20, not unusually low acceptance.
  Details, limitations and output locations are recorded below.
- The PDF-only overlap toy supports a mechanism: aligned Gaussian target
  and flat-topped quartic bias give a wider normalized product than
  separated centres. The product remains smooth and unimodal; extra bumps
  are not produced by multiplication itself. Poor finite-chain exploration
  is a strong explanation for part of the observed peak wonkiness, but
  fitted umbrella weights also contribute, and no smooth true peak has
  been established.
- The leading next test discussed is **per-window delta_cp proposal-scale
  tuning/adaptation during a pilot, followed by freezing for production**.
  First compare several larger delta_cp scales in representative windows,
  changing only that direction rather than all parameter step scales.
  Judge autocorrelation, agreement between independent jobs and ultimately
  observable variance per compute time, not acceptance alone. Adaptation
  is a promising candidate, not a demonstrated cure.
- At this earlier checkpoint, no new sampling run had been performed.
  The normalization solve and its input chains were left untouched by the
  mixing investigation.
- The scientific next steps remain: validate improved exploration with a
  controlled pilot, establish observable-specific MCMC variance estimates,
  then develop the variance-driven window allocation tool.
- This file is the persistent manual checkpoint; no `/checkpoint` skill is
  available in this environment.

### Handoff checkpoint: 2026-11-17, overnight sweep prepared

- The workspace root is not itself a Git repository; the three source
  repositories retain their separate histories. No commits were created
  during this work, and nothing is staged.
- Core remains on `feature-solver-memory`, HEAD `9e6f411d`. Its only two
  modified files are the solver optimizations/entry selection/convergence
  safeguards and the previously retained parameter step-scale DEBUG logging. There are no
  untracked core files. The earlier core test-target/test/documentation
  changes described in the initial audit are no longer in the worktree.
- The installed solver now includes window-arithmetic optimization, validated
  duplicate reuse, an optional entry cutoff, and strict convergence checks.
  Duplicate reuse was promoted at the user's request for the overnight sweep.
  The two further small optimization ideas remain hypotheses, not implementations.
- All performance jobs have completed or were explicitly stopped. The 60
  combined windows are ready, but there is still no validated converged solve.
  Do not restart the solve or overwrite existing experiment results without
  a new instruction. The overnight command below is prepared but has not been
  launched by the agent.

## Reusable setup and experiment locations

The PPE setup recipe and the rule keeping one-off scripts, binaries, logs,
and results outside the three source repositories are in
[the global Copilot instructions](/home/ppe/d/driley/davedots/copilot-instructions.md),
loaded through the `~/.copilot/copilot-instructions.md` symlink.
The recipe documents the environment, core/HK builds, input setup, and smoke
test. Compute Canada setup remains a TODO, not an assumed copy of PPE.

## Input files

- Standard OA2023 SK inputs were downloaded using `manage_inputs.py` with
  `--input-config-files oa2023-sk --remote-location NextcloudTom --mode download`,
  setting `MACH3_INPUTS=/data/neutrino02/MaCh3_inputs/HK_inputs_171126`.
- [mach3-hk/Inputs](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/mach3-hk/Inputs) now points to
  `/data/neutrino02/MaCh3_inputs/HK_inputs_171126`. The symlink target was
  verified on 2026-11-17.
- The destination contains minituples, OA2023 splines, detector error matrices
  (including HK 1-, 5-, and 10-year matrices), and oscillation binning.

## Copied repository audit

Observed 2026-11-17. All three branches match their locally recorded upstream
tracking refs; no remote fetch was performed. No changes are staged, and no
stashes were found.

- **MaCh3-batch-manager** (`main`): four tracked umbrella batch configurations
  are deleted locally, for `dcpzero` and `ppihalf` in IO and NO. They remain
  available in Git at HEAD.
- **mach3-core** (`feature-solver-memory`), latest recheck: two modified and
  no untracked   files. Changes are the window-function/duplicate optimizations and
  entry-selection/convergence safeguards in
  [UmbrellaSolver.cpp](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/mach3-core/CLI/Diagnostics/UmbrellaSampling/UmbrellaSolver.cpp)
  and the retained INFO-to-DEBUG step-size logging in
  [ParameterHandlerBase.cpp](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/mach3-core/Parameters/ParameterHandlerBase.cpp).
  The earlier test-target/test/documentation changes are no longer present.
  The solver memory implementation is committed at HEAD. Earlier
  commit `b9e4ffba` retains the fix that captures skipped-parameter step scales
  at the start of adaptive throws, after umbrella scaling, and changes the
  Cholesky diagonal tolerance from `1e-15` to `1e-16`.
- **mach3-hk** (`SPAsimov_UmbrellaFFlipSSTune_T2KOA2023`): 22 modified and
  26 untracked files. Changes comprise include-path adjustments; starting-point
  key renames; umbrella adaptation settings; flip-proposal configurations and
  tests; mass-ordering and umbrella test configurations; and generated umbrella
  burn-in files. An empty `test` file is also untracked. Some configuration
  paths refer to the original environment.

The Robbins-Monro diagnostic implementation, tests, documentation, HK run
files, ignored diagnostic build, and the local diagnostic branch were removed.
The branch had no commits unique relative to the current core branch. The
step-size DEBUG log was retained. The committed tolerance change and the
separately modified HK adaptation settings remain untouched. Decisions on the
remaining local changes are pending.

## Next steps

- Decide what to retain, store elsewhere, or discard from the audit above.
- Inspect the backup for the current uniform-sampling workflow and available
  observable outputs.
- Select initial observables and define how their MCMC variance will be
  estimated and compared.
- Run or analyze a baseline with the uniform allocation before designing the
  pilot-based allocation method.

## Stat-only MO_mpihalf processing

Started 2026-11-17 from
`/data/neutrino02/driley/CC_backups/stat_only/MO_mpihalf`.
Preflight validated 300 parallel files: 60 windows, five chains per window,
400,000 entries per chain (120,000,000 total). Burn-in files are excluded;
no thinning or additional entry cuts are applied.

Processing outputs are under
`/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf`.
`process.py` follows the batch-manager combine/solve workflow, using
`CombineMaCh3Chains` per window with metadata checks, followed by
`UmbrellaSolver` for `delta_cp` at tolerance `1e-10` with robustness checking.
The original orchestration used eight OpenMP threads. At the user's request,
cached evaluation was attempted first; allocation failure triggered on-demand
evaluation. That run used a 20-GiB solver address-space cap.

All 60 combined window files passed entry-count and center checks (2,000,000
entries each). The cached attempt failed explicitly with `std::bad_alloc` at
the memory cap (peak RSS 19,456,196 KiB); the subsequent on-demand solve was
later stopped as described below.

The full solve was stopped on 2026-11-17 at the user's request to benchmark
performance instead; it is not a validated solve. `manifest.json` records
stage, input provenance, per-chain entry ranges, and eventual validation.
Its current `"stage": "solving_on_demand"` is stale following cancellation;
it does not indicate an active solve or successful convergence.
Per-window combination logs and solver logs are in `log/`; combined files
are in `combined/`, and each solve mode has its own output subfolder.
Original input files remain untouched.

### Iteration-speed benchmark

The standalone harness in the processing directory's `benchmark/` includes
the current production solver source and uses its actual `zSolver` function,
compiled with the existing production flags. It loads all 120M samples once,
without thinning, and does not write a solved chain or diagnostic F matrices.
The full double-precision cache needs 53.64 GiB plus overhead, exceeding the
machine's 30 GiB of physical RAM, so these tests use on-demand evaluation.

Screening uses three iterations each on 1, 4, and 8 performance cores,
16 performance-core hardware threads, all 20 physical cores, and all 28
hardware threads. Each OpenMP worker is explicitly pinned. The two fastest
screened settings then run 200 iterations each; their final z vectors must
match exactly. Timing CSVs and final vectors are saved in `benchmark/`.
Human-readable, timestamped progress and 30-second heartbeats are written to
`log/benchmark.log`. No replacement full solve is scheduled.

The initial harness attempt had a ROOT branch-binding-order bug and was
discarded; its artifacts are labelled `failed_loader`. The corrected loader
checks branch readback and rejects constant sample buffers.

The long finalist benchmark was cancelled at the user's request after the
six screening configurations completed and six 200-iteration finalist steps
were recorded. Screening means (seconds/iteration):
1 P core 164.77; 4 P cores 41.02; 8 P cores 27.44; 16 P-core threads 21.41;
20 physical cores 38.99; all 28 threads 37.25. The 16 P-core threads were
clearly fastest, so no tie-break test was needed. All completed three-step
screening z vectors matched exactly.

### Sampling profile and duplicate checks

Completed a separate warm-up and five profiled iterations on CPUs 0-15
(16 hardware threads on eight performance cores), using all samples and
the production kernel. `profile/` holds perf data, timing CSVs, hotspot/call
reports, scripts, and a locally extracted perf executable. No system
package installation or source-repository modification was required.

The five iterations averaged 21.25 seconds while profiled. About 85% of
sampled CPU time was in the generalized-Gaussian calculation including its
callees, with about 45% in the exponential call path. The profile lost about
1% of samples, so these percentages are approximate. Detailed measurements
are in `profile/hotspots.txt`, `profile/callers.txt`, and `log/perf_stat.log`.

Five original job-0 chains (windows 0, 15, 30, 45, 59) contain `accProb` but
no acceptance-decision branch. Consecutive exact repeats of `delta_cp`
accounted for 72.6-79.6% of transitions; every such repeat also repeated all
stored parameter values in this subset. Counts are in
`profile/repeated_samples.json`. Reusing window evaluations for equal dcp
values would not require inferring whether a proposal was rejected.

Window-function arithmetic was optimized next, as recorded below.
Repeated-observable evaluation reuse was subsequently A/B-tested, also below.
Partial caching and scheduling changes are parked; diagnostic matrix
recomputation is not currently a priority. No full solve or performance
experiment remains running.

### Window-function optimization

Completed 2026-11-17. The only production change is in
[GetMulticanonicalWeightGenGaussian](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/mach3-core/CLI/Diagnostics/UmbrellaSampling/UmbrellaSolver.cpp):

- Compute the normalization and `2 * width^2` once per wrapped window
  evaluation, instead of separately inside each of its three components.
- Replace the single-use `generalisedGaussian2` helper with a local
  `generalisedGaussianN2` lambda and express the fixed squares as
  multiplications. The compiler already optimized the original fixed `pow`
  calls to multiplications;
  that spelling change alone is not the source of the measured improvement.
- Retain all three periodic contributions, all three standard double-precision
  exponentials, each component's normalization, and the original summation
  order. No tail cutoff, approximation, cache, threading, or scheduling
  change was introduced. Other bias functions are unchanged.

The external harness compiles the preserved original kernel and modified
production kernel into one executable with the existing production flags.
Both use all 120,000,000 samples, on-demand evaluation, and 16 OpenMP workers
pinned to CPUs 0-15. After one warm-up iteration per version, four five-step
blocks run in baseline / modified / modified / baseline order:

| Version | First block (s/iteration) | Second block | Mean over 10 iterations |
| --- | ---: | ---: | ---: |
| Original | 21.525 | 21.352 | 21.439 |
| Modified | 18.780 | 18.847 | 18.814 |

This is **12.24% less iteration time**, or **1.140x throughput** on this
machine and dataset (about 2.62 seconds saved per iteration). These are kernel
iteration timings, not a measured reduction in complete solve wall time;
input loading, diagnostics, output writing, and convergence are excluded.

Validation:

- 1,000,090 scalar comparisons, including random positive widths, window
  centers, periodic boundaries, and underflowing tails, returned exactly
  equal finite values.
- Full-data normalization vectors matched exactly after one and five
  iterations; all four saved five-step vectors are byte-identical.
- The production `UmbrellaSolver` target built successfully with the existing
  strict warning/error flags. Its installed executable was refreshed.

Baseline source, build script, generated reference kernel, comparison
executable, timings, and normalization vectors are outside the source
repositories, under the processing directory's `window_optimization/`.
Timestamped progress is in `log/window_optimization.log`. No full solve was
started.

### Optional circular-distance (`atan2`) comparison

Completed 2026-11-17. Renamed the production lambda from `component` to
`generalisedGaussianN2`; this is a naming-only follow-up. The production
`UmbrellaSolver` target rebuilt successfully, with no switch to circular
distance and no replacement of the installed executable for this experiment.

The alternative evaluates a single generalized Gaussian using
`atan2(sin(delta_cp - mean), cos(delta_cp - mean))` as its signed circular
distance. It was an **external experimental option only**, under the processing
directory's `atan2_comparison/`, not a production solver configuration option.
During the test its executable accepted `--method images`, `--method atan2`,
or `--method ab`. Original three-image benchmark results and executables were
preserved. At the user's subsequent request, the atan2 experiment's source,
build script, snapshot, object, and executable were removed; only measurement
files and the log remain. The obsolete production TODO suggesting atan2
wrapping was also removed.

The A/B test compiled both kernels together with production flags, loaded
all 120M samples, and pinned 16 OpenMP workers to CPUs 0-15. After a warm-up
per implementation, it ran three-step blocks in images / atan2 / atan2 /
images order:

| Method | First block (s/iteration) | Second block | Mean over 6 iterations |
| --- | ---: | ---: | ---: |
| Current three-image sum | 19.128 | 19.143 | 19.136 |
| Single Gaussian at atan2 distance | 31.122 | 30.918 | 31.020 |

The atan2 alternative took **62.10% longer per iteration (1.621x)** in this
test. These are within-run comparisons, not comparisons against the earlier
benchmark's absolute timing. No complete solve was run.

**Exact-output equality failed; the alternative was not promoted.**

- All actual window widths are 0.25. On 245,820 angle-grid evaluations using
  these windows, the largest absolute difference was `4.885e-15`.
- Across 1,843,200 actual-sample/window pairs (512 evenly spaced samples from
  each of the 60 chains, each evaluated against all 60 windows), 207,652
  values differed. Maximum absolute difference: `5.107e-15`; maximum
  difference relative to a window's peak: `3.273e-15`. Maximum symmetric
  pointwise relative difference was `4.099e-11` in the small tails. No
  zero/nonzero disagreement occurred in these checks.
- F matrices from those 512 samples per window differed in 986 of 3,600
  entries, with maximum absolute difference `1.596e-16`.
- After three full-data iterations, 38 of 60 normalization entries differed:
  maximum absolute difference `1.110e-16`, maximum symmetric relative
  difference `6.446e-16`. Each method reproduced its own saved vector exactly
  in its second timing block.
- The two definitions are not mathematically equivalent for general widths.
  At `delta_cp = pi`, `mean = 0`, `width = 2`, the three-image sum is
  `0.08513934755409856`, versus `0.04256967377704928` for circular distance.
  The current narrow windows suppress the extra images, but trigonometric
  wrapping still introduces floating-point rounding differences.

`atan2_comparison/ab/` contains timings, window metadata, saved vectors, and
`differences.csv`. The test deliberately returns exit code 2 for failed exact
equality after persisting all timing and difference measurements. Timestamped
progress is in `log/atan2_comparison.log`. The user decided to retain the
three-image implementation; the atan2 experiment is closed.

### Consecutive duplicate delta_cp reuse A/B test

Completed 2026-11-17. This was initially an **external benchmark candidate**;
it was subsequently promoted for the overnight sweep below. Its source, preserved production
baseline, generated kernel, executable, and build script are in the processing
directory's `duplicate_comparison/`. The executable supports
`--method recompute`, `--method reuse`, `--method ab` (default), and a
subsequently added `--method profile`, with separate output directories
protected against overwrite.

The candidate changes only the on-demand F-matrix loop:

- The first sample of every source window is always evaluated.
- When `samples[i][s] == samples[i][s - 1]`, reuse the previous window-value
  vector and inverse denominator. This uses exact equality, not a tolerance
  or an inferred rejection flag.
- Still accumulate every sample's contribution individually, in its original
  order. Do not multiply a contribution by the run length or thin the chain:
  those could change floating-point summation.
- Reset reused values for every source window and every F-matrix invocation,
  so changing normalization vectors cannot reuse a stale denominator.
- Preserve denominator validation and error reporting. No sample-sized cache
  is introduced; the existing per-window value vector is reused.

Scanning all 120,000,000 combined samples found **88,916,028 consecutive
duplicates (74.09669%)**, leaving 31,083,972 samples requiring fresh window
evaluations per iteration. Thus the main sample-loop window evaluations drop
from **7,200,000,000 to 1,865,038,320** per iteration; initial bias validation
still evaluates each window once.

Both kernels were compiled together with production flags and tested on all
120M samples, using on-demand evaluation and 16 workers pinned to CPUs 0-15.
After numerical checks and one warm-up per version, four five-step blocks ran
in recompute / reuse / reuse / recompute order:

| Method | First block (s/iteration) | Second block | Mean over 10 iterations |
| --- | ---: | ---: | ---: |
| Recompute every sample | 18.958 | 18.520 | 18.739 |
| Reuse consecutive identical delta_cp | 5.357 | 5.224 | 5.291 |

This is **71.77% less iteration time**, or **3.542x throughput**, saving about
13.45 seconds per iteration relative to the already optimized three-image
implementation. This measures the iteration kernel, not complete solve wall
time; no full solve was started.

Exact-output validation passed:

- 96 focused F-matrix and normalization cases cover all three bias functions,
  serial/OpenMP execution, and changing normalization vectors. Sample patterns
  include single entries, all duplicates, no duplicates, mixed runs,
  nonconsecutive repeats, adjacent distinct floating-point values, signed
  zero, and periodic boundaries.
- Both implementations explicitly reject NaN and infinity after a valid
  duplicate run, rather than accidentally reusing its valid denominator.
- Two full-data F matrices, with different normalization vectors, matched
  **bitwise in all 3,600 entries each**.
- Full-data normalization vectors matched bitwise after one and five
  iterations. All four saved five-step vectors are byte-identical to each
  other and to the preceding window-arithmetic benchmark's five-step vector.

`duplicate_comparison/ab/` contains timings, per-window duplicate counts,
exact-check results, and normalization vectors. Human-readable progress and
expected invalid-input test errors are in `log/duplicate_comparison.log`.
The user subsequently approved promotion: production now retains the
three-image window and reuses consecutive duplicate evaluations.

### Profile after duplicate reuse

Completed 2026-11-17 on the external duplicate-reuse candidate, not the
unchanged production iteration loop. The standalone harness loads all 120M
samples, pins 16 workers to CPUs 0-15, warms up once, then signals readiness.
The external `duplicate_comparison/profile.py` attaches perf before releasing
ten measured iterations. Input loading, focused tests, warm-up, and a complete
solve are excluded from the sampling interval.

The ten iterations averaged **4.507 seconds**, ranging from 4.058 to 4.955
seconds, with an upward timing drift. This is a separate profiled run, not
evidence of an additional improvement over the 5.291-second A/B mean.
No algorithm change was made during profiling.

Perf sampled user CPU time at 99 Hz with DWARF stacks. It recorded 65,954
samples and reported 1,257 lost samples (about 1.9%), so percentages are
approximate. Inclusive CPU attribution:

| Area | Approximate share |
| --- | ---: |
| Window evaluation, including callees | 80.6% |
| Generalized-Gaussian calculation, within window evaluation | 77.2% |
| Exponential call path, within the above (including its PLT entry) | 47.6% |
| On-demand matrix worker self time | 19.1% |

These are nested categories, not percentages to add together. Flat `exp`
self time alone is only 10.4%; much of its cost is in libm helpers.
Counters recorded roughly 2.50e12 cycles, 5.20e12 instructions (2.08
instructions/cycle), and a 0.127% branch-miss rate. The measured attachment
interval includes the startup handshake and is longer than the timed loop,
so its reported 14.1 average utilized CPUs is not a pure loop utilization
measurement.

#### Remaining low-risk candidates (not implemented or timed)

1. **Precompute fixed per-window constants.** The compiled window evaluator
   still calculates the normalization, `2 * width^2`, and shifted centers on
   every fresh sample/window pair. Instruction annotation confirms a scalar
   normalization division on every call. Prepare these values once per
   window, preserving the existing arithmetic and double precision. Keep
   sample-dependent division as division: replacing it with multiplication by
   a reciprocal could change rounding. Preserve each image and the existing
   normalized-term summation order. A/B-test bitwise equality and actual
   speed before promotion.
2. **Reuse normalized contributions for duplicate samples.** Currently the
   duplicate path still performs `(value * z_inv[i]) * inverse_denominator`
   for all 60 columns on every repeated sample. Calculate those contributions
   once for each new value and reuse them, while still adding each sample
   individually in its original order. Reset them per row and invocation.
   This removes repeated multiplications without run-length multiplication
   of the sum, but adds a pass on fresh values, so a net speedup needs testing.
   The matrix worker's roughly 19% self-time budget limits the potential of
   improvements confined to that area.

There is no newly demonstrated large, arithmetic-only speedup. Standard
exponentials remain expensive; approximations, tail cutoffs, reassociated
sums, and fast-math are not recommended as low-risk exact-output changes.

**Larger, still parked:** storing the 60 window weights once per consecutive
run would require `31,083,972 * 60 * 8` bytes, or **13.896 GiB of weight
payload**, versus 53.64 GiB for the original full cache. This is potentially
within this machine's RAM after adding raw samples, run metadata, and other
overheads, but requires a new run-compressed cache layout and peak-memory
validation. The existing `cache_windows: true` mode still needs the original
full cache; it has not become safe to enable. No caching or scheduling work
was started.

**Scalability requirement:** the user may need tests up to **1 billion
steps**. For 1 billion total samples across 60 windows, extrapolating the
current duplicate fraction gives roughly **116 GiB of run-compressed weight
payload**, before samples, metadata, and other overhead. With no duplicates,
the weight payload alone would be about **447 GiB**. Compression must not be
assumed sufficient to fit RAM. Any future cache design must have an explicit
memory budget and retain on-demand evaluation for uncached data, with checked
allocation-size arithmetic and 64-bit-capable sample/run counts and offsets.
No billion-step run or cache implementation has been started.

Raw perf data (531.5 MB), flat/inclusive reports, instruction annotation,
disassembly, timings, checks, duplicate counts, and the final vector are under
`duplicate_comparison/profile/`. Logs are
`log/duplicate_profile_iterations.log`, `log/duplicate_perf_record.log`, and
`log/duplicate_perf_stat.log`. All profiling processes completed; production
files and installed executables were not changed by this profiling task.

## Overnight nested-suffix length sweep

Prepared 2026-11-17; **not started by the agent**. User choices:
retain the last 10%, 25%, 50%, 75%, 90%, and 100% of each of the **60 combined
window files**, not of each original job. Save complete weighted chains and
diagnostics; analyse MCMC estimator variance later.

Production `UmbrellaSolver` was rebuilt and installed with the validated
duplicate-reuse loop. New optional `UmbrellaSolver.burnin_cutoff` counts
**leading tree entries to discard**, defaults to zero, and applies identically
to solving and output. It is not a cut on the `step` branch and does not
remove burn-in separately at concatenated original-job boundaries.
Negative cutoffs and empty selections fail explicitly. Nonconverged/stalled
solves fail without writing a weighted solution; convergence is also checked
on the final allowed iteration. ROOT runs in batch mode.

The external runner is at
`/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/length_sweep/`.
Launch on the benchmarked PPE machine:

```bash
tmux new-session -s umbrella-lengths 'bash /data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/length_sweep/run.sh --resume'
```

Detach with Ctrl-b, then d. The launcher sets up the environment automatically.
For a read-only preflight, use the same `run.sh` with `--check` instead.

| Retained suffix | Cutoff per window | Entries per window | Total entries |
| --- | ---: | ---: | ---: |
| 10% | 1,800,000 | 200,000 | 12,000,000 |
| 25% | 1,500,000 | 500,000 | 30,000,000 |
| 50% | 1,000,000 | 1,000,000 | 60,000,000 |
| 75% | 500,000 | 1,500,000 | 90,000,000 |
| 90% | 200,000 | 1,800,000 | 108,000,000 |
| 100% | 0 | 2,000,000 | 120,000,000 |

Settings: on-demand evaluation, no full cache, 16 hardware threads pinned to
CPUs 0-15 (eight physical P cores with SMT), tolerance `1e-10`, robustness
checking enabled, 10,000-iteration cap, and independent all-ones starts.
Assuming 2,000 iterations per fraction and the measured 5.291 seconds/full
iteration, iteration time totals **10.29 hours**; budget approximately
**11-13 hours** including diagnostics, output and validation. Slower
convergence can extend this substantially; the 10,000 cap is not a deadline.

Within `length_sweep/`, solutions and matrix diagnostics go under
`results/fraction_NNN/attempt_NN/`; per-solve logs and 30-second heartbeat
messages are in `log/`, configurations in `config/`, and input/selection
provenance and attempt status in `run_manifest.json`. Final `results/summary.csv`
lists outcomes. All original branches, weights, window IDs and entry order
are preserved. Original-job boundaries within each suffix are recorded for
later autocorrelation-aware analysis; nested suffixes are not independent
replicates.

The runner revalidates completed solutions on `--resume`, retries unfinished
fractions in new attempt directories, and never overwrites prior attempts.
It resumes at the fraction level, not a saved solver iteration. Explicit
nonconvergence is logged and other fractions continue; unexpected failures
stop the sweep. Changed inputs/executables are rejected, and an exclusive
lock prevents concurrent runners using the same work directory.

Validation completed before handoff: strict production build; all 96
focused kernel comparisons; bitwise equality of the promoted kernel's
five-step normalization vector on all 120M samples; tiny real-data
end-to-end suffix/default-cutoff/one-entry tests checking every original
scalar branch; invalid cutoffs; actual robustness convergence; rejection of
unconverged outputs; failed-fraction continuation; safe resume; final-cap
convergence; and the actual launcher/preflight against all 60 real files.
Only tiny fixture solves and short kernel checks were executed before handoff.

### Reweighted delta_cp plots

On 2026-11-18 the sweep manifest marked 10%, 25%, and 50% complete.
Their overlay is in `length_sweep/plots/reweighted_dcp_010_025_050.pdf`
under the processing directory. `length_sweep/plot_dcp.py` reads only
completed attempts from the manifest and overlays the solver's saved
weighted histograms as unit-area densities, without scanning the trees.
The three displayed integrals were verified to be one. This is a shape
comparison, not a measurement of MCMC estimator variance.

In the PPE ROOT environment, run `python3 plot_dcp.py` from `length_sweep/`
to include all currently completed fractions. Pass
`--fractions 10 25 50 75 90 100` to require all six for the final plot.
The default PDF filename encodes the included fractions; an existing PDF
is never overwritten (use `--output` to choose another path).

The weighted triangle plots for the same three fractions are in
`length_sweep/plots/reweighted_triangle_010_025_050.pdf`, one page per solve.
They show the six oscillation parameters, with normalized 1D marginals and
2D joint histograms on shared ranges and corresponding panel scales. All
retained entries and their weights were checked in each histogram.
Run `python3 plot_triangle.py` from `length_sweep/` in the PPE ROOT
environment to plot all completed fractions, or pass
`--fractions 10 25 50 75 90 100` to require the final six.

### Five-job Rhat within every window

Completed 2026-11-18 using the existing core `RHat` executable with `NThin=1`
on the five original parallel job files separately for each of the 60 windows.
Raw, unweighted samples were used: each window has its own biased target.
The installed core and HK setup scripts are both required (HK supplies
`MACH3` for covariance metadata paths). Diagnostics used E cores 16/17 to
avoid the active solve's pinned P-core threads.

The existing diagnostic computes ordinary unsplit, non-rank-normalized Rhat,
without folded Rhat in its low-memory mode. Its hard-coded selection is
`step >= floor(entries/5)`, not an entry-position cut. Each original job has
400,000 entries at steps 999,999 through 1,399,998, so the nominal 80,000
step cutoff retains **all 400,000 entries from every job**. No additional
burn-in or thinning was actually applied.
The user confirmed that these parallel production chains are expected to
have already completed burn-in, so retaining every row is appropriate for
this diagnostic; no additional burn-in exclusion is requested.

| Parameter | Maximum Rhat | Worst window | Windows > 1.01 | Windows > 1.1 |
| --- | ---: | ---: | ---: | ---: |
| sin2th_13 | 1.002138 | 4 | 0 | 0 |
| sin2th_23 | 1.002707 | 49 | 0 | 0 |
| delta_cp | 1.146990 | 17 | 30 | 1 |
| delm2_23 | 1.014540 | 17 | 1 | 0 |
| delm2_12 | 1.027059 | 40 | 5 | 0 |
| sin2th_12 | 1.016978 | 48 | 11 | 0 |

Window 17's five delta_cp job means are approximately -1.628, -1.526,
-1.412, -1.457, and -1.425 radians, indicating appreciable between-job
disagreement in that window. This supports investigating chain mixing;
convergence of umbrella normalization solves does not establish MCMC
convergence. Raw delta_cp Rhat is coordinate-dependent at the angular seam.

All 360 oscillation results were cross-checked against Welford-accumulated
within-job variances using the macro's population-variance convention.
Some fixed nuisance parameters produce tiny negative variances in the
macro's raw-moment calculation; those are not evidence of convergence and
should not be interpreted as valid Rhat estimates.

Outputs are in the external processing directory's `rhat/`:
`plots/rhat_by_window.pdf`, `results/oscillation_rhat.csv`,
`results/job_moments.csv`, `results/method.json`, and each window's original
`results/window_NNN/5Chains_diag.root`. `log/` holds macro and runner logs.
The reusable driver and plotter are `run.py` and `plot.py`.

### Why delta_cp Rhat is worse around windows 10-20

Completed 2026-11-18: compared all 300 original production jobs, retaining
all 400,000 entries/job with no thinning or additional burn-in. Work and
outputs are external, under
`/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/mixing/`.
No production code or scientific input changes were made. Diagnostic
workers used E cores 16/17, leaving the active solver on CPUs 0-15.

The existing MaCh3 `DiagMCMC` pilot (window 17, job 0) spent about 133 s in
its power-spectrum analysis but only 0.56 s calculating FFT autocorrelations.
An external subclass driver calls the existing protected preparation and
`AutoCorrelation_FFT()` methods, omitting unrelated plotting/fitting.
Its six pilot autocorrelation histograms were bitwise identical to the
full diagnostic. All 1,800 parameter/job mean and variance summaries match
the independent Welford scan used for Rhat.

**Acceptance is not the distinguishing problem.** Stored `accProb` is a
clamped Metropolis proposal-acceptance probability, not a binary flag.
Observed simultaneous changes in the six oscillation parameters were
also measured and closely match mean `accProb`.

| Metric | Window 17 | Window 30 (comparison) |
| --- | ---: | ---: |
| delta_cp Rhat | 1.146990 | 1.002138 |
| Mean acceptance probability | 27.286% | 26.743% |
| Observed state-change fraction | 27.283% | 26.749% |
| Median estimated delta_cp correlation time | 29,288 steps | 5,087 steps |
| Pooled within-job delta_cp SD | 0.1582 rad | 0.0502 rad |
| Mean RMS delta_cp increment, including rejected steps | 0.001307 rad | 0.001291 rad |
| Mean RMS increment / job SD | 0.00882 | 0.02598 |

Window 17's five jobs have delta_cp autocorrelation 0.925-0.976 at lag
1,000, and 0.335-0.776 at lag 10,000. Their histograms differ substantially;
the traces show long excursions and different occupancy, not just repeated
identical states from rejection. Median acceptance across windows 10-20
is 27.19%; the lowest-acceptance window is 45 at 20.22%, with Rhat 1.01086.
Window 20 also has long correlation times despite Rhat 1.00459: agreement
between five jobs is not by itself evidence of many independent samples.

Descriptive correlations with delta_cp Rhat:

| Window-level metric | Pearson, all 60 | Spearman, all 60 | Pearson excluding seam | Spearman excluding seam |
| --- | ---: | ---: | ---: | ---: |
| Median correlation-time estimate | +0.731 | +0.711 | +0.722 | +0.647 |
| Mean acceptance probability | +0.195 | +0.409 | +0.198 | +0.369 |
| RMS delta_cp increment / job SD | -0.282 | -0.699 | -0.640 | -0.632 |
| Within-job delta_cp SD | -0.053 | +0.338 | +0.759 | +0.597 |
| Mean absolute within-job delta_cp-delm2_23 correlation | +0.749 | +0.642 | +0.741 | +0.586 |

Windows 51-54 cross the raw angular seam; their apparent large raw jumps
and variance are coordinate artifacts. Both all-window and seam-excluded
correlations are saved. The scatter PDF excludes those four windows
explicitly; the all-window PDF shows their location and omits their raw
jump metrics so the relevant small increments remain visible.
Window 17's individual delta_cp-delm2_23 correlations are -0.154 to -0.330,
whereas absolute correlations with the other four oscillation parameters
are at most about 0.107. This is a secondary coupling, not proof of cause.
Correlations of Rhat with between-job mean spread are mathematically
coupled to Rhat and should not be treated as independent explanatory evidence.

**Likely mechanism:** near -pi/2 the sampled delta_cp distribution is wider,
but the absolute random-walk increment stays nearly unchanged. This means
far smaller moves relative to the width that needs exploring. Embedded
configurations/matrices for window 17, 30 and 45 job 0 have adaptation
disabled, `UmbrellaAdjustStepScale: True`, width 0.25, factor 1 and
`XsecStepScale: 0.01`. With the current source's adjustment
`individual_scale = width * factor / (2*pi)` and matrix delta_cp sigma
6.28331123, the nominal proposal sigma is approximately **0.00250005 rad**.
The observed RMS increment conditional on an actual state change is
approximately 0.0025 rad, consistent with that small scale. This is an
inference from recorded settings and current implementation, not directly
recorded proposed values. A future controlled pilot varying only the
delta_cp umbrella scale is warranted; no tuning change was made here.

Autocorrelation-time/ESS estimates require caution:

- MaCh3 FFT autocorrelation is circular (no zero padding), with lag zero
  stored in ROOT underflow bin 0, not regular bin 1.
- The analysis integrates an initial-positive, initial-monotone paired
  ACF, not the existing unwindowed MaCh3 ESS vector. The maximum measured
  lag is 24,999; **87 of 300 delta_cp jobs** remain positive through that
  range. Such estimates are truncated/uncertain and are flagged in CSVs.
  Window 17 has three flagged jobs; its nominal ESS values of about 11-26
  per 400,000 entries are illustrative, not reliable convergence claims.
- Independent NumPy circular FFTs agree within 9e-16 for job 0 in windows
  7, 12, 17 and 30. Zero-padded linear-FFT checks give similar qualitative
  results (window 17 job 0: correlation time 15,696 vs 15,547 circular).
- Cross-window correlations are descriptive, with different biased
  targets and related windows, not causal significance tests.
- Trace figures display 1,000-entry means for readability; histograms and
  all numerical statistics use every entry.

Reusable external files:

- `diagnose.cpp`, `build.py`: selective driver built with the production
  diagnostic's compiler/link flags.
- `run.py`: two-worker resumable per-job measurements; refuses ambiguous
  partial outputs (interrupted files were inspected and preserved apart).
- `analyse.py`: tables/plots; `--replace` explicitly regenerates its outputs.
- `check_pilot.py`, `check_configuration.py`: independent checks.
- `plots/mixing_by_window.pdf`: all-window acceptance, ACF-time and drift
  summary; `plots/rhat_mixing_correlations.pdf`: seam-excluded scatter plots;
  `plots/dcp_trace_acf_examples.pdf`: four pages for windows 7, 12, 17 and 30.
- `results/job_metrics.csv`, `job_autocorrelation.csv`, `window_metrics.csv`,
  `rhat_correlations.csv`, `linear_fft_crosscheck.csv`, `method.json`,
  `proposal_configuration.json`.
- `diagnostics/` contains input symlinks and existing MaCh3 ACF ROOT outputs;
  `log/` contains execution and validation logs.

### PDF-only target/bias overlap toy

On request, `mixing/toy_overlap.py` evaluates normalized probability
densities directly; **no sampler**. The illustrative real-line target is
Gaussian with SD 0.20 rad, multiplied by the actual quartic bias shape
`exp[-(x-c)^4/(4*w^4)]`, with width parameter `w=0.25` and beta 1.
This isolates local overlap geometry, not periodic-seam behavior, and is
not a fit to the measured posterior.

For centre separations 0, 0.5, 1.0 and 1.5 rad, product SDs are respectively
0.15642, 0.11728, 0.08781 and 0.07424 rad. Alignment therefore gives a
wider product **relative to separated windows**, not relative to the
original Gaussian target. A Gaussian-bias control, matched to the
quartic bias's own SD (0.20554 rad), gives product SD 0.14334 rad at every
separation. Its means/variances were checked against the exact formulas
at 151 separations; quartic widths also pass a grid-refinement check.

The quartic product's negative-log curvature is
`1/sigma^2 + 3*(x-c)^2/w^4`: flat bias centre, increasingly stiff flanks.
This supports the broader-window/small-fixed-step exploration mechanism,
but the strictly log-concave toy is always unimodal and cannot itself
generate extra bumps. Numerical density normalization also removes
differences in the tiny overlap integral between separated windows.

Saved two-page `mixing/plots/toy_target_bias_overlap.pdf`, numeric
`mixing/results/toy_overlap_widths.csv` and `mixing/log/toy_overlap.log`.

### Adaptive run: Rhat and burn-in scale investigation, 2026-11-19

Source runner:
`MaCh3-batch-manager/runners/mpihalf_stat_dcp_adapt_100k/`;
its `output` points to
`/data/neutrino02/driley/hk_umbrella_window_allocation/mpihalf_stat_dcp_adapt_100k`.
Despite the run name, production has **5,000 entries/job**, not 100,000;
100,000 is the burn-in length. Five production jobs for each of 60 windows
were analysed, excluding separate burn-in and matrix files.

The existing MaCh3 Rhat executable was rerun with thinning 1 and independent
Welford cross-checks, reusing the original driver via an external wrapper.
All 360 oscillation Rhats agreed. Stored production steps 99,999-104,998
are above the macro's 1,000 step cutoff, so all 5,000 entries/job remain.
Delta_cp window 17 improves from 1.14699 in the old 400k-job dataset to
1.00246; however delta_cp reaches 2.40917 in window 47, with 33 windows
above 1.01. Four of the other five oscillation parameters exceed 1.01 in
every window. This is not a controlled adaptation-only comparison:
production length and the actual umbrella width also changed.

Rhat outputs are under the new data directory's `rhat/`:
`plots/rhat_by_window.pdf`, `results/oscillation_rhat.csv`,
`results/job_moments.csv`, `results/method.json`, per-window macro ROOT
outputs and `log/`.

#### Burn-in adaptation versus fixed-scale production

On request, inspected every burn-in's recorded
`GlobalStepScale_xsec_cov` branch and final saved covariance matrix.
All 60 have 100,000 consecutive entries; Robbins-Monro is enabled in
burn-in, with StartThrow 30,000 and EndUpdate 80,000. All scale histories
are exactly constant after step 80,000. Adaptation is disabled in all
30 plotted production jobs and the adaptive-scale branch is absent.
The parallel chains load their window's final external matrix; they
do not continue adaptation.

| Window | Final burn-in global scale | Final saved delta_cp proposal sigma (rad) |
| --- | ---: | ---: |
| 0 | 0.00198401 | 0.00572837 |
| 10 | 0.907865 | 0.0122854 |
| 20 | 1.08669 | 0.0138094 |
| 30 | 0.598872 | 0.00609784 |
| 40 | 0.00330062 | 0.0000181168 |
| 47 | 0.00166134 | 0.00000950795 |
| 50 | 0.00162421 | 0.00000459537 |
| 59 | 0.401262 | 0.00412061 |

Across all windows, final global scales range from 0.00144711 (42) to
1.19626 (17). Several positive-delta_cp windows show both a falling
global scale and a tiny final physical delta_cp proposal width.
This supports the suspected scale/covariance-collapse mechanism there.
Global scale alone is not the physical step size: covariance changes too,
and the saved final matrix already includes the Robbins-Monro scale.
Do not multiply that matrix by the final global scale again.
The initial saved reference matrix does not include every per-parameter
individual-scale adjustment; its sigma ratio is explicitly labelled as
a saved-matrix ratio, not a ratio of actual initial/final proposals.

The new embedded config has AutoOverlapMode true, 60 windows and
SigmaOverlap 3: **actual umbrella width is pi/(59*3) = 0.0177491 rad**,
not the unused `UmbrellaWidth: 0.25` value. The old analysed run had
AutoOverlapMode false and actual width 0.25. This is an important
confounder when interpreting the improved window-17 delta_cp Rhat.

#### Additional burn-in-to-parallel scaling issue

The five non-delta_cp oscillation parameters are excluded from covariance
adaptation. Their saved matrix diagonal sigmas are unchanged between the
initial and final matrix, despite the changing global multiplier.
However, direct data checks show a separate substantial change at the
handoff to production:

- In representative windows 0/10/20/30/40/50, accepted RMS increments for
  sin2th_12, sin2th_13 and delm2_12 drop to about **1%** of their values
  in the frozen burn-in tail (steps 80,001-99,999).
- Example window 40: sin2th_12 drops from 0.00077976 to 0.00000781765;
  delta_cp remains essentially unchanged, 0.0000179115 to 0.0000179032.
- Thus poor Rhat in the other parameters is not explained simply by
  continued Robbins-Monro adaptation in production: there is none.
  Their much smaller inherited effective moves are independently visible
  in the saved samples.
- Current source is consistent with an extra global-scale factor during
  external-matrix loading for skipped parameters:
  `SaveAdaptiveToFile()` includes initial_scale squared in skipped matrix
  elements, while `InitialiseAdaption()` loads that matrix, resets scales,
  and reapplies nominal individual/global compensation through
  `SetIndivStepScaleForSkippedAdaptParams()`. With initial scale 0.01,
  this is consistent with the observed approximately 100-fold reduction.
  This should be investigated as an export/import scale-convention issue
  separately from delta_cp covariance/Robbins-Monro collapse.

On further inspection, the **extra factor is identified in the code**.
For a skipped parameter, the adaptive covariance copies the original throw
matrix; export multiplies its variance by the original global scale squared.
On import, `InitialiseAdaption()` captures the configured original global
and individual scales, loads that already globally scaled matrix, calls
`ResetIndivStepScale()` (global becomes one), then calls
`SetIndivStepScaleForSkippedAdaptParams()`, making the individual scale
`original_individual * original_global`. `CorrelateSteps()` multiplies
the Cholesky throw by this individual scale, so the global factor is
applied twice for skipped parameters. The adapted delta_cp does not take
this skipped-parameter compensation path. The current source and the
recorded run's configuration/matrices predict the observed factor; no
patched binary or controlled A/B has been run yet.

For example, window 40 sin2th_12: the saved matrix sigma is
0.0001299615, the nominal individual scale is 6 and the original global
scale is 0.01. The frozen-burn-in proposal sigma is therefore
0.0001299615 * 6 = 0.000779769; loading it gives
0.0001299615 * (6 * 0.01) = 0.00000779769. Measured accepted RMS
increments are 0.000779762 and 0.00000781765 respectively; these are
acceptance-conditioned observations, not directly measured proposals.
The same factor follows from recorded matrices for sin2th_12, sin2th_13
and delm2_12 in all six representative windows. An A/B fix must verify
full covariance, cross terms and other external-matrix workflows as well
as unchanged adapted-delta_cp behavior before a new production run.

No tuning or production-source fix was made, and no new sampling launched.

#### Saved plots, data and checks

Under the new data directory's `adaptation/`:

- `plots/final_step_scale_by_window.pdf`: requested final global scale for
  all 60 windows, physical saved delta_cp width, and saved-matrix sigma ratios.
- `plots/burnin_scale_evolution.pdf`: two pages, all-window histories and
  six representative burn-in histories; display every 100th entry, while
  final values and plateau checks use all entries.
- `plots/dcp_trace_acf_every_10_windows.pdf`: six pages for windows
  0, 10, 20, 30, 40 and 50; each has all five parallel traces, common-bin
  histograms and ACFs. Every one of the 5,000 production entries is used.
- `results/final_burnin_scales.csv`, `saved_proposal_sigmas.csv`,
  `saved_dcp_sigma_history.csv`, `parallel_examples_checks.csv`,
  `burnin_parallel_increment_comparison.csv`, `method.json`.
- `diagnostics/` holds external input symlinks, per-job CSVs and MaCh3
  ACF ROOT histograms; `log/` holds execution logs.
- `analyse.py`, `check_handoff.py`, `diagnose.cpp`, `build.py` reproduce
  the analysis. The existing external mixing plot script now exposes
  `plot_parallel_examples()` and a configurable-lag ACF reader; its
  original 25,000-lag default remains unchanged.
- The reusable [burn-in/parallel oscillation trace plotter](../scripts/core-scripts/plot_burnin_parallel_traces.py)
  is at the workspace root. Pass the original output directory as its
  positional argument; `--windows` chooses windows and `--output-dir`
  selects a fresh destination. `--parallel-jobs` sets the continuation count
  (default 5). Default windows are 0,10,20,30,40,50.

The existing selective MaCh3 FFT driver was reused with 2,500 lags,
appropriate for these shorter chains. All 30 displayed ACFs agree with
independent NumPy circular FFTs within 7e-16; job 0 also shows a
zero-padded linear-FFT comparison. Circular ACF at large relative lag
and raw angular-seam effects require caution. These plots describe short,
potentially nonstationary chains, not reliable long-run ESS estimates.

### 2026-11-19: adaptive matrix handoff fixes and submitted tests

The investigation above led to a frozen-reload fix in `mach3-core`:
when loading a saved MaCh3 matrix without continuing adaptation, the
skipped-parameter compensation no longer applies the original global
scale a second time. This assumes the external matrix follows the MaCh3
saved-matrix convention. The fix is committed on `feature-adaptive-umbrella`
as `cd0c13fa` (`double application of global scale fix`).

A separate, **uncommitted** change in `Parameters/AdaptiveMCMCHandler.*`
and `Parameters/ParameterHandlerBase.*` supports continuing covariance
adaptation without Robbins-Monro. It saves and restores the adaptive
scale and covariance sample count, together with the existing means,
and reconstructs the running covariance from the saved proposal matrix.
It warns if the source chain has steps after adaptation ended. This mode
requires the new metadata, so its test must use freshly generated burn-ins.
The fixes have been built and installed, but their numerical behaviour has
not yet been verified in completed fits.

Robbins-Monro resumption is **not fixed**: it can start from an incorrectly
scaled covariance and configured rather than saved scale. The user asked
to run this scenario anyway; treat its results as exploratory, not as a
validated continuation.

#### Handoff test runs

The user submitted both Glasgow Snakemake workflows. Local event logs
record submission of three burn-in jobs for each runner:

- [handoff_dcp](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager/runners/handoff_dcp):
  Condor cluster `55813`, three burn-ins and 45 planned continuations.
  For each window, slots 0-4 freeze adaptation, 5-9 continue adaptation
  without Robbins-Monro, and 10-14 continue it with Robbins-Monro.
- [handoff_three_params](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager/runners/handoff_three_params):
  Condor cluster `55814`, three burn-ins and 15 planned frozen continuations.

In both runs the windows are centred at -pi/2, 0 and +pi/2, with
umbrella width 0.25 and automatic overlap disabled. Burn-ins run for
20,000 steps, accumulating adaptation from step 10,000 and beginning
adaptive throws at 10,101. Each scenario has five 10,000-step
continuations per window. The first runner adapts only delta_cp in
burn-in; the second adapts delta_cp, sin2th_12 and delm2_12 with the
other parameters fixed. Scenarios 1-3 share the first runner's burn-ins.

Both runners passed their Snakemake dry runs after the full core and
JointFit worker build/install succeeded. Burn-in submission is recorded
locally; this is **not** evidence that the workflows or continuations
have completed. The standard target is `flags/umbrella_combined.flag`;
inspect each runner's `logs/` and workflow stage summary for progress
and built-in validation results.

Proposal snapshots were removed as requested, so the planned direct
comparison of the proposal at reload with the previous final matrix is
deferred. The external
[test directory](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff)
contains preparation inputs, build and dry-run logs; its `compare.py`
expects the removed snapshots and is not currently usable for this run.
Once the workflows finish, review their checks and results before drawing
conclusions or planning further production.

Both workflows subsequently reached their final targets with all stage
manifests passing. The first-pass trace overlays, observed increment
ratios, limitations and links to original outputs are collected in
[adaptive matrix handoff results](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/tests/2026-11-19-adaptive-matrix-handoff/README.md).
All worker stderr files include ROOT `unknown branch -> iep` messages;
their effect has not been investigated. Direct proposal-matrix
comparison remains outstanding.

#### Corrected three-parameter handoff test

The completed three-parameter run fixed sin2th_13, sin2th_23 and
delm2_23, which was not the intended test. Prepared a separate
[handoff_three_params_vary runner](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager/runners/handoff_three_params_vary)
and fresh output directory so those parameters vary but remain excluded
from adaptation. Delta CP, sin2th_12 and delm2_12 adapt in burn-in;
continuations reload the saved matrix with adaptation disabled. Baseline
and density remain fixed, as the user confirmed.

The corrected workflow is configured for the same three windows, 20k
burn-in and five 10k continuations per window. All 18 task configs match
the previous test apart from the fix-list and fresh output paths; the
standard Snakemake dry run passed. As of preparation, no jobs have been
submitted by the assistant. The previous outputs and report are preserved.

#### Objectives before starting another job

1. Revisit the default proposal step sizes for `delm2_12` and `sin2th_12`;
   their traces show poor exploration across the tested cases.
2. Investigate why adaptive sampling drives the `delta_cp` proposal scale
   toward zero in chains/windows where sampled `delta_cp` is far from its
   preferred value.

These are investigation/fix objectives only; no step-size or adaptation
changes have been made yet.
