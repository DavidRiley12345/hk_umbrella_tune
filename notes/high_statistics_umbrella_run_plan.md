# High-statistics umbrella run plan

Status: the one-window smoke test completed and was checked. The pipeline and
representative proposal-policy tests are authorized after implementation and
validation; neither has been submitted. The 60-window physics test and full production need
separate review and authorization. User approved beginning implementation on
2026-12-09.
Last updated: 2026-12-09.

This is the working record for decisions, implementation, validation and run
status. Requested settings are not evidence that generated configs or binaries
already implement them. Update the decisions and checklist as work proceeds.

## Objective

Run high-statistics, stat-only HK fits with umbrella sampling across delta-CP,
including sampling of tails beyond 5 sigma and transitions between modes.
Adapt delta-CP proposal size to window-dependent target widths while preserving
the pilot-derived proposal scales for the other oscillation parameters.
The quantities of interest are marginalized delta-CP posterior tails and
mass-ordering odds.
Coverage and the nominal sample count alone do not establish tail precision;
overlap, effective sample sizes and uncertainty in window normalization need
separate evaluation.

## Requested configuration

- Working installation: `/home/driley/Projects-HK-MaCh3/hk_umbrella_tune`.
- Base physics config:
  `../../hk_umbrella/mach3-hk/Configs/HK_T2KOA2023/HK10year_T2KOA2023Syst_postBANFF_Generated_binned_xsecllhtune_umbrella_flip.yaml`.
- 60 window centres from -180 through +174 degrees in 6-degree increments.
- Generalized-Gaussian width 0.25 rad, beta 1, auto-overlap off and
  umbrella-based initial step-scale adjustment off.
- Stat-only. Adapt delta-CP but not the other oscillation parameters; use
  pilot-derived individual step values for those other parameters.
- Use the six individual pilot scales listed below, preserving the effective
  proposal widths of the five non-adapted oscillation parameters.
- For now use only the reference delta-CP Asimov truth -1.601 rad. Retain the
  other reference truth values, exposure, oscillation priors and reactor setting;
  fix non-oscillation nuisance parameters, vary the six oscillation parameters,
  and fix baseline and density. Consider other truths after validation of the
  200k physics-test runs.
- Add a configuration-selectable Robbins-Monro mode with one shared scale for
  both mass orderings. Update it for accepted or rejected NO-to-NO and
  IO-to-IO proposals, but not ordering-changing proposals. Clarify handling
  of same-order proposals containing an explicitly triggered theta23 flip.
- Enable the functional ordering flip with the corrected factor of two, and
  the independent sin2th_23 flip; no coupled sin2th_23/sin2th_13 flip.
  Use the pilot's 50% independent flip gates and theta23 centre 0.5112.
- Use the pilot's RM target 0.230, covariance update interval 100 and save
  every 10 covariance updates.
- Full burn-in: 2,000,000 steps/window, covariance collection starts at 3,000,
  adaptive throws and RM updates start at 100,000, and adaptation continues to
  the end. Verify exact code boundary semantics.
- Pause after burn-in for manual review and explicit authorization; proposed
  continuation is five independent-seed chains/window, 1,000,000 steps each.
- Continuations freeze covariance and RM and load the final per-window proposal
  state. They are intended purely for stationary sample collection, with no
  additional continuation warm-up or burn-in exclusion. Validate that assumption
  with early-drift and stability diagnostics. Use distinct deterministic seeds
  recorded by run, window and chain.
- Outputs under `/project/6008045/driley/umbrella_stat_only_adaptive`, with
  separate test and production locations.
- Provide three selectable workflow modes: `pipe-line test` (60 windows, 100
  burn-in steps and five 100-step continuations per window, with shortened test-only adaptation
  milestones), `physics-test` (200,000 burn-in steps with approximately
  100,000 adaptive-throw steps, automatically followed by five 20,000-step
  frozen continuations per window), and `full stats run`.
- Compare the two shared-scale eligibility rules at -90, 0 and +90 degrees,
  each with 200k burn-in and five 20k frozen continuations; review before the
  full 60-window physics test. Start in the reference ordering and report
  observed transitions. Do not assume these centres span peak, shoulder and tail.
- Full-run continuations are blocked as a whole until the burn-in review.
- Reports should include acceptance and flip categories; parameter and scale
  traces and frozen drift; mixing, ordering transitions and window overlap;
  and exploratory posterior and ordering summaries. Short-test posterior
  summaries are diagnostic only, not precision or convergence claims.
- The corrected pilot's complete combined covariance may be used as a starting
  point for scales and flips, provided all effective physics inputs are checked
  against the HK10 reference and the factor-two formula is verified.

## Findings to verify during implementation

- The reference config is not stat-only and skips delta-CP adaptation. It uses
  umbrella-based initial step-scale adjustment, unlike the corrected pilot.
- Installed core has two ordering-specific RM scales. Its existing eligibility
  also excludes explicitly triggered flips even for a same-ordering proposal.
  RM currently starts strictly after `StartThrow` and ends before `EndUpdate`;
  check boundary semantics against the requested schedule.
- `ParameterHandlerBase` processes named flip groups independently but records
  only a single `flip_proposal_triggered` boolean. `MCMCBase` separately
  records source and proposed ordering before accept/reject. Tracking which
  groups fired is a localized proposal-metadata change, but must be propagated
  to diagnostics and tested, including both gates firing and rejected steps.
  A gate firing is not necessarily identical to the final proposed ordering
  changing, because the ordinary proposal precedes the functional flip.
- Excluding all flips and excluding ordering changes tune against different
  conditional acceptance populations. Neither a plausible global acceptance
  nor the previous pilot alone proves which is better, or proves the flip
  kernel is valid. Compare eligible acceptance, proposal-scale stability,
  ordering/octant mixing and frozen-chain observables; separately verify the
  flip transformation and Metropolis-Hastings assumptions.
- Skipped parameters have individual scales adjusted to cancel changes in the
  global RM scale; test effective proposal widths including frozen reload.
- The batch template has an `umbrella_burnin_only` target. Determine whether
  it can safely resume the same runner after review before adding a new gate.
- Prior corrected pilot: target acceptance 0.230, generalized-Gaussian width
  0.25 rad, beta 1, automatic overlap off, independent theta23 and ordering
  flip gates 50%, no umbrella initial step-scale adjustment. These are pilot
  settings, not yet approved settings for this run.
- Pilot-derived individual scales: `sin2th_12` 84.9193077734,
  `sin2th_23` 63.9700348405, `sin2th_13` 103.839591126,
  `delm2_12` 90.5997846482, `delm2_23` 16.7647456954, and initial
  `delta_cp` 1.89681186825. These are input multipliers, not physical proposal
  widths or the pilot's global RM multiplier. Source:
  [corrected pilot](../tests/ordering-adaptation-hk10-three-truths/README.md).
- On 2026-12-09, `diskusage_report --project` reported approximately
  6.997 million of 7 million files used on `rpp-blairt2k`. This is a shared
  quota and may change; verify actual headroom and projected file counts.
- One truth at full statistics implies 60 burn-in jobs and 300 continuation
  jobs: 120 million burn-in plus 300 million continuation steps. Different
  seeds from one burn-in endpoint do not by themselves prove independent mode
  exploration or 5-sigma precision.

## Checklist

- [ ] Resolve questions below and record decisions, including authorization.
- [x] Obtain user approval of the plan before starting implementation.
- [ ] Identify exact base inputs, pilot values, window centres and flip formula;
      preserve source provenance and compare effective generated configs.
- [ ] Implement config-selectable shared ordering-aware RM, retaining existing
      modes; test same-order accepted/rejected and cross-order proposals.
- [ ] Validate fixed effective proposal scales and matrix/scale handoff,
      including frozen continuations and the corrected functional flip.
- [ ] Add isolated, reproducible pipeline-test, physics-test and full-run
      configurations, with suitably short adaptation timing for the pipeline test.
- [ ] Provide a manual burn-in review gate and safe resumption; do not hold
      scheduler resources waiting for approval.
- [ ] Check compute environment, runtime libraries, seeds, resources, output
      access, file quotas and scheduler job counts; dry-run each intended target.
- [ ] Submit the authorized pipeline test after validation; check expected
      outputs, failure handling and burn-in-to-continuation handoff.
- [ ] Submit the authorized representative-window policy comparison after
  validation; review both variants before selecting the physics-test rule.
- [ ] Submit and review the 60-window physics test only when authorized; assess traces,
      eligible acceptance, ordering transitions, overlap and frozen sampling.
- [ ] Submit full burn-ins only when authorized; prepare a per-window review
      and require explicit approval before starting full continuations.
- [ ] Define and validate a tail-analysis and uncertainty procedure; distinguish
      operational success, mixing, convergence and claimed tail precision.

## Open decisions

Record answers here as they are supplied. Do not treat recommendations as
decisions until confirmed.

### Physics

1. Resolved: -1.601 rad only initially; consider other truths after the 200k
  physics test. Keep other reference truth values and exposure.
2. Resolved: retain reference oscillation priors and reactor setting; fix
  non-oscillation nuisances, vary six oscillation parameters, fix baseline and
  density.
3. Resolved: -180 through +174 degrees, spacing 6 degrees, no +180 duplicate.
4. Resolved: corrected pilot settings: generalized Gaussian, width 0.25 rad,
  beta 1, auto-overlap off, initial umbrella scale adjustment off.
5. Resolved: use the five pilot-derived scales and delta-CP initial scale above;
  the five other oscillation parameters continue varying.
6. Partially resolved: use 50% gates and theta23 centre 0.5112; no sin2th_13
  flip. Identify and verify the authoritative corrected factor-two formula.

### Adaptation and test runs

7. Partially resolved: measure ordering-only, ordering plus octant, octant-only
  and neither, alongside actual ordering changes. Compare same-order eligible
  versus no-triggered-flip eligible policies with shared scales, 200k burn-in
  and 5x20k frozen continuations at -90, 0 and +90 degrees before the
  60-window physics test.
8. Resolved: eligible-proposal RM target 0.230. This is not total acceptance
  or a delta-CP-only acceptance rate.
9. Resolved: covariance update every 100 steps, save every 10 updates, and
  start RM at the 100k adaptive-throw milestone. Verify boundary semantics.
10. Resolved: shorten test-only adaptation and save milestones so the 100-step
  pipeline test exercises adaptation and matrix handoff.
11. Resolved: five 20,000-step continuations per window, automatically started
  after the 200,000-step physics-test burn-in. Purpose is startup and early
  drift checking, not establishing long-run convergence.
12. Resolved: freeze covariance and RM in continuations and load the final
  proposal state per window. Keep all continuation steps for sampling; do not
  add continuation burn-in. Check the stationarity assumption before analysis.

### Review, operations and authorization

13. Partially resolved: block all full-run continuations until the burn-in
  review. Diagnostic thresholds remain open.
14. Resolved: produce the diagnostic categories in the requested configuration
  and an all-window review summary; determine practical output format.
15. Partially resolved: both marginalized delta-CP tails and mass-ordering odds
  matter. Target precision, tail uncertainty and independent-chain evidence
  requirements remain open; propose numerical thresholds after the
  representative-window comparison and agree before the 60-window test.
16. Partially resolved: output directory is
  `/project/6008045/driley/umbrella_stat_only_adaptive`. Slurm resources,
  concurrency and quota plan: estimate and report site limits, pilot runtime
  and projected file counts; stop for review if headroom or limits are
  insufficient.
17. Resolved: deterministic distinct recorded seeds per run, window and chain.
18. Partially resolved: pipeline and representative proposal-policy tests are
  authorized after implementation and validation; user will review their
  results before the 60-window 200k physics test and full production.
  Full burn-in and continuation remain separate approval decisions.

## Decision log

- 2026-12-09: User requested a durable Markdown record and interactive question
  tools.
- 2026-12-09: User selected -1.601 rad as the initial truth; kept the other
  reference physics settings as described above; chose the 60-centre 6-degree
  grid and corrected-pilot umbrella settings. Other truths await physics-test
  validation.
- 2026-12-09: User selected pilot individual scales, target 0.230, update and
  save cadences, 50% flip gates and theta23 centre 0.5112. User asked to
  investigate classification of ordering, octant and simultaneous flips;
  RM eligibility for same-order octant flips remains undecided.
- 2026-12-09: User chose to measure flip categories before deciding the
  full-run eligibility rule, approved shortened pipeline-test milestones, and
  chose five automatically started 20k frozen continuations per window for
  the physics test.
- 2026-12-09: User chose a representative-window comparison of RM eligibility
  policies, frozen proposal-state handoff, and deterministic distinct seeds.
- 2026-12-09: User chose 200k plus 5x20k for both representative comparison
  policies, an all-window full-production review gate, and output directory
  `/project/6008045/driley/umbrella_stat_only_adaptive`. Pipeline and comparison
  tests are authorized; review is required before the 60-window physics test
  and full production.
- 2026-12-09: User chose comparison centres -90, 0 and +90 degrees; no
  continuation warm-up or discarded burn-in; both delta-CP posterior tails and
  ordering odds as goals; and resource/quota estimation before submission.
- 2026-12-09: User selected full 60-window, five-continuation pipeline fan-out,
  RM starting with adaptive throws at 100k, the full diagnostic set described
  above, and numerical scientific thresholds to be proposed after comparison.
- 2026-12-09: User chose the reference starting ordering for the policy
  comparison, permitted use of the corrected pilot covariance subject to
  reference-physics and factor-two checks, and specified that short-test
  posterior summaries are diagnostic only. User requested plan review before
  any implementation.
- 2026-12-09: User chose to defer the unresolved Hastings/flip-kernel issue
  for discussion beyond this study and continue preparing operational tests.
  This decision does not resolve or validate the kernel.
- 2026-12-09: User chose to freeze the last-used proposal matrix, not the
  newer final adaptive estimate, and leave Slurm array concurrency uncapped.
  The reference starting vector is applied first; user then chose to preserve
  the existing behavior that moves delta-CP to each window center.

## Next operational step

The 60-window pipeline completed successfully; its 100-step chains are not
convergence tests. The next step is the three-window comparison of both
proposal-update policies. The user selected 12 GiB per job for both runners.
Recheck shared project quotas before submission. The user can launch each
workflow in a separate tmux window:

```bash
cd /home/driley/Projects-HK-MaCh3/hk_umbrella_tune/MaCh3-batch-manager/runners/high_statistics_policy_exclude_flips
set -o pipefail
/home/driley/.virtualenv/mach3_batch/bin/snakemake --profile snake_profiles --cores 1 flags/umbrella_combined.flag 2>&1 | tee -a logs/coordinator.log
```

```bash
cd /home/driley/Projects-HK-MaCh3/hk_umbrella_tune/MaCh3-batch-manager/runners/high_statistics_policy_include_same_order_flips
set -o pipefail
/home/driley/.virtualenv/mach3_batch/bin/snakemake --profile snake_profiles --cores 1 flags/umbrella_combined.flag 2>&1 | tee -a logs/coordinator.log
```

Each workflow submits 3 burn-in tasks followed by 15 continuation tasks.
Slurm email settings use `--mail-type=ALL`; coordinator email notifications
were skipped in the smoke and pipeline tests because `mailx` was unavailable.
`flags/umbrella_combined.flag` is a compatibility marker, not evidence that an
umbrella solver ran.

## Run and validation log

- 2026-12-10 12:20: The initial 400k-step submissions (9696749 exclude,
  9696748 include) failed before sampling because the newly generated workers
  omitted the NIWG setup. Restored the same explicit NIWG setup as the previous
  runners in both concrete worker scripts; shell syntax and library resolution
  passed. User authorized resubmission. Both RedoSnakefile dry-runs passed,
  with windows 0,1,2 selected and continuation reruns disabled. Resubmitted in
  tmux session `syst_300k`: exclude array 9700125, include array 9700126.
  Both arrays were queued when checked; worker startup is not yet verified.
- 2026-12-10: At the user's request prepared separate systematics burn-in-only
  comparisons with covariance collection from step 30000, adaptive throws and
  Robbins-Monro starting at 300000, and 400000 total steps. Each policy has
  three windows, the same respective seeds as the earlier comparison, 8 CPUs
  and 12 GiB per task. The five skipped oscillation parameters remain skipped.
  Both workflow dry-runs passed and all six generated burn-in configurations
  were checked. No jobs were submitted. Outputs and runners are separate from
  the earlier run. The user chose to inspect burn-ins before any continuation.
  Existing nonfinite-flip and Hastings concerns remain unresolved.
- 2026-12-10 10:44: Both stat-only policy workflows completed: each has three
  200k-entry burn-ins and fifteen 20k-entry continuations, with passing stage
  manifests. No non-finite oscillation entries or accepted ordering changes
  were found in those 36 trees. This is not a convergence assessment.
  The systematics exclude-flips workflow completed all three burn-ins but all
  15 continuations failed immediately while loading `xsec_cov_frozen_matrix`.
  The systematics include-same-order workflow completed only window 0;
  windows 1 and 2 failed on node fc20632 with Slurm exit 0:53 after three
  seconds and without worker logs or runtime status. The scheduler records do
  not establish why. No systematics include continuations were launched.
  All four completed systematics burn-ins have 200k entries and no non-finite
  oscillation entries. Their accepted ordering changes were 12, 2, 0 (exclude)
  and 202 (include window 0).
  The frozen xsec and SK matrices are finite and ROOT Cholesky decomposes them,
  but the core's custom Cholesky rejects pivots at or below absolute `1e-16`;
  the first xsec pivot for the three exclude windows is approximately
  `1.37e-36`, `2.85e-35`, and `7.05e-35`. The first SK pivots are below the
  same threshold too. Global adaptive scales shrank substantially: at the
  last exclude steps xsec was `6.16e-17` to `5.15e-16` and SK `1.38e-11`
  to `5.47e-11`; include window 0 was `2.05e-31` and `3.76e-21`.
  After step 100000, same-order eligible acceptance was approximately
  1.6%-3.0% for the exclude windows and 2.3% for include window 0, compared
  with the 23% target. The scale collapse needs investigation independently
  of the absolute-tolerance handoff failure. Do not retry or discard the
  completed outputs without resolving these issues and deciding how to proceed.
- 2026-12-10: The user requested systematics-enabled versions of both
  three-window policy comparisons and chose to keep the five non-delta-CP
  oscillation parameters skipped for adaptation. Prepared separate
  `high_statistics_systematics_policy_exclude_flips` and
  `high_statistics_systematics_policy_include_same_order_flips` runners.
  Flux/xsec and SK detector adapt; ND280 remains disabled, baseline and density
  fixed. All 36 generated configs, unique seeds, handoff paths and both
  workflow dry-runs passed. These new runners have not been submitted.
  A 101-step no-event-sample fixture transferred both last-used proposal
  matrices and posterior states for both policies, but a stricter 3601-step
  fixture found a non-finite ordering parameter accepted at step 2473, before
  adaptation started. Just before the flip, sin2th_23 was approximately
  1.00225; the functional ordering flip evaluated sqrt/asin outside its
  domain, after which the other flip mapped sin2th_23 back inside its bounds.
  The resulting NaN ordering value was accepted. This fixture has no HK event
  samples, so its occurrence and impact in real fits are not established.
  The failure is separate from the previously deferred Hastings concern.
  Its output is in
  [systematics_handoff.log](../high_statistics_umbrella_test/validation/systematics_handoff.log).
  It also showed all 125 flux/xsec, delta-CP, and 58 SK proposal variances
  changed after adaptation; skipped free oscillation variances were unchanged
  to floating-point precision. The 3601-step continuation failed to restore
  the NaN posterior state. The original stat-only burn-ins were still running
  when checked. Do not rebuild shared runtime libraries underneath those
  workflows or alter their continuation behavior without a decision.
  Investigation only, per user: the post-flip bounds check uses ordinary
  comparisons, which do not flag NaN; delm2_23 has a flat prior, so the
  no-sample test's likelihood stayed finite and the invalid proposal was
  accepted with probability 1. The event-sample behavior remains untested.
  Read-only snapshots of all six active stat-only burn-ins contained no
  non-finite values in the six oscillation branches through their last saved
  steps (20,000-40,000); saved sin2th_23 ranged from 0.4705 to 0.5542.
  This is a partial check, not a guarantee about later steps or unsaved
  proposals. No running jobs, source code, or builds were changed.
  The 12 GiB request has not been validated with active systematics; a real
  worker test and resource check remain necessary.
- 2026-12-10: After being informed of the non-finite flip and the untested
  systematics worker resources, the user opted to launch the systematics
  comparisons anyway. The user will submit and monitor the workflows.
- 2026-12-10: User selected 12 GiB per job for both three-window policy
  comparisons. Updated each concrete chain template and checked shell syntax;
  dry-runs passed. Each runner's 18 configs match the validated study copies
  and enable the initial-likelihood fix. Rendered array checks confirm
  3 burn-ins and 15 continuations per policy, 8 CPUs and 12 GiB per task.
  Pipeline median step rates were approximately 0.0396 s burn-in and
  0.0350 s continuation, suggesting roughly 2.2 hours for a 200k chain and
  12 minutes for a 20k chain before initialization and queueing. These are
  short-run estimates with substantial observed variation and may change
  during long adaptive runs. Shared project file quotas remain near limits.
  Neither policy workflow has been submitted.
- 2026-12-10: User selected 12 GiB per job for the 60-window pipeline, after
  the smoke test's near-limit memory usage. Updated only that concrete runner's
  chain template, used for both burn-in and continuation arrays. A fresh
  pipeline dry-run passed; rendering checks confirmed arrays 0-59 and 0-299,
  each requesting 8 CPUs and 12 GiB per task. The policy comparison memory
  requests were subsequently updated as described above.
- 2026-12-10: Smoke retry burn-in job 9603995 and continuation job 9604629
  completed successfully in 3:29 and 2:29 worker time, respectively, including
  startup. Both stage manifests passed. The two ROOT posterior trees each have
  100 entries and valid flip-diagnostic branches. The final burn-in state
  exactly matched all 133 parameters and `LogL` in the continuation's first,
  rejected step. The 133-by-133 frozen matrix was present, finite and
  symmetric; the continuation log confirms it loaded that matrix without
  adaptation. Exact effective-matrix handoff was separately checked by the
  no-sample fixture; this worker check does not independently reconstruct it.
  Flip-mask counts were 34/20/29/17 in burn-in and 18/31/23/28 in
  continuation; 11 and 15 proposals were accepted, respectively. These 100-step
  chains are pipeline checks, not convergence or posterior measurements.
  [Flip summary](../high_statistics_umbrella_test/validation/worker_smoke_flip_diagnostics.csv).
  Slurm reported peak batch MaxRSS 7,609,228 KiB and 8,015,028 KiB,
  respectively, against 8 GiB per job; the latter is about 95.5% of the
  requested memory. Queue and startup times vary, and more headroom should be
  considered before the full pipeline. Shared file quotas remain near their
  limits. Workflow email notifications were skipped because `mailx` was absent.
- 2026-12-10: Smoke burn-in job 9499418 failed with exit 134 and
  `malloc(): invalid size (unsorted)` during covariance construction; no
  ROOT output or continuation was produced. HK's factory object predated
  the core parameter-handler class-layout change and had not been rebuilt
  against the new header. Rebuilt and installed HK in its standard build;
  a short test using the real HK covariance factory and smoke config then
  constructed all 133 parameters successfully. This strongly suggests a
  stale-build ABI mismatch, but worker validation remains outstanding.
  Preserved the failed job's stdout, stderr and stage manifest in
  `high_statistics_umbrella_test/validation/worker_smoke_9499418_*`.
  Configured and dry-ran the targeted burn-in-only redo; no retry submitted.
- 2026-12-09: Added `General.MCMC.InitializeCurrentLikelihood`, enabled in
  the prepared test configs. On fresh chains it sets the umbrella center,
  evaluates the actual current state without drawing a preliminary proposal,
  and rejects an invalid initial likelihood. The default is false and retains
  the old behavior; continuation handling is unchanged. The separate
  Hastings issue remains unresolved.
  The no-sample fixture matched cached and independently recomputed likelihoods
  at fresh and resumed starts, with and without an umbrella, and rejected an
  out-of-bounds initial state. Both policies passed the 100/101-step frozen
  handoff and flip checks. The core was rebuilt and installed in its standard
  build; `JointFit` resolves that installed fitter library. All 396 study
  configs and their runner copies, plus the two smoke configs, enable the fix.
  Eight generator tests, the shared-scale regression, and a fresh smoke
  workflow dry-run passed. Fixture
  [log](../high_statistics_umbrella_test/validation/handoff_initial_likelihood_test.log).
  `diskusage_report` still warns that both shared project file quotas are
  close to their limits; check them again before larger submissions.
- 2026-12-09: A further no-sample initialization check found that the cached
  initial likelihood is evaluated at a preliminary proposal before
  delta-CP is moved to the window center; the cached value is not recalculated
  for the actual starting state. For two fixture seeds, the cached values
  were 336.989 and 428.089, while recomputing the no-sample likelihood at the
  actual starting state gave -0.444845. This can affect acceptance until the
  first accepted proposal synchronizes the likelihood. It is an existing,
  separate issue from Hastings and exact frozen handoff; it is addressed for
  these tests by the opt-in fix described above.
- 2026-12-09: Resolved the exact handoff mismatch described below. Burn-in
  optionally writes `xsec_cov_frozen_matrix`, a snapshot of the actual
  last-used covariance including individual and global scales, before the
  final adaptive update. The existing `xsec_cov_posfit_matrix` remains the
  final adaptive estimate. These test configs enable
  `SaveFinalProposalMatrix` and load the snapshot with
  `ExternalMatrixIncludesIndividualScales`; default behavior is unchanged.
  The no-event-sample fixture directly recorded the last-used matrix and
  verified handoff, parameter continuity and all flip categories for both
  policies, at 100 and 101 steps. The latter covers a final matrix-refresh
  boundary. This does not validate HK samples or worker execution.
- 2026-12-09: JointFit random initialization can trigger a flip before the
  first MCMC step. Set `StartParameters` to the reference oscillation vector
  in all test configs, restoring the requested initial ordering. JointFit
  applies these values after random initialization; umbrella initialization
  then moves delta-CP to the center, per user choice. Later proposals can flip.
  All 396 runner configs were rechecked against the validated originals.
- 2026-12-09: Generated and dry-ran four Slurm runners: one-window worker
  smoke (1 burn-in + 1 continuation), 60-window pipeline (60 + 300), and
  each policy comparison (3 + 15). All use eight CPUs, 8 GB, 36 hours and
  no array cap, per user choice. The concrete worker scripts source the
  installed NIWG setup after core and HK setup. Dry-runs do not execute
  worker jobs or prove worker access. The default Slurm template requests
  `--mail-type=ALL` for each task. No jobs were submitted.
- 2026-12-09: Project `rpp-blairt2k` had 6,996,814 / 7,000,000 files,
  leaving 3,186; `def-blairt2k` had 1,998,882 / 2,000,000, leaving 1,118.
  Project quotas are shared and can change. The pipeline and policy tests
  need at least 462 ROOT files under `rpp-blairt2k`, plus the smoke test's
  three ROOT files and any additional support files. Runner configs and
  Slurm logs are under home. `sacctmgr` returned no association limits.
- 2026-12-09: A prior Glasgow HK10 pilot reported 0.0546 s/step at eight
  CPUs. Using that only as a rough reference gives about 3.0 hours for a
  200k chain and 18 minutes for a 20k chain, before initialization and
  queueing. Hardware, fit settings and rate differ; obtain a worker smoke
  measurement before estimating these runs on this cluster. Pipeline and
  smoke chains have 100 steps and initialization may dominate their time.
- 2026-12-09: Added
  [flip diagnostic summary](../high_statistics_umbrella_test/summarize_flip_diagnostics.py),
  producing per-chain CSV counts and acceptance fractions by source and
  proposed ordering and triggered gate combination. Validated its counts and
  acceptance fractions against four no-sample fixture chains.
- 2026-12-09: Prepared stat-only test configs in
  [high_statistics_umbrella_test](../high_statistics_umbrella_test/): 360 for
  the 60-window pipeline and 18 for each three-window policy. The independent
  [config checker](../high_statistics_umbrella_test/verify_test_configs.py)
  checked all 396, including unique seeds, centers, schedules, reference
  physics settings, scales, flip formula, adaptation settings, and per-window
  handoff paths. They were subsequently wired to runners as described above.
- 2026-12-09: Installed the standard core build with the continuation
  flip-diagnostic configuration fix. A no-event-sample 100-step umbrella
  fixture exposed premature application of the ordering-aware RM global scale.
  Corrected it so initial scales are retained until adaptive throws start,
  rebuilt and installed in `mach3-core/build`. The five skipped oscillation
  proposal covariances now match their initial values and match the frozen
  continuation for both RM eligibility policies. The shared-scale regression
  and eight generator tests pass; login-node `JointFit` resolves the intended
  core and NIWG libraries.
- 2026-12-09: The same fixture exercised both policies, both independent flip
  bits, all four mask combinations, accepted and rejected proposals, ordering
  metadata, posterior parameter handoff, and frozen adaptation. It uses no HK
  event samples and is not an end-to-end HK or worker-node test. Initially,
  exact proposal-state handoff failed for delta-CP: in two 100-step examples,
  the effective variance changes from 0.367673 to 0.359887 and from 0.564532
  to 0.575327. The final saved adaptive covariance incorporates samples since
  the last periodic throw-matrix refresh; therefore it is not the last matrix
  used by burn-in. This was subsequently resolved as described above and was
  separate from the deferred Hastings concern.
  Fixture and detailed log:
  [source](../high_statistics_umbrella_test/validation/check_frozen_handoff.cpp),
  [log](../high_statistics_umbrella_test/validation/handoff_test.log).
- 2026-12-09: Current project report shows `rpp-blairt2k` at approximately
  6.997 million / 7 million files, and `def-blairt2k` at 1.999 million / 2
  million. These figures are rounded and shared. Resource and exact file
  headroom checks remained necessary at that point. The original Slurm worker
  template did not explicitly source the NIWG setup; concrete runners were
  subsequently updated as described above. Worker validation remains
  outstanding. No jobs submitted.
- 2026-12-09: Core has in-progress shared-scale and flip-diagnostic changes;
  they require a feature build and end-to-end validation. No fit jobs submitted.
- 2026-12-09: The user built HK `build/bin/JointFit` against the workspace core
  build. The installed core libraries predate the feature source changes, so
  this executable does not yet establish a feature-ready build. HK setup alone
  leaves NIWG libraries unresolved; additionally sourcing
  `/home/driley/NIWG/niwgreweight_hk_24.08/build/Linux/bin/setup.NIWG.sh`
  after ROOT, core and HK setup resolves them in the tested login environment.
  Verify the same environment and library provenance on workers.
- 2026-12-09: After the login1 interruption, login2 showed no active user Slurm
  jobs and the planned output directory was empty. Existing source changes and
  the isolated core build remain in place; no isolated HK feature build was
  present. The feature core's `libFitters.so` resolves `libParameters.so` and
  `libManager.so` from that isolated build. The isolated core `Fitters` target
  was checked successfully on login2.
- 2026-12-09: Compiled and ran `tests/test_shared_ordering_adaptation.cpp`
  against the isolated core libraries. Its shared/separate scale and
  same-order/cross-order eligibility checks passed. This does not test flip
  metadata, the fitter, proposal-state handoff or a complete workflow.
- 2026-12-09: The current RM predicate is
  `total_steps > StartThrow && total_steps < EndUpdate`, while covariance
  updating is permitted from `StartUpdate` through `EndUpdate` inclusive.
  Confirm the actual proposal and saved-step timing in an end-to-end test before
  choosing milestones; do not assume these counters are output tree indices.
  Project quota remained approximately 6.997 million of 7 million files used.
- 2026-12-09: Completed and installed the isolated core build in
  `mach3-core/build-ordering-adaptation`. Configured the separate HK build at
  `mach3-hk/build/ordering-adaptation` using that core, the existing NIWG
  installation, and the existing t2ksk-common source. `JointFit` compilation
  reached 58% but stopped with `Disk quota exceeded` on the home filesystem.
  Aggregate home usage was below quota; detailed `lfs quota -v` showed several
  individual storage targets at their current project quota limits. Retrying
  after removing a newly generated empty dependency file progressed to another
  quota error. No existing user data was removed. The HK build remains
  incomplete and its executable and runtime dependencies are not validated.
- 2026-12-09: At the user's request, removed the two feature-build directories
  and switched to the existing `mach3-core/build` and `mach3-hk/build`
  directories. Both standard builds and installations completed successfully.
  With ROOT, core, HK and NIWG setup sourced, `JointFit` resolves its core
  libraries to `mach3-core/build/lib` and its NIWG libraries to the existing
  NIWG installation. The focused shared-scale regression passed against the
  standard core build. A `JointFit --help` probe failed because this executable
  treats its first argument as a YAML file; it does not demonstrate a fitter
  failure. Worker-node resolution and end-to-end fits remain untested.
- 2026-12-09: Compared the specified HK10 T2K-OA reference covariance against
  the corrected pilot covariance. The pilot has substantively different
  non-oscillation errors and step scales, so it must not be used wholesale as
  the requested reference. The workspace HK10 T2K-OA covariance matches the
  reference within numerical rounding except for the approved factor-two
  ordering formula. Use that covariance as the basis and transfer only the six
  approved oscillation step scales.
- 2026-12-09: All 72 configured event and spline paths in the HK10 sample
  definition exist on login2. The reference's `GeneratedTuneFile` is absent
  from shared inputs, but current `ApplyFDTuning` uses `SetTune("Generated")`
  from the covariance and does not read that file when `UseGeneratedTune` is
  selected. Worker access and the actual initialization remain to be tested.
- 2026-12-09: Added opt-in deterministic per-window and per-chain seeds to the
  batch configuration generator; existing behavior is unchanged when omitted.
  Focused generator tests and shell syntax validation passed; a 60-window,
  five-continuation generation check produced 360 unique seeds. Separate runs
  must use non-overlapping seed ranges.
- 2026-12-09: Flip-kernel validation remains a scientific blocker. The code
  applies the ordering and octant transformations in a fixed order after a
  Gaussian proposal. Because the ordering correction depends on theta23, the
  two transformations do not commute. An illustrative independent-Gaussian
  two-parameter calculation at delta-CP zero used x=(0.002509, 0.528),
  y=(-0.002565529439, 0.501116854), and proposal widths
  (5.70001e-6, 0.0134337). Summing the four equally weighted flip-gate
  possibilities gave unnormalized forward and reverse densities 0.0396893 and
  0.0520798 (reverse/forward approximately 1.31). The current MR2T2 acceptance
  uses only the likelihood ratio. This is not a measurement of the complete
  six-dimensional kernel, but it means its symmetry cannot be assumed.
  Verify the full proposal and Metropolis-Hastings treatment before interpreting
  physics results or launching production.
- Flip-kernel impact toy: [source](../hastings_correction_study/umbrella_flip_posterior_impact_toy.cpp)
  compares the uncorrected and four-path Hastings-corrected algorithms on the
  same known, synthetic three-parameter target, with independent Gaussian
  proposals and ordering then octant flips. The ordering map uses the reference
  covariance's corrected formula. The toy fixes the other oscillation
  parameters, uses a 0.15 rad delta-CP proposal width, and omits nuisance
  parameters, realistic correlations and umbrella biases. Its
  parameter-dependent IO/NO odds are `exp(a*sin(delta_cp + 1.601))`.
  By construction the integrated true IO probability is 0.5 for all cases.
  Using 128 paired replicas, each with 40,000 burn-in and 400,000 recorded
  iterations, the uncorrected minus corrected IO probabilities were
  0.000827 +/- 0.000159 (a=0), 0.003940 +/- 0.000298 (a=1), and
  0.008983 +/- 0.000489 (a=2). For a=2, the corresponding change in
  P(delta-CP in [-180,-90) degrees) was -0.013236 +/- 0.000740.
  Errors are standard errors of paired replica differences. Corrected
  estimates agreed with the independently calculated target within Monte Carlo
  uncertainty. These are toy results, not estimates of actual HK bias.
  Full output is in the [study results directory](../hastings_correction_study/results/).
  See the [toy write-up and plots](../hastings_correction_study/umbrella_flip_posterior_toy_results.md).
- The toy now also compares a separate ordering-flip move with a 50/50 choice
  between Gaussian and standalone ordering steps, without an octant-flip move.
  At fixed auxiliary parameters the ordering flip is an involution with unit
  absolute Jacobian. For the strong toy case its IO probability was 50.013%,
  compared with 50.056% for the corrected combined proposal; the paired
  difference was -0.043 +/- 0.064 percentage points. This is a toy comparison,
  not validation of a full fitter implementation.