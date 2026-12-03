> Historical copy from [README.md](/data/neutrino02/driley/hk_umbrella_window_allocation/ordering_specific_delta_cp_adaptation_hk10yr_three_truths_20261129/README.md); original retained. Commands and relative paths may refer to the original location.

# HK10-year ordering-specific delta-CP adaptation

## Status

**2026-12-01 handoff:** all 90 chains and all three final-300k solves are
workflow-validated complete. Current plots include the three split-ordering
triangles and two four-page delta-CP PDFs (combined plus individual truths),
with truth markers and individual 1/3/5-sigma HPD ranges/boundaries.
See the [solve results](umbrella_solve_final300k_20261201/README.md)
and [workspace branch/change inventory](../../notes/handoff_2026-12-01.md).

**Scientific validation remains open.** Frozen-only re-solves, independent
replicates, overlap/weight ESS and normalization-aware uncertainty, and HPD
bin/tail sensitivity checks have been discussed but not performed for these
results. The existing fixed-nuisance ridge scans are not a fully profiled
likelihood comparison for this campaign. No new validation jobs were launched
for this handoff. In particular, a 5-sigma HPD label is not evidence that the
tail has been sampled accurately.

Submitted on 2026-11-29. The three burn-in-only workflows passed local
configuration validation, Snakemake dry-runs and 30-job Condor
submit-description dry-runs. All 90 final generated burn-in configurations
were checked against the settings below.

On revalidation, an incorrectly formed `--forcerun` command selected the full
workflow and attempted to submit the negative-truth runner without approval.
SSH authentication failed before Condor submission; no job ID was issued.
The failed submission and the runner's flags and logs were preserved. The
user subsequently authorized launch and restored the tunnel.

The three standard workflows were launched in tmux session
`ordering_hk10_dcp_500k_20261129`, with windows `dcp_m1601`, `dcp_zero`,
and `dcp_p1601`. Their Condor clusters are 56409, 56410, and 56411
respectively, each containing 30 jobs. On 2026-11-30 the negative-truth
workflow passed validation for all 30 windows; all 30 worker logs confirm
that separate ordering scales were enabled. The other two workflows timed
out after 24 hours while waiting for jobs. On 2026-12-01 they were resumed
without resubmission and both passed validation for all 30 windows.
Emails were skipped because `mailx` was unavailable.

Oscillation diagnostics contain 30 per-window figures for each truth:
[negative](/data/neutrino02/driley/hk_umbrella_window_allocation/ordering_specific_delta_cp_adaptation_hk10yr_three_truths_20261129/dcp_m1601/analysis/oscillation_diagnostics_20261130/plots),
[zero](/data/neutrino02/driley/hk_umbrella_window_allocation/ordering_specific_delta_cp_adaptation_hk10yr_three_truths_20261129/dcp_zero/analysis/oscillation_diagnostics_20261201/plots), and
[positive](/data/neutrino02/driley/hk_umbrella_window_allocation/ordering_specific_delta_cp_adaptation_hk10yr_three_truths_20261129/dcp_p1601/analysis/oscillation_diagnostics_20261201/plots).
Each shows the full 500,000-step traces and
histograms and autocorrelations for steps 400,000-499,999. These are
single-chain diagnostics, not a convergence determination. No R-hat was
calculated because there is only one independent chain per window.

Recorded active global step-scale plots overlay all 30 windows per truth:
[negative](dcp_m1601/analysis/global_step_scale_20261201/plots/xsec_global_step_scale_by_burnin_chain.pdf),
[zero](dcp_zero/analysis/global_step_scale_20261201/plots/xsec_global_step_scale_by_burnin_chain.pdf),
and [positive](dcp_p1601/analysis/global_step_scale_20261201/plots/xsec_global_step_scale_by_burnin_chain.pdf).
These show `GlobalStepScale_xsec_cov`, not the individual YAML StepScales
or both ordering scales separately. Switching orderings can change the
active scale even after updates stop at step 400,000. The
[plotter](analysis/global_step_scale_20261201/plot_global_step_scale.py)
accepts `--fit dcp_m1601`, `--fit dcp_zero`, or `--fit dcp_p1601`.

[Acceptance statistics](analysis/acceptance_rates_20261201/README.md)
report realized acceptance and mean `accProb` per window and pooled by
truth, source ordering, and period (full chain, RM adaptation, final 100k).
Accepted-state counts reconcile with all 90 worker logs. Source-order
rates include flip proposals and are not the RM-eligible acceptance rate.

[Final-300k umbrella solves](umbrella_solve_final300k_20261201/README.md)
were submitted as three one-off HTCondor jobs through an isolated Snakemake
runner on 2026-12-01. The existing solver's `burnin_cutoff: 200000` selects
steps 200000-499999 directly, without copying or trimming the input chains.
This intentionally includes adaptive samples; see the solve README for
settings, job IDs, logs, output paths and validation state.

The aim is to measure delta-CP adaptation across the full set of umbrella
windows while excluding flip-triggered and cross-order proposals from the
ordering-specific Robbins-Monro updates. The fits are stat-only, use the
HK10-year xsecLLH-tune inputs, and vary only the Asimov delta-CP truth between
the three runs.

## Runs and windows

| Run | Asimov delta-CP | Fit config | Workflow setup | Runner |
|---|---:|---|---|---|
| Negative | -1.601 rad | [base](dcp_m1601/base.yaml) | [setup](dcp_m1601/setup.yaml) | [runner](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager/runners/ordering_dcp_adapt_hk10yr_dcp_m1601_30w_500k_20261129) |
| Zero | 0 rad | [base](dcp_zero/base.yaml) | [setup](dcp_zero/setup.yaml) | [runner](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager/runners/ordering_dcp_adapt_hk10yr_dcp_zero_30w_500k_20261129) |
| Positive | +1.601 rad | [base](dcp_p1601/base.yaml) | [setup](dcp_p1601/setup.yaml) | [runner](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager/runners/ordering_dcp_adapt_hk10yr_dcp_p1601_30w_500k_20261129) |

Each run has 30 windows centred at -174, -162, ..., +162, +174 degrees.
There is one 500,000-step chain per window: 90 chains and 45 million steps
in total. There are no parallel continuations. The standard generator writes
30 unused one-step continuation configs per runner because the workflow
validator requires them; the selected burn-in-only target does not submit
them.

## Physics and starting values

- The reference is the [HK10-year xsecLLH-tune YAML](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/mach3-hk/Configs/HK_T2KOA2023/HK10year_HKSyst_10year_postBANFF_Generated_binned_xsecllhtune_umbrella_flip.yaml).
  `JointFit` uses `MR2T2`, SK is enabled, ND280 is disabled, Asimov is true,
  fake/real data are false, and `StatOnly` is true. In stat-only mode the
  non-oscillation xsec parameters are fixed and detector systematics are not
  added to the fitter.
- The [10-year SK sample definition](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/mach3-hk/Configs/Samples/HK_T2KOA2023/SKtoHK_OA2023_SamplesDefinition_10yrExposure.yaml),
  generated tune `Inputs/xsec_2021a_flux_21bv2_Run11_v23_AlphaQ3.root`
  (`xsec_param_nom`), and detector input
  `Inputs/hk_scaled_sk_errors_yr10.root` (`SKJointError_Erec_Total`) are
  inherited from HK10. `UseGeneratedTune=true`, `UseBANFFTune=false`; the
  retained BANFF file and matrix name are not the selected tune.
- The common Asimov vector, in covariance order, is
  `[0.307, 0.528, 0.0218, 7.53e-5, 0.002509, delta_cp, 295.0, 2.6]`.
  The positive mass splitting is normal ordering. `delta_cp` is the run's
  truth above. `JointFit` applies this vector when constructing Asimov data.
- The reference pilot's explicit start vector is
  `[0.307, 0.528, 0.0218, 7.53e-5, 0.002509, 1.601, 295.0, 2.6]`.
  The umbrella handler then sets the chain's starting delta-CP to that
  window's centre. These are starting values, not the Asimov truth.
- The six oscillation parameters vary; baseline 295 and density 2.6 are
  fixed. Gaussian priors apply to `sin2th_12` and `delm2_12`; the other four
  oscillation parameters have flat priors as in HK10. Delta-CP wraps at
  approximately -pi and +pi.

### Oscillation proposal parameters

The [campaign covariance](HK10yr_combined_derived_osc_scales_reference_flips.yaml)
is a copy of the complete 133-parameter HK10 combined covariance. All
physics values, errors, priors, correlations and other systematic entries
are preserved. Only the six StepScales and the explicitly requested flip
configuration differ from that covariance. The five non-delta-CP scales are
the median recommendations from the
[three-window adaptive pilot](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/oscillation_all_adapt_3x20k/results/step_scale_recommendation_summary.csv).
They are per-parameter input multipliers, not the pilot's global
Robbins-Monro scale or a full transferred pilot covariance.

| Parameter | Asimov truth | HK10 error | Input StepScale | Adapted? |
|---|---:|---:|---:|---|
| `sin2th_12` | 0.307 | 0.012996153277027784 | 84.9193077734 | No |
| `sin2th_23` | 0.528 | 0.021 | 63.9700348405 | No |
| `sin2th_13` | 0.0218 | 0.0007 | 103.839591126 | No |
| `delm2_12` | 0.0000753 | 0.0000018 | 90.5997846482 | No |
| `delm2_23` | 0.002509 | 0.000034 | 16.7647456954 | No |
| `delta_cp` | -1.601, 0 or +1.601 rad | 6.2833112289620034 | 1.89681186825 | Yes |
| `baseline` | 295 | 1.0 | 6.0 | Fixed |
| `density` | 2.6 | 0.01 | 1.0 | Fixed |

`XsecStepScale=0.01`, `NdDetStepScale=0.035`, `SKDetStepScale=0.05`, and
`OscStepScale=0.045` are inherited from HK10. The oscillation parameters are
in the combined `xsec_cov` block; these global values and the covariance
errors also affect proposal widths. Do not interpret the table's individual
StepScale as a physical one-sigma width.

`UmbrellaAdjustStepScale=false`, as explicitly chosen for this campaign.
Thus the handler does not replace the input delta-CP StepScale with
`0.25/(2*pi)`. This is an intentional departure from both the HK10 base and
the reference pilot. `UmbrellaStepScaleFactor=1.0` is retained but inactive.

## Flips and umbrella bias

- The reference pilot's flip setup is used: an independent `sin2th_23`
  reflection about 0.5112 and a functional `delm2_23` ordering flip. Each
  flip group has a 50% gate. There is no `sin2th_13` flip and no coupled
  theta23-theta13 flip. The ordering-flip formula and its five parameter
  dependencies are unchanged from HK10 and are visible in the campaign
  covariance.
- Umbrella sampling is enabled with generalized-Gaussian bias, beta 1,
  width 0.25 rad, 30 windows, no spline and no window flipping.
  `AutoOverlapMode=false`, so the HK10 `SigmaOverlap=2` and runner's
  `umbrella_overlap=3.0` do not calculate the actual width. The width is
  the explicit 0.25 rad.

## Adaptation settings

| Setting | Value and meaning |
|---|---|
| `StartUpdate` | 3,000: begin collecting states for the adaptive covariance |
| `StartThrow` | 50,000: begin using the adaptive throw matrix |
| `EndUpdate` | 400,000: stop covariance updates; RM updates require step strictly below this |
| `NSteps` | 500,000: includes approximately 100,000 steps after updates stop |
| `UpdateStep` | 100: update the throw matrix on this cadence after `StartThrow` |
| `SaveNIterations` | 10: save every tenth matrix-update iteration, plus the final matrix |
| `UseRobbinsMonro` / `TargetAcceptance` | true / 0.230, matching the reference target |
| `OrderingParameter` | `delm2_23`: its sign selects positive or negative ordering |
| `xsec_cov.DoAdaption` | true; no external starting matrix, no custom matrix blocks |
| `ParametersToSkip` | All 132 combined-covariance entries except `delta_cp`; the explicit list is in each base and generated config |
| `nddet_cov`, `skd_joint` | Adaptation disabled |
| `AcceptanceRateBatchSize` / `TotalRobbinsMonroRestarts` | Not configured; code defaults are 10,000 / 0 |

The code initializes both sector multipliers to `2.38/sqrt(133)`, about
0.20637. This is separate from the per-parameter StepScales above. Each
sector's multiplier is updated only for a same-order proposal for which no
special flip was triggered; the accepted/rejected outcome controls the
update direction. Any special flip group triggers the exclusion, including
the theta23 flip. The 23% target therefore describes eligible proposals,
not total acceptance.

The current implementation uses separate ordering multipliers but **not**
separate per-order accepted counters: its update step length uses total
steps. The adaptive covariance itself is shared across orderings. After
updates stop, the chain can still select the frozen multiplier corresponding
to its current ordering. The final matrix records the scale active when it
is saved, not an independently reloadable pair; this is why these tests do
not use frozen parallel continuations.

Proposal values are not saved (`General.SaveProposal` defaults to false),
matching the reference pilot. The outputs alone cannot identify every
rejected ordering flip or guarantee that both sectors were visited. Those
are limitations of the planned diagnostics, not evidence that the feature
worked.

## Other inherited settings and runtime

- `Seed=0` is retained in both General and MCMC config; no per-window seed
  override has been added. `StartFromPosterior=false`; no posterior or
  external adaptive matrix is used. `AutoSave=10000`, reactor constraint
  is off, and `ProcessMCMC=false`.
- Likelihood uses `Poisson` and `UpdateW2=false`. HK10's `UseXsec`,
  `UseNdDet`, and `UseSKDet` flags remain true and `UseOsc=false`; their
  effective use is subject to the stat-only behavior above. Atmospheric
  flat/fix lists and `XsecFix` are empty. The full inherited LLH-scan,
  predictive and sigma-variation settings are in each base YAML; they are
  not extra settings for this `JointFit` run.
- Each Condor chain requests 8 CPUs, 8 GB memory and 16 GB disk; the worker
  sets 8 OpenMP threads. The workflow uses Glasgow HTCondor and the verified
  [feature JointFit](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/mach3-hk/build/ordering-adaptation/bin/JointFit)
  through the existing feature-build adapter. The local feature build has
  `version.h`, which was visible on the submit host; the 30 completed
  negative-truth jobs initialized successfully on execute nodes.
- A prior HK10 burn-in took about 0.0546 s/step. Extrapolating gives roughly
  7.6 hours per 500k chain and 683 job-hours total, before queueing and
  variation; different adaptation can change the rate. This is not a
  prediction of calendar completion time.

The validation rule checks config and runner structure, not scientific
correctness or worker visibility. The workflow summary can label the final
target completed even when only that validation rule ran; at launch, no burn-in
completion flags or chain outputs had been produced.
