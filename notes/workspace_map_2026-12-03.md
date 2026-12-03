> Historical copy from [workspace_map_2026-12-03.md](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/workspace_map_2026-12-03.md); original retained. Commands and relative paths may refer to the original location.

# Umbrella allocation workspace map

Inventory on 2026-12-03. This is a navigation and cleanup **review**, not
permission to delete or move anything. No files were removed. The workspace
itself is not a Git repository; the three source directories are separate
repositories. Most run data lives in a separate `/data` directory.

After this snapshot, the three original ridge-scan directories were archived
under `.legacy/`; their organized counterparts are under `tests/ridge_scans/`.

**Legend:** KEEP = important current result, reusable tool or provenance;
REVIEW = possible cleanup after the listed checks, not a deletion decision;
HISTORY = useful context, but not a current validated result.

Sizes below are approximate filesystem usage from `du`, not logical file
sizes or guaranteed space recoverable. They do not follow symlinks. Sizes
can change; overlapping subdirectory sizes are not additive with their parent.

## At a glance

```text
~/Projects/hk_umbrella_window_allocation/              ~5.2 GiB
├── mach3-core/                   KEEP  core source, Git, builds
├── mach3-hk/                     KEEP  HK source, configs, builds, Inputs link
├── MaCh3-batch-manager/          KEEP  workflow, configs, runners and records
├── tests/                        KEEP  gathered investigation reports and plots
├── posterior_precision/          KEEP  allocation baseline analysis
├── mass_ordering_ridge_scan/     KEEP  2D likelihood maps and scanner
├── mass_ordering_ridge_scan_3d/  KEEP  3D scan and viewer
├── mass_ordering_ridge_scan_condor/    2D Condor runner and logs
├── condor-smoke/                 REVIEW  tiny initial scheduler test
├── mach3-condor-smoke/           KEEP/REVIEW  integration demo and outputs
├── plot_burnin_parallel_traces.py KEEP  handoff comparison helper
├── .github/skills/               KEEP  gather and job workflow guidance
├── AGENTS.md                     KEEP  workspace guidance
├── status.md                     KEEP  current summary + historical diary
├── handoff_2026-12-01.md         KEEP  historical code/run audit
└── workspace_map_2026-12-03.md   this map

/data/neutrino02/driley/hk_umbrella_window_allocation/ ~31 GiB
├── MO_mpihalf/                   KEEP  historical baseline, combined chains,
│                                      six weighted suffix solves (~24 GiB)
├── adaptive_matrix_handoff/      KEEP/REVIEW  pilots, handoff and failed/control
│                                      runs (~3.2 GiB)
├── ordering_specific_delta_cp_adaptation_hk10yr_three_truths_20261129/
│                                 KEEP  latest 90 chains and three solves (~2.6 GiB)
├── ordering_specific_adaptation_hk10yr_dcp_scan_30w_40k_4x200k_20261127/
│                                 HISTORY  misconfigured/partial campaign (~787 MiB)
├── mpihalf_stat_dcp_adapt_100k/  KEEP  60 burn-ins + 300 continuations (~509 MiB)
├── mpihalf_stat_dcp_adapt_10k/   KEEP/HISTORY  60-window pilot (~61 MiB)
├── asimov_peak_hk1yr_ordering_adaptation_pilot_20261127/
│                                 KEEP  ordering-aware pilot (~13 MiB)
├── ordering_specific_adaptation_feature_test_hk1yr_pm90_20261127/
│                                 KEEP  ordering-aware feature test (~9.8 MiB)
├── ordering_specific_adaptation_pilot_startthrow50k_endupdate100k_20261127/
│                                 KEEP  150k ordering-aware pilot (~8.2 MiB)
└── ordering_specific_adaptation_pilot_20261127/
                                  REVIEW  interrupted pilot log (~43 KiB)
```

The tree is grouped for readability: it does not list every generated window
file, every repository source file, or every nested output. The sections
below identify the important paths and known dependencies.

## Workspace: source repositories

| Location | What is there | Assessment |
|---|---|---|
| [mach3-core/](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/mach3-core) | Core fitter, adaptation, parameters, solver and independent Git history. `build/` and `build-ordering-adaptation/` are separate builds, each about 438 MiB. | **KEEP.** Current checkout is `feature/ordering-specific-adaptation` at `c7c2e485`; only untracked `AGENTS.md` was shown in `git status`. Do not remove builds without checking actual consumers and approval. |
| [mach3-hk/](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/mach3-hk) | HK apps, sample definitions, covariance/config files, plotting and Git history. `build/` is about 2.5 GiB, including `build/ordering-adaptation/` at about 1.3 GiB. | **KEEP.** Many tracked edits and untracked configs exist. They include inherited changes, flip corrections and experiments: review individually, not as one feature. |
| [mach3-hk/Inputs](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/mach3-hk/Inputs) | Symlink to `/data/neutrino02/MaCh3_inputs/HK_inputs_171126`, outside both workspace and run-data root. | **KEEP.** The linked inputs are needed by fits. Do not follow the link when considering cleanup. |
| [MaCh3-batch-manager/](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager) | Source/templates, setup scripts, configuration, tests and generated run directories, about 484 MiB. | **KEEP.** It has modified, deleted and untracked files. In particular, do not treat the four tracked YAML deletions as approved cleanup. |
| [runners/](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager/runners) | Generated runner configs, scripts, scheduler records, manifests, flags and logs for old and current runs. | **KEEP pending individual review.** Runners are paired with outputs in `/data`; their manifests help establish what ran and passed. `configs/` holds selected setup inputs; generated runners can have local changes. |

Core branch separation at inspection: compatibility `dcfa4733` includes
`b9e4ffba` umbrella initialization and `cd0c13fa` frozen-scale fix;
ordering commit `c7c2e485` is its child. The compatibility branch also has a
separate worktree at
[/home/ppe/d/driley/mach3-adaptive-umbrella-review-20261203T141327Z](/home/ppe/d/driley/mach3-adaptive-umbrella-review-20261203T141327Z).
Do not delete or unregister it without checking its state and approval.
Remote-tracking refs observed locally point to these commits; no fresh fetch
or remote verification was done here.

The [Dec 1 handoff](handoff_2026-12-01.md) gives detailed file-by-file
publication units, but its core branch and dirty-state descriptions predate
the two subsequent commits. The core-related status paragraph in
[status.md](status.md) is likewise historical, not the current Git state.

## Workspace: analyses, plots and tools

| Location | What and why it matters |
|---|---|
| [tests/2026-11-18-dcp-window-mixing/](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/tests/2026-11-18-dcp-window-mixing) | **KEEP.** Gathered baseline R-hat, mixing, reweighted plots, source links and checksums. Its copied suffix plot is a historical subset, not the later six-suffix overlay. |
| [tests/2026-11-19-adaptive-matrix-handoff/](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/tests/2026-11-19-adaptive-matrix-handoff) | **KEEP.** Frozen/adaptive handoff comparison, plots and limitations; the original three-parameter test fixed parameters inadvertently and the corrected varying-parameter run was incomplete. |
| [tests/2026-11-20-step-scale-6-vs-170/](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/tests/2026-11-20-step-scale-6-vs-170) | **KEEP.** Six successful 20k fixed-proposal comparisons, documented plots and source manifest. |
| [tests/mpihalf-stat-dcp-adapt-10k/](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/tests/mpihalf-stat-dcp-adapt-10k) | Pilot plotting script; actual 10k run and diagnostic output are on `/data`. **REVIEW** only after deciding whether the plotter remains useful for regeneration. |
| [posterior_precision/](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/posterior_precision) | **KEEP.** Analysis code, [report](../tests/posterior-precision/REPORT.md), results and plots for the 120M-row baseline and variance allocation. `cache/` is a reproducible extraction intermediate (~63 MiB allocated, ~1.7 GiB logical per README); deleting it would require extraction again. Allocation optimization itself is not implemented. |
| [mass_ordering_ridge_scan/](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/.legacy/mass_ordering_ridge_scan) | **KEEP.** 2D fixed-nuisance scanner, three 101x101 truth-point results, plots and tests. Historical stored flip-formula labels require inspection: `functional_flip` does not necessarily mean today's corrected expression. |
| [mass_ordering_ridge_scan_3d/](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/.legacy/mass_ordering_ridge_scan_3d) | **KEEP.** 3D fixed-nuisance scanner, viewer, 101x101x30 result and 5x5x5 pilot. The pilot subdirectory is ~857 KiB and is a possible **REVIEW** candidate, but preserve code, full result and relevant configs/metadata. |
| [mass_ordering_ridge_scan_condor/](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/.legacy/mass_ordering_ridge_scan_condor) | One-off 2D Condor runner, inputs and logs (~372 KiB); its derived science outputs are in the 2D scanner directory. **REVIEW** whether to archive after preserving submission/config provenance; it is not the standard chain runner. |
| [plot_burnin_parallel_traces.py](../scripts/core-scripts/plot_burnin_parallel_traces.py) | **KEEP.** Reusable burn-in/continuation comparison; documented by the handoff investigation. |
| `condor-smoke/` | Initial small CPU/scheduler connectivity test (~14 KiB at the earlier inventory). The directory was absent at the later Dec 3 script inventory. |
| [mach3-condor-smoke/](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/mach3-condor-smoke) | Three-window, short-chain integration test of submission, combine, solve and plotting (~12 MiB). **KEEP** README and workflow as a successful plumbing demonstration; **REVIEW** generated chains, plots and individual retry logs only after choosing what evidence to retain. It is not a physics-convergence test. |
| [.github/skills/](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/.github/skills) | **KEEP.** Workspace `gather` and `mach3-submit-jobs` workflows. |

The ridge maps fix nuisance parameters: they are not fully profiled scans or
independent validation of the latest posterior.

## Run-data root: important campaigns

All paths in this section are outside the workspace checkout:
[data root](/data/neutrino02/driley/hk_umbrella_window_allocation).

### Latest corrected HK10 result — KEEP

[Three-truth campaign](/data/neutrino02/driley/hk_umbrella_window_allocation/ordering_specific_delta_cp_adaptation_hk10yr_three_truths_20261129)
has 30 validated 500k chains at each of -1.601, 0 and +1.601 rad.
Its `dcp_m1601/`, `dcp_zero/` and `dcp_p1601/` contain inputs, output
chains and per-truth analyses (~559–560 MiB each). The campaign `analysis/`
holds shared acceptance and scale analyses. Its
[README](../tests/ordering-adaptation-hk10-three-truths/README.md)
links each actual runner and documents settings.

[Final-300k solves](/data/neutrino02/driley/hk_umbrella_window_allocation/ordering_specific_delta_cp_adaptation_hk10yr_three_truths_20261129/umbrella_solve_final300k_20261201)
contain:

```text
umbrella_solve_final300k_20261201/       ~984 MiB
├── plots/       final two four-page delta-CP PDFs and three triangles
├── results/     three weighted ROOT results and matrix evolution
├── config/      per-truth solver inputs
├── inputs/      links to original chains, not copies
├── build/       isolated solver and provenance
├── log/         build, submission, solver and plot logs
├── status/, flags/  workflow validation and completion records
├── support/     histogram and preview support
└── README.md, plot_results.py, Snakefile and validation/runner scripts
```

Keep the original chains, configs, validation records, solve outputs and
plotting provenance together. Solves use steps 200000–499999: **200k adaptive
plus 100k frozen**. Workflow validation does not establish MCMC convergence,
independent-chain R-hat, frozen-only stability or 5-sigma tail precision.

### Original baseline — KEEP, with large results to review individually

[MO_mpihalf/](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf)
(~24 GiB) is the original uniform-sampling baseline:

- [combined/](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/combined) (~5 GiB): combined window chains.
- [length_sweep/](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/length_sweep) (~18 GiB): six suffix solves, results, plots, configs and manifest. These support the mixing and precision studies.
- [mixing/](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/mixing), [rhat/](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/rhat) and [window_optimization/](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/window_optimization): diagnostics and allocation investigations.
- `benchmark/`, `profile/`, `duplicate_comparison/`, `atan2_comparison/`,
  `cached/` and `on_demand/`: solver experiments, timing or comparisons;
  [manifest.json](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/manifest.json)
  and logs provide context.

The original production chains are elsewhere, under
[/data/neutrino02/driley/CC_backups/stat_only/MO_mpihalf](/data/neutrino02/driley/CC_backups/stat_only/MO_mpihalf).
Before considering any individual large suffix output for removal, identify
its consumers and whether exact regeneration is possible and acceptable.
Do **not** treat the 18 GiB as automatically redundant: the six selections
answer different comparisons and the precision analysis uses the baseline.

### Adaptive handoff, scale and flip experiments

[adaptive_matrix_handoff/](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff)
(~3.2 GiB) is a collection, not one run:

- **KEEP** `handoff_dcp/`, `handoff_three_params/`, `handoff_three_params_vary/`
  and `first_results/` for the matrix handoff investigation; the last
  corrected varying-parameter run had 10/15 successful continuations.
- **KEEP** [oscillation_all_adapt_3x20k/](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/oscillation_all_adapt_3x20k):
  its scale-recommendation table supplies the latest campaign's individual
  proposal scales, and its diagnostic plotter is reused.
- **KEEP** `stepsize_compare_6_vs_170_6x20k/`,
  `oscillation_step_scale_derived_vs_nominal_3x20k/`,
  `oscillation_step_scale_derived_reenabled_flips_3x20k/` and
  `oscillation_step_scale_derived_coupled_s23_s13_3x20k/`: completed
  short pilot/control comparisons. See the
  [config and results report](../tests/adaptive-matrix-handoff/oscillation_fit_config_report.md).
- **HISTORY / REVIEW:** `oscillation_dcp_adapt_30windows_40k_4x200k_flip_s23_dm23/`
  had 30/30 burn-ins and 0/120 continuations; the
  `...flip_target10_corrected_restored_build_retry1/` run had 30/30 burn-ins
  and 84/120 continuations (~681 MiB). Retain failure logs, configs and
  manifests; inspect successful partial chains and consumers before selecting
  any for deletion.
- **KEEP as controls pending decision:** `...no_flip_NO_restored_build/`
  (~1.2 GiB) and `...no_flip_IO_restored_build/` (~1.1 GiB) have 30/30
  successful burn-ins. They are large but are not failed runs; establish
  their value for ordering controls before discarding.
- **REVIEW:** `...flip_target10_corrected_restored_build/` is an empty
  output directory by inspection (~512 bytes allocated); its separate runner
  records 0/30 burn-ins. Preserve the runner's failure evidence before any
  cleanup. Other initial/aborted and tiny pilot directories need per-run
  review rather than assuming matching names imply duplicates.

### Ordering-specific pilots and superseded campaign

- **KEEP:** [150k pilot](/data/neutrino02/driley/hk_umbrella_window_allocation/ordering_specific_adaptation_pilot_startthrow50k_endupdate100k_20261127),
  [HK1 Asimov-peak pilot](/data/neutrino02/driley/hk_umbrella_window_allocation/asimov_peak_hk1yr_ordering_adaptation_pilot_20261127)
  and [HK1 feature test](/data/neutrino02/driley/hk_umbrella_window_allocation/ordering_specific_adaptation_feature_test_hk1yr_pm90_20261127):
  plots, analyses, configuration and observed scale/acceptance behavior.
- **REVIEW:** [interrupted early pilot](/data/neutrino02/driley/hk_umbrella_window_allocation/ordering_specific_adaptation_pilot_20261127)
  has an early log and `Configs`/`Inputs` symlinks, not a completed fit;
  only ~43 KiB. Preserve any useful failure explanation before removing it.
- **HISTORY / REVIEW:** [Nov 27 HK10 campaign](/data/neutrino02/driley/hk_umbrella_window_allocation/ordering_specific_adaptation_hk10yr_dcp_scan_30w_40k_4x200k_20261127)
  (~787 MiB) was misconfigured for the requested delta-CP adaptation.
  Zero truth had 30/30 burn-ins and 118/120 continuations; its diagnostics
  describe this configuration, not the corrected campaign. Negative/positive
  runners lack stage manifests. Keep its warning README, configs, manifests
  and selected diagnostic evidence; assess each chain and plot's provenance
  before deciding if partial data can be removed.

### Earlier adaptive window campaigns

- **KEEP/HISTORY:** [10k pilot](/data/neutrino02/driley/hk_umbrella_window_allocation/mpihalf_stat_dcp_adapt_10k)
  (~61 MiB), 60 successful burn-ins and diagnostics; useful for the next run's setup.
- **KEEP:** [100k adaptive run](/data/neutrino02/driley/hk_umbrella_window_allocation/mpihalf_stat_dcp_adapt_100k)
  (~509 MiB), 60 successful burn-ins, 300 successful continuations,
  matrices, R-hat and other diagnostics. This is distinct from the original
  uniform baseline and the later ordering-aware campaigns.

## Practical cleanup shortlist

These are candidates for discussion, **not approved deletion commands**:

1. Generated Python `__pycache__` directories in the standalone analyses and
   untracked batch-manager bytecode: disposable interpreter caches, but tiny.
   Verify no process is currently using them. Do not remove source tests.
2. The empty restored-build output directory and interrupted pilot above:
   very small; preserve corresponding failure logs and runner records.
3. Selected generated chains or retry logs from the failed handoff/flip
   workflows, and the 3D pilot: only after checking whether plots, manifests,
   or debugging still rely on each exact file. Failed workflows may still
   contain successful partial outputs.
4. `mach3-condor-smoke` generated outputs and individual logs: first decide
   what demonstration/provenance to keep. Retaining the whole demo costs only
   ~12 MiB.
5. `posterior_precision/cache/`: regenerable but useful; deletion would
   force another scan. Check original input availability and reproduction
   costs first.
6. Large baseline suffix solves, no-flip controls, old campaign chains or
   builds: potentially worthwhile for space, but **high-impact review only**.
   Check exact inputs, links, scientific use, rebuild cost and backups first.

Do not delete `.snakemake` state, `flags/`, scheduler trackers or runner logs
merely because they look generated: they may be needed for validation,
recovery or provenance. Confirm the associated workflow is inactive and no
resume is intended. No live scheduler query or reference-completeness audit
was performed for this map.

## Related documentation

- [Workspace status and history](status.md).
- [Dec 1 detailed handoff](handoff_2026-12-01.md): useful experiment and
  source-change inventory, but its branch status predates Dec 3 commits.
- [Workspace guidance](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/AGENTS.md), [home guidance](/home/ppe/d/driley/AGENTS.md)
  and each repository's `AGENTS.md`.
- [Current campaign README](../tests/ordering-adaptation-hk10-three-truths/README.md)
  and [solve README](../tests/ordering-adaptation-hk10-three-truths/umbrella_solve_final300k_20261201/README.md).

This map combines a top-level filesystem inventory, selected directory sizes,
current local Git/worktree status and existing reports/manifests. It is not
an exhaustive file-by-file dependency check, new physics validation or live
scheduler/remote status check.
