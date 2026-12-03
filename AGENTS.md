# Agent guidance for this workspace

- Check applicable guidance at each level: `~/AGENTS.md` for user and Glasgow
  setup notes, this file for workspace context, and the relevant repository's
  `AGENTS.md` for repository-specific guidance. Also follow loaded user
  instructions and any applicable skills; do not treat a project status
  report as an instruction file.
- For MaCh3 job preparation, submission, monitoring, or resumption, use the
  `mach3-submit-jobs` skill when available and read
  `MaCh3-batch-manager/AGENTS.md`. Inspect the named runner and its current
  config and workflow rather than assuming old runner behavior.
- `status.md` and the relevant run's README or status files can provide
  historical context, but verify important settings against actual configs
  and runner state.

## Organisational guidance

- Maintain a clear separation between original files, copied workspace data, and organized test layouts.
- Always be thinking, is this a one of piece of code that can live buried in the layout, or should it be explicitly exposed and documented for reuse?
- If we write a new script that was a one-off, which end up being useful for multiple tests or workflows, consider promoting it to a documented and reusable location rather than leaving it buried in the layout.
- Keep scripts, results, plots and completed reports organized and clearly separated from raw or intermediate data. These normally sit in the home dir, or top level of the repo, while large data and logs should reside in dedicated storage locations.
- Document any deviations from the standard layout or workflow, including temporary workarounds, to ensure reproducibility and clarity for future users.

## Fit preparation and validation lessons

- Check the actual generated config and initialization log for every intended
  adapted parameter, not just `DoAdaption` or an enabled RM log. A parameter
  in `ParametersToSkip` is not tuned even when its covariance block adapts.
- Keep Asimov truth, starting state, likelihood inputs, individual StepScales,
  global RM scale and external covariance transfer distinct. Copy only the
  requested input/settings from a reference; compare the complete effective
  settings before launch. A pilot-derived individual StepScale is not its
  final global RM multiplier.
- Check that covariance collection, adaptive throws, adaptation end and chain
  end form the intended schedule. Do not silently substitute reference
  defaults or infer a new schedule from an inconsistent one.
- For this workspace the isolated feature builds are
  `mach3-core/build-ordering-adaptation/` and
  `mach3-hk/build/ordering-adaptation/`. HK's `MaCh3_DIR` and
  `NuOscillator_DIR` point to the feature core build root containing the
  package configs and target exports, not incomplete installed subdirectories.
  Verify runtime library resolution; a source branch does not identify which
  libraries an existing executable loads. Preserve the baseline builds.

## Analysis pitfalls

- Distinguish output/workflow validation from scientific convergence. State
  adaptive/frozen selections explicitly. A single chain per window does not
  supply independent-chain R-hat; do not silently substitute split-chain
  diagnostics for a requested independent-chain comparison.
- Total acceptance, source-order acceptance and RM-eligible acceptance have
  different denominators. Do not compare total acceptance directly to the
  ordering-aware RM target or infer rejected flip attempts from saved states.
- Inspect stored formulas in historical ridge-scan metadata: the old
  `functional_flip` label can mean the single-correction expression, not
  today's corrected factor-of-two expression.
- For histogram HPD regions, rank bins by density and accumulate bin
  probability mass, including the threshold-crossing bin. Preserve disconnected
  intervals and state the bin-resolution/whole-bin overshoot. A 5-sigma
  probability label alone does not validate tiny tails.
- When updating a named PDF, preserve the requested document structure
  (including combined/individual pages). Verify page counts and rendered
  previews as well as successful plot generation. Keep finished PDFs in
  `plots/`, logs in `log/`, and histogram/preview support in subdirectories.

## Analysis plotters

- The six-row by three-column oscillation trace, histogram, and ACF plotter is
  `.../adaptive_matrix_handoff/oscillation_all_adapt_3x20k/analysis/plot_oscillation_diagnostics.py`.
  The closely related 6-versus-170 scale variant is
  `.../adaptive_matrix_handoff/stepsize_compare_6_vs_170_6x20k/analysis/plot_oscillation_diagnostics.py`.
- The ordering-specific pilot wrapper is
  `.../ordering_specific_adaptation_pilot_startthrow50k_endupdate100k_20261127/analysis/plot_ordering_specific_adaptation_pilot.py`;
  it uses the first plotter above.
- The four-chain, per-window version for the HK10-year scan is
  `.../ordering_specific_adaptation_hk10yr_dcp_scan_30w_40k_4x200k_20261127/runs/dcp_zero/analysis/parallel_window_diagnostics.py`.
  It writes one figure per complete window under that run's
  `analysis/parallel_window_diagnostics/plots/`; it is specific to the
  delta-CP-zero fit and excludes windows without four successful chains.
- The zero-fit ordering-acceptance analysis is in
  `.../ordering_specific_adaptation_hk10yr_dcp_scan_30w_40k_4x200k_20261127/runs/dcp_zero/analysis/ordering_specific_acceptance/`.
  `plot_global_step_scale.py` overlays the recorded active xsec global scale
  for all burn-in windows; `analyze_accprob_by_source_ordering.py` summarizes
  `accProb` by pre-proposal ordering and records observed ordering flips.
  `plot_final_sector_scale_by_window.py` derives the final NO and IO multipliers
  separately, including the initialized scale for sectors with no post-StartThrow
  samples.
  `analyze_accprob_by_window.py` summarizes per-window acceptance probabilities,
  while `summarize_accprob_on_rm_updates.py` uses recorded scale changes to
  isolate and summarize proposals that updated each ordering's Robbins-Monro scale.
- The R-hat preview driver for that fit is
  `.../ordering_specific_adaptation_hk10yr_dcp_scan_30w_40k_4x200k_20261127/runs/dcp_zero/analysis/rhat_preview/run_rhat_preview.py`.
  Historical R-hat scripts are `.../MO_mpihalf/rhat/run.py` and
  `.../mpihalf_stat_dcp_adapt_100k/rhat/plot.py`.
- `.../MO_mpihalf/mixing/analyse.py` contains a historical multi-chain
  delta-CP trace, histogram, and ACF plotting helper; its 60-window/five-chain
  assumptions do not match newer runs without adaptation.

Here `...` denotes `/data/neutrino02/driley/hk_umbrella_window_allocation`.
