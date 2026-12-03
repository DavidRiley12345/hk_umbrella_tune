# Delta-CP peak shape and umbrella-window exploration

Collected 2026-11-18. This is a snapshot of existing results, not a new
analysis or an automatically refreshed dashboard. PDFs are copied locally;
large data outputs remain on their original storage. External links require
access to that storage.

## Question and conclusion

Why does the reweighted delta-CP peak look different between the 10% and 50%
solves, and why is five-job Rhat worse around windows 10-20?

**Slow delta-CP exploration is a strong explanation for part of the shape
instability, not low acceptance.** Both sampled composition and fitted
umbrella weights affect the comparison. Convergence of the normalization
solver does not establish convergence of the input MCMC chains.

| Metric | Window 17 | Window 30, comparison |
| --- | ---: | ---: |
| Raw delta-CP Rhat | 1.14699 | 1.00214 |
| Mean acceptance probability | 27.286% | 26.743% |
| Within-job delta-CP SD | 0.1582 rad | 0.0502 rad |
| Median estimated correlation time | 29,288 steps | 5,087 steps |
| Mean RMS increment, including rejected steps | 0.001307 rad | 0.001291 rad |

The broader windows are explored with almost unchanged absolute increments.
Recorded settings are consistent with a nominal delta-CP proposal sigma of
about 0.0025 rad. Per-window delta-CP scale tuning during a pilot, frozen for
production, is the leading proposed experiment, **not an implemented or
validated cure**.

## Collected plots

| Plot | What to look at |
| --- | --- |
| [Reweighted delta-CP, 10/25/50%](plots/reweighted_dcp_010_025_050.pdf) | The shape instability that motivated the investigation. Unit-area weighted distributions. |
| [Six-parameter triangles, 10/25/50%](plots/reweighted_triangle_010_025_050.pdf) | Three pages of weighted oscillation-parameter distributions, using all selected samples. |
| [Five-job Rhat across windows](plots/rhat_by_window.pdf) | Delta-CP disagreement concentrated near windows 10-20; other oscillation parameters provide controls. |
| [Acceptance and exploration across windows](plots/mixing_by_window.pdf) | High Rhat accompanies slow exploration, not an acceptance dip. Orange marks windows 10-20; grey marks the angular seam. |
| [Rhat versus mixing metrics](plots/rhat_mixing_correlations.pdf) | Descriptive associations, excluding four seam-crossing windows. |
| [Traces, distributions and autocorrelation](plots/dcp_trace_acf_examples.pdf) | Four pages: windows 7, 12, 17 and 30. Window 17 is page 3; jobs occupy different parts of the distribution for long periods. |
| [PDF-only target/bias overlap toy](plots/toy_target_bias_overlap.pdf) | Gaussian target times the actual quartic bias; aligned centres give a wider product than separated centres. Gaussian-bias control has separation-independent width. No sampler. |

Original PDF paths and SHA-256 checksums are recorded in
[plot_sources.csv](support/plot_sources.csv).

## Dataset and interpretation limits

- Original stat-only MO_mpihalf production: 60 windows, five jobs per window,
  400,000 entries/job. Rhat and mixing use all 120 million samples, without
  thinning or additional burn-in; the jobs are expected to be already burnt in.
- Length-sweep fractions are suffixes of each **combined window file**, not
  equal fractions of each original job. The 10% sample is the last 200,000
  entries of job 4; 25% combines the last 100,000 of job 3 and all of job 4;
  50% combines the last 200,000 of job 2 and all of jobs 3 and 4.
  Thus changing the fraction changes both chain length and job composition.
- Existing Rhat is ordinary unsplit raw-parameter Rhat, not rank-normalized
  or folded. Delta-CP is seam-coordinate dependent near +/-pi.
- Existing MaCh3 FFT autocorrelation is circular. Integration here uses an
  initial-positive, initial-monotone paired sequence, not MaCh3's unwindowed
  ESS vector. Of 300 delta-CP jobs, 87 reach the 25,000-lag measurement limit;
  estimates there are truncated/uncertain. They are not convergence claims.
- Four independent example FFT checks support the qualitative result.
  Trace displays use 1,000-entry means; statistics/histograms use every entry.
- Excluding seam windows 51-54, Rhat has Spearman correlation +0.647 with
  median correlation time, -0.632 with increment/SD and +0.369 with acceptance.
  These are descriptive associations, not causal significance tests.
- The toy uses a Gaussian target with SD 0.20 rad and quartic bias width
  parameter 0.25 rad. Product SD decreases from 0.1564 rad at aligned centres
  to 0.0742 rad at separation 1.5 rad. It never broadens beyond the original
  target and remains smooth and unimodal: it explains width differences,
  not extra peaks directly. It is not a fitted model of the real posterior.

## Original data outputs and reproducibility

### Input samples

- [Original 300 production jobs](/data/neutrino02/driley/CC_backups/stat_only/MO_mpihalf)
- [60 combined window files](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/combined)
- [Processing workspace](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf)

### Length sweep and weighted distributions

At collection: 10%, 25%, 50%, 75% complete; 90% marked running; 100% pending
in the authoritative manifest. **The copied comparison PDFs include only
10%, 25% and 50%**, not the newly completed 75%.

- [Authoritative run manifest](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/length_sweep/run_manifest.json)
- [All result directories, including matrix-evolution ROOT outputs](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/length_sweep/results)
- Weighted chains and solver histograms:
  [10%](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/length_sweep/results/fraction_010/attempt_01/umbrella.root),
  [25%](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/length_sweep/results/fraction_025/attempt_01/umbrella.root),
  [50%](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/length_sweep/results/fraction_050/attempt_01/umbrella.root),
  [75%](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/length_sweep/results/fraction_075/attempt_01/umbrella.root).
- [Configurations](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/length_sweep/config),
  [provenance](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/length_sweep/provenance),
  [logs](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/length_sweep/log)
- Scripts:
  [runner](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/length_sweep/run.py),
  [delta-CP plotter](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/length_sweep/plot_dcp.py),
  [triangle plotter](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/length_sweep/plot_triangle.py)

### Five-job Rhat

- [Oscillation Rhat table](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/rhat/results/oscillation_rhat.csv)
- [Per-job moments](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/rhat/results/job_moments.csv)
- [Method](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/rhat/results/method.json)
- [Per-window original macro ROOT outputs](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/rhat/results)
- [Runner](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/rhat/run.py),
  [plotter](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/rhat/plot.py),
  [logs](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/rhat/log)

### Acceptance, autocorrelation and proposal settings

- [Job metrics](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/mixing/results/job_metrics.csv)
- [Job autocorrelation/ESS estimates and limit flags](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/mixing/results/job_autocorrelation.csv)
- [Window metrics](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/mixing/results/window_metrics.csv)
- [All-window and seam-excluded correlations](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/mixing/results/rhat_correlations.csv)
- [Linear FFT cross-check](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/mixing/results/linear_fft_crosscheck.csv)
- [Recorded proposal configurations and inferred scale](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/mixing/results/proposal_configuration.json)
- [Method and caveats](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/mixing/results/method.json)
- [Per-job diagnostic ROOT histograms and CSVs](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/mixing/diagnostics)
- Scripts:
  [selective MaCh3 driver](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/mixing/diagnose.cpp),
  [build](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/mixing/build.py),
  [runner](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/mixing/run.py),
  [analysis/plotter](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/mixing/analyse.py),
  [pilot check](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/mixing/check_pilot.py),
  [configuration check](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/mixing/check_configuration.py)
- [Logs](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/mixing/log)

### PDF-only toy

- [Width scan table](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/mixing/results/toy_overlap_widths.csv)
- [Script with Gaussian-control and grid-refinement checks](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/mixing/toy_overlap.py)
- [Execution log](/data/neutrino02/driley/hk_umbrella_window_allocation/MO_mpihalf/mixing/log/toy_overlap.log)

See also the [project status](../../notes/status.md) for the full investigation
history, solver performance work and next steps.
