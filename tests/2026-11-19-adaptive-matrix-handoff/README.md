# Adaptive matrix handoff: first results

The report's log files were copied to [data storage](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive-matrix-handoff-report/log/); the originals remain here for now.

Collected 2026-11-19. Question: what happens to the sampled traces and
move sizes when a saved adaptive matrix is used by a new chain? These
are first-pass diagnostics, not a direct measurement of the proposal
matrix at initialisation.

**Correction:** the three-parameter test below fixed sin2th_13, sin2th_23
and delm2_23, contrary to the intended test. Its results are retained
here as labelled, but do not answer that intended test. A corrected
[runner](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager/runners/handoff_three_params_vary)
was prepared separately; those three parameters vary without adapting.
Baseline and density remain fixed, as in the original setup.

## Plots

Each trace PDF has one page per window, centred at -pi/2, 0 and +pi/2.
Blue is the 20,000-entry burn-in; the five coloured lines are the
10,000-entry continuations. The horizontal scales differ between the
burn-in and expanded parallel panels; each pair shares its vertical
scale. The last burn-in entry is connected to the first recorded entry
of each continuation. The first recorded continuation step is 19999,
the same as the last burn-in step, but is displayed one step later.
Delta CP is shown as a circular offset from the umbrella centre.

1. [Delta CP adapting in burn-in; frozen continuations](plots/dcp_frozen.pdf).
2. [Delta CP adapting in burn-in and continuations, without Robbins-Monro](plots/dcp_adaptive.pdf).
3. [Delta CP adapting in burn-in and continuations, with Robbins-Monro](plots/dcp_robbins_monro_EXPLORATORY.pdf).
   **Exploratory:** Robbins-Monro resumption is not fixed.
4. [Three adapted parameters; frozen continuations](plots/three_params_frozen.pdf).
   The other oscillation parameters were fixed.
5. [Observed increment RMS ratios](plots/increment_rms_ratios.pdf):
   a point for each continuation and window, comparing nonzero
   consecutive increments in its first 5,001 entries with those in
   the last 5,001 burn-in entries. Fixed parameters have no points.

All pages are also embedded below. In VS Code, open Markdown preview
with Ctrl+Shift+V to see them inline.

## What we observed

- Both workflows reached their final targets and their stage manifests
  passed: 3/3 burn-ins and 45/45 continuations in the delta CP runner,
  and 3/3 burn-ins and 15/15 continuations in the three-parameter runner.
  All six burn-ins and all 60 continuations are included in these plots.
- In the delta CP frozen case, the median continuation/burn-in ratio of
  nonzero increment RMS over 15 chains is 0.989 for sin2th_12, 0.991 for
  sin2th_13, and 1.002 for delm2_12. The corresponding ranges are
  0.934-1.037, 0.889-1.012 and 0.970-1.058. These observations do not
  show the approximately 100-fold reduction seen in the earlier run.
- In the no-Robbins-Monro adaptive continuations, the corresponding
  medians are 1.011, 0.966 and 1.010. For delta CP itself, median
  ratios by window are 0.869, 1.149 and 0.464. The frozen delta CP
  medians for the same windows are 0.856, 1.138 and 0.517.
- In the three-parameter frozen case, median ratios across the 15
  chains are 1.009 for delta CP, 0.981 for sin2th_12, and 1.007 for
  delm2_12.
- For the exploratory Robbins-Monro case, delta CP median ratios by
  window are 0.240, 0.321 and 1.175, with individual chains varying
  substantially in the +pi/2 window. These describe what happened;
  they do not establish the cause or validate Robbins-Monro resumption.

The ratios use **nonzero, acceptance-conditioned changes in recorded
samples**, not directly measured proposed steps. Each burn-in tail is
shared by the five continuations, and is still adapting; comparisons
of these correlated, short segments are not estimates of convergence
or proof of proposal-matrix equality. Different acceptance histories
and changing covariance can affect the ratios. Direct snapshots of
the initial proposal were removed, so the intended element-by-element
loaded-versus-saved matrix check remains outstanding. The existing
`compare.py` expects those snapshots and is not usable for this run.

Although all workflow manifests passed, every worker stderr file
(48/48 in the delta CP runner and 18/18 in the three-parameter runner)
contains ROOT `unknown branch -> iep` messages, along with shell/setup
messages. Their impact has not been investigated; workflow completion
does not establish that these messages are harmless.

### Closer look at the first three tests (2026-11-20)

For each window and scenario, compare the nonzero increment RMS from
the first 1,000 continuation increments with the last 1,000 burn-in
increments. Across all 15 frozen continuations, the median ratios are
1.058 for sin2th_12, 0.965 for sin2th_13 and 1.005 for delm2_12. This
is strong empirical evidence that the earlier approximately 100-fold
suppression is absent in this test, not a direct check of every matrix
element.

For delta CP, median first-1,000/last-1,000 ratios by window are:

| Continuation | -pi/2 | 0 | +pi/2 |
|---|---:|---:|---:|
| Frozen | 1.078 | 1.043 | 0.985 |
| Adaptive, no Robbins-Monro | 1.078 | 1.094 | 0.971 |
| Adaptive, with Robbins-Monro | 0.246 | 0.268 | 1.417 |

These are not proposal widths and the burn-in is still adapting. The
earlier first-5,000/last-5,000 ratios use a longer burn-in reference and
therefore need not match this more local comparison.

For no-Robbins-Monro continuations, the first available saved matrix
at step 20101 has a delta CP matrix sigma between 0.995 and 1.002 times
the burn-in final saved sigma across all 15 chains; it also records the
same adaptive scale and a sample count of 10103, up from 10000. This
supports continued adaptation, but it is a snapshot *after* 103
continuation updates, not the proposal at initialisation. The
Robbins-Monro case instead records first-available delta CP matrix
sigma ratios of about 0.20-0.21 in the first two windows and
0.77-0.82 in the third. Its restored scale is not implemented, so this
is an exploratory outcome rather than evidence of a correct restart.

The +pi/2 burn-in itself has a saved final delta CP matrix sigma of
2.68e-6 rad. In one frozen continuation, the last 5,000 entries span
only 0.000111 rad in delta CP. Thus preserving its move size through
the handoff does not mean the underlying burn-in has mixed well.

[Closer-review table](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/first_results/first_three_review.csv)
and [analysis script](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/first_results/review_first_three.py)
record the detailed calculations. The first-100-increment ratios in
that table are particularly noisy.

## Plot previews

### Delta CP: frozen continuations

![Frozen continuations, window centred at -pi/2](support/previews/dcp_frozen-1.png)

![Frozen continuations, window centred at 0](support/previews/dcp_frozen-2.png)

![Frozen continuations, window centred at +pi/2](support/previews/dcp_frozen-3.png)

### Delta CP: adaptive continuations, no Robbins-Monro

![Adaptive continuations, window centred at -pi/2](support/previews/dcp_adaptive-1.png)

![Adaptive continuations, window centred at 0](support/previews/dcp_adaptive-2.png)

![Adaptive continuations, window centred at +pi/2](support/previews/dcp_adaptive-3.png)

### Delta CP: adaptive continuations with Robbins-Monro (exploratory)

![Robbins-Monro continuations, window centred at -pi/2](support/previews/dcp_robbins_monro_EXPLORATORY-1.png)

![Robbins-Monro continuations, window centred at 0](support/previews/dcp_robbins_monro_EXPLORATORY-2.png)

![Robbins-Monro continuations, window centred at +pi/2](support/previews/dcp_robbins_monro_EXPLORATORY-3.png)

### Three adapted parameters: frozen continuations

![Three-parameter frozen continuations, window centred at -pi/2](support/previews/three_params_frozen-1.png)

![Three-parameter frozen continuations, window centred at 0](support/previews/three_params_frozen-2.png)

![Three-parameter frozen continuations, window centred at +pi/2](support/previews/three_params_frozen-3.png)

### Observed increment RMS ratios

![Nonzero increment RMS ratios by chain and window](support/previews/increment_rms_ratios-1.png)

## Sources and reproducibility

This collection is a snapshot, not an automatic refresh. The following
absolute links require access to the original workspace or shared storage.
No chains were copied here. The embedded PNGs are rendered from the
collected PDF pages using `pdftoppm -png -scale-to 2400`.

- [Delta CP chain and saved-matrix outputs](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/handoff_dcp)
  and [three-parameter chain and saved-matrix outputs](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/handoff_three_params).
- [Delta CP workflow summary](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager/runners/handoff_dcp/workflow_stage_summary.txt),
  [stage manifests](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager/runners/handoff_dcp/status),
  [configurations](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager/runners/handoff_dcp/temp_configs),
  [worker output](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager/runners/handoff_dcp/screen_output),
  [worker stderr](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager/runners/handoff_dcp/errors)
  and [scheduler logs](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager/runners/handoff_dcp/logs).
- [Three-parameter workflow summary](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager/runners/handoff_three_params/workflow_stage_summary.txt),
  [stage manifests](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager/runners/handoff_three_params/status),
  [configurations](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager/runners/handoff_three_params/temp_configs),
  [worker output](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager/runners/handoff_three_params/screen_output),
  [worker stderr](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager/runners/handoff_three_params/errors)
  and [scheduler logs](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/MaCh3-batch-manager/runners/handoff_three_params/logs).
- [Increment table](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/first_results/increment_summary.csv),
  [method and exact inputs](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/first_results/method.json),
  [trace analysis script](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/first_results/plot_handoff.py),
  [ratio plot script](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/first_results/plot_increment_ratios.py)
  and [shared trace reader](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/plot_burnin_parallel_traces.py).
- [Original plot directory](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff/first_results);
  [copy hashes and original paths](support/plot_sources.csv);
  [plotting logs](log/).

The plot scripts use the `mach3_core` conda environment with `setupATLAS`
and `startroota9`. To reproduce, copy both scripts to a fresh directory
and run `plot_handoff.py` followed by `plot_increment_ratios.py` there.
They write beside the scripts and refuse to overwrite existing plots.
Copy hashes verify file identity, not scientific correctness.
