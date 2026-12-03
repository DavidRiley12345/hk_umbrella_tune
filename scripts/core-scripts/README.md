# Reused plotting scripts

| Script | Purpose and limitations |
|---|---|
| [plot_oscillation_diagnostics.py](plot_oscillation_diagnostics.py) | Six-row trace, histogram and autocorrelation figure for the three 20k adaptive pilot chains. Defaults to its original runner; pass `--runner` and a fresh `--out`. Its three centres, entry count and config checks are specific to that pilot. |
| [plot_oscillation_diagnostics_stepscale_6_vs_170.py](plot_oscillation_diagnostics_stepscale_6_vs_170.py) | Related fixed-proposal six-chain StepScale comparison. It is a distinct historical version, not a generic replacement for the first script. |
| [plot_burnin_parallel_traces.py](plot_burnin_parallel_traces.py) | Burn-in versus continuation trace comparison; supports selecting parallel jobs. Requires the matching ROOT/Python environment. |

These are copies of the original scripts. See
[copied-file-origins.csv](../../tests/copied-file-origins.csv) for exact sources and
hashes. The `--help` entry point of the first plotter was checked; no plots
were regenerated. Use the original run manifests/configs and a fresh output
directory, preferably on `/data`, rather than overwriting old results.
