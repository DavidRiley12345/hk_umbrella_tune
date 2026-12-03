# One-off scripts

- [plot_delta_cp_adaptation_10k_pilot.py](plot_delta_cp_adaptation_10k_pilot.py):
  original 10k pilot plotter; its input chains are in
  [the 10k pilot data](/data/neutrino02/driley/hk_umbrella_window_allocation/mpihalf_stat_dcp_adapt_10k/).
- [compare_adaptive_matrix_snapshots.py](compare_adaptive_matrix_snapshots.py):
  historical matrix comparison; it expects snapshots that were removed, so it
  is **not usable as-is** for the documented handoff run.

These are unchanged copies. One-off submission and processing scripts tied
to a particular experiment are kept with that test, so their inputs and
results are discoverable together. The
[origin manifest](../../tests/copied-file-origins.csv) records original locations.
Check paths and dependencies before running anything.
