# HK umbrella window allocation

This project investigates umbrella-sampling window allocation, adaptation,
and mass-ordering proposals. Start with the [test index](tests/README.md)
or [notes](notes/README.md).

```text
scripts/
  core-scripts/          Reused plotting helpers
  one-off-scripts/       Standalone, experiment-specific helpers
tests/
  ridge_scans/           Related 2D, 3D and Condor scans
  ...                    Other tests, reports and plots
notes/                   General and historical notes
mach3-core/              Separate Git repository
mach3-hk/                Separate Git repository
MaCh3-batch-manager/     Separate Git repository
```

Find shared scripts in the [scripts index](scripts/README.md). Scripts tied
to a particular test remain with that test.

Final plots and scripts are collected here; original chains, logs and other
run data remain on [shared data storage](/data/neutrino02/driley/hk_umbrella_window_allocation/).
Data links require access to that filesystem. See
[copied-file-origins.csv](tests/copied-file-origins.csv) for the exact
originals and their SHA-256 hashes.

Original ridge-scan folders remain in `.legacy/`; other legacy directories
remain in place while their contents are reviewed. The initial Git commit
`52d5fd3` records the organized project and selected legacy code, notes and
configs. Raw data and logs are not included. The parent `.gitignore`
excludes legacy paths, the three nested repositories, data, logs and caches;
selected legacy files were explicitly tracked in the initial commit.
Review local paths, site-specific settings and content before publication.

Three copied core solver-source snapshots are also ignored: core source is
maintained in `mach3-core`, not published through this parent project.

**Reproducibility:** historical script copies may still depend on their
original locations, exact configs or local software. Their presence here
does not mean they have been tested as standalone programs. The test index
calls out verified entry points and known limitations.
