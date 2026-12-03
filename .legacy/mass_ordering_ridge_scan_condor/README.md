# Glasgow HTCondor ridge-map reruns

## Status: 2026-12-01

Both truth-point directories now contain derived scan summaries and plots:
[zero truth](../mass_ordering_ridge_scan/scan_data/condor_101x101_asimov_dcp0_20261126/summary.json)
and [positive truth](../mass_ordering_ridge_scan/scan_data/condor_101x101_asimov_dcp_plus1601_20261126/summary.json).
These are existing fixed-nuisance maps, not new profile scans or independent
validation of the latest posterior campaign. Their stored formula labels
are historical: inspect `predicted_ridge_formulas` rather than assuming
`functional_flip` denotes today's factor-of-two-corrected YAML.
No new submission or scheduler check was made for this documentation update.
The commands and temporary-storage warning below describe the original
preparation; recheck conditions and obtain launch approval for any new run.

This one-off Snakemake workflow prepares the two existing 101×101 2D ridge
scan variants for Glasgow HTCondor: Asimov δCP = 0 and +1.601 radians. Each
truth point has one NO and one IO `LLHMap` job, for four Condor jobs total.
Fresh scan directories are used; prior local results are not overwritten.

The worker setup and ROOT-output transfer follow the existing Glasgow Condor
workflow pattern. Each worker requests 8 CPUs, 8 GB of memory, and 16 GB of
disk. The worker writes the map to its scratch directory, validates that the
ROOT output is non-empty, and transfers the file to the scan directory.
After both ordering maps for a truth point arrive, the existing 2D app's
`--plot-only` mode produces the CSV summaries and plots locally.

## Dry runs

From the workspace root, first inspect the Snakemake plan:

```bash
conda run --no-capture-output -n mach3_core_batch \
  snakemake --snakefile mass_ordering_ridge_scan_condor/Snakefile \
  --directory mass_ordering_ridge_scan_condor \
  --configfile mass_ordering_ridge_scan_condor/config.yaml \
  --dry-run --cores 4
```

The separate per-map HTCondor validation uses `condor_submit -dry-run`; it
does not submit jobs:

```bash
conda run --no-capture-output -n mach3_core python \
  mass_ordering_ridge_scan_condor/submit_map.py validate \
  condor_101x101_asimov_dcp0_20261126 NO
```

Use the same `validate` command for `IO` and for the
`condor_101x101_asimov_dcp_plus1601_20261126` run before any real submission.
Inspect `mass_ordering_ridge_scan_condor/log/` for the generated submit
descriptions and dry-run ClassAds.

Do not run the Snakemake workflow without `--dry-run` until the user approves
submission. Recheck `hex-gpu:/tmp` before launch; it was full at the last
capacity check. The Condor queue is owned by the scheduler, while local
Snakemake controls submission and post-processing.
