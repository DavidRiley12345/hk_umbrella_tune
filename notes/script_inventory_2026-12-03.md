> Historical copy from [script_inventory_2026-12-03.md](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/script_inventory_2026-12-03.md); original retained. Commands and relative paths may refer to the original location.

# Script inventory: 2026-12-03

19 files under this workspace, grouped by directory. Snapshot, not a usage or deletion assessment.

Includes Python (`.py`), Bash/shell (`.sh`, `.bash`), C++ (`.cpp`, `.cc`, `.cxx`, ROOT `.C`), shell/Slurm templates and `.sbatch` files, plus other files with a shell or Python shebang. Python modules and tests are included, even when not executable.

Excludes `mach3-core/`, `mach3-hk/`, `MaCh3-batch-manager/`, `.git/`, C++ headers, binaries, Snakemake workflow files, and linked external directories. Symlinks are not followed; the separate `/data` run-data tree is not included.

The earlier workspace map recorded `condor-smoke/`; it was absent when this inventory was made. No files were removed by this inventory.

## Counts

| Area | Files |
|---|---:|
| (workspace root) | 1 |
| mach3-condor-smoke | 4 |
| mass_ordering_ridge_scan | 2 |
| mass_ordering_ridge_scan_3d | 2 |
| mass_ordering_ridge_scan_condor | 2 |
| posterior_precision | 7 |
| tests | 1 |

## Files

### Workspace root

- [plot_burnin_parallel_traces.py](../scripts/core-scripts/plot_burnin_parallel_traces.py)

### mach3-condor-smoke

- [check_chain.C](../tests/condor-integration-smoke/check_chain.C)
- [prepare.py](../tests/condor-integration-smoke/prepare.py)
- [submit.py](../tests/condor-integration-smoke/submit.py)
- [worker.sh](../tests/condor-integration-smoke/worker.sh)

### mass_ordering_ridge_scan

- [ridge_scan.py](../tests/ridge_scans/2d/ridge_scan.py)

### mass_ordering_ridge_scan/tests

- [test_ridge_scan.py](../tests/ridge_scans/2d/tests/test_ridge_scan.py)

### mass_ordering_ridge_scan_3d

- [ridge_scan_3d.py](../tests/ridge_scans/3d/ridge_scan_3d.py)

### mass_ordering_ridge_scan_3d/tests

- [test_ridge_scan_3d.py](../tests/ridge_scans/3d/tests/test_ridge_scan_3d.py)

### mass_ordering_ridge_scan_condor

- [submit_map.py](../tests/ridge_scans/condor/submit_map.py)
- [worker.sh](../tests/ridge_scans/condor/worker.sh)

### posterior_precision

- [analyse.py](../tests/posterior-precision/analyse.py)
- [estimators.py](../tests/posterior-precision/estimators.py)
- [extract.py](../tests/posterior-precision/extract.py)
- [nonlinear_check.py](../tests/posterior-precision/nonlinear_check.py)
- [run.sh](../tests/posterior-precision/run.sh)
- [scan.cpp](../tests/posterior-precision/scan.cpp)
- [test_estimators.py](../tests/posterior-precision/test_estimators.py)

### tests/mpihalf-stat-dcp-adapt-10k

- [plot_pilot.py](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/tests/mpihalf-stat-dcp-adapt-10k/plot_pilot.py)
