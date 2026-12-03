# Reorganization record: 2026-12-03

The organized layout began as a copy-first review. The three original
ridge-scan folders were subsequently moved to `.legacy/` with user approval;
most other originals remained at their old locations at that time. Existing
workflows were not submitted. Scripts using the old top-level ridge paths need updating. The
[origin manifest](../tests/copied-file-origins.csv) records original paths
and SHA-256 hashes for 480 individual copied files, together with the
current preserved-source path where it differs. Historical Markdown
copies have an origin note and may have rewritten links. The 2D and 3D scan
scripts also have path changes for the new layout; their hashes in the
manifest are of the originals.

The reusable and standalone one-off script directories were subsequently
moved from `tests/` to the top-level [scripts/](../scripts/). Test-specific
scripts remain with their tests.

Existing workspace data and logs were copied, not deleted, to:

| Original | Data-storage copy |
|---|---|
| `mass_ordering_ridge_scan/scan_data/`, `log/` | [ridge_scans/2d](/data/neutrino02/driley/hk_umbrella_window_allocation/ridge_scans/2d/) |
| `mass_ordering_ridge_scan_3d/scan_data/`, `log/` | [ridge_scans/3d](/data/neutrino02/driley/hk_umbrella_window_allocation/ridge_scans/3d/) |
| `mass_ordering_ridge_scan_condor/log/` | [ridge_scans/condor](/data/neutrino02/driley/hk_umbrella_window_allocation/ridge_scans/condor/) |
| `mach3-condor-smoke/` chains, combined chains, solver ROOT outputs and logs | [condor-integration-smoke](/data/neutrino02/driley/hk_umbrella_window_allocation/condor-integration-smoke/) |
| `posterior_precision/cache/`, `log/` | [posterior-precision](/data/neutrino02/driley/hk_umbrella_window_allocation/posterior-precision/) |
| `tests/2026-11-19-adaptive-matrix-handoff/log/` | [adaptive-matrix-handoff-report](/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive-matrix-handoff-report/) |

These copies were compared to their source files. Data already on `/data`
remains at its original path; plots and scripts from those runs were copied
into the organized tests. Some copied scripts still refer to original
locations. The Condor ridge wrapper in particular is not ready to run from
the copied layout.

Validation at reorganization: 2D ridge scanner 9/9 tests; 3D scanner 4/5,
with the same missing `double_correction_flip_dm23` failure in its original
location; posterior estimators 4/4 using the existing LCG environment.
These are not new physics validation runs. No source repositories were
modified, no parent Git repository was initialized, and nothing was pushed.

The parent repository was subsequently initialized. Initial commit `52d5fd3`
preserves the organized files and selected legacy code, notes and configs.
Seven approved duplicate originals were then removed; their paths in the
origin manifest are historical and their contents remain in that commit.

Prior to publishing, review site-specific paths and the intended visibility
of copied configurations, plots, notes and scripts. Nested repositories and
the copied core solver source snapshots are excluded in the parent ignore
file. Historical `/home` and `/data` references require the original
filesystem and may not resolve for other users.
