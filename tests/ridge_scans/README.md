# Mass-ordering ridge scans

- [2D scan](2d/README.md): scanner, fixed-nuisance maps and
  [plots](2d/plots/). A preserved copy of the exact maps and configs is in
  [scan_data](/data/neutrino02/driley/hk_umbrella_window_allocation/ridge_scans/2d/scan_data/).
- [3D scan](3d/README.md): scanner and viewer template. The original full
  [101x101x30 viewer](/data/neutrino02/driley/hk_umbrella_window_allocation/ridge_scans/3d/scan_data/full_101x101x30_sin2th23045to065_dcpminus1601_20261125T1345/viewer.html)
  and scan data were copied to `/data`; originals remain in the workspace.
- [Condor wrapper](condor/README.md): historical submission scripts. Its
  paths still refer to the original layout; do not run the copy as-is.

The copied 2D/3D scanner paths were updated for this layout; new scan data
and logs would go under `/data/neutrino02/driley/hk_umbrella_window_allocation/ridge_scans/`,
while final 2D plots go under `2d/plots/`. Existing data was copied, not moved.
No scans were run here.

**Known pre-existing issue:** the 3D product-generation test calls
`double_correction_flip_dm23`, which the current 2D scanner does not define.
The same test fails in the original locations. Its historical formula labels
also need careful review. Do not rely on new 3D products until this is
resolved separately. Existing fixed-nuisance results are not profile-likelihood
or marginalized-posterior validation.
