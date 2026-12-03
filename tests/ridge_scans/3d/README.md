> Historical copy from [README.md](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/.legacy/mass_ordering_ridge_scan_3d/README.md); original archived. Commands and relative paths may refer to the former location.

> Existing maps, configs and viewers were copied to [data storage](/data/neutrino02/driley/hk_umbrella_window_allocation/ridge_scans/3d/scan_data/); [logs](/data/neutrino02/driley/hk_umbrella_window_allocation/ridge_scans/3d/log/) are also copied there. See the [ridge-scan index](../README.md) for a pre-existing 3D product-generation failure.

# HK mass-ordering likelihood cubes

This is a separate application from `mass_ordering_ridge_scan/`; it does not
change or replace the existing 2D scanner. It uses the same MaCh3 `LLHMap`
executable and fixed-nuisance, no-umbrella setup, adding `sin2th_23` as a
third scan dimension.

The default pilot is a 5x5x5 grid for each ordering, with
`delta_cp=[-pi, pi]`, the existing NO/IO `delm2_23` ranges, and
`sin2th_23=[0.45, 0.65]`. The default Asimov truth is read from the existing
HK config (`delta_cp=-1.601 rad`); `--asimov-delta-cp` can override only that
truth value. For an override, the app writes a private copy of the active
covariance into the run directory and updates its `Generated` and
`PreFitValue` for `delta_cp`, so the fixed-covariance Asimov data use the
requested truth. The source MaCh3 covariance is not modified. All nuisance
parameters remain fixed and the multicanonical umbrella is disabled.

After both maps finish, the app creates a standalone `viewer.html` in the
scan directory. It shows NO and IO likelihood cubes side by side in cabinet
projection. Move the slider from left to right to clip away shallower
`sin2th_23` layers and inspect a deeper cross-section. The current slice
overlays the profiled ridge, plus the standard and doubled functional-flip
predictions in IO. It also shows NO-ridge predictions using a sign flip alone,
a sign flip minus `delm2_12`, and a sign flip minus `sin2th_12 * delm2_12`.
Use the checkboxes below the cubes to show or hide individual lines. The colour
selector switches between per-ordering and combined-NO/IO likelihood minima.

## Run

From the workspace root, in the configured PPE MaCh3 environment:

```bash
conda activate mach3_core
setupATLAS && startroota9 && lsetup cmake
source mach3-core/build/bin/setup.MaCh3.sh
source mach3-hk/build/bin/setup.MaCh3T2K.sh
python3 mass_ordering_ridge_scan_3d/ridge_scan_3d.py \
  --run-id pilot_5x5x5
```

`--points 5` is the default fallback for all three axes. For an anisotropic
grid, set the counts independently, for example:

```bash
python3 mass_ordering_ridge_scan_3d/ridge_scan_3d.py \
  --points-dcp 101 --points-dm23 101 --points-sin2th23 30 \
  --sin2th23-range 0.45 0.65 --run-id pilot_101x101x30
```

Use `--dry-run` to prepare the NO/IO configs without running `LLHMap`. After a
scan, open its `viewer.html` in a browser.
`--plot-only mass_ordering_ridge_scan_3d/scan_data/<run-id>` regenerates the
CSV products and viewer from existing ROOT maps.
