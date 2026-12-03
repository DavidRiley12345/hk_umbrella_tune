> Historical copy from [README.md](/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/.legacy/mass_ordering_ridge_scan/README.md); original archived. Commands and relative paths may refer to the former location.

> The existing input maps and configs were copied to [data storage](/data/neutrino02/driley/hk_umbrella_window_allocation/ridge_scans/2d/scan_data/); [logs](/data/neutrino02/driley/hk_umbrella_window_allocation/ridge_scans/2d/log/) are also copied there. The organized scanner now uses this data directory for new runs.

# HK mass-ordering likelihood ridge scan

This standalone application makes an oscillation-only, two-dimensional
likelihood map for the HK 10-year OA2023 sample. It uses the existing
`mach3-hk/build/bin/LLHMap` executable without modifying MaCh3.

Both ordering maps use the same normal-ordering Asimov pseudo-data from the
base HK config. Its oscillation truth is read from that config
(`sin2th_12=0.307`, `sin2th_23=0.528`, `sin2th_13=0.0218`,
`delm2_12=7.53e-5 eV^2`, `delm2_23=+2.509e-3 eV^2`, and
`delta_cp=-1.601 rad`). Only `delta_cp` and `delm2_23` are scanned; other
oscillation parameters are fixed at their Asimov values. The full standard HK
covariance is retained so MaCh3 can resolve required nominal dials, including
the EB dials. All covariance parameters and SK detector nuisance parameters
are fixed; `LLHMap` directly sets the two scan parameters at each grid point.
No nuisance parameters are varied or profiled.

At each `delta_cp` point, the ridge is the `delm2_23` point with the lowest
`LogL` branch value (the MaCh3 map stores `2LLH`, i.e. `-2 ln L`). The NO ridge is transformed with the current `delm2_23` functional-flip
formula in `OscCov_HK_SPAsimov_v1.yaml`, which reverses the sign of the
effective muon-neutrino mass splitting. The IO panel overlays the profiled IO
ridge and four predictions made from the NO ridge: the current functional
flip, the legacy single-correction flip, sign inversion only, and sign
inversion with only the `delm2_12 * sin2th_12` correction (omitting the
`delta_cp` term). Their coordinates are recorded in `profile_ridges.csv`, and
their formulas in the manifest and `summary.json`. Each run produces two plot versions. The
original plot shows `Delta(-2 ln L)` relative to each ordering's own best grid
point, with a shared logarithmic colour scale. A second plot, suffixed
`_global_minimum`, shows `Delta(-2 ln L)` relative to the single lowest grid
point across both orderings, so the IO map retains its offset from the NO best
fit. Each version uses a logarithmic colour scale with a floor of 0.1 and a
pooled 99th-percentile upper cap. `scan_points.csv` records both per-ordering
and combined-minimum likelihood differences; `summary.json` records both
scales and plot paths. The absolute IO-minus-NO best-fit `2LLH` difference and
the standard functional-flip penalty relative to the IO profile are also
reported in `summary.json` and `profile_ridges.csv`.

The app also plots the MR2T2 conditional acceptance probability for mapping
each NO-ridge point into IO with the current functional correction and the
legacy single-correction variant. It uses the unannealed MR2T2 rule
`min(1, exp(-Delta2NLL / 2))`, since the map stores `2NLL` while MR2T2 uses
`NLL`. The probability is conditional on the flip being proposed; the
MaCh3 flip-group gate proposes a flip 50% of the time. This likelihood-only
diagnostic excludes multicanonical/umbrella bias, which is disabled for these
scans. The acceptance probabilities and interpolated IO likelihoods are
included in `profile_ridges.csv`.

The default scan uses 101 points in each dimension and scans
`delta_cp=[-pi, pi]`, `delm2_23=[+2.35e-3, +2.65e-3] eV^2` for NO and
`[-2.7e-3, -2.4e-3] eV^2` for IO. The point counts can be raised for a
refined map or reduced for a quick smoke test.

## Run

Run from the workspace root in the configured PPE MaCh3 environment:

```bash
conda activate mach3_core
setupATLAS && startroota9 && lsetup cmake
source mach3-core/build/bin/setup.MaCh3.sh
source mach3-hk/build/bin/setup.MaCh3T2K.sh
python3 mass_ordering_ridge_scan/ridge_scan.py
```

Use `--points-dcp 5 --points-dm23 7 --run-id pilot` for a small smoke scan,
or `--dry-run` to write the configurations and show the `LLHMap` commands
without launching either scan. Override only the Asimov truth's `delta_cp`
with `--asimov-delta-cp 0`; other truth parameters remain unchanged. For an
override, the app writes a private copy of the active covariance into the run
directory and updates its `Generated` and `PreFitValue` for `delta_cp`, so the
fixed-covariance Asimov data use the requested truth. The source MaCh3
covariance is not modified. The default generated-tune file path can be
overridden with `--generated-tune-file`.

In an interactive terminal, each ordering shows a moving activity bar and
elapsed time. It is intentionally indeterminate: `LLHMap` does not report
point-by-point progress, so the bar does not claim a percentage complete.

Each run gets a unique directory under `scan_data/` containing both ROOT
maps, the generated configs, a manifest, and CSVs for all scan points and
profile ridges. Runs with an Asimov override also contain the private
covariance copy. MaCh3 logs go in `log/`; the finished PDF and PNG go in
`plots/`. Existing scan directories are never overwritten. To recreate
derived outputs from an existing scan:

```bash
python3 mass_ordering_ridge_scan/ridge_scan.py --plot-only \
  mass_ordering_ridge_scan/scan_data/<run-id>
```
