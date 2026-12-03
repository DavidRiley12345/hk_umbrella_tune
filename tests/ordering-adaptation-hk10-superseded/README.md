> Historical copy from [README.md](/data/neutrino02/driley/hk_umbrella_window_allocation/ordering_specific_adaptation_hk10yr_dcp_scan_30w_40k_4x200k_20261127/README.md); original retained. Commands and relative paths may refer to the original location.

# Historical HK10 campaign: not the requested delta-CP adaptation test

Status recorded 2026-12-01. Preserve these files as investigation history;
do not use this campaign as evidence for the corrected feature test.

- Intended layout: three truths, 30 windows, 40k burn-ins and four 200k
  continuations/window.
- The zero-truth burn-in configs skipped all six oscillation parameters
  during adaptation. They adapted the unskipped combined-covariance subset,
  not delta-CP as requested.
- The requested pilot-derived larger individual oscillation StepScales were
  not applied. The pilot's global RM multiplier and derived individual
  StepScales are different quantities.
- All continuations disabled adaptation. The zero-truth local manifest
  records 30/30 passing burn-ins but only 118/120 passing continuations;
  failed tasks are 84 (window 21, job 0) and 98 (window 24, job 2).
- Negative/positive runner directories have no stage manifests. Their
  presence alone does not establish a submitted or completed fit.
- The exact cause of the extremely low continuation acceptance was not
  isolated; do not attribute it solely to frozen adaptation.

Existing zero-truth trace, acceptance, scale and R-hat diagnostics remain
historical diagnostics of this configuration, not the replacement campaign.

The [corrected Nov 29 campaign](../ordering-adaptation-hk10-three-truths/README.md)
has all 90 500k chains and three final-300k solves validated complete.
See the [workspace handoff](../../notes/handoff_2026-12-01.md)
for branch/change inventories and outstanding scientific checks.
