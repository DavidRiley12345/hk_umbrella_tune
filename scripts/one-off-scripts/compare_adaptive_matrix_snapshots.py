#!/usr/bin/env python3
"""Compare saved burn-in matrices and the proposals used in their continuations."""

import csv
from pathlib import Path

import numpy as np
import ROOT


ROOT_DIR = Path(__file__).resolve().parent
BLOCK = "xsec_cov"
CASES = (
    ("handoff_dcp", ("frozen", "adaptive", "robbins_monro")),
    ("handoff_three_params", ("frozen_three_params",)),
)


def matrix(obj):
    n = obj.GetNrows()
    return np.array([[obj(i, j) for j in range(n)] for i in range(n)])


def snapshot(path, stage):
    with ROOT.TFile.Open(str(path)) as f:
        cov = matrix(f.Get(f"{BLOCK}_{stage}_throw_matrix"))
        raw_scales = f.Get(f"{BLOCK}_{stage}_proposal_scales")
        scales = np.array([raw_scales(i) for i in range(raw_scales.GetNrows())])
    return cov, scales


def difference(reference, actual):
    # Normalize by proposal widths so tiny mass-splitting entries are not
    # hidden by large entries. Include all off-diagonal elements.
    widths = np.sqrt(np.diag(reference))
    denom = np.outer(widths, widths)
    if not np.all(np.isfinite(actual)) or not np.all(np.isfinite(denom)):
        raise ValueError("Non-finite proposal covariance")
    residual = actual - reference
    if np.any(residual[denom == 0] != 0):
        return float("inf")
    return np.max(np.abs(residual[denom > 0]) / denom[denom > 0])


def main():
    rows = []
    for folder, cases in CASES:
        directory = ROOT_DIR / folder
        for window, centre in enumerate((-90, 0, 90)):
            with ROOT.TFile.Open(str(directory / f"burnin_matrix_{window}.root")) as f:
                saved = matrix(f.Get(f"{BLOCK}_posfit_matrix"))
            burn_cov, burn_scales = snapshot(directory / f"burnin_window_{window}.root", "final")
            burn_proposal = burn_cov * np.outer(burn_scales, burn_scales)
            for idx, case in enumerate(cases):
                for replica in range(5):
                    path = directory / f"parallel_window_{window}_job_{5 * idx + replica}.root"
                    loaded, scales = snapshot(path, "initial")
                    final, final_scales = snapshot(path, "final")
                    proposal = loaded * np.outer(scales, scales)
                    final_proposal = final * np.outer(final_scales, final_scales)
                    frozen = case.startswith("frozen")
                    raw = difference(saved, loaded) if frozen else None
                    handoff = difference(burn_proposal, proposal)
                    drift = difference(proposal, final_proposal)
                    tolerance = 1e-8
                    passed = handoff <= tolerance and (
                        raw <= tolerance and drift <= tolerance if frozen else drift > tolerance
                    )
                    rows.append((case, centre, replica, raw, handoff, drift, passed))
    destination = ROOT_DIR / "comparison.csv"
    with destination.open("x", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("case", "centre_deg", "replica", "saved_vs_loaded_raw",
                         "burnin_final_vs_parallel_initial_effective",
                         "parallel_initial_vs_final_effective", "passed"))
        writer.writerows(rows)
    failures = sum(not row[-1] for row in rows)
    print(f"{len(rows) - failures}/{len(rows)} passed; see {destination}")
    return bool(failures)


if __name__ == "__main__":
    raise SystemExit(main())
