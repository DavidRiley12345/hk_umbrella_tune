#!/usr/bin/env python3
"""Summarize accProb for proposals that visibly update each ordering's RM scale."""

import csv
import json
from pathlib import Path

import numpy as np
import ROOT
import yaml


RUNNER = Path(
    "/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/"
    "MaCh3-batch-manager/runners/"
    "ordering_specific_adapt_hk10yr_dcp_zero_30w_40k_4x200k_20261127"
)
SOURCE = Path(
    "/data/neutrino02/driley/hk_umbrella_window_allocation/"
    "ordering_specific_adaptation_hk10yr_dcp_scan_30w_40k_4x200k_20261127/"
    "runs/dcp_zero/output"
)
OUTPUT = Path(__file__).resolve().parent
WINDOWS = 30
ENTRIES = 40_000
ORDERINGS = ((1, "NO"), (-1, "IO"))

ROOT.gROOT.SetBatch(True)


def main():
    settings = yaml.safe_load(
        (RUNNER / "temp_configs/tempConfig_burnin_0.yaml").read_text()
    )["AdaptionOptions"]["Settings"]
    start_throw = int(settings["StartThrow"])
    end_update = int(settings["EndUpdate"])

    scale_summary_path = OUTPUT / "results/scale_update_counts_by_window.csv"
    with scale_summary_path.open(newline="") as stream:
        scale_summary = {
            (int(row["window"]), row["ordering"]): row
            for row in csv.DictReader(stream)
        }
    if len(scale_summary) != WINDOWS * len(ORDERINGS):
        raise RuntimeError(f"Unexpected scale-update summary rows: {scale_summary_path}")

    rows = []
    for window in range(WINDOWS):
        chain_path = SOURCE / f"burnin_window_{window}.root"
        root_file = ROOT.TFile.Open(str(chain_path), "READ")
        if (
            not root_file
            or root_file.IsZombie()
            or root_file.TestBit(ROOT.TFile.kRecovered)
        ):
            raise RuntimeError(f"Invalid or recovered burn-in chain: {chain_path}")
        tree = root_file.Get("posteriors")
        if (
            not tree
            or tree.GetEntries() != ENTRIES
            or any(
                not tree.GetBranch(name)
                for name in (
                    "step",
                    "accProb",
                    "delm2_23",
                    "GlobalStepScale_xsec_cov",
                )
            )
        ):
            root_file.Close()
            raise RuntimeError(f"Missing branch or unexpected chain length: {chain_path}")
        root_file.Close()

        arrays = ROOT.RDataFrame("posteriors", str(chain_path)).AsNumpy(
            ["step", "accProb", "delm2_23", "GlobalStepScale_xsec_cov"]
        )
        steps = np.asarray(arrays["step"], dtype=np.int64)
        probabilities = np.asarray(arrays["accProb"], dtype=np.float64)[1:]
        posterior_order = np.sign(
            np.asarray(arrays["delm2_23"], dtype=np.float64)
        ).astype(np.int8)
        source_order = posterior_order[:-1]
        destination_order = posterior_order[1:]
        proposal_steps = steps[1:]
        scales = np.asarray(
            arrays["GlobalStepScale_xsec_cov"], dtype=np.float64
        )[1:]
        if (
            len(steps) != ENTRIES
            or np.any(np.diff(steps) != 1)
            or not np.all(np.isfinite(probabilities))
            or np.any(probabilities < 0)
            or np.any(probabilities > 1)
            or not np.all(np.isfinite(scales))
            or np.any(scales <= 0)
            or np.any(posterior_order == 0)
        ):
            raise RuntimeError(f"Invalid step, accProb, ordering, or scale: {chain_path}")

        matrix_path = SOURCE / f"burnin_matrix_{window}.root"
        matrix_file = ROOT.TFile.Open(str(matrix_path), "READ")
        if (
            not matrix_file
            or matrix_file.IsZombie()
            or matrix_file.TestBit(ROOT.TFile.kRecovered)
        ):
            raise RuntimeError(f"Invalid or recovered adaptive matrix: {matrix_path}")
        final_scale_object = matrix_file.Get("xsec_cov_posfit_matrix_adaptive_scale")
        if not final_scale_object:
            matrix_file.Close()
            raise RuntimeError(f"Missing final scale: {matrix_path}")
        final_scale = float(final_scale_object.GetVal())
        matrix_file.Close()

        for sign, name in ORDERINGS:
            indices = np.flatnonzero(source_order == sign)
            update_indices = []
            update_deltas = []
            for before, after in zip(indices[:-1], indices[1:]):
                if not (start_throw < proposal_steps[before] < end_update):
                    continue
                difference = float(scales[after] - scales[before])
                if difference != 0:
                    update_indices.append(int(before))
                    update_deltas.append(difference)

            if len(indices) and indices[-1] == len(proposal_steps) - 1:
                last = int(indices[-1])
                if start_throw < proposal_steps[last] < end_update:
                    if source_order[last] == destination_order[last]:
                        difference = float(final_scale - scales[last])
                        if difference != 0:
                            update_indices.append(last)
                            update_deltas.append(difference)
                    elif not np.isclose(
                        final_scale, scales[last], rtol=0.0, atol=0.0
                    ):
                        raise RuntimeError(
                            f"Final scale differs after an ordering crossing in window {window}"
                        )

            expected = int(
                scale_summary[(window, name)]["observed_rm_scale_updates"]
            )
            if len(update_indices) != expected:
                raise RuntimeError(
                    f"Scale update count mismatch for window {window}, {name}: "
                    f"{len(update_indices)} != {expected}"
                )
            update_probs = probabilities[update_indices]
            row = scale_summary[(window, name)]
            rows.append(
                {
                    "window": window,
                    "center_degrees": row["center_degrees"],
                    "ordering": name,
                    "rm_scale_update_events": expected,
                    "accProb_sum_on_scale_updates": (
                        float(update_probs.sum()) if expected else ""
                    ),
                    "mean_accProb_on_scale_updates": (
                        float(update_probs.mean()) if expected else ""
                    ),
                    "scale_up_updates": int(row["observed_scale_up_updates"]),
                    "scale_down_updates": int(row["observed_scale_down_updates"]),
                    "accepted_scale_updates": int(row["scale_update_acceptances"]),
                    "accepted_fraction_on_scale_updates": (
                        float(row["rm_update_acceptance_fraction"])
                        if expected
                        else ""
                    ),
                    "active_source_order_proposals": int(
                        row["active_rm_source_proposals"]
                    ),
                    "active_source_proposals_without_observed_update": int(
                        row["active_proposals_without_observed_scale_update"]
                    ),
                }
            )

    path = OUTPUT / "results/accprob_on_rm_scale_updates_by_window.csv"
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(path)


if __name__ == "__main__":
    main()
