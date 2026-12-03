#!/usr/bin/env python3
"""Summarize burn-in acceptance probabilities and scale updates by window."""

import csv
import json
import re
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
STATUS = RUNNER / "status/burnin_stage_status.json"
SCREEN_OUTPUT = RUNNER / "screen_output"
OUTPUT = Path(__file__).resolve().parent
WINDOWS = 30
ENTRIES = 40_000
ORDERINGS = ((1, "NO"), (-1, "IO"))
OSCILLATION_PARAMETERS = (
    "sin2th_12",
    "sin2th_23",
    "sin2th_13",
    "delm2_12",
    "delm2_23",
    "delta_cp",
)

ROOT.gROOT.SetBatch(True)


def summary(values):
    values = np.asarray(values, dtype=np.float64)
    if not len(values):
        return {"n": 0, "sum_accProb": "", "mean_accProb": ""}
    return {
        "n": int(len(values)),
        "sum_accProb": float(values.sum()),
        "mean_accProb": float(values.mean()),
    }


def write_csv(path, rows):
    if not rows:
        raise RuntimeError(f"Refusing to write an empty table: {path}")
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    status = json.loads(STATUS.read_text())
    expected = set(range(WINDOWS))
    completed = set(int(task) for task in status.get("completed_task_ids", []))
    failed = {int(item["task_id"]) for item in status.get("failed_tasks", [])}
    if (
        status.get("stage") != "burnin"
        or status.get("passed") is not True
        or set(status.get("expected_task_ids", [])) != expected
        or completed - failed != expected
    ):
        raise RuntimeError(f"Burn-in manifest does not confirm all 30 chains: {STATUS}")

    center_file = RUNNER / "umbrella_centers.txt"
    centers = {}
    for line in center_file.read_text().splitlines():
        window, center, *_ = line.split()
        centers[int(window)] = float(center)
    if set(centers) != expected:
        raise RuntimeError(f"Expected 30 umbrella centres in {center_file}")

    config_path = RUNNER / "temp_configs/tempConfig_burnin_0.yaml"
    config = yaml.safe_load(config_path.read_text())
    settings = config["AdaptionOptions"]["Settings"]
    if settings.get("OrderingParameter") != "delm2_23":
        raise RuntimeError(f"Unexpected ordering parameter in {config_path}")
    if not settings.get("UseRobbinsMonro"):
        raise RuntimeError(f"Robbins-Monro is disabled in {config_path}")
    start_throw = int(settings["StartThrow"])
    end_update = int(settings["EndUpdate"])

    probability_rows = []
    scale_rows = []
    accepted_re = re.compile(r"(\d+) steps were accepted\.")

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
        branches = {branch.GetName() for branch in tree.GetListOfBranches()} if tree else set()
        state_branches = sorted(
            name for name in branches if re.fullmatch(r"param_[0-9]+", name)
        )
        state_branches.extend(
            name for name in OSCILLATION_PARAMETERS if name in branches
        )
        required = (
            "step",
            "accProb",
            "delm2_23",
            "GlobalStepScale_xsec_cov",
        )
        if (
            not tree
            or tree.GetEntries() != ENTRIES
            or any(name not in branches for name in required)
            or not state_branches
        ):
            root_file.Close()
            raise RuntimeError(f"Missing branch or unexpected chain length: {chain_path}")
        root_file.Close()

        arrays = ROOT.RDataFrame("posteriors", str(chain_path)).AsNumpy(
            list(required) + state_branches
        )
        steps = np.asarray(arrays["step"], dtype=np.int64)
        probabilities = np.asarray(arrays["accProb"], dtype=np.float64)
        ordering_values = np.asarray(arrays["delm2_23"], dtype=np.float64)
        scales = np.asarray(arrays["GlobalStepScale_xsec_cov"], dtype=np.float64)
        states = np.column_stack(
            [np.asarray(arrays[name], dtype=np.float64) for name in state_branches]
        )
        if (
            len(steps) != ENTRIES
            or steps[0] != 0
            or np.any(np.diff(steps) != 1)
            or not np.all(np.isfinite(probabilities))
            or np.any(probabilities < 0)
            or np.any(probabilities > 1)
            or not np.all(np.isfinite(ordering_values))
            or np.any(ordering_values == 0)
            or not np.all(np.isfinite(scales))
            or np.any(scales <= 0)
            or not np.all(np.isfinite(states))
        ):
            raise RuntimeError(f"Invalid step, accProb, order, scale, or state values: {chain_path}")

        log_path = SCREEN_OUTPUT / f"output_burnin_{window}.txt"
        accepted_matches = accepted_re.findall(log_path.read_text())
        if not accepted_matches:
            raise RuntimeError(f"Missing final accepted-step count in {log_path}")
        accepted_total = int(accepted_matches[-1])
        accepted = np.zeros(ENTRIES, dtype=bool)
        accepted[1:] = np.any(states[1:] != states[:-1], axis=1)
        first_accept = accepted_total - int(accepted[1:].sum())
        if first_accept not in (0, 1):
            raise RuntimeError(
                f"Saved state changes do not reconcile with accepted count "
                f"{accepted_total} in {log_path}"
            )
        accepted[0] = bool(first_accept)
        if int(accepted.sum()) != accepted_total:
            raise RuntimeError(f"Accepted-step count mismatch in {log_path}")

        posterior_order = np.sign(ordering_values).astype(np.int8)
        source_order = posterior_order[:-1]
        destination_order = posterior_order[1:]
        proposal_steps = steps[1:]
        proposal_probabilities = probabilities[1:]
        proposal_accepted = accepted[1:]
        proposal_scales = scales[1:]

        row = {
            "window": window,
            "center_degrees": centers[window],
            "total_proposals": int(len(proposal_steps)),
            "total_accProb_sum_expected_acceptances": float(
                proposal_probabilities.sum()
            ),
            "total_accProb_mean": float(proposal_probabilities.mean()),
            "total_accepted_steps": int(proposal_accepted.sum()),
            "total_acceptance_fraction": float(proposal_accepted.mean()),
        }

        for sign, name in ORDERINGS:
            mask = source_order == sign
            probs = summary(proposal_probabilities[mask])
            accepts = int(proposal_accepted[mask].sum())
            row.update(
                {
                    f"{name}_source_proposals": probs["n"],
                    f"{name}_source_accProb_sum": probs["sum_accProb"],
                    f"{name}_source_accProb_mean": probs["mean_accProb"],
                    f"{name}_source_accepted": accepts,
                    f"{name}_source_acceptance_fraction": (
                        accepts / probs["n"] if probs["n"] else ""
                    ),
                }
            )

        for source_sign, source_name in ORDERINGS:
            for destination_sign, destination_name in ORDERINGS:
                mask = (
                    (source_order == source_sign)
                    & (destination_order == destination_sign)
                )
                probs = summary(proposal_probabilities[mask])
                accepts = int(proposal_accepted[mask].sum())
                label = f"{source_name}_to_{destination_name}"
                row.update(
                    {
                        f"observed_{label}_proposals": probs["n"],
                        f"observed_{label}_accProb_sum": probs["sum_accProb"],
                        f"observed_{label}_accProb_mean": probs["mean_accProb"],
                        f"observed_{label}_accepted": accepts,
                    }
                )
                if source_sign != destination_sign and accepts != probs["n"]:
                    raise RuntimeError(
                        f"An observed ordering crossing was not accepted in window {window}"
                    )

        probability_rows.append(row)

        final_matrix_path = SOURCE / f"burnin_matrix_{window}.root"
        matrix_file = ROOT.TFile.Open(str(final_matrix_path), "READ")
        if (
            not matrix_file
            or matrix_file.IsZombie()
            or matrix_file.TestBit(ROOT.TFile.kRecovered)
        ):
            raise RuntimeError(f"Invalid or recovered adaptive matrix: {final_matrix_path}")
        final_scale_object = matrix_file.Get("xsec_cov_posfit_matrix_adaptive_scale")
        if not final_scale_object:
            matrix_file.Close()
            raise RuntimeError(f"Missing final adaptive scale in {final_matrix_path}")
        final_active_scale = float(final_scale_object.GetVal())
        matrix_file.Close()
        if not np.isfinite(final_active_scale) or final_active_scale <= 0:
            raise RuntimeError(f"Invalid final adaptive scale in {final_matrix_path}")

        for sign, name in ORDERINGS:
            indices = np.flatnonzero(source_order == sign)
            active_count = int(
                np.count_nonzero(
                    (proposal_steps[indices] > start_throw)
                    & (proposal_steps[indices] < end_update)
                )
            )
            updates = 0
            no_updates = 0
            scale_up = 0
            scale_down = 0
            update_accepts = 0

            for before, after in zip(indices[:-1], indices[1:]):
                step = int(proposal_steps[before])
                if not (start_throw < step < end_update):
                    continue
                difference = float(proposal_scales[after] - proposal_scales[before])
                if difference == 0:
                    no_updates += 1
                    continue
                updates += 1
                scale_up += int(difference > 0)
                scale_down += int(difference < 0)
                update_accepts += int(proposal_accepted[before])
                if bool(difference > 0) != bool(proposal_accepted[before]):
                    raise RuntimeError(
                        f"Scale update direction disagrees with acceptance in "
                        f"window {window}, ordering {name}, step {step}"
                    )

            last_index = int(indices[-1]) if len(indices) else None
            terminal_status = "no_source_proposals"
            if (
                last_index is not None
                and start_throw < proposal_steps[last_index] < end_update
            ):
                if int(source_order[last_index]) != int(destination_order[last_index]):
                    if not proposal_accepted[last_index]:
                        raise RuntimeError(
                            f"Ordering changed without an accepted proposal in window {window}"
                        )
                    no_updates += 1
                    terminal_status = "accepted_ordering_crossing_no_source_update"
                elif last_index == len(proposal_steps) - 1:
                    difference = final_active_scale - float(proposal_scales[last_index])
                    if difference == 0:
                        no_updates += 1
                        terminal_status = "final_matrix_confirms_no_scale_change"
                    else:
                        updates += 1
                        scale_up += int(difference > 0)
                        scale_down += int(difference < 0)
                        update_accepts += int(proposal_accepted[last_index])
                        terminal_status = "final_matrix_confirms_terminal_scale_update"
                        if bool(difference > 0) != bool(proposal_accepted[last_index]):
                            raise RuntimeError(
                                f"Final scale update direction disagrees with acceptance "
                                f"in window {window}, ordering {name}"
                            )
                else:
                    terminal_status = "terminal_source_step_not_observable"

            if updates + no_updates > active_count:
                raise RuntimeError(
                    f"Scale event count exceeds active proposals in window {window}, {name}"
                )
            no_observed_update = active_count - updates
            source_mask = source_order == sign
            scale_rows.append(
                {
                    "window": window,
                    "center_degrees": centers[window],
                    "ordering": name,
                    "source_order_proposals": int(source_mask.sum()),
                    "active_rm_source_proposals": active_count,
                    "accepted_active_source_proposals": int(
                        proposal_accepted[source_mask & (proposal_steps > start_throw)
                                          & (proposal_steps < end_update)].sum()
                    ),
                    "observed_rm_scale_updates": updates,
                    "observed_scale_up_updates": scale_up,
                    "observed_scale_down_updates": scale_down,
                    "active_proposals_without_observed_scale_update": no_observed_update,
                    "scale_update_acceptances": update_accepts,
                    "rm_update_acceptance_fraction": (
                        update_accepts / updates if updates else ""
                    ),
                    "terminal_ordering_sample_handling": terminal_status,
                }
            )

        print(f"Window {window:02d}: acceptance and scale-change summaries validated", flush=True)

    results = OUTPUT / "results"
    results.mkdir(parents=True, exist_ok=True)
    write_csv(results / "accprob_by_window_and_ordering.csv", probability_rows)
    write_csv(results / "scale_update_counts_by_window.csv", scale_rows)
    metadata = {
        "fit": "dcp_zero",
        "stage": "burnin",
        "windows": WINDOWS,
        "entries_per_chain": ENTRIES,
        "accProb_alignment": (
            "The first accProb entry is excluded. Each remaining accProb is grouped "
            "by the sign of delm2_23 in the preceding saved state."
        ),
        "accProb_sum_interpretation": (
            "The sum of per-proposal MH acceptance probabilities is the expected "
            "number of accepted proposals; the mean is the average per-proposal "
            "acceptance probability."
        ),
        "observed_transition_limitation": (
            "NO->NO and IO->IO rows classify adjacent saved state signs. Rejected "
            "cross-order proposals leave the saved sign unchanged, and proposal "
            "target values / flip-trigger flags were not saved, so these rows are "
            "not exact candidate-order proposal classes. Source-order summaries "
            "include all proposals initiated in that ordering."
        ),
        "accepted_step_method": (
            "Infer accepted steps from changes in saved parameter states; reconcile "
            "the per-step count against the final 'steps were accepted' line in "
            "each burn-in screen log."
        ),
        "scale_update_method": (
            "Follow the prior pilot method: attribute recorded GlobalStepScale_xsec_cov "
            "changes to their source-order sector, compare successive observations "
            "of each sector, and validate the scale-change direction against the "
            "inferred accepted/rejected step. The terminal sector step uses the final "
            "adaptive-matrix scale when the chain ends in that ordering."
        ),
        "adaptation_window": {
            "start_throw_exclusive": start_throw,
            "end_update_exclusive": end_update,
        },
        "scale_no_update_limitation": (
            "The no-observed-update count is active source-order proposals minus "
            "observed scale updates; the saved chain does not identify rejected "
            "cross-order candidates or the flip-trigger flag, so it cannot isolate "
            "all local proposals that were intentionally excluded from adaptation."
        ),
    }
    with (results / "accprob_by_window_method.json").open("x") as stream:
        json.dump(metadata, stream, indent=2)
        stream.write("\n")

    print(f"Acceptance table: {results / 'accprob_by_window_and_ordering.csv'}")
    print(f"Scale-update table: {results / 'scale_update_counts_by_window.csv'}")


if __name__ == "__main__":
    main()
