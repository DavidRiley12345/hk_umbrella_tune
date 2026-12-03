#!/usr/bin/env python3
"""Summarize burn-in acceptance probabilities by pre-proposal ordering."""

import csv
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
import ROOT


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
OUTPUT = Path(__file__).resolve().parent
WINDOWS = 30
ENTRIES = 40_000
SOURCE_ORDERS = ((1, "NO"), (-1, "IO"))

ROOT.gROOT.SetBatch(True)


def summarize(values):
    values = np.asarray(values, dtype=np.float64)
    if not len(values):
        return {
            "proposals": 0,
            "mean_accProb": "",
            "median_accProb": "",
            "q05_accProb": "",
            "q25_accProb": "",
            "q75_accProb": "",
            "q95_accProb": "",
        }
    quantiles = np.quantile(values, [0.05, 0.25, 0.5, 0.75, 0.95])
    return {
        "proposals": len(values),
        "mean_accProb": float(values.mean()),
        "median_accProb": float(quantiles[2]),
        "q05_accProb": float(quantiles[0]),
        "q25_accProb": float(quantiles[1]),
        "q75_accProb": float(quantiles[3]),
        "q95_accProb": float(quantiles[4]),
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

    pooled_sources = defaultdict(list)
    pooled_flips = defaultdict(list)
    per_chain_source_rows = []
    per_chain_flip_rows = []
    total_proposals = 0
    excluded_first_rows = 0

    for window in range(WINDOWS):
        path = SOURCE / f"burnin_window_{window}.root"
        root_file = ROOT.TFile.Open(str(path), "READ")
        if (
            not root_file
            or root_file.IsZombie()
            or root_file.TestBit(ROOT.TFile.kRecovered)
        ):
            raise RuntimeError(f"Invalid or recovered burn-in chain: {path}")
        tree = root_file.Get("posteriors")
        required = ("step", "accProb", "delm2_23")
        if (
            not tree
            or tree.GetEntries() != ENTRIES
            or any(not tree.GetBranch(name) for name in required)
        ):
            root_file.Close()
            raise RuntimeError(f"Missing branch or unexpected chain length: {path}")
        root_file.Close()

        arrays = ROOT.RDataFrame("posteriors", str(path)).AsNumpy(list(required))
        steps = np.asarray(arrays["step"], dtype=np.int64)
        probabilities = np.asarray(arrays["accProb"], dtype=np.float64)
        ordering = np.asarray(arrays["delm2_23"], dtype=np.float64)
        if (
            len(steps) != ENTRIES
            or np.any(np.diff(steps) != 1)
            or not np.all(np.isfinite(probabilities))
            or np.any(probabilities < 0)
            or np.any(probabilities > 1)
            or not np.all(np.isfinite(ordering))
            or np.any(ordering == 0)
        ):
            raise RuntimeError(f"Invalid steps, accProb, or ordering values in {path}")

        signs = np.sign(ordering).astype(np.int8)
        source_sign = signs[:-1]
        target_sign = signs[1:]
        proposal_probabilities = probabilities[1:]
        total_proposals += len(proposal_probabilities)
        excluded_first_rows += 1

        for sign, name in SOURCE_ORDERS:
            selected = proposal_probabilities[source_sign == sign]
            pooled_sources[name].append(selected)
            per_chain_source_rows.append(
                {
                    "window": window,
                    "center_degrees": centers[window],
                    "source_ordering": name,
                    **summarize(selected),
                }
            )

        for source_sign_value, source_name in SOURCE_ORDERS:
            for target_sign_value, target_name in SOURCE_ORDERS:
                if source_sign_value == target_sign_value:
                    continue
                label = f"{source_name}->{target_name}"
                selected = proposal_probabilities[
                    (source_sign == source_sign_value)
                    & (target_sign == target_sign_value)
                ]
                pooled_flips[label].append(selected)
                per_chain_flip_rows.append(
                    {
                        "window": window,
                        "center_degrees": centers[window],
                        "observed_ordering_flip": label,
                        **summarize(selected),
                    }
                )
        print(
            f"Window {window:02d}: {len(proposal_probabilities):,} source-classified "
            "proposals scanned",
            flush=True,
        )

    pooled_rows = [
        {"source_ordering": name, **summarize(np.concatenate(pooled_sources[name]))}
        for _, name in SOURCE_ORDERS
    ]
    flip_rows = [
        {
            "observed_ordering_flip": label,
            **summarize(np.concatenate(pooled_flips[label])),
        }
        for label in ("NO->IO", "IO->NO")
    ]

    results = OUTPUT / "results"
    results.mkdir(parents=True, exist_ok=True)
    write_csv(results / "accprob_by_source_ordering.csv", pooled_rows)
    write_csv(results / "accprob_by_chain_and_source_ordering.csv", per_chain_source_rows)
    write_csv(results / "observed_ordering_flips.csv", flip_rows)
    write_csv(results / "observed_ordering_flips_by_chain.csv", per_chain_flip_rows)

    metadata = {
        "fit": "dcp_zero",
        "stage": "burnin",
        "windows": WINDOWS,
        "entries_per_chain": ENTRIES,
        "classified_proposals": total_proposals,
        "first_accProb_entry_excluded_per_chain": excluded_first_rows,
        "grouping": "pre-proposal ordering from the previous saved delm2_23 state",
        "alignment": (
            "DoStep records accProb, PostStepProcess fills the posterior row, then "
            "AdaptiveStep runs; therefore row i accProb is grouped by row i-1 ordering."
        ),
        "proposal_target_ordering_saved": False,
        "limitation": (
            "Rejected cross-order proposals cannot be assigned a target ordering "
            "because proposal values were not saved. Observed flips are state-sign "
            "changes in adjacent saved rows and are reported separately."
        ),
        "other_truth_points": (
            "No burn-in outputs or status manifests are currently available for "
            "delta_cp=-1.601 or +1.601."
        ),
    }
    with (results / "accprob_method.json").open("x") as stream:
        json.dump(metadata, stream, indent=2)
        stream.write("\n")

    for row in pooled_rows:
        print(
            f"{row['source_ordering']}: n={row['proposals']:,}, "
            f"mean accProb={row['mean_accProb']:.6f}, "
            f"median={row['median_accProb']:.6f}, "
            f"q25-q75={row['q25_accProb']:.6f}-{row['q75_accProb']:.6f}",
            flush=True,
        )
    for row in flip_rows:
        print(
            f"Observed {row['observed_ordering_flip']}: n={row['proposals']:,}, "
            f"mean accProb={row['mean_accProb'] or 'n/a'}",
            flush=True,
        )


if __name__ == "__main__":
    main()
