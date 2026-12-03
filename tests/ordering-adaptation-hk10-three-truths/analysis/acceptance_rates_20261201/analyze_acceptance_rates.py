#!/usr/bin/env python3
"""Summarize realized acceptance and accProb by pre-proposal ordering."""

import csv
import json
import re
from pathlib import Path

import numpy as np
import ROOT
import yaml


ROOT.gROOT.SetBatch(True)
OUTPUT = Path(__file__).resolve().parent
CAMPAIGN = OUTPUT.parents[1]
RUNNERS = Path(
    "/home/ppe/d/driley/Projects/hk_umbrella_window_allocation/"
    "MaCh3-batch-manager/runners"
)
FITS = ("dcp_m1601", "dcp_zero", "dcp_p1601")
PARAMETERS = ("sin2th_12", "sin2th_23", "sin2th_13", "delm2_12", "delm2_23", "delta_cp")
PERIODS = {
    "full_chain": (1, 499999),
    "rm_adaptation": (50001, 399999),
    "frozen": (400000, 499999),
}


def summarize(fit, window, center, period, ordering, accepted, probabilities, crossings):
    n = len(accepted)
    return {
        "fit": fit,
        "window": window,
        "center_degrees": center,
        "period": period,
        "first_step": PERIODS[period][0],
        "last_step": PERIODS[period][1],
        "source_ordering": ordering,
        "proposals": n,
        "accepted": int(accepted.sum()),
        "acceptance_fraction": float(accepted.mean()) if n else "",
        "sum_accProb": float(probabilities.sum()),
        "mean_accProb": float(probabilities.mean()) if n else "",
        "accepted_ordering_crossings": int(crossings.sum()),
    }


def write_csv(path, rows):
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    rows = []
    for fit in FITS:
        runner = RUNNERS / f"ordering_dcp_adapt_hk10yr_{fit}_30w_500k_20261129"
        manifest = json.loads((runner / "status/burnin_stage_status.json").read_text())
        if not manifest["passed"] or set(manifest["completed_task_ids"]) != set(range(30)):
            raise RuntimeError(f"Incomplete workflow: {runner}")
        centers = {
            int(fields[0]): float(fields[1])
            for fields in map(str.split, (runner / "umbrella_centers.txt").read_text().splitlines())
        }
        for window in range(30):
            path = CAMPAIGN / fit / f"output/burnin_window_{window}.root"
            root_file = ROOT.TFile.Open(str(path), "READ")
            if not root_file or root_file.IsZombie() or root_file.TestBit(ROOT.TFile.kRecovered):
                raise RuntimeError(f"Invalid ROOT file: {path}")
            tree = root_file.Get("posteriors")
            macro = root_file.Get("MaCh3_Config")
            required = ["step", "accProb", *PARAMETERS]
            if (not tree or not macro or tree.GetEntries() != 500000
                    or any(not tree.GetBranch(name) for name in required)):
                raise RuntimeError(f"Missing data or unexpected length: {path}")
            config = yaml.safe_load("\n".join(str(line.GetString()) for line in macro.GetListOfLines()))
            settings = config["AdaptionOptions"]["Settings"]
            if (config["General"]["StatOnly"] is not True
                    or config["General"]["Systematics"]["OscFix"] != ["baseline", "density"]
                    or settings["StartThrow"] != 50000 or settings["EndUpdate"] != 400000):
                raise RuntimeError(f"Unexpected fit settings: {path}")
            root_file.Close()
            arrays = ROOT.RDataFrame("posteriors", str(path)).AsNumpy(required)
            steps = np.asarray(arrays["step"], dtype=np.int64)
            probabilities = np.asarray(arrays["accProb"], dtype=float)
            states = [np.asarray(arrays[name], dtype=float) for name in PARAMETERS]
            ordering = np.sign(arrays["delm2_23"])
            if (not np.array_equal(steps, np.arange(500000))
                    or not np.all(np.isfinite(probabilities))
                    or np.any((probabilities < 0) | (probabilities > 1))
                    or any(not np.all(np.isfinite(state)) for state in states)
                    or np.any(ordering == 0)):
                raise RuntimeError(f"Invalid posterior values: {path}")
            accepted = np.logical_or.reduce([state[1:] != state[:-1] for state in states])
            log = runner / f"screen_output/output_burnin_{window}.txt"
            counts = re.findall(r"(\d+) steps were accepted\.", log.read_text())
            if not counts or int(counts[-1]) - int(accepted.sum()) not in (0, 1):
                raise RuntimeError(f"State-change acceptances do not reconcile with {log}")
            crossings = ordering[1:] != ordering[:-1]
            if np.any(crossings & ~accepted):
                raise RuntimeError(f"Ordering changed without acceptance: {path}")
            for period, (first, last) in PERIODS.items():
                period_mask = (steps[1:] >= first) & (steps[1:] <= last)
                for label, sign in (("total", None), ("NO", 1), ("IO", -1)):
                    mask = period_mask if sign is None else period_mask & (ordering[:-1] == sign)
                    rows.append(summarize(
                        fit, window, centers[window], period, label,
                        accepted[mask], probabilities[1:][mask], crossings[mask],
                    ))
            print(f"{fit}: {window + 1}/30 windows analyzed and accepted count reconciled", flush=True)

    pooled = []
    for fit in FITS:
        for period in PERIODS:
            for ordering in ("total", "NO", "IO"):
                selected = [r for r in rows if (r["fit"], r["period"], r["source_ordering"])
                            == (fit, period, ordering)]
                n = sum(r["proposals"] for r in selected)
                count = sum(r["accepted"] for r in selected)
                prob_sum = sum(r["sum_accProb"] for r in selected)
                pooled.append({
                    "fit": fit, "period": period, "source_ordering": ordering,
                    "proposals": n, "accepted": count,
                    "acceptance_fraction": count / n if n else "",
                    "mean_accProb": prob_sum / n if n else "",
                    "accepted_ordering_crossings": sum(r["accepted_ordering_crossings"] for r in selected),
                })
    results = OUTPUT / "results"
    results.mkdir(parents=True, exist_ok=True)
    write_csv(results / "acceptance_by_window_period_ordering.csv", rows)
    write_csv(results / "acceptance_pooled_by_truth_period_ordering.csv", pooled)
    metadata = {
        "fits": list(FITS), "windows_per_fit": 30, "entries_per_chain": 500000,
        "periods_inclusive": PERIODS,
        "grouping": "Source ordering from the preceding saved delm2_23 state.",
        "accepted_method": "Any change in the six oscillation parameter states; counts reconcile with each worker log, allowing 0 or 1 acceptance in the excluded first row.",
        "first_row": "Excluded from every full-chain statistic because its source state is not saved.",
        "pooled_method": "Proposal-weighted counts and probabilities, not an unweighted mean of window rates.",
        "limitations": "Source-order rates include flips and local proposals; they are not the RM-eligible acceptance rate. Rejected cross-order proposals cannot be identified without saved candidate values. No independent-binomial error bars are assumed for these correlated adaptive chains.",
    }
    with (results / "method.json").open("x") as stream:
        json.dump(metadata, stream, indent=2)
        stream.write("\n")
    lines = [
        "# Acceptance rates for the three HK10-year truth points", "",
        "Realized acceptance is inferred from saved state changes and reconciled",
        "against every worker's final accepted-step count. NO/IO denotes the",
        "**source ordering before the proposal**, including both local and flip",
        "proposals. It is not the subset targeted at 23% by Robbins-Monro.", "",
        "Rates are proposal-weighted across all 30 windows per truth.", "",
        "| Fit | Period | Ordering | Proposals | Accepted | Acceptance | Mean accProb |",
        "|---|---|---|---:|---:|---:|---:|",
    ]
    for row in pooled:
        rate = f"{100 * row['acceptance_fraction']:.3f}%" if row["proposals"] else "n/a"
        probability = f"{100 * row['mean_accProb']:.3f}%" if row["proposals"] else "n/a"
        lines.append(f"| {row['fit']} | {row['period']} | {row['source_ordering']} | "
                     f"{row['proposals']:,} | {row['accepted']:,} | {rate} | {probability} |")
    lines.extend([
        "", "## Selections and outputs", "",
        "- Full chain: steps 1-499999; step 0 is excluded because its source state is not saved.",
        "- RM adaptation: steps 50001-399999, including proposals excluded from RM updates.",
        "- Frozen: steps 400000-499999.",
        "- No samples in a sector means an undefined rate, not zero acceptance.",
        "- Accepted crossings are counted, but rejected cross-order attempts cannot be identified.",
        "- These statistics do not establish convergence or provide independent-binomial error bars.",
        "", "[Per-window statistics](results/acceptance_by_window_period_ordering.csv)",
        "| [Pooled statistics](results/acceptance_pooled_by_truth_period_ordering.csv)",
        "| [Method](results/method.json)",
        "| [Analysis script](analyze_acceptance_rates.py)", "",
    ])
    with (OUTPUT / "README.md").open("x") as stream:
        stream.write("\n".join(lines))
    for row in pooled:
        if row["period"] == "frozen":
            print(row, flush=True)


if __name__ == "__main__":
    main()
