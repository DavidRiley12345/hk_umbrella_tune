#!/usr/bin/env python3
"""Print per-chain proposal categories and acceptance rates as CSV.

Mask bit 0 is the ordering flip gate; bit 1 is the theta23 flip gate.
Source and target describe the proposed move before acceptance.
"""

import argparse
from collections import Counter
import csv
import sys

import ROOT


def summarize(path, writer):
    root_file = ROOT.TFile.Open(path, "READ")
    if not root_file or root_file.IsZombie():
        raise ValueError(f"Cannot open ROOT file: {path}")
    try:
        tree = root_file.Get("posteriors")
        if not tree or not tree.InheritsFrom("TTree") or tree.GetEntries() == 0:
            raise ValueError(f"Missing or empty posteriors tree: {path}")
        branches = ("proposal_source_ordering", "proposal_target_ordering",
                    "proposal_flip_mask", "proposal_accepted")
        missing = [name for name in branches if not tree.GetBranch(name)]
        if missing:
            raise ValueError(f"Missing diagnostic branches in {path}: {', '.join(missing)}")
        counts = Counter()
        for entry in tree:
            source = int(entry.proposal_source_ordering)
            target = int(entry.proposal_target_ordering)
            mask = int(entry.proposal_flip_mask)
            if source not in (-1, 0, 1) or target not in (-1, 0, 1) or mask not in range(4):
                raise ValueError(f"Invalid diagnostic values in {path}: {source}, {target}, {mask}")
            counts[(source, target, mask, bool(entry.proposal_accepted))] += 1
        ordering = {-1: "invalid", 0: "NO", 1: "IO"}
        flips = ("none", "ordering", "theta23", "ordering+theta23")
        for source, target, mask in sorted({key[:3] for key in counts}):
            accepted = counts[(source, target, mask, True)]
            rejected = counts[(source, target, mask, False)]
            total = accepted + rejected
            writer.writerow((path, ordering[source], ordering[target], flips[mask],
                             accepted, rejected, total, accepted / total))
    finally:
        root_file.Close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("chains", nargs="+", help="Burn-in or continuation ROOT files")
    args = parser.parse_args()
    ROOT.gROOT.SetBatch(True)
    writer = csv.writer(sys.stdout)
    writer.writerow(("chain", "source_ordering", "proposed_ordering", "flip_gates",
                     "accepted", "rejected", "proposals", "acceptance_fraction"))
    for path in args.chains:
        summarize(path, writer)


if __name__ == "__main__":
    main()
